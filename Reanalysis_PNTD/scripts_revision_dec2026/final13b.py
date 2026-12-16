import os, re, glob, subprocess, collections, itertools, sys, tempfile, gzip
from multiprocessing import Pool
BASE = os.environ.get("BASE", ".")
def sh(c):
    return subprocess.run(c, shell=True, capture_output=True, text=True).stdout
G = BASE + "/01_genomes_annotations/TREU927/"
def _first(pat):
    L = [f for f in glob.glob(G + "*") if re.search(pat, f)]
    return L[0] if L else ""
REF = _first(r"\.(fna|fa|fasta)$"); GFF = _first(r"\.gff3?(\.gz)?$")
MONO = ["MU10", "MU09", "RoTat", "STIB805", "OVI", "Dodola", "TeApND1", "BoTat", "IVM"]
PLEO = ["Antat", "STIB247", "EATRO2340", "EATRO3", "STIB900", "ABBA", "STIB386"]
LIN = {"evansiA": ["RoTat1.2", "MU09", "STIB805"], "evansiB": ["MU10", "ivm_t1"], "OVItype": ["OVI", "Dodola943", "TeApND1"],
       "BoTat": ["BoTat"], "brucei": ["STIB247", "Antat9013"], "rhodesiense": ["EATRO3", "STIB900", "EATRO2340"], "gambiense2": ["ABBA", "STIB386"]}
MONOL = ["evansiA", "evansiB", "OVItype", "BoTat"]
REPEAT = re.compile(r"VSG|variant surface|expression site|ESAG|GRESAG|RHS|retrotransposon|transposon|ISG|trans-sialidase|MASP|surface protein|surface glycoprotein", re.I)
CT = {}; _a = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"; _i = 0
for _x in "TCAG":
    for _y in "TCAG":
        for _z in "TCAG": CT[_x + _y + _z] = _a[_i]; _i += 1
comp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
RX = re.compile(r"[ACGTacgt\+\-]")
def lab(n):
    st = os.path.basename(n)[:-4]
    for t in MONO:
        if st.lower().startswith(t.lower()): return st, "Mono"
    for t in PLEO:
        if st.lower().startswith(t.lower()): return st, "Pleo"
    return st, "?"
def load_genes():
    genes = collections.OrderedDict()
    op = gzip.open if GFF.endswith(".gz") else open
    for l in op(GFF, "rt"):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS": continue
        m = re.search(r"locus_tag=([^;]+)", f[8]) or re.search(r"Parent=([^;]+)", f[8])
        if not m: continue
        d = genes.setdefault(m.group(1), {"chrom": f[0], "strand": f[6], "segs": set(), "prod": ""})
        d["segs"].add((int(f[3]), int(f[4])))
        pm = re.search(r"product=([^;]+)", f[8])
        if pm and not d["prod"]: d["prod"] = pm.group(1)[:50]
    return genes
def build_maps(glist, seq):
    pos2 = {}; models = []
    for gi, (g, d) in enumerate(glist):
        segs = sorted(d["segs"]); pos = []
        if d["strand"] == "+":
            for s, e in segs: pos += range(s, e + 1)
        else:
            for s, e in sorted(segs, reverse=True): pos += range(e, s - 1, -1)
        if len(pos) % 3: models.append(None); continue
        cs = [seq[p - 1] if d["strand"] == "+" else comp.get(seq[p - 1], "N") for p in pos]
        models.append((pos, cs, d["strand"]))
        for k, p in enumerate(pos): pos2[p] = (gi, k)
    return models, pos2
def parse(b):
    snp = collections.Counter(); ind = collections.Counter(); i = 0; n = len(b)
    while i < n:
        c = b[i]
        if c == "^": i += 2; continue
        if c == "$": i += 1; continue
        if c in "+-":
            j = i + 1
            while j < n and b[j].isdigit(): j += 1
            L = int(b[i + 1:j]); ind[L if c == "+" else -L] += 1; i = j + L; continue
        u = c.upper()
        if u in "ACGT": snp[u] += 1
        i += 1
    return snp, ind
def process(lines, models, pos2, n):
    cov = collections.defaultdict(lambda: [0] * n); lof = collections.defaultdict(lambda: collections.defaultdict(list))
    for ln in lines:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 3 + 3 * n: continue
        hit = pos2.get(int(f[1]))
        if hit is None: continue
        gi, k = hit; mo = models[gi]
        if mo is None: continue
        pos, cs, strand = mo
        for si in range(n):
            d = int(f[3 + 3 * si])
            if d < 8: continue
            cov[gi][si] += 1
            b = f[4 + 3 * si]
            if not RX.search(b): continue
            snp, ind = parse(b)
            if ind:
                L, v = max(ind.items(), key=lambda x: x[1])
                if v / d >= 0.8 and L % 3 != 0: lof[gi][si].append("fs%+d@%d" % (L, k // 3 + 1)); continue
            if snp:
                a, v = snp.most_common(1)[0]
                if v / d >= 0.8:
                    ab = a if strand == "+" else comp[a]; cod = k // 3 * 3
                    codon = cs[cod:cod + 3]; alt = codon[:]; alt[k - cod] = ab
                    ra, aa = CT.get("".join(codon)), CT.get("".join(alt))
                    if aa == "*" and ra != "*": lof[gi][si].append("stop@%d" % (k // 3 + 1))
                    elif cod == 0 and "".join(alt) != "ATG" and "".join(codon) == "ATG": lof[gi][si].append("startloss")
    return cov, lof
def work(args):
    chrom, glist, paths = args; n = len(paths)
    seq = "".join(sh("samtools faidx %s %s" % (REF, chrom)).split("\n")[1:]).upper()
    models, pos2 = build_maps(glist, seq)
    bed = tempfile.mktemp(suffix=".bed", dir="/tmp")
    segs = sorted(set((s, e) for g, d in glist for s, e in d["segs"]))
    with open(bed, "w") as fh:
        for s, e in segs: fh.write("%s\t%d\t%d\n" % (chrom, s - 1, e))
    cmd = ["samtools", "mpileup", "-B", "-Q", "20", "-q", "20", "-d", "100000", "-f", REF, "-r", chrom, "-l", bed] + paths
    pr = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    cov, lof = process(pr.stdout, models, pos2, n); pr.wait(); os.remove(bed)
    rows = {}
    for gi, (g, d) in enumerate(glist):
        mo = models[gi]
        prot = "".join(CT.get("".join(mo[1][i:i + 3]), "?") for i in range(0, len(mo[1]), 3)) if mo and g in ("Tb927.5.2580", "Tb927.2.4020") else ""
        rows[g] = {"len": len(mo[0]) if mo else -1, "cov": list(cov[gi]) if gi in cov else [0] * n, "lof": {si: v for si, v in lof[gi].items()} if gi in lof else {}, "prod": d["prod"], "chrom": chrom, "prot": prot}
    return rows
def analyse(rows, names, cls):
    n = len(names); lin_of = {}
    for l, toks in LIN.items():
        for si, nm in enumerate(names):
            if any(nm.lower().startswith(t.lower()) for t in toks): lin_of[si] = l
    members = {l: [si for si in range(n) if lin_of.get(si) == l] for l in LIN}
    status = {}
    for g, r in rows.items():
        if r["len"] <= 0: continue
        status[g] = [None if r["cov"][si] / r["len"] < 0.8 else (1 if r["lof"].get(si) else 0) for si in range(n)]
    return lin_of, members, status
def score_tables(status, members, genes_keep):
    A = {}; B = {}
    for g in genes_keep:
        s = status[g]
        A[g] = {l: bool(m) and all(s[si] == 1 for si in m) for l, m in members.items()}
        B[g] = {l: any(s[si] == 1 for si in m) for l, m in members.items()}
    return A, B
def score(A, B, S, kmin):
    out = []
    for g in A:
        if sum(A[g][l] for l in S) >= kmin and not any(B[g][l] for l in A[g] if l not in S): out.append(g)
    return out
def report(rows, names, cls):
    lin_of, members, status = analyse(rows, names, cls)
    with open("/tmp/lof_scan_calls.tsv", "w") as fh:
        fh.write("gene\tchrom\tproduct\tlen\t" + "\t".join(names) + "\n")
        for g, r in rows.items():
            fh.write("%s\t%s\t%s\t%d\t%s\n" % (g, r["chrom"], r["prod"], r["len"], "\t".join("NA" if (r["len"] <= 0 or r["cov"][si] / r["len"] < 0.8) else (",".join(r["lof"][si]) if si in r["lof"] and r["lof"][si] else "0") for si in range(len(names)))))
    print("\n== [A] lineages:", "; ".join("%s=%s" % (l, ",".join(names[si] for si in m)) for l, m in members.items()))
    print("== [B] genes evaluable (coverage >=0.8 at depth >=8) and genes with a homozygous LoF, per isolate")
    for si, nm in enumerate(names):
        ev = sum(1 for g in status if status[g][si] is not None); lf = sum(1 for g in status if status[g][si] == 1)
        print("   %-26s %-5s evaluable %5d  LoF %4d" % (nm, cls[nm], ev, lf))
    import statistics
    for tag, keepf in (("all genes", lambda g: True), ("excluding repeat/surface families", lambda g: not REPEAT.search(rows[g]["prod"]))):
        keep = [g for g in status if keepf(g)]; A, B = score_tables(status, members, keep)
        print("\n== [C] shared homozygous loss-of-function across monomorphic lineages (%s; %d genes); lineage-intact null over all 35 assignments" % (tag, len(keep)))
        for kmin in (4, 3, 2):
            obs = len(score(A, B, MONOL, kmin)); null = [len(score(A, B, list(S), kmin)) for S in itertools.combinations(list(LIN), 4)]
            p = sum(1 for x in null if x >= obs) / len(null)
            print("   in >=%d of 4 monomorphic lineages and in no pleomorphic isolate: observed %d; null mean %.2f, max %d; p = %.3f" % (kmin, obs, statistics.mean(null), max(null), p))
        if tag == "all genes":
            hits = score(A, B, MONOL, 3)
            print("   observed genes (>=3 lineages), up to 20:")
            for g in hits[:20]:
                ex = [(names[si], rows[g]["lof"][si][0]) for si in range(len(names)) if si in rows[g]["lof"] and rows[g]["lof"][si]][:3]
                print("     %-14s %-44s %s" % (g, rows[g]["prod"], ex))
    print("\n== [D] sanity: the two genes checked before, and the numbering of Tb927.5.2580")
    for g in ("Tb927.2.4020", "Tb927.5.2580"):
        if g in rows: print("   %s status per isolate:" % g, status.get(g))
    p = rows.get("Tb927.5.2580", {}).get("prot", "")
    if p: print("   Tb927.5.2580 reference protein (%d aa): residue 93 = %s, 149 = %s, 241 = %s" % (len(p), p[92:93], p[148:149], p[240:241]))
    print("\ndone; calls saved to /tmp/lof_scan_calls.tsv")


if __name__ == "__main__":
    bams = [b for b in glob.glob(BASE + "/16_replication_isolates/**/*.bam", recursive=True) if "sub10" not in b]
    ivm = sh("find %s -maxdepth 6 -name ivm_t1_vs_TREU927.sorted.bam | head -1" % BASE).strip()
    if ivm: bams.append(ivm)
    best = {}
    for b in bams:
        k, c = lab(b)
        if k not in best or os.path.getsize(b) > os.path.getsize(best[k][0]): best[k] = (b, c)
    names = list(best); paths = [best[k][0] for k in names]; cls = {k: best[k][1] for k in names}
    genes = load_genes(); by = collections.defaultdict(list)
    for g, d in genes.items(): by[d["chrom"]].append((g, d))
    jobs = sorted(((c, l, paths) for c, l in by.items()), key=lambda x: -len(x[1]))
    print("== %d isolates, %d CDS-bearing genes on %d sequences; scanning with samtools mpileup (depth>=8, MAPQ>=20)" % (len(names), len(genes), len(jobs)))
    rows = {}
    with Pool(min(8, os.cpu_count() or 4, len(jobs))) as pool:
        for r in pool.imap_unordered(work, jobs):
            rows.update(r); print("  done %s (%d genes)" % (next(iter(r.values()))["chrom"], len(r)), flush=True)
    report(rows, names, cls)
