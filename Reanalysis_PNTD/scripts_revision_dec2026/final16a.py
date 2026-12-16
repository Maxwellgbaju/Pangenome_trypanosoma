import os, re, glob, subprocess, collections, tempfile, gzip, statistics, pickle
SINGLE = set()
from multiprocessing import Pool
import numpy as np
BASE = os.environ.get("BASE", ".")
def sh(c): return subprocess.run(c, shell=True, capture_output=True, text=True).stdout
G0 = BASE + "/01_genomes_annotations/TREU927/"
def _first(pat):
    L = [f for f in glob.glob(G0 + "*") if re.search(pat, f)]
    return L[0] if L else ""
REF = _first(r"\.(fna|fa|fasta)$"); GFF = _first(r"\.gff3?(\.gz)?$")
MONO = ["MU10", "MU09", "RoTat", "STIB805", "OVI", "Dodola", "TeApND1", "BoTat", "IVM"]
PLEO = ["Antat", "STIB247", "EATRO2340", "EATRO3", "STIB900", "ABBA", "STIB386"]
REPEAT = re.compile(r"VSG|variant surface|expression site|ESAG|GRESAG|RHS|retrotransposon|transposon|ISG|trans-sialidase|MASP|surface protein|surface glycoprotein", re.I)
CT = {}; _a = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"; _i = 0
for _x in "TCAG":
    for _y in "TCAG":
        for _z in "TCAG": CT[_x + _y + _z] = _a[_i]; _i += 1
comp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
RX = re.compile(r"[ACGTacgt\+\-]")
def lab(n):
    st = os.path.basename(n)[:-4]
    for t in MONO + PLEO:
        if st.lower().startswith(t.lower()): return st, "Mono" if t in MONO else "Pleo"
    return st, "?"
def load_genes():
    genes = collections.OrderedDict()
    for l in (gzip.open(GFF, "rt") if GFF.endswith(".gz") else open(GFF)):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS": continue
        m = re.search(r"locus_tag=([^;]+)", f[8]) or re.search(r"Parent=([^;]+)", f[8])
        if not m: continue
        d = genes.setdefault(m.group(1), {"chrom": f[0], "strand": f[6], "segs": set(), "prod": ""})
        d["segs"].add((int(f[3]), int(f[4])))
        pi = re.search(r"protein_id=([^;]+)", f[8])
        if pi and "pid" not in d: d["pid"] = pi.group(1)
        pm = re.search(r"product=([^;]+)", f[8])
        if pm and not d["prod"]: d["prod"] = pm.group(1)[:50]
    return genes
def sfrac(codon, j):
    ref = CT.get("".join(codon))
    if ref is None or ref == "*": return None
    syn = 0
    for alt in "ACGT":
        if alt == codon[j]: continue
        c2 = codon[:]; c2[j] = alt
        if CT.get("".join(c2)) == ref: syn += 1
    return syn / 3.0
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
        sf = [sfrac(cs[k // 3 * 3:k // 3 * 3 + 3], k % 3) for k in range(len(cs))]
        models.append((pos, cs, d["strand"], sf))
        for k, p in enumerate(pos): pos2[p] = (gi, k)
    return models, pos2
def parse(b):
    snp = collections.Counter(); ind = 0; i = 0; n = len(b)
    while i < n:
        c = b[i]
        if c == "^": i += 2; continue
        if c == "$": i += 1; continue
        if c in "+-":
            j = i + 1
            while j < n and b[j].isdigit(): j += 1
            L = int(b[i + 1:j]); ind += 1; i = j + L; continue
        u = c.upper()
        if u in "ACGT": snp[u] += 1
        i += 1
    return snp, ind
def process(lines, models, pos2, n):
    acc = {}
    for ln in lines:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 3 + 3 * n: continue
        hit = pos2.get(int(f[1]))
        if hit is None: continue
        gi, k = hit; mo = models[gi]
        if mo is None: continue
        pos, cs, strand, sf = mo; s = sf[k]
        if s is None: continue
        A = acc.get(gi)
        if A is None: A = acc[gi] = np.zeros((n, 7))
        cod = k // 3 * 3
        for si in range(n):
            d = int(f[3 + 3 * si])
            if d < 8: continue
            b = f[4 + 3 * si]
            if "*" in b and b.count("*") >= 0.5 * d: continue
            a = A[si]; a[0] += 1; a[1] += s; a[2] += 1 - s
            if not RX.search(b): continue
            snp, ind = parse(b)
            if not snp or ind >= 0.5 * d: continue
            top, v = snp.most_common(1)[0]; fr = v / d
            if fr >= 0.8: col = 3
            elif fr >= 0.25 and v >= 4: col = 5
            else: continue
            ab = top if strand == "+" else comp[top]
            codon = cs[cod:cod + 3]; alt = codon[:]; alt[k - cod] = ab
            a[col + (0 if CT.get("".join(alt)) == CT.get("".join(codon)) else 1)] += 1
    return acc
def work(args):
    chrom, glist, paths = args; n = len(paths)
    seq = "".join(sh("samtools faidx %s %s" % (REF, chrom)).split("\n")[1:]).upper()
    models, pos2 = build_maps(glist, seq)
    bed = tempfile.mktemp(suffix=".bed", dir="/tmp")
    with open(bed, "w") as fh:
        for s, e in sorted(set((s, e) for g, d in glist for s, e in d["segs"])): fh.write("%s\t%d\t%d\n" % (chrom, s - 1, e))
    cmd = ["samtools", "mpileup", "-B", "-Q", "20", "-q", "20", "-d", "100000", "-f", REF, "-r", chrom, "-l", bed] + paths
    pr = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    acc = process(pr.stdout, models, pos2, n); pr.wait(); os.remove(bed)
    rows = {}
    for gi, (g, d) in enumerate(glist):
        mo = models[gi]
        if mo is None: continue
        allp = [p for s, e in d["segs"] for p in (s, e)]
        rows[g] = dict(chrom=chrom, start=min(allp), end=max(allp), len=len(mo[0]), prod=d["prod"], pid=d.get("pid", ""), acc=acc.get(gi, np.zeros((n, 7))))
    return rows
def analyse(rows, names, L, rng):
    ok = [g for g in rows if rows[g]["chrom"] in L and rows[g]["len"] > 0]
    ev = np.array([[rows[g]["acc"][si, 0] / rows[g]["len"] >= 0.8 for si in range(len(names))] for g in ok])
    A = np.array([rows[g]["acc"] for g in ok])
    dist = np.array([min(rows[g]["start"], L[rows[g]["chrom"]] - rows[g]["end"]) for g in ok], float)
    rep = np.array([bool(REPEAT.search(rows[g]["prod"])) for g in ok])
    sc = np.array([rows[g].get("pid", "") in SINGLE for g in ok])
    print("single-copy genes (one TREU927 gene in the orthogroup): %d of %d analysed" % (sc.sum(), len(ok)))
    def tot(mask, het):
        T = (A * mask[:, :, None]).sum(axis=1)
        Sd = T[:, 3] + (0.5 * T[:, 5] if het else 0); Nd = T[:, 4] + (0.5 * T[:, 6] if het else 0)
        return T[:, 1], T[:, 2], Sd, Nd
    def pp(S, N, Sd, Nd, idx):
        s = Sd[idx].sum() / max(S[idx].sum(), 1e-9); nn = Nd[idx].sum() / max(N[idx].sum(), 1e-9); return s, nn, nn / s if s > 0 else np.nan
    def boot(S, N, Sd, Nd, near, far, B=2000):
        r1 = []; r2 = []
        for _ in range(B):
            a = rng.choice(near, len(near)); b = rng.choice(far, len(far))
            sa, na, wa = pp(S, N, Sd, Nd, a); sb, nb, wb = pp(S, N, Sd, Nd, b)
            if sb > 0 and sa > 0 and wb > 0: r1.append(sa / sb); r2.append(wa / wb)
        return np.percentile(r1, [2.5, 97.5]), np.percentile(r2, [2.5, 97.5])
    full = ev.all(axis=1); some = ev.sum(axis=1) >= max(1, len(names) // 2)
    sets = [("all genes callable in at least half of the isolates, homozygous differences", some, None, False),
            ("excluding repeat/surface families", some & ~rep, None, False),
            ("genes callable in all %d isolates" % len(names), full, None, False),
            ("single-copy genes, excluding repeat/surface families, homozygous", some & sc & ~rep, None, False),
            ("single-copy genes, excluding repeat/surface families, homozygous plus half-weight heterozygous", some & sc & ~rep, None, True),
            ("homozygous plus half-weight heterozygous", some, None, True)]
    for tag, gm, _, het in sets:
        S, N, Sd, Nd = tot(ev.astype(float), het)
        for w in (250000, 100000):
            near = np.where(gm & (dist <= w))[0]; far = np.where(gm & (dist > w))[0]
            if len(near) < 20 or len(far) < 20: print("   %s, <%d kb: too few genes (%d near, %d far)" % (tag, w // 1000, len(near), len(far))); continue
            sa, na, wa = pp(S, N, Sd, Nd, near); sb, nb, wb = pp(S, N, Sd, Nd, far); c1, c2 = boot(S, N, Sd, Nd, near, far)
            print("== %s; <%d kb (%d near, %d far genes)" % (tag, w // 1000, len(near), len(far)))
            print("   pS near %.5f far %.5f ratio %.2f (95%% CI %.2f-%.2f);  pN near %.5f far %.5f;  pN/pS near %.3f far %.3f ratio %.2f (95%% CI %.2f-%.2f)" % (sa, sb, sa / sb, c1[0], c1[1], na, nb, wa, wb, wa / wb, c2[0], c2[1]))
    print("== per isolate (homozygous, genes callable in that isolate, <250 kb): ratio of pS near/far and of pN/pS near/far")
    rr = []
    for si, nm in enumerate(names):
        m = ev[:, si]; T = A[:, si, :] * m[:, None]
        near = m & (dist <= 250000); far = m & (dist > 250000)
        if near.sum() < 20 or far.sum() < 20: continue
        def pr(ix):
            s = T[ix, 3].sum() / max(T[ix, 1].sum(), 1e-9); n_ = T[ix, 4].sum() / max(T[ix, 2].sum(), 1e-9); return s, n_
        sa, na = pr(near); sb, nb = pr(far)
        if sa > 0 and sb > 0 and na > 0 and nb > 0: rr.append((nm, sa / sb, (na / sa) / (nb / sb)))
    for nm, a, b in rr: print("   %-24s pS ratio %.2f   pN/pS ratio %.2f" % (nm, a, b))
    if rr: print("   isolates with pS ratio >1: %d of %d; with pN/pS ratio >1: %d of %d; median pS ratio %.2f, median pN/pS ratio %.2f" % (sum(1 for x in rr if x[1] > 1), len(rr), sum(1 for x in rr if x[2] > 1), len(rr), statistics.median(x[1] for x in rr), statistics.median(x[2] for x in rr)))
if __name__ == "__main__":
    bams = [b for b in glob.glob(BASE + "/16_replication_isolates/**/*.bam", recursive=True) if "sub10" not in b]
    ivm = sh("find %s -maxdepth 6 -name ivm_t1_vs_TREU927.sorted.bam | head -1" % BASE).strip()
    if ivm: bams.append(ivm)
    best = {}
    for b in bams:
        k, c = lab(b)
        if k not in best or os.path.getsize(b) > os.path.getsize(best[k][0]): best[k] = (b, c)
    names = list(best); paths = [best[k][0] for k in names]
    L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(REF + ".fai") if l.startswith("NC_")}
    ogf = os.environ.get("OGF") or sh("find %s -name Orthogroups.tsv | head -1" % BASE).strip()
    if ogf:
        oh = open(ogf).readline().rstrip("\n").split("\t"); it = [i for i, h in enumerate(oh) if "TREU927" in h or "GCF_000002445" in h]
        if it:
            for l in list(open(ogf))[1:]:
                f = l.rstrip("\n").split("\t")
                if len(f) > it[0]:
                    t = [x.strip() for x in f[it[0]].split(",") if x.strip()]
                    if len(t) == 1: SINGLE.add(t[0])
    print("orthogroups:", ogf, "| single-copy TREU927 proteins:", len(SINGLE))
    genes = load_genes(); by = collections.defaultdict(list)
    for g, d in genes.items():
        if d["chrom"] in L: by[d["chrom"]].append((g, d))
    jobs = sorted(((c, l, paths) for c, l in by.items()), key=lambda x: -len(x[1]))
    print("== %d isolates, %d genes on %d nuclear chromosome accessions; samtools mpileup (depth>=8, MAPQ>=20, BQ>=20, no BAQ)" % (len(names), sum(len(v) for v in by.values()), len(jobs)), flush=True)
    rows = {}
    with Pool(min(8, os.cpu_count() or 4, len(jobs))) as pool:
        for r in pool.imap_unordered(work, jobs):
            rows.update(r); print("  done %s (%d genes)" % (next(iter(r.values()))["chrom"] if r else "?", len(r)), flush=True)
    pickle.dump((rows, names, L), open("/tmp/pn_rows.pkl", "wb"))
    print("\npS and pN are substitutions per synonymous / nonsynonymous site relative to TREU927 (divergence from the reference, not within-population diversity)")
    analyse(rows, names, L, np.random.default_rng(1))
    print("\ndone")
