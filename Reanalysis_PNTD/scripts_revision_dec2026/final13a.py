import os, re, glob, subprocess, collections
BASE = os.environ["BASE"]
def sh(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True); return r.stdout
G = BASE + "/01_genomes_annotations/TREU927/"
REF = [f for f in glob.glob(G + "*") if re.search(r"\.(fna|fa|fasta)$", f)][0]
GFF = [f for f in glob.glob(G + "*") if re.search(r"\.gff3?(\.gz)?$", f)][0]
MONO = ["MU10", "MU09", "RoTat", "STIB805", "OVI", "Dodola", "TeApND1", "BoTat", "IVM"]
PLEO = ["Antat", "STIB247", "EATRO2340", "EATRO3", "STIB900", "ABBA", "STIB386"]
def lab(n):
    st = os.path.basename(n)[:-4]
    for t in MONO:
        if st.lower().startswith(t.lower()): return st, "Mono"
    for t in PLEO:
        if st.lower().startswith(t.lower()): return st, "Pleo"
    return st, "?"
bams = [b for b in glob.glob(BASE + "/16_replication_isolates/**/*.bam", recursive=True) if "sub10" not in b]
ivm = sh("find %s -maxdepth 6 -name ivm_t1_vs_TREU927.sorted.bam | head -1" % BASE).strip()
if ivm: bams.append(ivm)
best = {}
for b in bams:
    k, c = lab(b)
    if k not in best or os.path.getsize(b) > os.path.getsize(best[k][0]): best[k] = (b, c)
print("== BAMs used (%d): isolate class size_GB" % len(best))
for k, (b, c) in sorted(best.items(), key=lambda x: x[1][1]):
    print("  %-10s %-5s %5.1f %s" % (k, c, os.path.getsize(b) / 1e9, os.path.basename(b)))
print("  bcftools on PATH:", bool(sh("which bcftools").strip()), "| samtools:", bool(sh("which samtools").strip()))
names = list(best); paths = [best[n][0] for n in names]; cls = {n: best[n][1] for n in names}
targets = ["Tb927.2.4020", "Tb927.5.2580", "Tb927.11.3400"]
lines = [l.rstrip("\n").split("\t") for l in open(GFF) if not l.startswith("#")]
extra = {}
for f in lines:
    if len(f) > 8 and f[2] == "gene" and re.search(r"(Name|gene|gene_synonym|description)=[^;]*(\bRBP10\b|\bZC3H20\b)", f[8]):
        m = re.search(r"locus_tag=([^;]+)", f[8])
        if m and m.group(1) not in targets: extra[m.group(1)] = 1; targets.append(m.group(1))
print("  extra genes found by name (RBP10/ZC3H20):", list(extra) or "none")
CT = {}
b = "TCAG"; aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for x in b:
    for y in b:
        for z in b: CT[x + y + z] = aas[i]; i += 1
comp = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
def parse(bases):
    c = collections.Counter(); ind = 0; i = 0
    while i < len(bases):
        ch = bases[i]
        if ch == "^": i += 2; continue
        if ch == "$": i += 1; continue
        if ch in "+-":
            j = i + 1
            while bases[j].isdigit(): j += 1
            n = int(bases[i + 1:j]); ind += 1; i = j + n; continue
        if ch in ".,": c["ref"] += 1
        elif ch in "*#": c["*"] += 1
        elif ch.upper() in "ACGT": c[ch.upper()] += 1
        i += 1
    return c, ind
res = {}
for g in targets:
    gl = [f for f in lines if len(f) > 8 and re.search(r"(?:=|-)" + re.escape(g) + r"(?:;|$)", f[8])]
    gene = [f for f in gl if f[2] == "gene"]; cds = [f for f in gl if f[2] == "CDS"]
    if not gene: print("\n== %s: not found in GFF" % g); continue
    ch, strand = gene[0][0], gene[0][6]; gs, ge = int(gene[0][3]), int(gene[0][4])
    prod = (re.search(r"description=([^;]+)", gene[0][8]) or [0, ""])[1][:60]
    segs = sorted((int(f[3]), int(f[4])) for f in cds) or [(gs, ge)]
    seq = "".join(l.strip() for l in sh("samtools faidx %s %s:%d-%d" % (REF, ch, gs, ge)).split("\n")[1:]).upper()
    pos = []
    for s, e in (segs if strand == "+" else sorted(segs, reverse=True)):
        pos += list(range(s, e + 1)) if strand == "+" else list(range(e, s - 1, -1))
    base = lambda p: seq[p - gs] if strand == "+" else comp[seq[p - gs]]
    cs = [base(p) for p in pos]; idx = {p: k for k, p in enumerate(pos)}
    print("\n== %s %s:%d-%d (%s) %s | CDS %d nt (%s)" % (g, ch, gs, ge, strand, prod, len(cs), "frame ok" if len(cs) % 3 == 0 else "FRAME CHECK"))
    out = sh("samtools mpileup -aa -B -Q 20 -q 20 -d 100000 -f %s -r %s:%d-%d %s 2>/dev/null" % (REF, ch, gs, ge, " ".join(paths)))
    st = {n: {"dsum": 0, "n": 0, "hom": [], "het": [], "syn": 0, "indel": 0} for n in names}
    for ln in out.split("\n"):
        f = ln.split("\t")
        if len(f) < 3 + 3 * len(names): continue
        p = int(f[1])
        if p not in idx: continue
        k = idx[p]
        for si, n in enumerate(names):
            d = int(f[3 + 3 * si]); c, ind = parse(f[4 + 3 * si]); s = st[n]
            s["dsum"] += d; s["n"] += 1
            tot = sum(v for kk, v in c.items() if kk != "ref") + c["ref"]
            if tot < 8: continue
            if (c["*"] + ind) / tot >= 0.5: s["indel"] += 1; continue
            alts = [(v, kk) for kk, v in c.items() if kk in "ACGT" and kk != f[2].upper()]
            if not alts: continue
            v, a = max(alts); fr = v / tot
            if fr < 0.25 or v < 4: continue
            cod = k // 3 * 3
            if cod + 3 > len(cs): continue
            codon = cs[cod:cod + 3]; ab = a if strand == "+" else comp[a]
            alt = codon[:]; alt[k - cod] = ab
            ra, aa = CT.get("".join(codon), "?"), CT.get("".join(alt), "?")
            if ra == aa: s["syn"] += 1; continue
            (s["hom"] if fr >= 0.8 else s["het"]).append("%s%d%s" % (ra, k // 3 + 1, aa))
    res[g] = st
    for n in sorted(names, key=lambda x: cls[x]):
        s = st[n]
        print("  %-10s %-5s depth %6.0f  hom: %-48s het: %d  syn: %d  indel-pos: %d" % (n, cls[n], s["dsum"] / max(s["n"], 1), (", ".join(s["hom"][:8]) + (" +%d" % (len(s["hom"]) - 8) if len(s["hom"]) > 8 else "")) or "-", len(s["het"]), s["syn"], s["indel"]))
    nm = sum(1 for n in names if cls[n] == "Mono"); npl = sum(1 for n in names if cls[n] == "Pleo")
    allv = collections.defaultdict(lambda: {"Mono": [], "Pleo": []})
    for n in names:
        for v in st[n]["hom"]:
            if cls[n] in ("Mono", "Pleo"): allv[v][cls[n]].append(n)
    print("  homozygous amino-acid changes by class (Mono n=%d, Pleo n=%d):" % (nm, npl))
    for v, d in sorted(allv.items(), key=lambda x: -len(x[1]["Mono"]))[:12]:
        print("    %-8s Mono %d/%d  Pleo %d/%d   %s" % (v, len(d["Mono"]), nm, len(d["Pleo"]), npl, ",".join(d["Mono"][:9]) + (" | " + ",".join(d["Pleo"]) if d["Pleo"] else "")))
print("\ndone")
