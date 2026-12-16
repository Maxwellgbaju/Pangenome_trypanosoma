import os, re, glob, gzip, shutil, subprocess, sys
import numpy as np
BASE = os.environ["BASE"]; G = BASE + "/01_genomes_annotations/"
FRAG = {"NT_165287.1", "NT_165288.1"}
def sh(cmd, t=600):
    try: return subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=t).stdout
    except Exception as e: return ""
def opn(p): return gzip.open(p, "rt") if p.endswith(".gz") else open(p)
def fasta(p):
    h, s = None, []
    with opn(p) as f:
        for l in f:
            if l[0] == ">":
                if h is not None: yield h, "".join(s)
                h, s = l[1:].strip(), []
            else: s.append(l.strip())
    if h is not None: yield h, "".join(s)
def attrs(a): return dict(x.split("=", 1) for x in a.strip().split(";") if "=" in x)
# ---------- TREU927 annotation
T = G + "TREU927/"
fna = glob.glob(T + "*.fna")[0]; gff = glob.glob(T + "*.gff")[0]; faa = glob.glob(T + "*.faa")[0]
L = {h.split()[0]: len(s) for h, s in fasta(fna)}
feat, genes, feats = {}, {}, []
for l in open(gff):
    if l[0] == "#": continue
    c = l.rstrip("\n").split("\t")
    if len(c) < 9: continue
    a = attrs(c[8]); i = a.get("ID", "")
    feat[i] = (c[2], a.get("Parent", ""), a)
    if c[2] == "gene": genes[i] = dict(chrom=c[0], s=int(c[3]), e=int(c[4]), name=a.get("locus_tag", a.get("Name", i)), prod="", prot=[])
    if c[2] in ("mobile_genetic_element", "repeat_region"): feats.append((c[0], (int(c[3]) + int(c[4])) // 2))
def up(i):
    for _ in range(5):
        if i in genes: return i
        i = feat.get(i, ("", "", {}))[1]
    return None
for i, (t, par, a) in feat.items():
    if t in ("CDS", "mRNA", "transcript"):
        g = up(par) if par else None
        if g:
            if a.get("product") and not genes[g]["prod"]: genes[g]["prod"] = a["product"]
            if a.get("protein_id"): genes[g]["prot"].append(a["protein_id"])
prot2gene = {p: g for g, d in genes.items() for p in d["prot"]}
byname = {d["name"]: g for g, d in genes.items()}
print("TREU927: %d genes, %d mobile/repeat features, %d with protein ids" % (len(genes), len(feats), len(prot2gene)))
# ---------- [1] VSG union and the origin of n = 111
print("\n== [1] VSG sets and the origin of n = 111")
protlen = {h.split()[0]: len(s) for h, s in fasta(faa)}
hm = sorted(glob.glob(BASE + "/17_miniprot_audit/vsg/*.hmm"))
sets = {}
for h in hm:
    tag = "PF13206" if "13206" in h else "PF00913" if "00913" in h else None
    if not tag: continue
    out = sh("hmmsearch --noali --tblout /tmp/_v_%s.tbl %s %s >/dev/null 2>&1; cat /tmp/_v_%s.tbl" % (tag, h, faa, tag))
    ids = set(); idsall = set()
    for l in out.split("\n"):
        if not l or l[0] == "#": continue
        c = l.split()
        if float(c[4]) <= 1e-10:
            idsall.add(c[0])
            if protlen.get(c[0], 0) >= 350: ids.add(c[0])
    sets[tag] = ids; sets[tag + "_any"] = idsall
if "PF00913" in sets:
    cand = {"PF00913": sets["PF00913"], "PF13206": sets["PF13206"], "union": sets["PF00913"] | sets["PF13206"],
            "union any length": sets["PF00913_any"] | sets["PF13206_any"]}
    for k, v in cand.items():
        gs = {prot2gene[p] for p in v if p in prot2gene}
        fr = sum(genes[g]["chrom"] in FRAG for g in gs)
        nc = sum(genes[g]["chrom"].startswith("NC_007") for g in gs)
        print("  %-17s proteins %3d  genes %3d  on chr11 fragments %2d  on chr1-10 %3d  other sequences %2d  genes without fragments %3d" % (k, len(v), len(gs), fr, nc, len(gs) - fr - nc, len(gs) - fr))
    VSGU = {prot2gene[p] for p in cand["union"] if p in prot2gene}
else:
    print("  no .hmm profiles found in 17_miniprot_audit/vsg"); VSGU = set()
txt = {g for g, d in genes.items() if re.search(r"variant surface|VSG", d["prod"], re.I)}
print("  annotation text   genes %3d  on chr11 fragments %2d  without fragments %3d" % (len(txt), sum(genes[g]["chrom"] in FRAG for g in txt), sum(genes[g]["chrom"] not in FRAG for g in txt)))
hit = []
for f in sh("find %s -maxdepth 5 -type f \\( -iname '*vsg*' -o -iname '*variant*' \\) ! -name '*.bam' ! -name '*.png' ! -name '*.eps' ! -name '*.pdf' 2>/dev/null | head -60" % BASE).split("\n"):
    if f and os.path.getsize(f) < 5e7:
        try:
            n = sum(1 for _ in open(f, errors="ignore"))
            if n in (111, 112, 113): hit.append("%s (%d lines)" % (f.replace(BASE, "$BASE"), n))
        except Exception: pass
print("  files with 111-113 lines:", "; ".join(hit) if hit else "none")
# ---------- [2] mobile-element permutation test, reproduction of 0.789 then ESAG and VSG
print("\n== [2] mobile-element test: reproduction (20 loci) and the sets that were not re-run")
rng = np.random.default_rng(20261202); N = 10000
cls = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]
ix = {k: i for i, k in enumerate(cls[0])}
dels = {byname[r[ix["locus_name"]]] for r in cls[1:] if r[ix["classification"]] == "TRUE_DELETION" and r[ix["locus_name"]] in byname}
chrfeats = [(c, m) for c, m in feats if c in L and c not in FRAG]
pool = {}
for g, d in genes.items():
    if d["chrom"] in L and d["chrom"] not in FRAG: pool.setdefault(d["chrom"], []).append(d["s"])
def bn(c, p): return min(int(min(p, L[c] - p) / (L[c] / 2) * 10), 9)
def test(S, conv):
    tg = {}
    for g in S:
        d = genes[g]
        if d["chrom"] in FRAG or d["chrom"] not in L: continue
        tg.setdefault(d["chrom"], []).append((d["s"], d["e"]))
    if not tg: return None
    def nd(c, p):
        t = tg[c]
        if conv == "interval": return min(0 if a <= p <= b else min(abs(p - a), abs(p - b)) for a, b in t)
        return min(abs(p - (a + b) // 2) for a, b in t)
    F = [(c, m) for c, m in chrfeats if c in tg]
    obs = np.mean([nd(c, m) for c, m in F])
    cache = {c: {} for c in tg}; draws = np.zeros((N, len(F)))
    for j, (c, m) in enumerate(F):
        b = bn(c, m); cand = [p for p in pool[c] if bn(c, p) == b] or pool[c]
        dv = np.array([nd(c, p) for p in cand], float)
        draws[:, j] = dv[rng.integers(0, len(dv), N)]
    null = draws.mean(1)
    return len(F), len(S), obs, null.mean(), (1 + (null <= obs).sum()) / (N + 1)
def show(lab, S):
    for conv in ("interval", "midpoint"):
        r = test(S, conv)
        if r: print("  %-34s %-8s features %3d targets %3d  obs %7.0f  null %7.0f  ratio %.3f  p %.4f" % (lab, conv, r[0], r[1], r[2], r[3], r[2] / r[3], r[4]))
show("20 loci (expect ~0.789, 255)", dels)
esag = {g for g, d in genes.items() if re.search(r"ESAG|expression site-associated|GRESAG|adenylate cyclase", d["prod"], re.I)}
show("ESAG/GRESAG/adenylate cyclase text", esag)
if VSGU:
    show("VSG union (as published design)", VSGU)
    show("VSG PF00913 only", {prot2gene[p] for p in sets["PF00913"] if p in prot2gene})
show("VSG annotation text", txt)
# ---------- [3] Tb09.244.0810: is the chromosome 10 copy a relocation?
print("\n== [3] Tb09.244.0810 (XP_827757.1): do its neighbours map beside the chromosome 10 copy?")
g0 = byname.get("Tb09.244.0810")
mp = shutil.which("miniprot")
if g0 and mp:
    ch = genes[g0]["chrom"]; order = sorted([g for g, d in genes.items() if d["chrom"] == ch], key=lambda g: genes[g]["s"])
    k = order.index(g0); win = [g for g in order[max(0, k - 10):k + 11] if genes[g]["prot"]]
    seqs = dict((h.split()[0], s) for h, s in fasta(faa))
    with open("/tmp/_nb.faa", "w") as f:
        for g in win: f.write(">%s|%s\n%s\n" % (genes[g]["name"], genes[g]["prot"][0], seqs[genes[g]["prot"][0]]))
    ivm = glob.glob(G + "IVM-t1/*.fna")[0]
    paf = sh("miniprot -t4 --outs=0.4 %s /tmp/_nb.faa 2>/dev/null | grep -v '^##'" % ivm)
    best = {}
    for l in paf.split("\n"):
        c = l.split("\t")
        if len(c) < 12: continue
        q = c[0]; sc = int(c[9])
        if q not in best or sc > best[q][0]: best[q] = (sc, c[5], int(c[7]), float(c[9]) / max(float(c[10]), 1), (int(c[3]) - int(c[2])) / int(c[1]))
    cnt = {}
    for q in [genes[g]["name"] + "|" + genes[g]["prot"][0] for g in win]:
        b = best.get(q)
        if b: cnt[b[1]] = cnt.get(b[1], []) + [b[2]]
        print("  %-30s %s" % (q.split("|")[0], ("%s:%d id~%.2f cov %.2f" % (b[1], b[2], b[3], b[4])) if b else "no hit"))
    print("  hits per IVM-t1 sequence:", "; ".join("%s n=%d span %d-%d kb" % (c, len(v), min(v) // 1000, max(v) // 1000) for c, v in cnt.items()))
else:
    print("  skipped (gene or miniprot not found)")
# ---------- [4] audit rows for the 20 deletions
print("\n== [4] audit rows for the 20 depth-supported deletions (for Table 3)")
af = glob.glob(BASE + "/17_miniprot_audit/*IVM*audit*.tsv")
if af:
    rows = [l.rstrip("\n").split("\t") for l in open(af[0])]
    print("  columns:", ", ".join(rows[0])[:230])
    for r in rows[1:]:
        if any(x == "TRUE_DELETION" for x in r): print("  " + " | ".join(x[:22] for x in r)[:200])
else: print("  audit file not found")
# ---------- [5] assembly statistics for OVI and Lister427
print("\n== [5] OVI and Lister427 assembly statistics")
def stats(label, fa, gf):
    seqs = list(fasta(fa)); Ls = [len(s) for _, s in seqs]
    def n50(v):
        v = sorted(v, reverse=True); t = sum(v); c = 0
        for x in v:
            c += x
            if c >= t / 2: return x
    contigs = []; gaps = gbp = 0
    for _, s in seqs:
        s = s.upper(); pcs = re.split(r"N{10,}", s); gaps += len(pcs) - 1; contigs += [len(x) for x in pcs if x]
        gbp += sum(len(m.group()) for m in re.finditer(r"N{10,}", s))
    ch = [(h, s) for h, s in seqs if re.search(r"chromosome|^NC_|^CM\d|^LR|^OZ", h, re.I) and len(s) >= 500000]
    TEL = re.compile(r"(?:TTAGGG){5,}|(?:CCCTAA){5,}")
    ends = sum(bool(TEL.search(s[:20000].upper())) + bool(TEL.search(s[-20000:].upper())) for _, s in ch)
    ng = npg = 0; src = {}
    if gf:
        for l in opn(gf):
            c = l.split("\t")
            if len(c) > 8 and l[0] != "#":
                ng += c[2] == "gene"; npg += c[2] == "pseudogene"; src[c[1]] = src.get(c[1], 0) + 1
    print("  %-10s seqs %d  bp %d  scaffoldN50 %d  contigN50 %d  gaps %d  gap_bp %d  chr-scale %d  other_bp %d  telo_ends %d/%d  genes %d  pseudo %d  src %s" % (
        label, len(seqs), sum(Ls), n50(Ls), n50(contigs), gaps, gbp, len(ch), sum(Ls) - sum(len(s) for _, s in ch), ends, 2 * len(ch), ng, npg, ",".join("%s:%d" % kv for kv in sorted(src.items(), key=lambda x: -x[1])[:2])))
ovd = BASE + "/09_cross_strain_checks/OVI/"
ovf = glob.glob(ovd + "OVI.fna")
if ovf: stats("OVI", ovf[0], (glob.glob(ovd + "*.gff*") or [None])[0])
lf = [x for x in sh("find %s %s -maxdepth 5 -type f \\( -iname '*lister*' -o -iname '*964036035*' -o -iname '*L427*' \\) \\( -name '*.fna*' -o -name '*.fa' -o -name '*.fasta*' -o -name '*.fa.gz' \\) 2>/dev/null | head -5" % (BASE, os.path.expanduser("~"))).split("\n") if x]
if not lf:
    sh("cd /tmp && rm -rf _l427 && mkdir _l427 && cd _l427 && curl -sL --max-time 240 -o l.zip 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_964036035.1/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF&hydrated=FULLY_HYDRATED' && unzip -oq l.zip", 400)
    lf = [x for x in sh("find /tmp/_l427 -name '*.fna'").split("\n") if x]
    lg = [x for x in sh("find /tmp/_l427 -name '*.gff'").split("\n") if x]
else: lg = []
if lf: stats("Lister427", lf[0], lg[0] if lg else None)
else: print("  Lister427: not found on disk and the download failed")
# ---------- [6] BUSCO and IQ-TREE details for R2-11
print("\n== [6] IQ-TREE and BUSCO details (R2-11)")
for f in sh("find %s -maxdepth 6 -name '*.iqtree' ! -path '*intermediate_files*' 2>/dev/null | head -6" % BASE).split("\n"):
    if not f: continue
    keep = [l.strip() for l in open(f, errors="ignore") if re.search(r"^Input data|^Number of constant sites|^Number of invariant|^Model of substitution|^Best-fit|^Number of parsimony|ASC|^Alignment has|^Number of distinct|^Bootstrap|^Rate heterogeneity|^Seed", l)]
    print("  %s:" % f.replace(BASE, "$BASE")); [print("     " + k[:150]) for k in keep[:9]]
for f in sh("find %s -maxdepth 6 -name 'short_summary*' ! -path '*intermediate_files*' 2>/dev/null | head -8" % BASE).split("\n"):
    if f:
        l = [x.strip() for x in open(f, errors="ignore") if "C:" in x]
        print("  %s: %s" % (os.path.basename(f)[:60], l[0][:90] if l else ""))
ft = sh("find %s -maxdepth 6 -name 'full_table*' ! -path '*intermediate_files*' 2>/dev/null | head -8" % BASE).split("\n")
print("  BUSCO full_table files on disk:", len([x for x in ft if x]), "| stop-codon check files:", sh("find %s -maxdepth 5 \\( -iname '*stop*' -o -iname '*internal_stop*' \\) -type f ! -path '*intermediate_files*' 2>/dev/null | head -5" % BASE).replace("\n", "; ")[:300])
print("  minimap2/paftools settings in scripts:", sh("grep -rhoE 'minimap2 [^|;>]{0,60}-x asm[0-9]+[^|;>]{0,60}|paftools.js [^|;>]{0,80}' --include=*.sh --include=*.py %s 2>/dev/null | sort | uniq -c | sort -rn | head -4" % BASE).replace("\n", " || ")[:420])
