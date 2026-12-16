import os, re, glob, csv, gzip, subprocess, sys, traceback, collections
import numpy as np
BASE = os.environ["BASE"]; HOME = os.path.expanduser("~"); FIG = BASE + "/figures_R2"; os.makedirs(FIG, exist_ok=True)
def sh(c, t=900):
    try: return subprocess.run(c, shell=True, capture_output=True, text=True, timeout=t).stdout.strip()
    except Exception as e: return ""
def rel(p): return p.replace(BASE, "$BASE")
def opn(f): return gzip.open(f, "rt") if f.endswith(".gz") else open(f)
def sec(title):
    def deco(fn):
        print("\n== " + title)
        try: fn()
        except Exception as e: print("  FAILED: %r" % (e,)); traceback.print_exc(limit=1, file=sys.stdout)
        return fn
    return deco
def fasta(f):
    n = None; s = []
    for l in opn(f):
        if l[0] == ">":
            if n is not None: yield n, "".join(s)
            n = l[1:].split()[0]; s = []
        else: s.append(l.strip())
    if n is not None: yield n, "".join(s)
def grep(pat, inc, where, n=6, extra=""):
    inc_ = " ".join("--include='%s'" % i for i in inc)
    o = sh("grep -rhoE %s %s --exclude-dir=intermediate_files --exclude-dir=.git %s %s 2>/dev/null | sed 's/^[ \\t]*//' | sort | uniq -c | sort -rn | head -%d" % (inc_, extra, "'%s'" % pat, where, n))
    return o
SC = ["*.sh", "*.py", "*.slurm", "*.sbatch", "*.R", "*.md", "*.txt", "*.log", "*.out", "*.err"]
TG = BASE + "/01_genomes_annotations/TREU927"

@sec("[1] Table 10: miniprot class by group, and annotation under the hit")
def t10():
    for af in sorted(glob.glob(BASE + "/17_miniprot_audit/*audit*.tsv")):
        rows = list(csv.DictReader(open(af), delimiter="\t"))
        if not rows or "class" not in rows[0]: continue
        print("  file:", rel(af), "rows", len(rows))
        G = collections.OrderedDict()
        for r in rows: G.setdefault(r["class"], []).append(r)
        print("  %-20s %5s %7s %8s %9s %9s %7s | %5s %6s %6s %7s" % ("group", "n", "NO_HIT", "DIVERGED", "TRUNCATED", "DISRUPTED", "INTACT", "hits", "pseudo", "gene", "unannot"))
        for g, rs in G.items():
            c = collections.Counter(r["miniprot"] for r in rs)
            hits = [r for r in rs if r["miniprot"] != "NO_HIT"]
            a = collections.Counter(r["annotation"] for r in hits)
            print("  %-20s %5d %7d %8d %9d %9d %7d | %5d %6d %6d %7d" % (g[:20], len(rs), c["NO_HIT"], c["DIVERGED"], c["TRUNCATED"], c["DISRUPTED"], c["INTACT"], len(hits), a["PSEUDOGENE_ANNOTATED"], a["GENE_ANNOTATED"], a["UNANNOTATED"]))
t10

@sec("[2] R2-4: Poisson q-values against the classes, and the depth rule in the scripts")
def qv():
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]
    ix = {k: i for i, k in enumerate(tab[0])}
    C = collections.defaultdict(list)
    for r in tab[1:]: C[r[ix["classification"]]].append((float(r[ix["p_value"]]), float(r[ix["q_value"]]), float(r[ix["mean_depth"]])))
    print("  %-20s %5s %12s %12s %12s %12s %8s" % ("class", "n", "q min", "q median", "q max", "p min", "q<0.05"))
    for k, v in C.items():
        p = np.array([x[0] for x in v]); q = np.array([x[1] for x in v])
        print("  %-20s %5d %12.3g %12.3g %12.3g %12.3g %8d" % (k, len(v), q.min(), np.median(q), q.max(), p.min(), (q < .05).sum()))
    print("  depth rule / MAPQ lines in scripts:")
    for l in grep(r"[^\n]{0,70}(MAPQ|mapq|-q 10|mapping quality)[^\n]{0,70}", SC, BASE + "/16_replication_isolates " + BASE + "/06_gene_loss_validation", 6).split("\n"):
        print("   ", l[:170])
qv

@sec("[3a] R2-11: how internal stops were counted (script lines)")
def stops():
    for l in sh("grep -rniE \"internal.stop|stop.codon|count\\('\\*'\\)|'\\*' in|\\.strip\\('\\*'\\)\" --include=*.py --include=*.sh --include=*.R --exclude-dir=intermediate_files %s 2>/dev/null | head -8" % BASE).split("\n"):
        print("   ", rel(l)[:200])
stops
@sec("[3b] R2-11: internal stops recounted from the BUSCO single-copy protein files")
def busco():
    ds = [d for d in sh("find %s -maxdepth 8 -type d -name single_copy_busco_sequences ! -path '*intermediate_files*' 2>/dev/null" % BASE).split("\n") if d]
    print("  single_copy_busco_sequences directories:", len(ds))
    res = {}
    for d in ds:
        ids = {}
        for f in glob.glob(d + "/*.faa"):
            s = "".join(l.strip() for l in open(f) if l[0] != ">")
            ids[os.path.basename(f)[:-4]] = ("*" in s.rstrip("*"))
        res[d] = ids
        print("  %-60s complete single-copy %3d  with internal stop %3d (%.1f%% of complete, %.1f%% of 130)" % (rel(d)[-60:], len(ids), sum(ids.values()), 100 * sum(ids.values()) / max(len(ids), 1), 100 * sum(ids.values()) / 130))
    if len(res) >= 6:
        allc = set.intersection(*[set(v) for v in res.values()])
        ok = [m for m in allc if not any(v[m] for v in res.values())]
        print("  complete single-copy in all %d: %d; of those stop-free in all: %d" % (len(res), len(allc), len(ok)))
busco
@sec("[3c] R2-11: minimap2 / paftools / MAFFT settings found in scripts, logs and shell history")
def tools():
    for k, pat in (("minimap2/paftools", r"(minimap2[^|;>&\n]{0,90}-x[ ]?asm[0-9]+[^|;>&\n]{0,60}|paftools\.js[^|;>&\n]{0,100})"), ("MAFFT/trimming", r"(mafft[^|;>&\n]{0,80}|trimal[^|;>&\n]{0,60}|clipkit[^|;>&\n]{0,60}|Gblocks[^|;>&\n]{0,60})")):
        o = grep(pat, SC, BASE + " " + HOME + "/.bash_history", 5)
        print("  " + k + ":"); [print("    " + l[:190]) for l in o.split("\n") if l]
        if not o: print("    nothing found: the settings must be read from the run itself or re-run with stated parameters")
tools
@sec("[3d] R2-11: OVI test: alignment identity and coverage of each genome against TREU927; OVI reads if present")
def ovi():
    if not sh("which minimap2"): print("  minimap2 not on PATH"); return
    ref = glob.glob(TG + "/*.fna")[0]
    gs = {}
    for p in glob.glob(BASE + "/01_genomes_annotations/*/"):
        n = os.path.basename(p.rstrip("/"))
        if n in ("TREU927", "intermediate_files"): continue
        f = glob.glob(p + "*.fna") + glob.glob(p + "*.fa")
        if f: gs[n] = f[0]
    o = glob.glob(BASE + "/09_cross_strain_checks/OVI/OVI.fna")
    if o: gs["OVI"] = o[0]
    L = dict(fasta(ref)); tot = sum(len(s) for s in L.values())
    print("  %-10s %9s %8s %7s %7s %7s %7s %7s" % ("genome", "alns", "TREU927 covered", "id p5", "p25", "p50", "p75", "p95"))
    for n, f in gs.items():
        paf = "/tmp/_aln_%s.paf" % n
        if not os.path.exists(paf) or os.path.getsize(paf) == 0: sh("minimap2 -x asm20 -c -t 8 %s %s > %s 2>/dev/null" % (ref, f, paf), 3600)
        idt = []; w = []; iv = collections.defaultdict(list)
        for l in open(paf):
            c = l.split("\t")
            if len(c) < 12: continue
            bl = int(c[10]); idt.append(int(c[9]) / bl); w.append(bl); iv[c[5]].append((int(c[7]), int(c[8])))
        if not idt: print("  %-10s no alignments" % n); continue
        idt = np.array(idt); w = np.array(w); o_ = np.argsort(idt); cw = np.cumsum(w[o_]) / w.sum()
        q = [idt[o_][np.searchsorted(cw, x)] for x in (.05, .25, .5, .75, .95)]
        cov = 0
        for k, v in iv.items():
            v.sort(); a = b = None
            for s, e in v:
                if a is None: a, b = s, e
                elif s <= b: b = max(b, e)
                else: cov += b - a; a, b = s, e
            if a is not None: cov += b - a
        print("  %-10s %9d %14.1f%% %7.3f %7.3f %7.3f %7.3f %7.3f" % (n, len(idt), 100 * cov / tot, *q))
    rd = [x for x in sh("find %s %s -maxdepth 6 -iname '*OVI*' \\( -name '*.fastq*' -o -name '*.fq*' -o -name '*.bam' -o -name '*.sra' \\) 2>/dev/null | head -6" % (BASE, HOME)).split("\n") if x]
    print("  OVI read files:", rd if rd else "none on disk (needs SRA download for the OVI run, then: minimap2 -ax sr TREU927.fna r1 r2)")
    bams = [x for x in rd if x.endswith(".bam")]
    if bams and sh("which samtools"): print("  flagstat:", sh("samtools flagstat %s | head -n 7 | tr '\\n' ';'" % bams[0])[:300])
ovi

@sec("[4] R2-12: where the corrected (non-redundant) VSG count comes from")
def vsg():
    fs = [f for f in sh("find %s -maxdepth 5 -type f \\( -iname '*vsg*' -o -iname '*redundan*' -o -iname '*duplicat*' \\) ! -name '*.bam' ! -name '*.png' ! -name '*.eps' ! -name '*.pdf' ! -name '*.hmm' ! -path '*intermediate_files*' 2>/dev/null | head -40" % BASE).split("\n") if f]
    for f in fs:
        try:
            n = sum(1 for _ in open(f, errors="ignore")); h = open(f, errors="ignore").readline().strip()[:110]
        except Exception: continue
        print("  %-70s %6d lines | %s" % (rel(f)[-70:], n, h))
    print("  scripts that dedup / correct VSG:")
    for l in sh("grep -rliE 'non-?redundant|corrected|dedup|duplicat' --include=*.py --include=*.sh --exclude-dir=intermediate_files %s 2>/dev/null | xargs grep -liE 'vsg|pf00913' 2>/dev/null | head -6" % BASE).split("\n"):
        if l: print("    ", rel(l))
vsg

@sec("[5] R2-7: gene-family enrichment among depleted candidates (partial + deletion vs present; all 1,538 vs all genes)")
def fam():
    from scipy.stats import fisher_exact
    gff = glob.glob(TG + "/*.gff")[0]
    genes = {}
    for l in open(gff):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) < 9: continue
        at = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
        if c[2] == "gene": genes[at.get("ID")] = (c[0], int(c[3]), at.get("description") or at.get("product") or at.get("Name") or "")
    for l in open(gff):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) < 9 or c[2] not in ("mRNA", "CDS", "transcript"): continue
        at = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
        par = at.get("Parent", "").split(",")[0]
        if par in genes and "product" in at and not genes[par][2]: genes[par] = (genes[par][0], genes[par][1], at["product"])
    byloc = {(v[0], v[1]): (k, v[2]) for k, v in genes.items()}
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]
    ix = {k: i for i, k in enumerate(tab[0])}
    rows = []
    for r in tab[1:]:
        ch, s = r[ix["chrom"]], int(float(r[ix["gene_start"]])); hit = None
        for d in (0, 1, -1):
            if (ch, s + d) in byloc: hit = byloc[(ch, s + d)]; break
        rows.append((r[ix["classification"]], (hit[1] if hit else "").lower(), hit is not None))
    print("  candidates matched to a GFF gene: %d of %d; genes with a product: %d of %d" % (sum(x[2] for x in rows), len(rows), sum(bool(v[2]) for v in genes.values()), len(genes)))
    F = collections.OrderedDict([("VSG", r"variant surface|\bvsg\b"), ("ESAG/GRESAG", r"esag|gresag|expression site"), ("RHS", r"retrotransposon hot|\brhs\b"), ("adenylate cyclase", r"adenylate cyclase"),
        ("procyclin/ISG", r"procyclin|invariant surface|\bisg"), ("trans-sialidase", r"sialidase"), ("mucin-like", r"mucin"), ("transporter", r"transporter|permease"), ("kinase", r"kinase"),
        ("hypothetical", r"hypothetical|unspecified"), ("pseudogene/fragment", r"pseudogene|fragment|truncated")])
    dep = [x for x in rows if x[0] in ("PARTIAL_DISRUPTION", "TRUE_DELETION")]; pre = [x for x in rows if x[0] == "PRESENT"]
    allp = [v[2].lower() for v in genes.values()]
    out = []
    for k, pat in F.items():
        a = sum(bool(re.search(pat, x[1])) for x in dep); b = len(dep) - a; c = sum(bool(re.search(pat, x[1])) for x in pre); d = len(pre) - c
        o, p = fisher_exact([[a, b], [c, d]])
        a2 = sum(bool(re.search(pat, x[1])) for x in rows); b2 = len(rows) - a2; c2 = sum(bool(re.search(pat, g)) for g in allp) - a2; d2 = len(allp) - len(rows) - c2
        o2, p2 = fisher_exact([[a2, b2], [max(c2, 0), max(d2, 0)]])
        out.append((k, a, len(dep), c, len(pre), o, p, a2, len(rows), o2, p2))
    def bh(ps):
        ps = np.array(ps); o = np.argsort(ps); q = np.empty(len(ps)); m = len(ps); prev = 1
        for rank, i in zip(range(m, 0, -1), o[::-1]): prev = min(prev, ps[i] * m / rank); q[i] = prev
        return q
    q1 = bh([x[6] for x in out]); q2 = bh([x[10] for x in out])
    print("  %-20s | depleted %-9s present %-11s OR      p      q    | candidates %-10s OR      p      q" % ("family", "n/79", "n/1459", "n/1538"))
    for x, a, b in zip(out, q1, q2):
        print("  %-20s | %3d/%-5d     %4d/%-6d  %6.2f %7.3g %6.3g | %4d/%-6d  %6.2f %7.3g %6.3g" % (x[0], x[1], x[2], x[3], x[4], x[5], x[6], a, x[7], x[8], x[9], x[10], b))
    print("  GO/InterPro files:", sh("find %s %s -maxdepth 4 \\( -iname '*.gaf*' -o -iname '*go_term*' -o -iname '*interpro*' -o -iname '*GO_annot*' \\) 2>/dev/null | head -4" % (BASE, HOME)).replace("\n", "; ") or "none found")
fam

@sec("[6] R2-minor: ruptures settings and orthogroup counts (6,449 vs 6,018)")
def mino():
    try:
        import ruptures as rpt; print("  ruptures version", rpt.__version__)
    except Exception as e: print("  ruptures not importable here:", e)
    for l in grep(r"[^\n]{0,60}(rpt\.[A-Za-z]+\([^)]*\)|pen=[^,) ]+|\.predict\([^)]*\))[^\n]{0,40}", ["*.py", "*.sh"], BASE, 6).split("\n"): print("   ", l[:170])
    og = sh("find %s -maxdepth 6 -name 'Orthogroups.GeneCount.tsv' ! -path '*intermediate_files*' 2>/dev/null | head -3" % BASE).split("\n")
    for f in [x for x in og if x]:
        rows = [l.rstrip("\n").split("\t") for l in open(f)]
        h = rows[0]; sp = h[1:-1]; M = np.array([[int(x) for x in r[1:-1]] for r in rows[1:]])
        print("  %s: %d orthogroups, taxa %s" % (rel(f), len(M), ",".join(sp)))
        print("    present in all taxa %d | all taxa and single-copy in each %d | all taxa, single copy in at least one %d" % ((M > 0).all(1).sum(), (M == 1).all(1).sum(), ((M > 0).all(1) & (M == 1).any(1)).sum()))
mino

@sec("[7] Fig 3B inputs: H3.V / replicate-concordance window files")
def h3v():
    for f in sh("find %s %s -maxdepth 6 -type f \\( -iname '*h3v*' -o -iname '*h3.v*' -o -iname '*concordance*' -o -iname '*replicate*window*' -o -iname '*bedgraph*' -o -iname '*.bw' \\) ! -name '*.bam' ! -name '*.png' ! -name '*.pdf' ! -path '*intermediate_files*' 2>/dev/null | head -14" % (BASE, HOME)).split("\n"):
        if f: print("  %-80s %9s bytes | %s" % (rel(f)[-80:], os.path.getsize(f), open(f, errors="ignore").readline().strip()[:80]))
h3v

@sec("[8] S1 Fig: redraw from the final threshold run")
def s1():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, pandas as pd
    fs = glob.glob(BASE + "/**/array_threshold_sensitivity*EXCLUDING*RESULTS*.txt", recursive=True) + glob.glob(BASE + "/**/array_threshold_sensitivity_results.tsv", recursive=True)
    print("  files:", [rel(f) for f in fs])
    df = None
    for f in fs:
        for sep in ("\t", r"\s+", ","):
            try:
                d = pd.read_csv(f, sep=sep, engine="python")
                if {"gap_bp", "min_array_size", "array_ratio"} <= set(d.columns): df = d; src = f; break
            except Exception: pass
        if df is not None: break
    if df is None:
        for f in fs[:1]: print("  could not parse; head:"); print("\n".join("   " + l[:150] for l in open(f).read().split("\n")[:14]))
        return
    print("  using", rel(src), "rows", len(df), "columns", list(df.columns)[:9])
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6), dpi=200)
    for g, d in df.groupby("gap_bp"):
        d = d.sort_values("min_array_size"); ax[0].plot(d["min_array_size"], d["array_ratio"], marker="o", ms=3.5, lw=1.2, label="gap %s bp" % g)
        if "array_psingleton_ratio" in d: ax[1].plot(d["min_array_size"], d["array_psingleton_ratio"], marker="s", ms=3.5, lw=1.2, label="gap %s bp" % g)
    for a, t in zip(ax, ("Dense VSG arrays", "Arrays relative to singletons")):
        a.axhline(1, color="grey", lw=.8, ls="--"); a.set_xlabel("Minimum VSG genes per array"); a.set_ylabel("Observed / null distance ratio"); a.set_title(t, fontsize=9); a.spines[["top", "right"]].set_visible(False)
    ax[0].legend(fontsize=6.5, frameon=False); plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/S1_Fig." + e)
    print("  wrote", rel(FIG) + "/S1_Fig.png and .pdf")
    if "singleton_p" in df: print("  singleton_p range %.3g to %.3g; dose-response holds in %s of %d settings" % (df["singleton_p"].min(), df["singleton_p"].max(), (df["dose_response_holds"].astype(str).str.lower() == "true").sum() if "dose_response_holds" in df else "n/a", len(df)))
s1

@sec("[9] Fig 3A: chromosome 7 depth and gene track (no relocation track)")
def f3a():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    bam = BASE + "/16_replication_isolates/ivm_sub10.bam"
    if not os.path.exists(bam) or not sh("which samtools"): print("  bam or samtools missing"); return
    chrom = "NC_007280.1"; lo, hi = 2100000, 2240000; BIN = 500
    whole = sh("samtools depth -r %s %s" % (chrom, bam), 1800).split("\n")
    d = np.zeros(2300000)
    for l in whole:
        if l: c = l.split("\t"); d[int(c[1])] = int(c[2])
    med = float(np.median([d[i:i + 1000].mean() for i in range(0, 2200000, 1000) if d[i:i + 1000].mean() > 0]))
    seg = d[lo:hi]; nb = len(seg) // BIN; y = seg[:nb * BIN].reshape(nb, BIN).mean(1) / med; x = lo + BIN * (np.arange(nb) + .5)
    gff = glob.glob(TG + "/*.gff")[0]; G = []
    for l in open(gff):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) > 8 and c[2] == "gene" and c[0] == chrom and int(c[4]) >= lo and int(c[3]) <= hi:
            at = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv); G.append((int(c[3]), int(c[4]), c[6], at.get("Name", at.get("ID", "")), at.get("description", at.get("product", ""))))
    span = (2147506, 2191514)
    zero = d[span[0]:span[1]]; print("  chr7 median 1-kb-bin depth %.1fx; span %d-%d: mean %.2fx (%.3f of median), %.1f%% of bases at zero depth" % (med, span[0], span[1], zero.mean(), zero.mean() / med, 100 * (zero == 0).mean()))
    fig, ax = plt.subplots(2, 1, figsize=(8.2, 3.9), dpi=200, sharex=True, gridspec_kw=dict(height_ratios=[3, 1.1]))
    ax[0].fill_between(x / 1e6, y, step="mid", color="#4a4a4a", lw=0); ax[0].axvspan(span[0] / 1e6, span[1] / 1e6, color="#d62728", alpha=.12, lw=0)
    ax[0].set_ylabel("IVM-t1 read depth\n(fraction of chr7 median)"); ax[0].set_ylim(0, max(1.6, np.percentile(y, 99.5)))
    for s, e, st, n, ds in G:
        g4 = bool(re.search(r"gresag ?4|gres?ag", (n + ds).lower())); ax[1].add_patch(plt.Rectangle((s / 1e6, 0.2 if st == "+" else -0.55), (e - s) / 1e6, .35, color="#d62728" if g4 else "#9e9e9e", lw=0))
    ax[1].set_ylim(-.9, .9); ax[1].set_yticks([]); ax[1].set_xlabel("TREU927 chromosome 7 (NC_007280.1), Mb"); ax[1].set_xlim(lo / 1e6, hi / 1e6)
    for a in ax: a.spines[["top", "right"]].set_visible(False)
    ax[1].text(lo / 1e6, .75, "red: annotated GRESAG; grey: other genes; shaded: Tb927.7.7470-7.7530", fontsize=6.5, va="top")
    plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/Fig3A_chr7_depth." + e)
    print("  wrote", rel(FIG) + "/Fig3A_chr7_depth.png and .pdf;", len(G), "genes in window")
f3a
print("\nfigures folder:", rel(FIG))
