import os, re, glob, collections, subprocess, sys, traceback
import numpy as np
BASE = os.environ["BASE"]; FIG = BASE + "/figures_R2"; os.makedirs(FIG, exist_ok=True)
TG = BASE + "/01_genomes_annotations/TREU927/"
def sh(c, t=60):
    try: return subprocess.run("timeout %d %s" % (t, c), shell=True, capture_output=True, text=True, timeout=t + 5).stdout.strip()
    except Exception: return ""
def sec(title):
    def deco(fn):
        print("\n== " + title, flush=True)
        try: fn()
        except Exception as e: print("  FAILED: %r" % (e,)); traceback.print_exc(limit=2, file=sys.stdout)
        sys.stdout.flush(); return fn
    return deco
def small(files, mx=2e6): return [f for f in files if os.path.isfile(f) and os.path.getsize(f) < mx]
def gl(*pats):
    o = []
    for p in pats: o += glob.glob(p)
    return sorted(set(o))
def grep(files, pat, n=10, w=200):
    rx = re.compile(pat); k = 0
    for f in files:
        try: L = open(f, errors="replace").read().split("\n")
        except Exception: continue
        for i, l in enumerate(L):
            if rx.search(l):
                print("    %s:%d: %s" % (os.path.basename(f), i + 1, l.strip()[:w])); k += 1
                if k >= n: return
    if k == 0: print("    (no match)")

@sec("[1] provenance, fast (no directory walks; every command has a timeout)")
def s1():
    snp = BASE + "/13_genomewide_snp_tree"
    print("  SNP-tree folder (first 40 entries):"); print("   ", sh("ls %s | head -40" % snp).replace("\n", "  "))
    fl = small(gl(snp + "/*.py", snp + "/*.sh", snp + "/*.sbatch", snp + "/*.log", snp + "/*.out", snp + "/*.txt", snp + "/*/*.sh", snp + "/*/*.log", snp + "/*/*.out"))
    print("  files searched in the SNP-tree folder:", len(fl))
    print("  minimap2 / paftools lines:"); grep(fl, r"paftools|asm5|asm10|asm20|minimap2|call -[a-zA-Z]|-cx|--cs", 12)
    print("  Slurm logs in $BASE and 13_*: lines naming minimap2 / paftools"); grep(small(gl(BASE + "/*.out", BASE + "/*.err", BASE + "/slurm*", BASE + "/logs/*"))[:80], r"paftools|asm5|asm10|asm20|minimap2 .*-[cx]", 8)
    print("  VCF headers:")
    for v in gl(snp + "/*_variants.vcf")[:2]:
        print("   ", os.path.basename(v)); [print("     " + l[:170]) for l in sh("grep -m8 '^##' %s" % v).split("\n") if l]
    print("  tags on the first alignment of Lister427_vs_TREU927.paf:")
    l = sh("head -1 %s/Lister427_vs_TREU927.paf" % snp).split("\t"); print("   ", "  ".join(x[:40] for x in l[12:]))
    print("  miniprot_audit.py thresholds:"); grep(gl(BASE + "/17_miniprot_audit/*audit*.py"), r"(?i)dist|thresh|near|_end|gap|[0-9]{4,}", 14)
    print("  build_core_snp_alignment.py:"); grep([snp + "/build_core_snp_alignment.py"], r"minimap|paf|MAPQ|mapq|min_|len|identity|gap|'N'|\"N\"", 16)
    for f in ("02_qc_busco/build_concatenated_alignment.py",):
        print("  " + f + " (gaps, trimming):"); grep([BASE + "/" + f], r"(?i)gap|trim|column|mafft|iqtree|'-'|\"-\"|ambig|\bX\b", 12)
s1

@sec("[10b] S3: which BUSCO markers are in the tree, against the 109 'yes' list")
def s10b():
    yes = {l.split("\t")[0] for l in open(FIG + "/S3_Table_BUSCO_status.tsv").read().split("\n")[1:] if l.endswith("\tyes")}
    print("  S3 'yes' markers:", len(yes))
    for f in gl(BASE + "/02_qc_busco/*marker*.py", BASE + "/02_qc_busco/*shared*.py"):
        print("  script", os.path.basename(f), "- criteria lines:"); grep([f], r"Complete|Duplicated|Fragmented|Missing|identity|min|max|len|ratio|exclude|skip", 14)
    cands = small(gl(BASE + "/02_qc_busco/*marker*", BASE + "/02_qc_busco/*shared*", BASE + "/02_qc_busco/*/*marker*", BASE + "/02_qc_busco/*/*shared*", BASE + "/02_qc_busco/*partition*", BASE + "/02_qc_busco/*concat*"), 3e6)
    best = []
    for f in cands:
        if f.endswith((".py", ".sh", ".png", ".pdf")): continue
        try: ids = set(re.findall(r"\b\d{3,6}at\d{3,7}\b", open(f, errors="replace").read()))
        except Exception: continue
        if len(ids) >= 90: best.append((abs(len(ids) - 108), f, ids))
    best.sort(key=lambda x: x[0])
    for d, f, ids in best[:6]:
        print("  %-60s %d markers | in S3-yes not in file: %s | in file not in S3-yes: %s" % (os.path.basename(f), len(ids), sorted(yes - ids)[:4], sorted(ids - yes)[:4]))
    if not best: print("  no marker-list file found; send: ls $BASE/02_qc_busco | head -60")
s10b

@sec("[9] Fig 5 redraw; depth fraction = mean_depth / genome mean (baselines tried)")
def s9():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from scipy.stats import mannwhitneyu
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]; ix = {k: i for i, k in enumerate(tab[0])}
    Lc = {}; fn = gl(TG + "*.fna")[0]; h = None
    for l in open(fn):
        if l[0] == ">": h = l[1:].split()[0]; Lc[h] = 0
        else: Lc[h] += len(l.strip())
    rows = tab[1:]
    md = np.array([float(r[ix["mean_depth"]]) for r in rows]); gl_ = np.array([float(r[ix["gene_length"]]) for r in rows])
    gm_w = float((md * gl_).sum() / gl_.sum()); print("  all genes in table: %d | length-weighted mean of mean_depth %.1f | median %.1f" % (len(rows), gm_w, np.median(md)))
    R = [r for r in rows if r[ix["classification"]] == "TRUE_DELETION" and r[ix["chrom"]] in Lc]
    print("  deletion loci found:", len(R), "| their mean_depth range %.3f to %.3f" % (min(float(r[ix["mean_depth"]]) for r in R), max(float(r[ix["mean_depth"]]) for r in R)))
    dist = [max(0, min(int(float(r[ix["gene_start"]])), Lc[r[ix["chrom"]]] - int(float(r[ix["gene_end"]])))) for r in R]; d0 = np.array([float(r[ix["mean_depth"]]) for r in R])
    res = []
    for nm, gm in (("494.09 (full IVM-t1 vs TREU927, text)", 494.09), ("473.1 (self-aligned)", 473.1), ("432.7 (median of full BAM)", 432.7), ("49.4 (10% subsample)", 49.409), ("table gene-weighted mean", gm_w)):
        dep = d0 / gm; near = dep[np.array(dist) < 250000]; far = dep[np.array(dist) >= 250000]
        t = mannwhitneyu(near, far, alternative="two-sided", method="exact").pvalue; o = mannwhitneyu(near, far, alternative="less", method="exact").pvalue
        print("  baseline %-40s near n=%d mean %.4f | far n=%d mean %.4f | two-sided %.3f | one-sided %.3f" % (nm, len(near), near.mean(), len(far), far.mean(), t, o))
        res.append((abs(near.mean() - 0.0042), nm, gm, near, far, t))
    print("  text: near n=12 mean 0.0042 | far n=8 mean 0.0143 | two-sided 0.020 | one-sided 0.010")
    res.sort(key=lambda x: x[0]); _, nm, gm, near, far, t = res[0]; print("  drawing with baseline:", nm)
    B, V = "#D55E00", "#0072B2"
    rng = np.random.default_rng(3); fig, ax = plt.subplots(figsize=(4.8, 4.3), dpi=300)
    for i, (v, c, lab) in enumerate(((near, B, "Near a chromosome end (<250 kb)"), (far, V, "Far from a chromosome end (>=250 kb)"))):
        ax.scatter(i + rng.uniform(-.12, .12, len(v)), v, s=40, color=c, edgecolor="black", lw=.5, zorder=3, label="%s, n=%d" % (lab, len(v))); ax.hlines(v.mean(), i - .28, i + .28, color=c, lw=2.4)
        ax.text(i + .31, v.mean(), "mean %.4f" % v.mean(), va="center", fontsize=7)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Near\n(n=%d)" % len(near), "Far\n(n=%d)" % len(far)]); ax.set_xlim(-.6, 1.9)
    ax.set_ylabel("Depth fraction (locus depth / genome-wide mean)"); ax.legend(fontsize=6.5, frameon=False, loc="upper left")
    ax.set_title("Mann-Whitney U, two-sided exact p = %.3f" % t, fontsize=8); ax.spines[["top", "right"]].set_visible(False); plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/Fig5_depth_by_chromosome_end.%s" % e)
    print("  wrote $BASE/figures_R2/Fig5_depth_by_chromosome_end.png and .pdf")
s9

@sec("[8b] coverage breadth: per-locus matrix (15 isolates, no subsample) and IVM-t1 from the full BAM")
def s8b():
    import pandas as pd
    d = pd.read_csv(FIG + "/coverage_breadth_20loci.tsv", sep="\t"); print("  columns:", list(d.columns)); print("  rows:", len(d))
    num = [c for c in d.columns if re.search(r"(?i)breadth|frac|cov", c) and d[c].dtype != object]
    cat = [c for c in d.columns if d[c].dtype == object]
    iso = next((c for c in cat if d[c].nunique() in range(14, 19)), None); loc = next((c for c in cat if d[c].nunique() == 20 and c != iso), None)
    if iso is None or loc is None or not num: print("  cannot infer layout; head:"); print(d.head(3).to_string()); return
    v = num[0]; d = d[~d[iso].str.contains("sub10")]; m = d.pivot_table(index=loc, columns=iso, values=v)
    print("  using breadth column %s; %d loci x %d isolates" % (v, m.shape[0], m.shape[1]))
    grp = {"evansi": r"evansi|RoTat|MU09|MU10|STIB805", "OVI/equiperdum": r"OVI|BoTat|Dodola|TeApND", "brucei": r"brucei", "rhodesiense": r"rhodesiense", "gambiense": r"gambiense"}
    for locus, row in m.iterrows():
        low = [c for c in m.columns if row[c] < 0.1]
        print("  %-22s low (<0.1) in %2d/%d: %s" % (str(locus)[:22], len(low), m.shape[1], ", ".join(x[:14] for x in low)[:150]))
    print("  loci with breadth <0.1 in every evansi isolate and in no brucei/rhodesiense/gambiense isolate:",
          [str(l) for l, row in m.iterrows() if all(row[c] < 0.1 for c in m.columns if re.search(grp["evansi"], c)) and not any(row[c] < 0.1 for c in m.columns if re.search("brucei|rhodesiense|gambiense", c) and not re.search(grp["evansi"], c))])
    bam = (sh("find %s -maxdepth 3 -name ivm_t1_vs_TREU927.sorted.bam | head -1" % BASE, 60) or "").split("\n")[0]
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]; ix = {k: i for i, k in enumerate(tab[0])}
    R = [r for r in tab[1:] if r[ix["classification"]] == "TRUE_DELETION"]
    if not bam: print("  full BAM not found"); return
    br = []
    for r in R:
        o = sh("samtools depth -a -r %s:%d-%d %s" % (r[ix["chrom"]], int(float(r[ix["gene_start"]])) + 1, int(float(r[ix["gene_end"]])), bam), 120).split("\n")
        dp = [int(x.split("\t")[2]) for x in o if x.count("\t") == 2]; br.append(np.mean(np.array(dp) >= 1) if dp else np.nan)
    br = np.array(br); print("  IVM-t1 full BAM (%s): %d loci | mean breadth %.2f | loci <0.1: %d | >=0.9: %d" % (os.path.basename(bam), len(br), np.nanmean(br), int((br < .1).sum()), int((br >= .9).sum())))
s8b
print("\ndone", flush=True)
