import os, re, glob, collections, subprocess, sys, traceback, gzip
import numpy as np
BASE = os.environ["BASE"]; FIG = BASE + "/figures_R2"; os.makedirs(FIG, exist_ok=True)
G = BASE + "/01_genomes_annotations/"; TG = G + "TREU927/"; FRAG = {"NT_165287.1", "NT_165288.1"}
def sh(c, t=900):
    try: return subprocess.run(c, shell=True, capture_output=True, text=True, timeout=t).stdout.strip()
    except Exception: return ""
def rel(p): return p.replace(BASE, "$BASE")
def sec(title):
    def deco(fn):
        print("\n== " + title, flush=True)
        try: fn()
        except Exception as e: print("  FAILED: %r" % (e,)); traceback.print_exc(limit=3, file=sys.stdout)
        sys.stdout.flush(); return fn
    return deco
def fasta(p):
    h, s = None, []
    for l in open(p):
        if l[0] == ">":
            if h is not None: yield h, "".join(s)
            h, s = l[1:].strip(), []
        else: s.append(l.strip())
    if h is not None: yield h, "".join(s)
def save(name):
    import matplotlib.pyplot as plt
    plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig("%s/%s.%s" % (FIG, name, e))
    plt.close("all"); print("  wrote", rel(FIG) + "/" + name + ".png and .pdf", flush=True)

# ---------------------------------------------------------------- Fig 3A
def fig3a_plot(bins, x0, genes, feats, region, cssr, stats, clip=4.0):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, (a, b) = plt.subplots(2, 1, figsize=(8.2, 4.6), dpi=200, gridspec_kw=dict(height_ratios=[3, 1.6]), sharex=True)
    xs = (x0 + np.arange(len(bins)) * 1000 + 500) / 1e6
    a.bar(xs, np.minimum(bins, clip), width=.001, color="#4d4d4d", lw=0)
    for x, v in zip(xs, bins):
        if v > clip: a.annotate("%.1f" % v, (x, clip), xytext=(x + .002, clip * .9), fontsize=6, color="#b2182b", arrowprops=dict(arrowstyle="-", color="#b2182b", lw=.5))
    if region: a.axvspan(region[0] / 1e6, region[1] / 1e6, color="#fbe3e3", zorder=0)
    a.set_ylim(0, clip); a.set_ylabel("IVM-t1 read depth\n(fraction of chromosome 7 median; 1 kb bins)", fontsize=7)
    if stats: a.set_title(stats, fontsize=7)
    a.set_xlim(x0 / 1e6, (x0 + len(bins) * 1000) / 1e6)
    for r in (a, b): r.spines[["top", "right"]].set_visible(False)
    rows = []
    for g in sorted(genes, key=lambda g: g[0]):
        for i, end in enumerate(rows):
            if g[0] > end + 500: rows[i] = g[1]; row = i; break
        else: rows.append(g[1]); row = len(rows) - 1
        b.add_patch(plt.Rectangle((g[0] / 1e6, 1.2 + row * 1.0), (g[1] - g[0]) / 1e6, .7, color="#b2182b" if g[2] else "#9a9a9a", lw=0))
    ytop = 1.2 + max(len(rows), 1) * 1.0
    for f in feats: b.add_patch(plt.Rectangle((f[0] / 1e6, 0.1), max(f[1] - f[0], 300) / 1e6, .7, color="#5a1a8a" if f[2] == "VIPER" else "#c8c8c8", lw=0))
    if cssr: b.axvline(cssr / 1e6, color="#ff7f0e", lw=1.4); b.text(cssr / 1e6 + .0008, ytop + .15, "cSSR", color="#ff7f0e", fontsize=6.5, ha="left")
    b.set_ylim(0, ytop + .8); b.set_yticks([]); b.set_xlabel("TREU927 chromosome 7 (NC_007280.1), Mb", fontsize=8)
    from matplotlib.patches import Patch
    b.legend(handles=[Patch(color="#b2182b", label="GRESAG / adenylate cyclase gene"), Patch(color="#9a9a9a", label="other gene"), Patch(color="#5a1a8a", label="VIPER"), Patch(color="#c8c8c8", label="other repeat")],
             fontsize=6, frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(.5, -.42))
    save("Fig3A_chr7_depth")

@sec("[A] Fig 3A: IVM-t1 depth across the chromosome 7 region, genes, VIPER and repeats, cSSR")
def sA():
    lo, hi, W = 2080000, 2240000, 1000
    gff = glob.glob(TG + "*.gff")[0]; genes = []; feats = []; tags = {}; ftypes = collections.Counter()
    skip = {"region", "gene", "mRNA", "CDS", "exon", "pseudogene", "ncRNA", "rRNA", "tRNA", "snoRNA", "snRNA", "transcript", "lnc_RNA", "five_prime_UTR", "three_prime_UTR", "sequence_feature", "origin_of_replication", "centromere"}
    for l in open(gff):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) < 9 or c[0] != "NC_007280.1": continue
        s, e = int(c[3]), int(c[4])
        if e < lo or s > hi: continue
        a = c[8]
        if c[2] in ("gene", "pseudogene"):
            lt = (re.search(r"locus_tag=([^;]+)", a) or re.search(r"Name=([^;]+)", a) or [0, ""])[1]
            txt = a; genes.append((s, e, bool(re.search(r"(?i)GRESAG|adenylate cyclase|ESAG ?4", txt)))); tags[lt.replace("_", ".")] = (s, e)
        elif c[2] not in skip:
            ftypes[c[2]] += 1; feats.append((s, e, "VIPER" if re.search(r"(?i)VIPER", a) else "rep"))
    print("  genes in plotted window: %d (GRESAG-type red: %d) | other feature types: %s" % (len(genes), sum(g[2] for g in genes), dict(ftypes)))
    a1, a2 = tags.get("Tb927.7.7470"), tags.get("Tb927.7.7530")
    region = (a1[0], a2[1]) if a1 and a2 else (2147506, 2191514)
    print("  shaded region %s: %s" % ("from Tb927.7.7470 to 7.7530" if a1 and a2 else "fallback from the depth profile", region))
    fnas = glob.glob(TG + "*.fna")[0]; L7 = {h.split()[0]: len(s) for h, s in fasta(fnas)}["NC_007280.1"]
    cands = [b for b in sh("find %s -maxdepth 5 -name '*.bam' 2>/dev/null | grep -i -E 'ivm|IVM'" % BASE).split("\n") if b]
    cands = sorted(cands, key=lambda b: ("sub10" not in b.lower(), len(b)))[:6]
    best = None
    for b in cands:
        if sh("samtools view -H %s | grep -c 'SN:NC_007280.1'" % b) in ("", "0"): continue
        bed = "/tmp/_c7.bed"
        with open(bed, "w") as o:
            for s in range(0, L7 - W + 1, W): o.write("NC_007280.1\t%d\t%d\n" % (s, s + W))
        v = np.array([float(x.split("\t")[3]) / W for x in sh("samtools bedcov %s %s" % (bed, b)).split("\n") if x]); med = float(np.median(v))
        print("   %-48s chr7 median depth %.1fx (earlier analysis: 43.4x)" % (os.path.basename(b), med))
        if best is None or abs(med - 43.4) < abs(best[1] - 43.4): best = (b, med)
    if not best: print("  no IVM-t1 BAM against TREU927 found; stop here and send: find $BASE -name '*.bam' | head -40"); return
    b, med = best; print("  using", rel(b), "median %.1fx" % med)
    bed = "/tmp/_w.bed"
    with open(bed, "w") as o:
        for s in range(lo, hi, W): o.write("NC_007280.1\t%d\t%d\n" % (s, s + W))
    bins = np.array([float(x.split("\t")[3]) / W for x in sh("samtools bedcov %s %s" % (bed, b)).split("\n") if x]) / med
    d = np.array([int(x.split("\t")[2]) for x in sh("samtools depth -a -r NC_007280.1:%d-%d %s" % (region[0], region[1], b)).split("\n") if x]) / med
    stats = "shaded region: mean %.3f of median; %.1f%% of bases at zero depth" % (d.mean(), 100 * (d == 0).mean()) if len(d) else ""
    print("  " + stats + " (earlier analysis: 0.092 and 78.5% for 2,147,506-2,191,514)"); print("  largest bin %.1f x median at %.3f Mb" % (bins.max(), (lo + 1000 * bins.argmax()) / 1e6))
    fig3a_plot(bins, lo, genes, feats, region, 2197000, stats)
sA

# ---------------------------------------------------------------- Fig 3B
def fig3b_plot(k, lk, nwin):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from scipy.stats import spearmanr, pearsonr
    rs, _ = spearmanr(k.x, k.y); rp, _ = pearsonr(k.x, k.y)
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.6), dpi=200)
    ax[0].hexbin(k.x, k.y, gridsize=70, bins="log", cmap="Greys", mincnt=1); lim = [min(k.x.min(), k.y.min()), max(k.x.max(), k.y.max())]
    ax[0].plot(lim, lim, color="grey", lw=.6, ls=":")
    if len(lk): ax[0].scatter(lk.x, lk.y, s=30, color="#d62728", zorder=3, label="chromosome 7 cSSR windows"); ax[0].legend(fontsize=6.5, frameon=False, loc="upper left")
    ax[0].set_xlabel("H3.V log$_2$ ChIP/input, replicate 1"); ax[0].set_ylabel("replicate 2")
    ax[0].set_title("A. Replicate concordance (%d windows of 4 kb)\nSpearman %.2f, Pearson %.2f" % (len(k), rs, rp), fontsize=8)
    ax[1].hist(k.z, bins=80, color="#b0b0b0", edgecolor="none")
    for _, r in lk.iterrows(): ax[1].axvline(r.z, color="#d62728", lw=1.5)
    if len(lk): ax[1].text(.97, .95, "cSSR windows: %.0f to %.0fth percentile" % (100 * (k.z < lk.z.min()).mean(), 100 * (k.z < lk.z.max()).mean()), transform=ax[1].transAxes, ha="right", va="top", fontsize=7, color="#d62728")
    ax[1].set_xlabel("Replicate-averaged log$_2$ ChIP/input"); ax[1].set_ylabel("Windows"); ax[1].set_title("B. Genome-wide distribution", fontsize=8)
    for a in ax: a.spines[["top", "right"]].set_visible(False)
    save("Fig3B_h3v_concordance")

@sec("[B] Fig 3B: H3.V replicate concordance, cSSR windows marked, filter as in the Results text (input depth >= 3x in both inputs)")
def sB():
    import pandas as pd
    df = pd.read_csv(FIG + "/h3v_windows_4kb.tsv", sep="\t"); pc = .1
    df["x"] = np.log2((df.chip1n + pc) / (df.in1n + pc)); df["y"] = np.log2((df.chip2n + pc) / (df.in2n + pc)); df["z"] = (df.x + df.y) / 2
    k = df[(df.in1 >= 3) & (df.in2 >= 3)]
    print("  windows kept: %d of %d (text: 12,418)" % (len(k), len(df)))
    ok = (df.contig == "CAXIWE010000067.1").any(); print("  contig CAXIWE010000067.1 in table:", ok)
    lk = k[(k.contig == "CAXIWE010000067.1") & (k.end > 113982) & (k.start < 117966)]
    for _, r in lk.iterrows(): print("    %s:%d-%d rep1 %.2f (%.1fth pct) rep2 %.2f (%.1fth pct) (text: 86.7/87.5 and 89.1/83.1)" % (r.contig, r.start, r.end, r.x, 100 * (k.x < r.x).mean(), r.y, 100 * (k.y < r.y).mean()))
    from scipy.stats import spearmanr, pearsonr
    print("  Spearman %.2f, Pearson %.2f (text: 0.81 and 0.92)" % (spearmanr(k.x, k.y)[0], pearsonr(k.x, k.y)[0]))
    fig3b_plot(k, lk, len(df))
sB

# ---------------------------------------------------------------- Fig 4
def fig4_plot(panels, N):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, len(panels), figsize=(3.7 * len(panels), 3.5), dpi=200, squeeze=False)
    for i, (a, (nm, o, nl)) in enumerate(zip(ax[0], panels)):
        p = (1 + (nl <= o).sum()) / (N + 1); ps = "p $\\leq$ %.4f" % p if (nl <= o).sum() == 0 else "p = %.4f" % p
        a.hist(nl / 1e3, bins=60, color="#b0b0b0", edgecolor="none"); a.axvline(o / 1e3, color="#d62728", lw=1.8); a.axvline(nl.mean() / 1e3, color="black", lw=1, ls="--")
        a.set_xlabel("Mean distance to chromosome end (kb)"); a.set_ylabel("Permutations"); a.set_title("%s. %s" % ("ABC"[i], nm), fontsize=8)
        a.text(.97, .95, "observed %.0f kb\nnull mean %.0f kb\nratio %.2f, %s" % (o / 1e3, nl.mean() / 1e3, o / nl.mean(), ps), transform=a.transAxes, ha="right", va="top", fontsize=7)
        a.spines[["top", "right"]].set_visible(False)
    save("Fig4_chromosome_end_null")

@sec("[C] Fig 4: three panels, and a sensitivity check of the null (candidate pool versus all TREU927 genes)")
def sC():
    rng = np.random.default_rng(20261202); N = 10000
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]; ix = {k: i for i, k in enumerate(tab[0])}
    R = [dict(chrom=r[ix["chrom"]], s=int(float(r[ix["gene_start"]])), e=int(float(r[ix["gene_end"]])), cls=r[ix["classification"]]) for r in tab[1:]]
    Lc = {h.split()[0]: len(s) for h, s in fasta(glob.glob(TG + "*.fna")[0])}
    dist = lambda c, s, e: max(0, min(s, Lc[c] - e))
    ok = [r for r in R if r["chrom"] in Lc and r["chrom"] not in FRAG]
    poolC = collections.defaultdict(list)
    for r in ok: poolC[r["chrom"]].append(dist(r["chrom"], r["s"], r["e"]))
    poolA = collections.defaultdict(list)
    for l in open(glob.glob(TG + "*.gff")[0]):
        if l[0] == "#": continue
        c = l.split("\t")
        if len(c) > 8 and c[2] == "gene" and c[0] in Lc and c[0] not in FRAG: poolA[c[0]].append(dist(c[0], int(c[3]), int(c[4])))
    poolC = {k: np.array(v) for k, v in poolC.items()}; poolA = {k: np.array(v) for k, v in poolA.items()}
    print("  pool sizes: candidate loci %d; all TREU927 genes %d (excluding chromosome 11 fragments)" % (sum(map(len, poolC.values())), sum(map(len, poolA.values()))))
    print("  mean distance to chromosome end: candidates %.0f kb; all genes %.0f kb" % (np.mean(np.concatenate(list(poolC.values()))) / 1e3, np.mean(np.concatenate(list(poolA.values()))) / 1e3))
    nullm = lambda pool, chroms: np.mean([rng.choice(pool[c], N) for c in chroms], axis=0)
    D = sorted([r for r in ok if r["cls"] == "TRUE_DELETION"], key=lambda r: (r["chrom"], r["s"]))
    items = [("IVM-t1 deletion loci (n=%d)" % len(D), [r["chrom"] for r in D], [dist(r["chrom"], r["s"], r["e"]) for r in D])]
    U = []
    for r in D:
        if U and U[-1][0] == r["chrom"] and r["s"] - U[-1][2] <= 25000: U[-1][2] = max(U[-1][2], r["e"])
        else: U.append([r["chrom"], r["s"], r["e"]])
    items.append(("same loci as %d independent units (25 kb)" % len(U), [u[0] for u in U], [max(0, min((u[1] + u[2]) // 2, Lc[u[0]] - (u[1] + u[2]) // 2)) for u in U]))
    f = BASE + "/17_miniprot_audit/DAL972_audit.tsv"
    if os.path.exists(f):
        t = [l.rstrip("\n").split("\t") for l in open(f)]; h = {k: i for i, k in enumerate(t[0])}; qs = [r[h["query"]] for r in t[1:] if r[h["class"]] == "DAL972_CANDIDATE"]
        sp = {}
        for l in open(glob.glob(TG + "*.gff")[0]):
            if l[0] == "#": continue
            c = l.rstrip("\n").split("\t")
            if len(c) > 8 and c[2] == "CDS":
                m = re.search(r"protein_id=([^;]+)", c[8])
                if m:
                    pid = m.group(1); s_, e_ = int(c[3]), int(c[4])
                    sp[pid] = (c[0], min(sp.get(pid, (0, 1e12, 0))[1], s_), max(sp.get(pid, (0, 0, 0))[2], e_))
        hit = [sp[q] for q in qs if q in sp]; print("  DAL972 candidates %d; matched %d; after excluding fragments %d (text: 298)" % (len(qs), len(hit), len([x for x in hit if x[0] in Lc and x[0] not in FRAG])))
        hit = [x for x in hit if x[0] in Lc and x[0] not in FRAG]
        if len(hit) >= .75 * len(qs): items.append(("DAL972 candidates (n=%d; exploratory)" % len(hit), [x[0] for x in hit], [dist(x[0], int(x[1]), int(x[2])) for x in hit]))
    panels = []
    print("  set                                          candidate-pool null      all-genes null (sensitivity)")
    for nm, chroms, ds in items:
        o = float(np.mean(ds)); nC = nullm(poolC, chroms); nA = nullm(poolA, chroms); pC = (1 + (nC <= o).sum()) / (N + 1); pA = (1 + (nA <= o).sum()) / (N + 1)
        print("  %-44s null %.0f kb ratio %.2f p %.4f | null %.0f kb ratio %.2f p %.4f" % (nm[:44], nC.mean() / 1e3, o / nC.mean(), pC, nA.mean() / 1e3, o / nA.mean(), pA)); panels.append((nm, o, nC))
    fig4_plot(panels, N)
sC

# ---------------------------------------------------------------- S1 Fig
@sec("[D] S1 Fig: from the run behind Table 5 (EXCLUDING chromosome 11 fragments); offset markers, dose-response flagged")
def sD():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    f = glob.glob(BASE + "/08_rhs_dde_spatial/array_threshold_sensitivity_EXCLUDING_chr11frag_RESULTS.txt")[0]; rows = []
    for l in open(f):
        c = l.split()
        if len(c) >= 7 and c[0].isdigit() and c[6] in ("YES", "NO"): rows.append((int(c[0]), int(c[1]), int(c[2]), int(c[3]), float(c[4]), float(c[5]), c[6]))
    print("  rows: %d; dose-response holds in %d of %d" % (len(rows), sum(r[6] == "YES" for r in rows), len(rows)))
    fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=200); col = {10: "#1f77b4", 15: "#ff7f0e", 20: "#2ca02c"}; off = {10: -.04, 15: 0, 20: .04}
    for g in (10, 15, 20):
        d = sorted(r for r in rows if r[0] == g); x = np.array([r[1] for r in d]) + off[g]
        ax.plot(x, [r[4] for r in d], "-o", color=col[g], lw=1.5, ms=5, label="Arrays, gap %d kb" % g); ax.plot(x, [r[5] for r in d], "--s", color=col[g], lw=1.2, ms=4.5, mfc="white", label="Singletons, gap %d kb" % g)
        for r, xx in zip(d, x):
            if r[6] == "YES": ax.plot(xx, r[4], "o", color=col[g], ms=8, mfc="none", mew=1.2)
    ax.axhline(1, color="grey", lw=.8, ls=":"); ax.set_xticks([2, 3, 4]); ax.set_xlabel("Minimum VSG genes per array"); ax.set_ylabel("Observed / null distance ratio")
    ax.set_ylim(.5, 1.05); ax.spines[["top", "right"]].set_visible(False); ax.legend(fontsize=6.5, frameon=False, ncol=2, loc="lower right")
    ax.text(.02, .03, "Open ring: arrays more enriched than singletons (%d of %d settings)" % (sum(r[6] == "YES" for r in rows), len(rows)), transform=ax.transAxes, fontsize=6.5)
    save("S1_Fig")
sD
print("\ndone", flush=True)
