import os, re, glob, collections, subprocess, sys, traceback
import numpy as np
BASE = os.environ["BASE"]; FIG = BASE + "/figures_R2"; os.makedirs(FIG, exist_ok=True)
G = BASE + "/01_genomes_annotations/"; TG = G + "TREU927/"; FRAG = {"NT_165287.1", "NT_165288.1"}
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D
# Okabe-Ito colour-blind-safe palette; one colour = one meaning in every figure
C = dict(blue="#0072B2", verm="#D55E00", green="#009E73", orange="#E69F00", sky="#56B4E9", purple="#CC79A7", ink="#222222", grey="#8A94A0", lgrey="#D5DAE0")
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8.5, "axes.titlesize": 9, "axes.titleweight": "bold", "axes.linewidth": .8, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42, "legend.frameon": False, "axes.edgecolor": C["ink"], "text.color": C["ink"],
                     "axes.labelcolor": C["ink"], "xtick.color": C["ink"], "ytick.color": C["ink"]})
def sh(c, t=900):
    try: return subprocess.run(c, shell=True, capture_output=True, text=True, timeout=t).stdout.strip()
    except Exception: return ""
def rel(p): return p.replace(BASE, "$BASE")
def sec(title):
    def deco(fn):
        if os.environ.get("ONLY") and title[1] not in os.environ["ONLY"]: return fn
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
def save(name, fig=None):
    for e in ("png", "pdf"): (fig or plt).savefig("%s/%s.%s" % (FIG, name, e), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close("all"); print("  wrote", rel(FIG) + "/" + name + ".png and .pdf", flush=True)

# ============================================================ Fig 3A
def fig3a_plot(bins, x0, genes, feats, region, cssr, stats, cend, clip=4.0):
    fig, (a, b) = plt.subplots(2, 1, figsize=(8.6, 5.2), gridspec_kw=dict(height_ratios=[3.2, 1.7], hspace=.06), sharex=True)
    xs = (x0 + np.arange(len(bins)) * 1000 + 500) / 1e6
    col = np.where(bins < .25, C["verm"], np.where(bins > 1.75, C["orange"], C["blue"]))
    if region: a.axvspan(region[0] / 1e6, region[1] / 1e6, color="#FBE9DD", zorder=0, lw=0); b.axvspan(region[0] / 1e6, region[1] / 1e6, color="#FBE9DD", zorder=0, lw=0)
    a.bar(xs, np.minimum(bins, clip), width=.00092, color=col, lw=0, zorder=2)
    a.axhline(1, color=C["ink"], lw=.7, ls=(0, (4, 3)), zorder=3)
    for x, v in zip(xs, bins):
        if v > clip: a.annotate("%.1f×" % v, (x, clip), xytext=(x + .0045, clip * .88), fontsize=7.5, color=C["ink"], fontweight="bold", arrowprops=dict(arrowstyle="-", color=C["ink"], lw=.6), ha="left", va="center")
    if region: a.text(sum(region) / 2e6, clip * .95, "Tb927.7.7470\u20137.7530\n(%.0f kb)\n%s" % ((region[1] - region[0]) / 1e3, stats), ha="center", va="top", fontsize=7.2, color=C["verm"], fontweight="bold", linespacing=1.45)
    a.set_ylim(0, clip); a.set_ylabel("IVM-t1 read depth\n(× chromosome 7 median, 1 kb bins)")
    a.set_xlim(x0 / 1e6, (x0 + len(bins) * 1000) / 1e6); a.tick_params(labelbottom=False)
    rows = []
    for g in sorted(genes, key=lambda g: g[0]):
        for i, end in enumerate(rows):
            if g[0] > end + 400: rows[i] = g[1]; row = i; break
        else: rows.append(g[1]); row = len(rows) - 1
        b.add_patch(Rectangle((g[0] / 1e6, 1.25 + row), (g[1] - g[0]) / 1e6, .72, color=C["purple"] if g[2] else C["lgrey"], lw=0, zorder=2))
    ytop = 1.25 + max(len(rows), 1)
    for f in feats: b.add_patch(Rectangle((f[0] / 1e6, .15), max(f[1] - f[0], 350) / 1e6, .72, color=C["green"] if f[2] == "mobile_genetic_element" else C["sky"], lw=0, zorder=2))
    redg = sorted([g for g in genes if g[2]], key=lambda g: g[0])
    for i, g in enumerate(redg): b.text((g[0] + g[1]) / 2e6, ytop + .15 + .75 * (i % 2), g[3].replace("Tb927.", ""), ha="center", va="bottom", fontsize=6, color=C["purple"], fontweight="bold")
    if cssr:
        for r in (a, b): r.axvline(cssr / 1e6, color=C["ink"], lw=.9, zorder=4)
        b.text(cssr / 1e6 + .0007, ytop + .15, "cSSR", fontsize=7, fontweight="bold", va="bottom", ha="left")
    if cend: b.text(cend / 1e6, ytop + .95, "chr. end", fontsize=6.5, ha="right", va="bottom", style="italic")
    b.set_ylim(0, ytop + 1.9); b.set_yticks([.5, 1.6 + (len(rows) - 1) / 2]); b.set_yticklabels(["repeats", "genes"], fontsize=7); b.tick_params(axis="y", length=0)
    b.spines["left"].set_visible(False); b.set_xlabel("TREU927 chromosome 7 (NC_007280.1), Mb")
    hs = [Patch(color=C["blue"], label="depth 0.25–1.75×"), Patch(color=C["verm"], label="depth < 0.25×"), Patch(color=C["orange"], label="depth > 1.75× (axis clipped at 4×)"),
          Patch(color=C["purple"], label="GRESAG / adenylate cyclase gene"), Patch(color=C["lgrey"], label="other gene"), Patch(color=C["green"], label="VIPER / mobile element"), Patch(color=C["sky"], label="microsatellite"), Line2D([], [], color=C["ink"], lw=.9, ls=(0, (4, 3)), label="chromosome 7 median"), Line2D([], [], color=C["ink"], lw=1.1, label="cSSR position")]
    fig.legend(handles=hs, fontsize=7, ncol=5, loc="upper center", bbox_to_anchor=(.5, .015), columnspacing=1.4, handlelength=1.2)
    save("Fig3A_chr7_depth", fig)

@sec("[A] Fig 3A: IVM-t1 depth across the chromosome 7 region (clipped at the chromosome end), GRESAG genes from product text, repeats by type")
def sA():
    lo, hi, W = 2080000, 2240000, 1000
    gene = {}; owner = {}; prod = collections.defaultdict(str); feats = []
    for l in open(glob.glob(TG + "*.gff")[0]):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) < 9 or c[0] != "NC_007280.1": continue
        s, e = int(c[3]), int(c[4])
        if e < lo or s > hi: continue
        a = c[8]; ID = (re.search(r"(?:^|;)ID=([^;]+)", a) or [0, ""])[1]; par = (re.search(r"Parent=([^;]+)", a) or [0, ""])[1]
        if c[2] in ("gene", "pseudogene"):
            lt = (re.search(r"locus_tag=([^;]+)", a) or re.search(r"Name=([^;]+)", a) or [0, ID])[1]; gene[ID] = [s, e, lt.replace("_", "."), a]
        elif c[2] in ("mRNA", "transcript", "CDS", "exon"):
            if c[2] != "CDS" and ID: owner[ID] = par
            g = owner.get(par, par); prod[g] += " " + (re.search(r"product=([^;]+)", a) or [0, ""])[1] + " " + (re.search(r"description=([^;]+)", a) or [0, ""])[1]
        elif c[2] in ("mobile_genetic_element", "microsatellite", "repeat_region", "dispersed_repeat", "tandem_repeat", "repeat_unit", "satellite_DNA"):
            feats.append((s, e, c[2], a))
    rx = re.compile(r"(?i)GRESAG|adenylate cyclase|ESAG ?4")
    genes = [(v[0], v[1], bool(rx.search(v[3] + " " + prod.get(k, ""))), v[2]) for k, v in gene.items()]
    print("  genes in window %d; GRESAG / adenylate cyclase (product text): %s" % (len(genes), ", ".join(g[3] for g in genes if g[2]) or "none"))
    print("  repeat features by type:", dict(collections.Counter(f[2] for f in feats)))
    lt = {v[2]: v for v in gene.values()}
    region = (lt["Tb927.7.7470"][0], lt["Tb927.7.7530"][1]) if "Tb927.7.7470" in lt and "Tb927.7.7530" in lt else (2147506, 2191514)
    L7 = {h.split()[0]: len(s) for h, s in fasta(glob.glob(TG + "*.fna")[0])}["NC_007280.1"]; hi_e = min(hi, (L7 // W) * W)
    print("  chromosome 7 length %d bp (%.3f Mb); plotted window %d-%d" % (L7, L7 / 1e6, lo, hi_e))
    cands = sorted([b for b in sh("find %s -maxdepth 5 -name '*.bam' 2>/dev/null | grep -i ivm" % BASE).split("\n") if b], key=lambda b: ("sub10" not in b.lower(), len(b)))[:6]; best = None
    for b in cands:
        if sh("samtools view -H %s | grep -c 'SN:NC_007280.1'" % b) in ("", "0"): continue
        with open("/tmp/_c7.bed", "w") as o:
            for s in range(0, L7 - W + 1, W): o.write("NC_007280.1\t%d\t%d\n" % (s, s + W))
        med = float(np.median([float(x.split("\t")[3]) / W for x in sh("samtools bedcov /tmp/_c7.bed %s" % b).split("\n") if x]))
        print("   %-40s chr7 median %.1fx (earlier analysis 43.4x)" % (os.path.basename(b), med))
        if best is None or abs(med - 43.4) < abs(best[1] - 43.4): best = (b, med)
    if not best: print("  no IVM-t1 BAM found"); return
    b, med = best
    with open("/tmp/_w.bed", "w") as o:
        for s in range(lo, hi_e, W): o.write("NC_007280.1\t%d\t%d\n" % (s, s + W))
    bins = np.array([float(x.split("\t")[3]) / W for x in sh("samtools bedcov /tmp/_w.bed %s" % b).split("\n") if x]) / med
    d = np.array([int(x.split("\t")[2]) for x in sh("samtools depth -a -r NC_007280.1:%d-%d %s" % (region[0], region[1], b)).split("\n") if x]) / med
    stats = "mean %.2f× median\n%.1f%% of bases at zero depth" % (d.mean(), 100 * (d == 0).mean()); print("  " + stats.replace("\n", "; ") + " (earlier: 0.092 and 78.5%)")
    pk = lo + 1000 * int(bins.argmax()); print("  largest bin %.1fx at %d; features near it:" % (bins.max(), pk))
    for f in feats + [(v[0], v[1], "gene", v[2]) for v in gene.values()]:
        if f[1] >= pk - 3000 and f[0] <= pk + 4000: print("    %s %d-%d %s" % (f[2], f[0], f[1], str(f[3])[:60]))
    print("  bins at <0.25x: %d of %d; at >1.75x: %d" % ((bins < .25).sum(), len(bins), (bins > 1.75).sum()))
    fig3a_plot(bins, lo, genes, [(f[0], f[1], f[2]) for f in feats if f[2] in ("mobile_genetic_element", "microsatellite")], region, int(os.environ["CSSR"]) if os.environ.get("CSSR") else None, stats, L7 if L7 <= hi else None)
sA

# ============================================================ Fig 3B
def fig3b_plot(k, lk, top):
    from scipy.stats import spearmanr, pearsonr
    rs, rp = spearmanr(k.x, k.y)[0], pearsonr(k.x, k.y)[0]
    fig, ax = plt.subplots(1, 2, figsize=(9.0, 3.9), gridspec_kw=dict(wspace=.28, width_ratios=[1, 1.05]))
    a = ax[0]; hb = a.hexbin(k.x, k.y, gridsize=65, bins="log", cmap="Blues", mincnt=1, linewidths=0, zorder=1)
    lim = [min(k.x.min(), k.y.min()) - .3, max(k.x.max(), k.y.max()) + .3]; a.plot(lim, lim, color=C["ink"], lw=.7, ls=(0, (4, 3)), zorder=2); a.set_xlim(lim); a.set_ylim(lim); a.set_aspect("equal")
    a.scatter(lk.x, lk.y, s=48, color=C["verm"], edgecolor="white", lw=1, zorder=4)
    for i, (_, r) in enumerate(lk.iterrows()): a.annotate("cSSR window" if i == 0 else "", (r.x, r.y), xytext=(r.x + 1.6, r.y - 2.4), fontsize=7, color=C["verm"], fontweight="bold", arrowprops=dict(arrowstyle="-", color=C["verm"], lw=.7))
    a.set_xlabel("H3.V log$_2$ ChIP/input, replicate 1"); a.set_ylabel("H3.V log$_2$ ChIP/input, replicate 2")
    a.set_title("Replicate concordance", loc="left"); a.text(.04, .96, "Spearman ρ = %.2f\nPearson r = %.2f\n%s windows of 4 kb\n%s" % (rs, rp, format(len(k), ","), top), transform=a.transAxes, va="top", fontsize=7.5, linespacing=1.5)
    cax = a.inset_axes([.55, .12, .38, .028]); cb = fig.colorbar(hb, cax=cax, orientation="horizontal"); cb.set_label("windows per hexagon (log scale)", fontsize=6.5, labelpad=3); cax.xaxis.set_label_position("top"); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=6.5, length=2)
    a = ax[1]; thr = k.z.quantile(.95); n, e, p = a.hist(k.z, bins=90, color=C["lgrey"], edgecolor="none", zorder=1)
    for pt, l_, r_ in zip(p, e[:-1], e[1:]):
        if l_ >= thr: pt.set_facecolor(C["sky"])
    a.axvline(thr, color=C["blue"], lw=.9, ls=(0, (4, 3)), zorder=2); a.text(thr + .12, n.max() * .62, "top 5%%\n(> %.2f)" % thr, color=C["blue"], fontsize=7, fontweight="bold", va="center")
    for i, (_, r) in enumerate(lk.iterrows()):
        a.axvline(r.z, color=C["verm"], lw=1.6, zorder=3)
    mid = lk.z.mean(); a.annotate("cSSR windows\n(%s percentile)" % " and ".join("%.0fth" % (100 * (k.z < z).mean()) for z in sorted(lk.z)), (mid, n.max() * 1.0), xytext=(mid - 1.0, n.max() * 1.12), ha="right", va="center", fontsize=7, color=C["verm"], fontweight="bold", arrowprops=dict(arrowstyle="-", color=C["verm"], lw=.7))
    a.set_xlabel("Replicate-averaged H3.V log$_2$ ChIP/input"); a.set_ylabel("Windows"); a.set_title("Genome-wide distribution", loc="left"); a.set_ylim(0, n.max() * 1.3)
    save("Fig3B_h3v_concordance", fig)

@sec("[B] Fig 3B: replicate concordance and genome-wide distribution; top-5% overlap between replicates")
def sB():
    import pandas as pd
    df = pd.read_csv(FIG + "/h3v_windows_4kb.tsv", sep="\t"); pc = .1
    df["x"] = np.log2((df.chip1n + pc) / (df.in1n + pc)); df["y"] = np.log2((df.chip2n + pc) / (df.in2n + pc)); df["z"] = (df.x + df.y) / 2
    k = df[(df.in1 >= 3) & (df.in2 >= 3)]; lk = k[(k.contig == "CAXIWE010000067.1") & (k.end > 113982) & (k.start < 117966)]
    t1, t2 = k.x >= k.x.quantile(.95), k.y >= k.y.quantile(.95); ov = 100 * (t1 & t2).sum() / t1.sum()
    print("  windows %d; top 5%% of replicate 1 also in top 5%% of replicate 2: %.1f%% (%d of %d; 5%% by chance); earlier draft said 82%%" % (len(k), ov, (t1 & t2).sum(), t1.sum()))
    print("  cSSR windows, replicate-averaged percentile: %s" % ", ".join("%.1f" % (100 * (k.z < z).mean()) for z in lk.z))
    fig3b_plot(k, lk, "top-5%% windows shared\nby replicates: %.0f%%" % ov)
sB

# ============================================================ Fig 4
def fig4_plot(panels, N):
    fig, ax = plt.subplots(1, len(panels), figsize=(3.5 * len(panels), 3.5), gridspec_kw=dict(wspace=.28))
    for i, (a, (nm, o, nl, strain)) in enumerate(zip(np.atleast_1d(ax), panels)):
        base = C["blue"] if strain == "IVM" else C["green"]; p = (1 + (nl <= o).sum()) / (N + 1); ps = "p ≤ %.4f" % p if (nl <= o).sum() == 0 else "p = %.4f" % p
        n, e, pt = a.hist(nl / 1e3, bins=60, color=base, alpha=.45, edgecolor="none", zorder=1)
        a.axvline(nl.mean() / 1e3, ymax=.64, color=C["ink"], lw=1, ls=(0, (4, 3)), zorder=2)
        a.axvline(o / 1e3, color=C["verm"], lw=2.2, zorder=3); a.plot([o / 1e3], [n.max() * 1.04], "v", color=C["verm"], ms=7, clip_on=False, zorder=4)
        a.set_ylim(0, n.max() * 1.55); a.set_xlabel("Mean distance to chromosome end (kb)"); a.set_ylabel("Permutations" if i == 0 else "")
        a.set_title(nm, fontsize=8.2, loc="left")
        a.text(.97, .97, "observed %.0f kb\nnull mean %.0f kb\nratio %.2f\n%s" % (o / 1e3, nl.mean() / 1e3, o / nl.mean(), ps), transform=a.transAxes, ha="right", va="top", fontsize=7.5, linespacing=1.45, bbox=dict(fc="white", ec="none", pad=1.5), zorder=5)
    hs = [Patch(color=C["blue"], alpha=.45, label="null, IVM-t1 comparison"), Patch(color=C["green"], alpha=.45, label="null, DAL972 comparison"), Line2D([], [], color=C["verm"], lw=2.2, label="observed mean"), Line2D([], [], color=C["ink"], lw=1, ls=(0, (4, 3)), label="null mean")]
    fig.legend(handles=hs, fontsize=7.5, ncol=4, loc="upper center", bbox_to_anchor=(.5, -.03))
    save("Fig4_chromosome_end_null", fig)

@sec("[C] Fig 4: three panels, plus a sensitivity check of the null (candidate pool versus all TREU927 genes)")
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
    print("  pool sizes: candidate loci %d; all genes %d" % (sum(map(len, poolC.values())), sum(map(len, poolA.values()))))
    nullm = lambda pool, chroms: np.mean([rng.choice(pool[c], N) for c in chroms], axis=0)
    D = sorted([r for r in ok if r["cls"] == "TRUE_DELETION"], key=lambda r: (r["chrom"], r["s"]))
    items = [("A. IVM-t1 deletion loci (n = %d)" % len(D), [r["chrom"] for r in D], [dist(r["chrom"], r["s"], r["e"]) for r in D], "IVM")]
    U = []
    for r in D:
        if U and U[-1][0] == r["chrom"] and r["s"] - U[-1][2] <= 25000: U[-1][2] = max(U[-1][2], r["e"])
        else: U.append([r["chrom"], r["s"], r["e"]])
    items.append(("B. %d independent units (25 kb)" % len(U), [u[0] for u in U], [max(0, min((u[1] + u[2]) // 2, Lc[u[0]] - (u[1] + u[2]) // 2)) for u in U], "IVM"))
    f = BASE + "/17_miniprot_audit/DAL972_audit.tsv"
    if os.path.exists(f):
        t = [l.rstrip("\n").split("\t") for l in open(f)]; h = {k: i for i, k in enumerate(t[0])}; qs = [r[h["query"]] for r in t[1:] if r[h["class"]] == "DAL972_CANDIDATE"]; sp = {}
        for l in open(glob.glob(TG + "*.gff")[0]):
            if l[0] == "#": continue
            c = l.rstrip("\n").split("\t")
            if len(c) > 8 and c[2] == "CDS":
                m = re.search(r"protein_id=([^;]+)", c[8])
                if m: pid = m.group(1); sp[pid] = (c[0], min(sp.get(pid, (0, 1e12, 0))[1], int(c[3])), max(sp.get(pid, (0, 0, 0))[2], int(c[4])))
        hit = [sp[q] for q in qs if q in sp]; hit = [x for x in hit if x[0] in Lc and x[0] not in FRAG]
        if len(hit) >= .75 * len(qs): items.append(("C. DAL972 (n = %d; exploratory)" % len(hit), [x[0] for x in hit], [dist(x[0], int(x[1]), int(x[2])) for x in hit], "DAL"))
    panels = []
    for nm, chroms, ds, strain in items:
        o = float(np.mean(ds)); nC = nullm(poolC, chroms); nA = nullm(poolA, chroms); pC = (1 + (nC <= o).sum()) / (N + 1); pA = (1 + (nA <= o).sum()) / (N + 1)
        print("  %-46s null %.0f kb ratio %.2f p %.4f | all-genes null %.0f kb ratio %.2f p %.4f" % (nm[:46], nC.mean() / 1e3, o / nC.mean(), pC, nA.mean() / 1e3, o / nA.mean(), pA)); panels.append((nm, o, nC, strain))
    fig4_plot(panels, N)
sC

# ============================================================ S1 Fig
def s1_plot(rows):
    fig, ax = plt.subplots(1, 3, figsize=(9.0, 3.5), sharey=True, gridspec_kw=dict(wspace=.08)); nyes = sum(r[6] == "YES" for r in rows)
    for a, g in zip(ax, (10, 15, 20)):
        d = sorted(r for r in rows if r[0] == g); x = np.array([r[1] for r in d]); ya = np.array([r[4] for r in d]); ys = np.array([r[5] for r in d])
        a.axhline(1, color=C["ink"], lw=.7, ls=(0, (2, 3)), zorder=1); a.fill_between(x, ya, ys, where=ya < ys, color=C["blue"], alpha=.14, interpolate=True, lw=0, zorder=1)
        a.plot(x, ys, "--s", color=C["orange"], lw=1.6, ms=6, mfc="white", mew=1.5, zorder=3); a.plot(x, ya, "-o", color=C["blue"], lw=1.8, ms=6, zorder=4)
        for xi, r in zip(x, d):
            if r[6] == "YES": a.plot(xi, r[4], "o", ms=12, mfc="none", mec=C["ink"], mew=1.1, zorder=5)
            up = (r[4] >= r[5]) and r[4] < .95
            a.text(xi, r[4] + (.028 if up else -.035), "%.2f" % r[4], ha="center", va="bottom" if up else "top", fontsize=6.5, color=C["blue"], fontweight="bold")
            a.text(xi, r[5] + (.028 if r[4] < r[5] else -.035), "%.2f" % r[5], ha="center", va="bottom" if r[4] < r[5] else "top", fontsize=6.5, color="#9A6700", fontweight="bold")
        a.set_xticks([2, 3, 4]); a.set_xlim(1.6, 4.4); a.set_ylim(.55, 1.06); a.set_title("Clustering gap %d kb" % g, loc="left"); a.set_xlabel("Minimum VSG genes per array")
    ax[0].set_ylabel("Observed / null distance ratio"); ax[0].text(.04, .035, "lower = closer to chromosome ends", transform=ax[0].transAxes, fontsize=6.5, style="italic")
    hs = [Line2D([], [], color=C["blue"], marker="o", lw=1.8, label="VSG arrays"), Line2D([], [], color=C["orange"], marker="s", mfc="white", mew=1.5, ls="--", lw=1.6, label="VSG singletons"),
          Line2D([], [], color=C["ink"], marker="o", mfc="none", ms=10, lw=0, label="arrays more enriched than singletons (%d of %d settings)" % (nyes, len(rows)))]
    fig.legend(handles=hs, fontsize=7.5, ncol=3, loc="upper center", bbox_to_anchor=(.5, -.04)); save("S1_Fig", fig)

@sec("[D] S1 Fig: small multiples by clustering gap, run behind Table 5 (chromosome 11 fragments excluded)")
def sD():
    rows = []
    for l in open(glob.glob(BASE + "/08_rhs_dde_spatial/array_threshold_sensitivity_EXCLUDING_chr11frag_RESULTS.txt")[0]):
        c = l.split()
        if len(c) >= 7 and c[0].isdigit() and c[6] in ("YES", "NO"): rows.append((int(c[0]), int(c[1]), int(c[2]), int(c[3]), float(c[4]), float(c[5]), c[6]))
    print("  rows %d; arrays more enriched than singletons in %d of %d" % (len(rows), sum(r[6] == "YES" for r in rows), len(rows))); s1_plot(rows)
sD
print("\ndone", flush=True)
