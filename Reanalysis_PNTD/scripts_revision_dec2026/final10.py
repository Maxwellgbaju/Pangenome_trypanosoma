import os, re, glob, collections, subprocess, sys, traceback, gzip
import numpy as np
BASE = os.environ["BASE"]; HOME = os.path.expanduser("~"); FIG = BASE + "/figures_R2"; os.makedirs(FIG, exist_ok=True)
G = BASE + "/01_genomes_annotations/"; TG = G + "TREU927/"
FRAG = {"NT_165287.1", "NT_165288.1"}
def sh(c, t=3600):
    try: return subprocess.run(c, shell=True, capture_output=True, text=True, timeout=t).stdout.strip()
    except Exception: return ""
def rel(p): return p.replace(BASE, "$BASE")
def sec(title):
    def deco(fn):
        print("\n== " + title, flush=True)
        try: fn()
        except Exception as e: print("  FAILED: %r" % (e,)); traceback.print_exc(limit=2, file=sys.stdout)
        sys.stdout.flush(); return fn
    return deco
def show(cmd, n=40, w=210):
    for l in sh(cmd).split("\n")[:n]: print("  " + rel(l)[:w])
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
EX = "--exclude-dir=intermediate_files --exclude-dir=.git --exclude-dir=my_conda"

@sec("[1] R2-11: paftools / assembly preset for the SNP tree, and gap handling in the alignment scripts")
def s1():
    print("  paftools or asm presets in scripts:")
    show("grep -rnE 'paftools|asm5|asm10|asm20|call -f|-l 1000|-L ' --include=*.py --include=*.sh --include=*.sbatch --include=*.slurm %s %s 2>/dev/null | head -12" % (EX, BASE), 12, 230)
    print("  13_genomewide_snp_tree:"); show("ls %s/13_genomewide_snp_tree | head -25" % BASE, 25, 120)
    for f in ("02_qc_busco/build_concatenated_alignment.py", "15_cruzi_outgroup/build_eight_genome_tree.py", "14_congolense_outgroup/build_rooted_seven_genome_tree.py"):
        print("  gap / column handling in " + f + ":"); show("grep -nE \"'-'|\\\"-\\\"|gap|replace|iqtree|trimal|cat |'X'\" %s/%s | head -12" % (BASE, f), 12, 200)
s1

@sec("[2] R2-12: VSG repertoire per genome, raw and redundancy-collapsed (blastp, 90/95/99% identity), fragments and unplaced sequences counted separately")
def s2():
    hm = {("PF13206" if "13206" in h else "PF00913"): h for h in glob.glob(BASE + "/17_miniprot_audit/vsg/*.hmm") if "13206" in h or "00913" in h}
    if len(hm) < 2: print("  profiles not found"); return
    if not sh("which blastp makeblastdb hmmsearch"): print("  blastp/hmmsearch missing"); return
    def cluster(prots, lens, hits, ident):
        order = sorted(prots, key=lambda p: -lens[p]); rep = {}; adj = collections.defaultdict(set)
        for q, s, pid, al, ql, sl in hits:
            if q != s and pid >= ident and al >= 0.9 * min(ql, sl): adj[q].add(s); adj[s].add(q)
        for p in order:
            if p in rep: continue
            rep[p] = p
            for q in adj[p]:
                if q not in rep: rep[q] = p
        return rep
    print("  %-10s %-8s %6s | %5s %8s %6s | clusters at 90%% / 95%% / 99%%   | clusters with a chromosome-scale copy (95%%) | unplaced-only clusters (95%%)" % ("genome", "set", "n>=350", "chrom", "unplaced", "frag", ))
    for gen in ("TREU927", "DAL972", "IVM-t1"):
        d = G + gen + "/"; faa = (glob.glob(d + "*.faa") or [None])[0]; fna = (glob.glob(d + "*.fna") or [None])[0]; gff = (glob.glob(d + "*.gff") or [None])[0]
        if not (faa and fna and gff): print("  %s: files missing" % gen); continue
        slen = {h.split()[0]: len(s) for h, s in fasta(fna)}; prot_seq = {h.split()[0]: s for h, s in fasta(faa)}
        p2c = {}
        for l in open(gff):
            if l[0] == "#": continue
            c = l.rstrip("\n").split("\t")
            if len(c) > 8 and c[2] == "CDS":
                m = re.search(r"protein_id=([^;]+)", c[8])
                if m: p2c.setdefault(m.group(1), c[0])
        sets = {}
        for tag, h in hm.items():
            out = sh("hmmsearch --noali --tblout /tmp/_v9_%s_%s.tbl %s %s >/dev/null 2>&1; cat /tmp/_v9_%s_%s.tbl" % (gen, tag, h, faa, gen, tag))
            sets[tag] = {l.split()[0] for l in out.split("\n") if l and l[0] != "#" and float(l.split()[4]) <= 1e-10 and len(prot_seq.get(l.split()[0], "")) >= 350}
        sets["union"] = sets["PF00913"] | sets["PF13206"]
        for tag in ("PF00913", "union"):
            S = sorted(sets[tag])
            if not S: print("  %-10s %-8s none" % (gen, tag)); continue
            lens = {p: len(prot_seq[p]) for p in S}; fa = "/tmp/_v9_%s_%s.faa" % (gen, tag)
            with open(fa, "w") as o:
                for p in S: o.write(">%s\n%s\n" % (p, prot_seq[p]))
            sh("makeblastdb -in %s -dbtype prot -out %s >/dev/null 2>&1" % (fa, fa))
            raw = sh("blastp -query %s -db %s -evalue 1e-20 -max_target_seqs 100 -outfmt '6 qseqid sseqid pident length qlen slen' 2>/dev/null" % (fa, fa))
            hits = [(c[0], c[1], float(c[2]), int(c[3]), int(c[4]), int(c[5])) for c in (l.split("\t") for l in raw.split("\n") if l)]
            loc = {p: ("frag" if p2c.get(p) in FRAG else "chrom" if slen.get(p2c.get(p), 0) >= 500000 else "unplaced") for p in S}
            cl = {i: cluster(S, lens, hits, i) for i in (90, 95, 99)}
            n = {k: len(set(v.values())) for k, v in cl.items()}
            r95 = collections.defaultdict(list)
            for p, r in cl[95].items(): r95[r].append(p)
            withchr = sum(any(loc[p] in ("chrom", "frag") for p in m) for m in r95.values()); unp = len(r95) - withchr
            c = collections.Counter(loc.values())
            print("  %-10s %-8s %6d | %5d %8d %6d | %5d / %5d / %5d | %d | %d" % (gen, tag, len(S), c["chrom"], c["unplaced"], c["frag"], n[90], n[95], n[99], withchr, unp))
s2

@sec("[3] S1 Fig: redraw from array_threshold_sensitivity_EXCLUDING_chr11frag_RESULTS.txt (the run behind Table 5)")
def s3():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    f = glob.glob(BASE + "/08_rhs_dde_spatial/array_threshold_sensitivity_EXCLUDING_chr11frag_RESULTS.txt")[0]
    rows = []
    for l in open(f):
        c = l.split()
        if len(c) >= 7 and c[0].isdigit() and c[6] in ("YES", "NO"): rows.append((int(c[0]), int(c[1]), int(c[2]), int(c[3]), float(c[4]), float(c[5]), c[6]))
    print("  rows parsed:", len(rows), "| dose-response holds in", sum(r[6] == "YES" for r in rows), "of", len(rows))
    fig, ax = plt.subplots(figsize=(6.4, 4.2), dpi=200); col = {10: "#1f77b4", 15: "#ff7f0e", 20: "#2ca02c"}
    for g in (10, 15, 20):
        d = sorted(r for r in rows if r[0] == g); x = [r[1] for r in d]
        ax.plot(x, [r[4] for r in d], "-o", color=col[g], lw=1.5, ms=5, label="Arrays, gap %d kb" % g)
        ax.plot(x, [r[5] for r in d], "--s", color=col[g], lw=1.2, ms=4.5, label="Singletons, gap %d kb" % g)
    ax.axhline(1, color="grey", lw=.8, ls=":"); ax.set_xticks([2, 3, 4]); ax.set_xlabel("Minimum VSG genes per array"); ax.set_ylabel("Observed / null distance ratio")
    ax.set_ylim(0.5, 1.05); ax.spines[["top", "right"]].set_visible(False); ax.legend(fontsize=6.5, frameon=False, ncol=2, loc="lower right")
    plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/S1_Fig." + e)
    print("  wrote", rel(FIG) + "/S1_Fig.png and .pdf")
s3

@sec("[4] Fig 4: null distributions for chromosome-end proximity (locus level and unit level), saved draws")
def s4():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    rng = np.random.default_rng(20261202); N = 10000
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]
    ix = {k: i for i, k in enumerate(tab[0])}
    R = [dict(chrom=r[ix["chrom"]], s=int(float(r[ix["gene_start"]])), e=int(float(r[ix["gene_end"]])), cls=r[ix["classification"]]) for r in tab[1:]]
    Lc = {h.split()[0]: len(s) for h, s in fasta(glob.glob(TG + "*.fna")[0])}
    dist = lambda r: max(0, min(r["s"], Lc[r["chrom"]] - r["e"]))
    ok = [r for r in R if r["chrom"] in Lc and r["chrom"] not in FRAG]; pool = {}
    for r in ok: pool.setdefault(r["chrom"], []).append(dist(r))
    pool = {k: np.array(v) for k, v in pool.items()}
    D = sorted([r for r in ok if r["cls"] == "TRUE_DELETION"], key=lambda r: (r["chrom"], r["s"]))
    def nullmeans(chroms): return np.mean([rng.choice(pool[c], N) for c in chroms], axis=0)
    obs1 = np.mean([dist(r) for r in D]); n1 = nullmeans([r["chrom"] for r in D]); p1 = (1 + (n1 <= obs1).sum()) / (N + 1)
    U = []
    for r in D:
        if U and U[-1][0] == r["chrom"] and r["s"] - U[-1][2] <= 25000: U[-1][2] = max(U[-1][2], r["e"])
        else: U.append([r["chrom"], r["s"], r["e"]])
    mids = [max(0, min((u[1] + u[2]) // 2, Lc[u[0]] - (u[1] + u[2]) // 2)) for u in U]
    obs2 = np.mean(mids); n2 = nullmeans([u[0] for u in U]); p2 = (1 + (n2 <= obs2).sum()) / (N + 1)
    print("  loci : n=%d obs %.0f kb null %.0f kb ratio %.3f p %.4f" % (len(D), obs1 / 1e3, n1.mean() / 1e3, obs1 / n1.mean(), p1))
    print("  units: n=%d obs %.0f kb null %.0f kb ratio %.3f p %.4f" % (len(U), obs2 / 1e3, n2.mean() / 1e3, obs2 / n2.mean(), p2))
    np.savetxt(FIG + "/fig4_null_locus.txt", n1, fmt="%.1f"); np.savetxt(FIG + "/fig4_null_unit.txt", n2, fmt="%.1f")
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.4), dpi=200)
    for a, nl, ob, p, t in ((ax[0], n1, obs1, p1, "20 loci"), (ax[1], n2, obs2, p2, "%d independent units (25 kb)" % len(U))):
        a.hist(nl / 1e3, bins=60, color="#b0b0b0", edgecolor="none"); a.axvline(ob / 1e3, color="#d62728", lw=1.8)
        a.axvline(nl.mean() / 1e3, color="black", lw=1, ls="--"); a.set_xlabel("Mean distance to chromosome end (kb)"); a.set_ylabel("Permutations"); a.set_title(t, fontsize=9)
        a.text(.97, .95, "observed %.0f kb\nnull mean %.0f kb\nratio %.2f, p = %.4f" % (ob / 1e3, nl.mean() / 1e3, ob / nl.mean(), p), transform=a.transAxes, ha="right", va="top", fontsize=7)
        a.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/Fig4_chromosome_end_null.%s" % e)
    print("  wrote", rel(FIG) + "/Fig4_chromosome_end_null.png and .pdf")
s4

def h3v_stats_plot(df, locus_idx):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from scipy.stats import spearmanr, pearsonr
    k = df[(df.in1n >= .25) & (df.in2n >= .25)].copy(); pc = .1
    k["x"] = np.log2((k.chip1n + pc) / (k.in1n + pc)); k["y"] = np.log2((k.chip2n + pc) / (k.in2n + pc)); k["z"] = (k.x + k.y) / 2
    rs, ps = spearmanr(k.x, k.y); rp, pp = pearsonr(k.x, k.y)
    print("  windows %d of %d kept (input >= 0.25x library median in both inputs); replicate concordance of log2 ChIP/input: Spearman %.2f, Pearson %.2f" % (len(k), len(df), rs, rp))
    lk = k[k.index.isin(locus_idx)] if locus_idx is not None else k.iloc[:0]
    if len(lk):
        zl = lk.z.mean(); pct = 100 * (k.z < zl).mean(); print("  locus windows kept %d; mean replicate-averaged log2 %.2f = %.1fth percentile of all windows (replicate 1 alone %.1fth, replicate 2 alone %.1fth)" % (len(lk), zl, pct, 100 * (k.x < lk.x.mean()).mean(), 100 * (k.y < lk.y.mean()).mean()))
    else: print("  locus not placed on Lister427; percentile not computed")
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.6), dpi=200)
    hb = ax[0].hexbin(k.x, k.y, gridsize=70, bins="log", cmap="Greys", mincnt=1); lim = [min(k.x.min(), k.y.min()), max(k.x.max(), k.y.max())]
    ax[0].plot(lim, lim, color="grey", lw=.6, ls=":")
    if len(lk): ax[0].scatter(lk.x, lk.y, s=22, color="#d62728", zorder=3, label="chromosome 7 cSSR windows"); ax[0].legend(fontsize=6.5, frameon=False, loc="upper left")
    ax[0].set_xlabel("H3.V log$_2$ ChIP/input, replicate 1"); ax[0].set_ylabel("replicate 2"); ax[0].set_title("Replicate concordance (%d windows of 4 kb)\nSpearman %.2f, Pearson %.2f" % (len(k), rs, rp), fontsize=8)
    ax[1].hist(k.z, bins=80, color="#b0b0b0", edgecolor="none")
    if len(lk): ax[1].axvline(lk.z.mean(), color="#d62728", lw=1.8); ax[1].text(.97, .95, "locus: %.0fth percentile" % pct, transform=ax[1].transAxes, ha="right", va="top", fontsize=7, color="#d62728")
    ax[1].set_xlabel("Replicate-averaged log$_2$ ChIP/input"); ax[1].set_ylabel("Windows"); ax[1].set_title("Genome-wide distribution", fontsize=8)
    for a in ax: a.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/Fig3B_h3v_concordance." + e)
    print("  wrote", rel(FIG) + "/Fig3B_h3v_concordance.png and .pdf")

@sec("[5] Fig 3B: H3.V replicate concordance on Lister427 (4 kb windows regenerated from the BAMs)")
def s5():
    import pandas as pd
    R = BASE + "/11_chromatin_validation/raw_reads/"
    nm = collections.OrderedDict([("chip1", "h3v_chip_to_Lister427.sorted.bam"), ("chip2", "h3v_chip_rep2_to_Lister427.sorted.bam"), ("in1", "h3v_input_to_Lister427.sorted.bam"), ("in2", "h3v_input_rep2_to_Lister427.sorted.bam")])
    for k, v in nm.items():
        if not os.path.exists(R + v): print("  missing", v); return
    W = 4000; wins = []
    for l in sh("samtools idxstats %s%s" % (R, nm["chip1"])).split("\n"):
        c = l.split("\t")
        if len(c) >= 3 and c[0] != "*":
            for s in range(0, int(c[1]) - W + 1, W): wins.append((c[0], s, s + W))
    bed = "/tmp/_w4k.bed"
    with open(bed, "w") as o:
        for w in wins: o.write("%s\t%d\t%d\n" % w)
    df = pd.DataFrame(wins, columns=["contig", "start", "end"])
    for k, v in nm.items():
        out = sh("samtools bedcov %s %s%s" % (bed, R, v)).split("\n"); df[k] = [float(l.split("\t")[3]) / W for l in out if l]
        print("  counted", k, flush=True)
    for k, ki in (("chip1", "chip1n"), ("chip2", "chip2n"), ("in1", "in1n"), ("in2", "in2n")):
        pos = df[k][df[k] > 0]; df[ki] = df[k] / pos.median()
    df.to_csv(FIG + "/h3v_windows_4kb.tsv", sep="\t", index=False); print("  wrote", rel(FIG) + "/h3v_windows_4kb.tsv", len(df), "windows")
    # place the TREU927 chromosome 7 cSSR (NC_007280.1:2,195,000-2,199,000) on Lister427
    locus = None
    lf = [x for x in sh("find %s %s -maxdepth 5 -type f \\( -iname '*lister*' -o -iname '*L427*' -o -iname '*964036035*' \\) \\( -name '*.fna*' -o -name '*.fa' -o -name '*.fasta*' -o -name '*.fa.gz' \\) 2>/dev/null | head -3" % (BASE, HOME)).split("\n") if x]
    if lf and sh("which minimap2 samtools"):
        ref = glob.glob(TG + "*.fna")[0]; sh("samtools faidx %s NC_007280.1:2195000-2199000 > /tmp/_cssr.fa" % ref)
        paf = [l.split("\t") for l in sh("minimap2 -x asm20 -c --secondary=no -t 8 %s /tmp/_cssr.fa 2>/dev/null" % lf[0]).split("\n") if l]
        if paf:
            b = max(paf, key=lambda c: int(c[9])); ctg, s0, e0 = b[5], int(b[7]), int(b[8])
            print("  cSSR window placed at %s:%d-%d (%d of %s bp matched) in %s" % (ctg, s0, e0, int(b[9]), b[1], rel(lf[0])))
            locus = df.index[(df.contig == ctg) & (df.end > s0) & (df.start < e0)].tolist()
    else: print("  Lister427 fasta not found; locus not placed")
    h3v_stats_plot(df, locus)
s5
print("\ndone", flush=True)
