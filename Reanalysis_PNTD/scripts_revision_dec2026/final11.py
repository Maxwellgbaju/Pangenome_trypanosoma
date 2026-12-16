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
        ONLYSEC = os.environ.get("ONLY")
        if ONLYSEC and re.match(r"\[(\d+)\]", title).group(1) not in ONLYSEC.split(","): return fn
        print("\n== " + title, flush=True)
        try: fn()
        except Exception as e: print("  FAILED: %r" % (e,)); traceback.print_exc(limit=2, file=sys.stdout)
        sys.stdout.flush(); return fn
    return deco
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
def textfiles(dirs, exts):
    out = []
    for d in dirs:
        for dp, dn, fn in os.walk(d):
            dn[:] = [x for x in dn if x not in ("tmp_download", "intermediate_files", ".git", "my_conda", "colabfold_output")]
            for f in fn:
                if f.endswith(exts) and os.path.getsize(os.path.join(dp, f)) < 2e6: out.append(os.path.join(dp, f))
    return out
def grep_lines(files, pat, n=14, w=220):
    k = 0; rx = re.compile(pat)
    for f in files:
        try: lines = open(f, errors="replace").read().split("\n")
        except Exception: continue
        for i, l in enumerate(lines):
            if rx.search(l):
                print("  %s:%d: %s" % (rel(f), i + 1, l.strip()[:w])); k += 1
                if k >= n: return
    if k == 0: print("  (no match)")
def cds_spans(gff):
    sp = {}
    for l in open(gff):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) > 8 and c[2] == "CDS":
            m = re.search(r"protein_id=([^;]+)", c[8])
            if m:
                pid = m.group(1); s, e = int(c[3]) - 1, int(c[4])
                if pid in sp: sp[pid] = (c[0], min(sp[pid][1], s), max(sp[pid][2], e))
                else: sp[pid] = (c[0], s, e)
    return sp

@sec("[1] R2-11: minimap2 preset and paftools filters for the SNP tree; gap handling in the alignment scripts")
def s1():
    snp = BASE + "/13_genomewide_snp_tree"
    print("  command lines or presets recorded (SNP-tree folder, any text file):")
    grep_lines(textfiles([snp], (".py", ".sh", ".log", ".txt", ".out", ".err", ".sbatch", ".md")), r"paftools|asm5|asm10|asm20|CMD: minimap2|minimap2 .*-[cx]|call -[a-zA-Z]", 14)
    print("  same search over the other pipeline folders (scripts, logs):")
    top = [d for d in glob.glob(BASE + "/*") if os.path.isdir(d) and "13_genomewide" not in d]
    grep_lines(textfiles(top, (".py", ".sh", ".sbatch", ".log", ".out", ".err")), r"paftools|-x asm|-cx asm|--cs\b|CMD: minimap2", 12)
    print("  VCF header lines:")
    for v in sorted(glob.glob(snp + "/*_variants.vcf"))[:2]:
        print("   ", os.path.basename(v)); [print("     " + l[:170]) for l in sh("grep '^##' %s | head -8" % v).split("\n") if l]
    print("  tags on the first alignment line of Lister427_vs_TREU927.paf:")
    l = sh("head -1 %s/Lister427_vs_TREU927.paf" % snp).split("\t"); print("   ", "  ".join(x[:40] for x in l[12:]))
    print("  miniprot_audit.py: distance / end / gap thresholds:")
    grep_lines(glob.glob(BASE + "/17_miniprot_audit/*audit*.py"), r"(?i)dist|thresh|near|_end|gap|[0-9]{4,}", 12)
    print("  build_core_snp_alignment.py, lines about filters / minimap / gaps / N:")
    grep_lines([snp + "/build_core_snp_alignment.py"], r"minimap|paf|MAPQ|mapq|min|len|identity|gap|'N'|\"N\"|-", 18)
    for f in ("02_qc_busco/build_concatenated_alignment.py", "15_cruzi_outgroup/build_eight_genome_tree.py", "14_congolense_outgroup/build_rooted_seven_genome_tree.py"):
        print("  " + f + ", lines about gaps, trimming, columns, mafft, iqtree:")
        grep_lines([BASE + "/" + f], r"(?i)gap|trim|column|mafft|iqtree|'-'|\"-\"|replace|strip\(|ljust|ambig|\bX\b", 12)
s1

@sec("[2] chromosome 7 window: which genes lie in TREU927 NC_007280.1:2,100,000-2,200,000 (is Tb927.7.7540 among them?)")
def s2():
    gff = glob.glob(TG + "*.gff")[0]; rows = []
    for l in open(gff):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) > 8 and c[0] == "NC_007280.1" and c[2] in ("gene", "pseudogene") and int(c[4]) >= 2100000 and int(c[3]) <= 2200000:
            a = c[8]; lt = (re.search(r"locus_tag=([^;]+)", a) or re.search(r"Name=([^;]+)", a) or [0, "?"])[1]
            pr = (re.search(r"description=([^;]+)", a) or re.search(r"product=([^;]+)", a) or [0, ""])[1]
            rows.append((int(c[3]), int(c[4]), c[2], lt, pr[:60]))
    for r in sorted(rows): print("  %9d %9d %-10s %-16s %s" % r)
    print("  gene features in window:", len(rows), "| 7540 present:", any("7540" in r[3] or "7_7540" in r[3] for r in rows))
    hit = sh("grep -n -E '7[._]7540' %s | cut -c1-230 | head -3" % gff)
    print("  grep 7.7540 / 7_7540 in GFF:", hit if hit else "no line")
s2

def h3v_plot(df, lk_idx, filt_name):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from scipy.stats import spearmanr, pearsonr
    k = df.copy(); pc = .1
    k["x"] = np.log2((k.chip1n + pc) / (k.in1n + pc)); k["y"] = np.log2((k.chip2n + pc) / (k.in2n + pc)); k["z"] = (k.x + k.y) / 2
    rs, _ = spearmanr(k.x, k.y); rp, _ = pearsonr(k.x, k.y)
    lk = k[k.index.isin(lk_idx)]
    print("  [%s] windows %d; Spearman %.2f, Pearson %.2f; windows overlapping the locus kept: %d" % (filt_name, len(k), rs, rp, len(lk)))
    for i, r in lk.iterrows():
        print("    locus window %s:%d-%d  rep1 log2 %.2f (%.1fth pct)  rep2 log2 %.2f (%.1fth pct)  mean %.2f (%.1fth pct)" % (r.contig, r.start, r.end, r.x, 100 * (k.x < r.x).mean(), r.y, 100 * (k.y < r.y).mean(), r.z, 100 * (k.z < r.z).mean()))
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.6), dpi=300)
    ax[0].hexbin(k.x, k.y, gridsize=70, bins="log", cmap="Greys", mincnt=1); lim = [min(k.x.min(), k.y.min()), max(k.x.max(), k.y.max())]
    ax[0].plot(lim, lim, color="grey", lw=.6, ls=":")
    if len(lk): ax[0].scatter(lk.x, lk.y, s=26, color="#d62728", zorder=3, label="chromosome 7 cSSR windows"); ax[0].legend(fontsize=6.5, frameon=False, loc="upper left")
    ax[0].set_xlabel("H3.V log$_2$ ChIP/input, replicate 1"); ax[0].set_ylabel("replicate 2")
    ax[0].set_title("Replicate concordance (%d windows of 4 kb)\nSpearman %.2f, Pearson %.2f" % (len(k), rs, rp), fontsize=8)
    ax[1].hist(k.z, bins=80, color="#b0b0b0", edgecolor="none")
    for i, r in lk.iterrows(): ax[1].axvline(r.z, color="#d62728", lw=1.5)
    if len(lk): ax[1].text(.97, .95, "cSSR windows: %.0f-%.0fth percentile" % (100 * (k.z < lk.z.min()).mean(), 100 * (k.z < lk.z.max()).mean()), transform=ax[1].transAxes, ha="right", va="top", fontsize=7, color="#d62728")
    ax[1].set_xlabel("Replicate-averaged log$_2$ ChIP/input"); ax[1].set_ylabel("Windows"); ax[1].set_title("Genome-wide distribution", fontsize=8)
    for a in ax: a.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/Fig3B_h3v_concordance." + e)
    print("  wrote", rel(FIG) + "/Fig3B_h3v_concordance.png and .pdf (filter: %s)" % filt_name)

@sec("[3] Fig 3B: H3.V concordance with the chromosome 7 cSSR marked (locus = Lister427 CAXIWE010000067.1:113,982-117,966, as in the Results text)")
def s3():
    import pandas as pd
    df = pd.read_csv(FIG + "/h3v_windows_4kb.tsv", sep="\t")
    print("  windows in table:", len(df), "| contigs:", df.contig.nunique(), "| CAXIWE010000067.1 present:", (df.contig == "CAXIWE010000067.1").any())
    loc = df.index[(df.contig == "CAXIWE010000067.1") & (df.end > 113982) & (df.start < 117966)].tolist()
    k3 = df[(df.in1 >= 3) & (df.in2 >= 3)]
    print("  windows with input depth >= 3x in both replicates:", len(k3), "(text says 12,418)")
    k25 = df[(df.in1n >= .25) & (df.in2n >= .25)]
    print("  for comparison, the filter input >= 0.25 x library median keeps", len(k25), "windows")
    h3v_plot(k3, loc, "input depth >= 3x in both inputs")
s3

@sec("[4] Fig 4: three panels (IVM-t1 loci, IVM-t1 units, DAL972 candidates) from one pool-based null, 10,000 draws")
def s4():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    rng = np.random.default_rng(20261202); N = 10000
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]
    ix = {k: i for i, k in enumerate(tab[0])}
    R = [dict(chrom=r[ix["chrom"]], s=int(float(r[ix["gene_start"]])), e=int(float(r[ix["gene_end"]])), cls=r[ix["classification"]]) for r in tab[1:]]
    Lc = {h.split()[0]: len(s) for h, s in fasta(glob.glob(TG + "*.fna")[0])}
    dist = lambda c, s, e: max(0, min(s, Lc[c] - e))
    ok = [r for r in R if r["chrom"] in Lc and r["chrom"] not in FRAG]; pool = {}
    for r in ok: pool.setdefault(r["chrom"], []).append(dist(r["chrom"], r["s"], r["e"]))
    pool = {k: np.array(v) for k, v in pool.items()}
    def nullm(chroms): return np.mean([rng.choice(pool[c], N) for c in chroms], axis=0)
    D = sorted([r for r in ok if r["cls"] == "TRUE_DELETION"], key=lambda r: (r["chrom"], r["s"]))
    o1 = np.mean([dist(r["chrom"], r["s"], r["e"]) for r in D]); n1 = nullm([r["chrom"] for r in D])
    U = []
    for r in D:
        if U and U[-1][0] == r["chrom"] and r["s"] - U[-1][2] <= 25000: U[-1][2] = max(U[-1][2], r["e"])
        else: U.append([r["chrom"], r["s"], r["e"]])
    o2 = np.mean([max(0, min((u[1] + u[2]) // 2, Lc[u[0]] - (u[1] + u[2]) // 2)) for u in U]); n2 = nullm([u[0] for u in U])
    panels = [("IVM-t1 deletion loci (n=%d)" % len(D), o1, n1), ("same loci as %d independent units" % len(U), o2, n2)]
    f = BASE + "/17_miniprot_audit/DAL972_audit.tsv"
    if os.path.exists(f):
        t = [l.rstrip("\n").split("\t") for l in open(f)]; h = {k: i for i, k in enumerate(t[0])}
        qs = [r[h["query"]] for r in t[1:] if r[h["class"]] == "DAL972_CANDIDATE"]
        sp = cds_spans(glob.glob(TG + "*.gff")[0]); hit = [sp[q] for q in qs if q in sp]
        print("  DAL972 candidates in audit: %d; matched to TREU927 CDS by protein id: %d" % (len(qs), len(hit)))
        hit = [x for x in hit if x[0] in Lc and x[0] not in FRAG]
        print("  after excluding chromosome 11 fragments: %d (text says 298)" % len(hit))
        if hit:
            o3 = np.mean([dist(c, s, e) for c, s, e in hit]); n3 = nullm([c for c, s, e in hit])
            panels.append(("DAL972 candidates (n=%d)" % len(hit), o3, n3))
    for nm, o, nl in panels:
        print("  %-38s obs %.0f kb null %.0f kb ratio %.3f p %.4f" % (nm, o / 1e3, nl.mean() / 1e3, o / nl.mean(), (1 + (nl <= o).sum()) / (N + 1)))
    fig, ax = plt.subplots(1, len(panels), figsize=(3.6 * len(panels), 3.4), dpi=300, squeeze=False)
    for a, (nm, o, nl) in zip(ax[0], panels):
        a.hist(nl / 1e3, bins=60, color="#b0b0b0", edgecolor="none"); a.axvline(o / 1e3, color="#d62728", lw=1.8); a.axvline(nl.mean() / 1e3, color="black", lw=1, ls="--")
        a.set_xlabel("Mean distance to chromosome end (kb)"); a.set_ylabel("Permutations"); a.set_title(nm, fontsize=8)
        a.text(.97, .95, "observed %.0f kb\nnull %.0f kb\nratio %.2f, p = %.4f" % (o / 1e3, nl.mean() / 1e3, o / nl.mean(), (1 + (nl <= o).sum()) / (N + 1)), transform=a.transAxes, ha="right", va="top", fontsize=7)
        a.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/Fig4_chromosome_end_null." + e)
    print("  wrote", rel(FIG) + "/Fig4_chromosome_end_null.png and .pdf")
s4

@sec("[5] ruptures PELT: sensitivity of the change-points to the penalty (penalty 10 is the published value)")
def s5():
    import ruptures as rpt
    W = 50000
    Lc = {h.split()[0]: len(s) for h, s in fasta(glob.glob(TG + "*.fna")[0])}; gs = {}
    for l in open(glob.glob(TG + "*.gff")[0]):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) > 8 and c[2] == "gene": gs.setdefault(c[0], []).append(int(c[3]))
    dens = {}
    for ch in sorted(Lc):
        nw = Lc[ch] // W
        if nw < 10: continue
        d = np.zeros(nw)
        for p in gs.get(ch, []): d[min(int(p // W), nw - 1)] += 1
        dens[ch] = d
    pens = [1, 2, 5, 10, 20, 50, 100]; cps = {}
    for ch, d in dens.items():
        a = rpt.Pelt(model="rbf").fit(d.reshape(-1, 1))
        for pen in pens: cps[(ch, pen)] = [c for c in a.predict(pen=pen) if c < len(d)]
    print("  chromosomes analysed: %d (windows of 50 kb)" % len(dens))
    print("  penalty  total change-points  median per chromosome  of the pen=10 points, share found within +/-1 window")
    for pen in pens:
        tot = sum(len(cps[(c, pen)]) for c in dens); med = np.median([len(cps[(c, pen)]) for c in dens])
        base = [(c, b) for c in dens for b in cps[(c, 10)]]
        sh_ = np.mean([any(abs(b - x) <= 1 for x in cps[(c, pen)]) for c, b in base]) if base else float("nan")
        print("  %-8d %-20d %-22.1f %.2f" % (pen, tot, med, sh_))
    with open(FIG + "/pelt_penalty_sensitivity.tsv", "w") as o:
        o.write("chrom\tpenalty\tchangepoints_Mb\n")
        for (c, pen), v in sorted(cps.items()): o.write("%s\t%d\t%s\n" % (c, pen, ",".join("%.2f" % (x * W / 1e6) for x in v)))
    print("  wrote", rel(FIG) + "/pelt_penalty_sensitivity.tsv")
s5

def vsg_sets(gen):
    d = G + gen + "/"; faa = glob.glob(d + "*.faa")[0]; seq = {h.split()[0]: s for h, s in fasta(faa)}
    hm = {("PF13206" if "13206" in h else "PF00913"): h for h in glob.glob(BASE + "/17_miniprot_audit/vsg/*.hmm") if "13206" in h or "00913" in h}
    out = sh("hmmsearch --noali --tblout /tmp/_v11.tbl %s %s >/dev/null 2>&1; cat /tmp/_v11.tbl" % (hm["PF00913"], faa))
    S = sorted({l.split()[0] for l in out.split("\n") if l and l[0] != "#" and float(l.split()[4]) <= 1e-10 and len(seq.get(l.split()[0], "")) >= 350})
    return S, seq

def cluster95(S, seq, ident=95):
    fa = "/tmp/_v11_vsg.faa"
    with open(fa, "w") as o:
        for p in S: o.write(">%s\n%s\n" % (p, seq[p]))
    sh("makeblastdb -in %s -dbtype prot -out %s >/dev/null 2>&1" % (fa, fa))
    raw = sh("blastp -query %s -db %s -evalue 1e-20 -max_target_seqs 100 -outfmt '6 qseqid sseqid pident length qlen slen' 2>/dev/null" % (fa, fa))
    adj = collections.defaultdict(set)
    for l in raw.split("\n"):
        if not l: continue
        q, s, pid, al, ql, sl = l.split("\t")
        if q != s and float(pid) >= ident and int(al) >= 0.9 * min(int(ql), int(sl)): adj[q].add(s); adj[s].add(q)
    rep = {}
    for p in sorted(S, key=lambda x: -len(seq[x])):
        if p in rep: continue
        rep[p] = p
        for q in adj[p]:
            if q not in rep: rep[q] = p
    return rep

@sec("[6] R2-12: IVM-t1 VSGs split by accession (chromosome = CM accession, unplaced = other), clusters at 95%")
def s6():
    S, seq = vsg_sets("IVM-t1"); sp = cds_spans(glob.glob(G + "IVM-t1/*.gff")[0])
    loc = {p: ("chrom" if sp.get(p, ("?",))[0].startswith("CM") else "unplaced") for p in S}
    c = collections.Counter(loc.values()); print("  PF00913 proteins >=350 aa: %d | on CM accessions %d | unplaced %d (text: 37 and 20)" % (len(S), c["chrom"], c["unplaced"]))
    rep = cluster95(S, seq); cl = collections.defaultdict(list)
    for p, r in rep.items(): cl[r].append(p)
    withchr = sum(any(loc[p] == "chrom" for p in m) for m in cl.values())
    print("  distinct sequences at 95%%: %d | with a copy on a CM accession: %d | unplaced only: %d" % (len(cl), withchr, len(cl) - withchr))
    un = [p for p in S if loc[p] == "unplaced"]; print("  the %d unplaced proteins fall into %d clusters; %d of them also have a copy on a CM accession" % (len(un), len({rep[p] for p in un}), len({rep[p] for p in un if any(loc[q] == 'chrom' for q in cl[rep[p]])})))
    open("/tmp/_v11_reps.txt", "w").write("\n".join("%s\t%s\t%s" % (p, rep[p], loc[p]) for p in S))
s6

@sec("[7] R2-12: depth flagging (0.35-0.65 x genome mean) of the IVM-t1 VSGs, on all 57 and on the distinct sequences; control = all other genes")
def s7():
    from scipy.stats import fisher_exact
    S, seq = vsg_sets("IVM-t1"); sp = cds_spans(glob.glob(G + "IVM-t1/*.gff")[0])
    rows = [l.split("\t") for l in open("/tmp/_v11_reps.txt").read().split("\n") if l]; rep = {r[0]: r[1] for r in rows}; loc = {r[0]: r[2] for r in rows}
    bams = [b for b in sh("find %s -maxdepth 5 -name '*.bam' 2>/dev/null | grep -i -E 'ivm|IVM' | grep -v -i -E 'treu|lister|eatro|OVI|sub10' | head -20" % BASE).split("\n") if b]
    print("  candidate IVM-t1 BAMs:", len(bams)); [print("   ", rel(b)) for b in bams[:8]]
    chosen = None
    for b in bams:
        if sh("samtools view -H %s | grep -c CM010678.1" % b) not in ("", "0"):
            cov = sh("samtools coverage %s" % b).split("\n")[1:]
            tot = sum(float(c.split("\t")[2]) - float(c.split("\t")[1]) + 1 for c in cov if c); bases = sum((float(c.split("\t")[6]) * (float(c.split("\t")[2]) - float(c.split("\t")[1]) + 1)) for c in cov if c)
            gm = bases / tot; print("   %s genome mean depth %.1f (earlier analysis used 473.07)" % (os.path.basename(b), gm))
            if abs(gm - 473.07) / 473.07 < 0.05 and chosen is None: chosen = (b, gm)
    if not chosen: print("  no BAM with mean depth near 473; stop here and send the BAM list"); return
    b, gm = chosen; print("  using", rel(b))
    ids = [p for p in sp if sp[p][0].startswith("CM")] + [p for p in S if p not in sp or not sp[p][0].startswith("CM")]
    ids = list(dict.fromkeys(ids)); bed = "/tmp/_v11.bed"
    with open(bed, "w") as o:
        for p in ids:
            if p in sp: o.write("%s\t%d\t%d\t%s\n" % (sp[p][0], sp[p][1], sp[p][2], p))
    for Q in (0, 10):
        out = sh("samtools bedcov -Q %d %s %s" % (Q, bed, b)); dep = {}
        for l in out.split("\n"):
            c = l.split("\t")
            if len(c) >= 5: dep[c[3]] = float(c[4]) / max(1, int(c[2]) - int(c[1])) / gm
        fl = lambda p: 0.35 <= dep.get(p, -1) <= 0.65
        v57 = sum(fl(p) for p in S); reps = sorted({rep[p] for p in S}); v41 = sum(fl(p) for p in reps)
        others = [p for p in dep if p not in set(S)]; o_fl = sum(fl(p) for p in others)
        print("  MAPQ>=%d: flagged %d of %d VSGs (text: 17 of 57); %d of %d distinct sequences; other genes %d of %d (%.1f%%)" % (Q, v57, len(S), v41, len(reps), o_fl, len(others), 100 * o_fl / max(1, len(others))))
        print("     one-sided Fisher, 57 VSGs vs other genes: OR %.2f p %.2g | distinct sequences vs other genes: OR %.2f p %.2g" % (
            fisher_exact([[v57, len(S) - v57], [o_fl, len(others) - o_fl]], alternative="greater")[0], fisher_exact([[v57, len(S) - v57], [o_fl, len(others) - o_fl]], alternative="greater")[1],
            fisher_exact([[v41, len(reps) - v41], [o_fl, len(others) - o_fl]], alternative="greater")[0], fisher_exact([[v41, len(reps) - v41], [o_fl, len(others) - o_fl]], alternative="greater")[1]))
        if Q == 0: keep = (v57, v41, o_fl, len(others), len(reps))
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    v57, v41, o_fl, no, nr = keep
    fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.6), dpi=300)
    x = np.arange(3); raw = [37, 10, 57]; col = [37, 10, nr]
    ax[0].bar(x - .19, raw, .38, color="#9a9a9a", label="Raw HMM-confirmed"); ax[0].bar(x + .19, col, .38, color="#0072B2", label="Distinct (>=95% identity)")
    for i in range(3): ax[0].text(i - .19, raw[i] + 1, raw[i], ha="center", fontsize=7); ax[0].text(i + .19, col[i] + 1, col[i], ha="center", fontsize=7)
    ax[0].set_xticks(x); ax[0].set_xticklabels(["TREU927", "DAL972", "IVM-t1"], fontsize=8); ax[0].set_ylabel("VSG (PF00913) count"); ax[0].legend(fontsize=6.5, frameon=False); ax[0].set_title("A. Repertoire size, raw and non-redundant", fontsize=8)
    ax[1].bar([0, 1, 2], [100 * v57 / 57, 100 * v41 / nr, 100 * o_fl / no], color=["#D55E00", "#E69F00", "#B8C2CC"])
    for i, (a, b2) in enumerate([(v57, 57), (v41, nr), (o_fl, no)]): ax[1].text(i, 100 * a / b2 + 1, "%d/%d" % (a, b2), ha="center", fontsize=7)
    ax[1].set_xticks([0, 1, 2]); ax[1].set_xticklabels(["VSG, all 57", "VSG, distinct", "other genes"], fontsize=8); ax[1].set_ylabel("% genes at 0.35-0.65 x genome mean depth"); ax[1].set_title("B. Duplication-like depth signature", fontsize=8)
    for a in ax: a.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/Fig7_VSG_correction.%s" % e)
    print("  wrote", rel(FIG) + "/Fig7_VSG_correction.png and .pdf")
s7

@sec("[8] R2-4: coverage breadth of the 20 deletion loci in the 16 isolates (fraction of locus bases with depth >= 1)")
def s8():
    print("  run_replication.sh lines about bam / depth:"); grep_lines([BASE + "/16_replication_isolates/run_replication.sh"], r"(?i)bam|samtools|bedcov|depth", 8)
    bams = sorted(sh("find %s/16_replication_isolates -maxdepth 3 -name '*.bam' 2>/dev/null" % BASE).split("\n"))
    bams = [b for b in bams if b]; print("  BAMs found: %d" % len(bams)); [print("   ", rel(b)) for b in bams[:20]]
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]; ix = {k: i for i, k in enumerate(tab[0])}
    L = [(r[ix["chrom"]], int(float(r[ix["gene_start"]])), int(float(r[ix["gene_end"]])), r[0]) for r in tab[1:] if r[ix["classification"]] == "TRUE_DELETION"]
    print("  loci:", len(L))
    res = []
    for b in bams:
        if sh("samtools view -H %s | grep -c NC_007280.1" % b) in ("", "0"): continue
        br = []
        for c, s, e, nm in L:
            d = [int(x.split("\t")[2]) for x in sh("samtools depth -a -r %s:%d-%d %s" % (c, s, e, b)).split("\n") if x]
            br.append(sum(1 for v in d if v >= 1) / max(1, len(d)))
        res.append((os.path.basename(b), br))
    with open(FIG + "/coverage_breadth_20loci.tsv", "w") as o:
        o.write("isolate\t" + "\t".join(x[3] for x in L) + "\n")
        for n, br in res: o.write(n + "\t" + "\t".join("%.3f" % v for v in br) + "\n")
    print("  isolate / loci with breadth < 0.1 / loci with breadth >= 0.9 / mean breadth")
    for n, br in res: print("  %-44s %2d %2d %.2f" % (n[:44], sum(v < .1 for v in br), sum(v >= .9 for v in br), np.mean(br)))
    print("  wrote", rel(FIG) + "/coverage_breadth_20loci.tsv")
s8

@sec("[9] Fig 5: depth fraction of the 20 deletion loci, near (<250 kb) versus far from a chromosome end, relabelled")
def s9():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from scipy.stats import mannwhitneyu
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]; ix = {k: i for i, k in enumerate(tab[0])}
    print("  columns:", ", ".join(tab[0]))
    dc = [k for k in tab[0] if re.search(r"(?i)frac|ratio", k) and re.search(r"(?i)depth|cov|mean", k)] or [k for k in tab[0] if re.search(r"(?i)frac|ratio", k)]
    if not dc: print("  no depth-fraction column found; send the column list"); return
    dc = dc[0]; print("  using depth column:", dc)
    Lc = {h.split()[0]: len(s_) for h, s_ in fasta(glob.glob(TG + "*.fna")[0])}
    R = [r for r in tab[1:] if r[ix["classification"]] == "TRUE_DELETION" and r[ix["chrom"]] in Lc]
    dist = [max(0, min(int(float(r[ix["gene_start"]])), Lc[r[ix["chrom"]]] - int(float(r[ix["gene_end"]])))) for r in R]; dep = [float(r[ix[dc]]) for r in R]
    near = [d for d, x in zip(dep, dist) if x < 250000]; far = [d for d, x in zip(dep, dist) if x >= 250000]
    t = mannwhitneyu(near, far, alternative="two-sided", method="exact"); o = mannwhitneyu(near, far, alternative="less", method="exact")
    print("  near n=%d mean %.4f | far n=%d mean %.4f | two-sided exact p %.3f | one-sided p %.3f (text: 12, 0.0042, 8, 0.0143, 0.020, 0.010)" % (len(near), np.mean(near), len(far), np.mean(far), t.pvalue, o.pvalue))
    rng = np.random.default_rng(3); fig, ax = plt.subplots(figsize=(4.6, 4.2), dpi=300)
    for i, (v, c, nm) in enumerate(((near, "#D55E00", "Near a chromosome end (<250 kb)"), (far, "#0072B2", "Far from a chromosome end (>=250 kb)"))):
        ax.scatter(i + rng.uniform(-.12, .12, len(v)), v, s=34, color=c, edgecolor="black", lw=.5, zorder=3, label="%s, n=%d" % (nm, len(v))); ax.hlines(np.mean(v), i - .28, i + .28, color=c, lw=2.2)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Near\n(n=%d)" % len(near), "Far\n(n=%d)" % len(far)]); ax.set_xlim(-.6, 1.6)
    ax.set_ylabel("Depth fraction (locus depth / genome-wide mean)"); ax.legend(fontsize=6.5, frameon=False, loc="upper left")
    ax.set_title("Mann-Whitney U, two-sided exact p = %.3f" % t.pvalue, fontsize=8); ax.spines[["top", "right"]].set_visible(False); plt.tight_layout()
    for e in ("png", "pdf"): plt.savefig(FIG + "/Fig5_depth_by_chromosome_end.%s" % e)
    print("  wrote", rel(FIG) + "/Fig5_depth_by_chromosome_end.png and .pdf")
s9

@sec("[10] S3 Table: BUSCO full_table status for every genome (source for the marker selection)")
def s10():
    fts = [f for f in textfiles([BASE + "/02_qc_busco"], (".tsv", ".txt")) if os.path.basename(f).startswith("full_table")]
    print("  full_table files found:", len(fts)); [print("   ", rel(f)) for f in fts[:14]]
    if not fts: return
    names = ["TREU927", "DAL972", "IVM-t1", "IVM", "EATRO1125", "OVI", "Lister427", "L427", "cruzi", "congolense"]
    M = collections.OrderedDict()
    for f in fts:
        g = next((n for n in names if n.lower() in f.lower()), os.path.basename(os.path.dirname(f)))
        for l in open(f):
            if l[0] == "#" or not l.strip(): continue
            c = l.rstrip("\n").split("\t"); M.setdefault(c[0], {})
            st = c[1]
            if g in M[c[0]] and M[c[0]][g] != st: st = "Duplicated" if "Duplicated" in (st, M[c[0]][g]) else st
            M[c[0]][g] = st
    gens = sorted({g for v in M.values() for g in v})
    with open(FIG + "/S3_Table_BUSCO_status.tsv", "w") as o:
        o.write("busco_id\t" + "\t".join(gens) + "\tcomplete_single_copy_in_all\n")
        for b, v in M.items(): o.write(b + "\t" + "\t".join(v.get(g, "NA") for g in gens) + "\t" + ("yes" if all(v.get(g) == "Complete" for g in gens) else "no") + "\n")
    print("  genomes:", gens)
    for g in gens: print("   %-12s %s" % (g, dict(collections.Counter(v.get(g, "NA") for v in M.values()))))
    six = [g for g in gens if g in ("TREU927", "DAL972", "IVM-t1", "IVM", "EATRO1125", "OVI", "Lister427", "L427")]
    print("  complete single-copy in all %d ingroup genomes: %d (text: 108)" % (len(six), sum(all(v.get(g) == "Complete" for g in six) for v in M.values())))
    print("  wrote", rel(FIG) + "/S3_Table_BUSCO_status.tsv")
s10
print("\ndone", flush=True)
