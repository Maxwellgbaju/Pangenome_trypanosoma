import os, re, glob, collections, subprocess, sys, traceback
import numpy as np
BASE = os.environ["BASE"]; HOME = os.path.expanduser("~")
def sh(c, t=1800):
    try: return subprocess.run(c, shell=True, capture_output=True, text=True, timeout=t).stdout.strip()
    except Exception: return ""
def rel(p): return p.replace(BASE, "$BASE")
def sec(title):
    def deco(fn):
        print("\n== " + title, flush=True)
        try: fn()
        except Exception as e: print("  FAILED: %r" % (e,)); traceback.print_exc(limit=1, file=sys.stdout)
        sys.stdout.flush(); return fn
    return deco
def show(cmd, n=40, w=210):
    for l in sh(cmd).split("\n")[:n]: print("  " + rel(l)[:w])
EX = "--exclude-dir=intermediate_files --exclude-dir=.git --exclude-dir=my_conda"
TG = BASE + "/01_genomes_annotations/TREU927"

@sec("[A] BUSCO: which directory is which genome, and the has_internal_stop function")
def a():
    for d in sh("find %s -maxdepth 8 -type d -name single_copy_busco_sequences ! -path '*intermediate_files*' 2>/dev/null" % BASE).split("\n"):
        if not d: continue
        fs = glob.glob(d + "/*.faa"); st = []
        for f in fs:
            s = "".join(l.strip() for l in open(f) if l[0] != ">")
            if "*" in s.rstrip("*"): st.append(os.path.basename(f)[:-4])
        print("  %-110s n=%3d internal-stop markers: %s" % (rel(d).replace("/busco_sequences/single_copy_busco_sequences", ""), len(fs), ",".join(st) or "-"))
    f = BASE + "/02_qc_busco/find_shared_clean_markers.py"
    print("  --- find_shared_clean_markers.py lines 1-75 ---")
    show("sed -n 1,75p %s" % f, 75, 170)
    print("  --- where 23.8 / 25.4 appear in scripts or tables ---")
    show("grep -rnE '23\\.8|25\\.4' --include=*.py --include=*.sh --include=*.tsv --include=*.csv %s %s 2>/dev/null | head -8" % (EX, BASE), 8, 220)
a

@sec("[B] R2-4: how frac_all and frac_mapq10 are defined (denominators)")
def b():
    show("grep -rnE 'frac_all|frac_mapq10|depth_mapq10|genome_mean|gmean|mean_depth *=' --include=*.py --include=*.sh %s %s 2>/dev/null | head -22" % (EX, BASE + "/16_replication_isolates"), 22, 230)
b

@sec("[C] R2-11: exact minimap2 / paftools / MAFFT / trimming / ruptures lines (file:line)")
def c():
    for k, pat in (("minimap2/paftools", "minimap2|paftools"), ("MAFFT / trimming", "mafft|trimal|clipkit|gblocks"), ("ruptures", "ruptures|rpt\\.")):
        print("  " + k + ":")
        show("grep -rnE '%s' --include=*.py --include=*.sh --include=*.slurm --include=*.sbatch %s %s 2>/dev/null | grep -v '^Binary' | head -10" % (pat, EX, BASE), 10, 230)
    print("  history:"); show("grep -nE 'paftools|minimap2 .*asm|mafft|trimal' %s/.bash_history 2>/dev/null | tail -6" % HOME, 6, 230)
c

@sec("[D] R2-12: the VSG correction scripts")
def d():
    r = BASE + "/06_gene_loss_validation/raw_reads_ivm_self/"
    for f in ("make_fig_vsg_correction_v2.py", "vsg_duplication_rate_comparison.py", "check_qsby_redundancy.py"):
        print("  --- %s ---" % f); show("grep -nE '[0-9]|blast|identity|coverage|cluster|redundan|thresh|print' %s%s | head -34" % (r, f), 34, 190)
d

@sec("[E] 6,449 versus 6,018: genes per taxon inside the core orthogroups")
def e():
    f = sh("find %s -name Orthogroups.GeneCount.tsv ! -path '*intermediate_files*' | head -1" % BASE)
    rows = [l.rstrip("\n").split("\t") for l in open(f)]; sp = rows[0][1:-1]; M = np.array([[int(x) for x in r[1:-1]] for r in rows[1:]])
    core = (M > 0).all(1)
    print("  core orthogroups %d; genes inside them per taxon: %s; all genes per taxon: %s" % (core.sum(), dict(zip(sp, M[core].sum(0))), dict(zip(sp, M.sum(0)))))
    print("  orthogroups with >=1 gene in TREU927: %d; present in at least two taxa: %d" % ((M[:, sp.index("TREU927")] > 0).sum(), ((M > 0).sum(1) >= 2).sum()))
e

@sec("[F] OVI reads against TREU927 compared with the other isolates (mapped fraction)")
def f():
    bams = sorted(glob.glob(BASE + "/16_replication_isolates/*.bam"))
    for b in bams:
        o = sh("samtools flagstat -@4 %s | grep -E 'in total|primary mapped|mapped \\(' | head -3" % b, 900)
        m = re.search(r"(\d+) \+ 0 in total", o); p = re.search(r"mapped \(([\d.]+)%", o)
        print("  %-42s %12s reads  mapped %s%%" % (os.path.basename(b)[:42], m.group(1) if m else "?", p.group(1) if p else "?"))
f

@sec("[G] R2-7: gene-family enrichment, product text taken from the mRNA/CDS (fixed)")
def g():
    from scipy.stats import fisher_exact
    gff = glob.glob(TG + "/*.gff")[0]; genes = {}; kids = {}
    for l in open(gff):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) < 9: continue
        at = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
        if c[2] in ("gene", "pseudogene"): genes[at.get("ID")] = [c[0], int(c[3]), at.get("description") or at.get("product") or ""]
        elif "product" in at and "Parent" in at: kids.setdefault(at["Parent"].split(",")[0], at["product"])
    rna2gene = {}
    for l in open(gff):
        if l[0] == "#": continue
        c = l.rstrip("\n").split("\t")
        if len(c) > 8 and c[2] in ("mRNA", "transcript", "rRNA", "tRNA", "ncRNA"):
            at = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
            if at.get("Parent") in genes and "product" in at: rna2gene[at["ID"]] = at["Parent"]; kids.setdefault(at["Parent"], at["product"])
    for gid, v in genes.items():
        if not v[2]: v[2] = kids.get(gid, "")
    print("  genes %d; with product text %d; example: %s" % (len(genes), sum(bool(v[2]) for v in genes.values()), [v[2] for v in list(genes.values())[:3]]))
    byloc = {(v[0], v[1]): v[2] for v in genes.values()}
    tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]
    ix = {k: i for i, k in enumerate(tab[0])}; rows = []
    for r in tab[1:]:
        ch, s = r[ix["chrom"]], int(float(r[ix["gene_start"]])); t = None
        for dd in (0, 1, -1):
            if (ch, s + dd) in byloc: t = byloc[(ch, s + dd)]; break
        rows.append((r[ix["classification"]], (t or "").lower(), t is not None))
    F = collections.OrderedDict([("VSG", r"variant surface|\bvsg\b"), ("ESAG/GRESAG", r"esag|gresag|expression site"), ("RHS", r"retrotransposon hot|\brhs\b"), ("adenylate cyclase", r"adenylate cyclase"),
        ("procyclin/ISG", r"procyclin|invariant surface|\bisg"), ("trans-sialidase", r"sialidase"), ("mucin-like", r"mucin"), ("transporter", r"transporter|permease"), ("kinase", r"kinase"),
        ("hypothetical", r"hypothetical|unspecified"), ("pseudogene/fragment", r"pseudogene|fragment|truncated")])
    dep = [x for x in rows if x[0] in ("PARTIAL_DISRUPTION", "TRUE_DELETION")]; pre = [x for x in rows if x[0] == "PRESENT"]; allp = [v[2].lower() for v in genes.values()]
    out = []
    for k, pat in F.items():
        a = sum(bool(re.search(pat, x[1])) for x in dep); c = sum(bool(re.search(pat, x[1])) for x in pre)
        o, p = fisher_exact([[a, len(dep) - a], [c, len(pre) - c]])
        a2 = a + c; c2 = sum(bool(re.search(pat, t)) for t in allp) - a2
        o2, p2 = fisher_exact([[a2, len(rows) - a2], [max(c2, 0), max(len(allp) - len(rows) - c2, 0)]])
        out.append((k, a, c, o, p, a2, o2, p2))
    def bh(ps):
        ps = np.array(ps); o = np.argsort(ps); q = np.empty(len(ps)); m = len(ps); prev = 1
        for rank, i in zip(range(m, 0, -1), o[::-1]): prev = min(prev, ps[i] * m / rank); q[i] = prev
        return q
    q1 = bh([x[4] for x in out]); q2 = bh([x[7] for x in out])
    print("  family               depleted/%d  present/%d     OR       p       q   | in 1538   OR       p       q" % (len(dep), len(pre)))
    for x, a_, b_ in zip(out, q1, q2):
        print("  %-20s %5d      %6d   %7.2f %8.3g %7.3g | %6d %7.2f %8.3g %7.3g" % (x[0], x[1], x[2], x[3], x[4], a_, x[5], x[6], x[7], b_))
g

@sec("[H] Table 10: pseudogene overlap of the background set among non-diverged hits")
def h():
    import csv
    for af in sorted(glob.glob(BASE + "/17_miniprot_audit/IVM*audit*.tsv")):
        rs = [r for r in csv.DictReader(open(af), delimiter="\t") if r["class"] == "BACKGROUND" and r["miniprot"] not in ("NO_HIT", "DIVERGED")]
        c = collections.Counter(r["annotation"] for r in rs); print("  background usable hits %d: pseudogene %d, gene %d, unannotated %d" % (len(rs), c["PSEUDOGENE_ANNOTATED"], c["GENE_ANNOTATED"], c["UNANNOTATED"]))
h

@sec("[I] Fig 3B inputs: the H3.V runs table and the genome-wide cSSR script")
def i():
    show("cat %s/11_chromatin_validation/h3v_deposition_runs.tsv" % BASE, 12, 200)
    show("sed -n 1,60p %s/06_gene_loss_validation/16_genomewide_cssr_h3v_validation.py" % BASE, 60, 190)
    show("ls -la %s/11_chromatin_validation | head -30" % BASE, 30, 150)
i
@sec("[J] S1 Fig inputs: the final threshold results file")
def j():
    d = BASE + "/08_rhs_dde_spatial/"
    show("head -30 %sarray_threshold_sensitivity_EXCLUDING_chr11frag_RESULTS.txt" % d, 30, 200)
    show("cat %sarray_threshold_sensitivity_results.tsv | head -12" % d, 12, 200)
j
print("\ndone", flush=True)
