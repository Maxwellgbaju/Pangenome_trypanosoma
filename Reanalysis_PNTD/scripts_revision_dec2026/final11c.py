import os, re, glob, subprocess, sys
import numpy as np, pandas as pd
BASE = os.environ["BASE"]; FIG = BASE + "/figures_R2"
def sh(c, t=60):
    try: return subprocess.run("timeout %d %s" % (t, c), shell=True, capture_output=True, text=True, timeout=t + 5).stdout.strip()
    except Exception: return ""
snp = BASE + "/13_genomewide_snp_tree"
print("== [A] where minimap2 / paftools was run (shell history, small scripts, alignment folders)")
print(sh("grep -h -E 'minimap2.*(asm|-cx|--cs)|paftools' ~/.bash_history 2>/dev/null | sort -u | head -8") or "  (nothing in shell history)")
for f in sorted(glob.glob(snp + "/check_*.sh"))[:3]: print("  ", os.path.basename(f), "->", sh("grep -E 'paftools|minimap|asm' %s | head -3" % f)[:200] or "no minimap/paftools line")
print(sh("find %s -maxdepth 2 \\( -name '*.sh' -o -name '*.sbatch' -o -name '*.py' \\) -size -200k | xargs grep -l -E 'paftools|-x asm' 2>/dev/null | head -6" % BASE, 90) or "  (no script under $BASE with paftools / -x asm, depth 2)")
print("  VCF first 3 lines:", sh("head -3 %s/DAL972_variants.vcf" % snp).replace("\n", " | ")[:300])
print("\n== [B] miniprot_audit.py")
print(sh("find %s -maxdepth 3 -name '*miniprot*audit*' | head -5" % BASE, 90))
for f in sh("find %s -maxdepth 3 -name '*miniprot*audit*.py' | head -2" % BASE, 90).split("\n"):
    if f: print(sh("grep -n -i -E 'dist|thresh|near|gap|[0-9]{4,}' %s | head -14" % f))
print("\n== [C] gap handling")
print("-- build_core_snp_alignment.py lines 36-70"); print(sh("sed -n 36,70p %s/build_core_snp_alignment.py" % snp))
print("-- build_concatenated_alignment.py lines 38-75"); print(sh("sed -n 38,75p %s/02_qc_busco/build_concatenated_alignment.py" % BASE))
print("\n== [D] coverage breadth, wide table")
d = pd.read_csv(FIG + "/coverage_breadth_20loci.tsv", sep="\t"); d["isolate"] = d["isolate"].str.replace(".bam", "", regex=False)
d = d[~d["isolate"].str.contains("sub10")].set_index("isolate"); d.columns = [c.split("|")[-1] for c in d.columns]
print("  isolates:", len(d), "| loci:", d.shape[1])
EV = r"evansi|RoTat|MU09|MU10|STIB805"; ST = r"brucei|rhodesiense|gambiense"
for c in d.columns:
    low = [i for i in d.index if d.loc[i, c] < 0.1]
    print("  %-14s low(<0.1) in %2d/15: %s" % (c, len(low), ", ".join(x.split("_")[0][:9] for x in low)))
ev = [i for i in d.index if re.search(EV, i)]; st = [i for i in d.index if re.search(ST, i) and i not in ev]
print("  evansi isolates (%d):" % len(ev), ev)
print("  loci low in ALL evansi isolates:", [c for c in d.columns if all(d.loc[i, c] < .1 for i in ev)], "| of these, low in no other isolate:", [c for c in d.columns if all(d.loc[i, c] < .1 for i in ev) and not any(d.loc[i, c] < .1 for i in d.index if i not in ev)])
print("  per-isolate mean breadth:", {i.split("_")[0][:9]: round(float(d.loc[i].mean()), 2) for i in d.index})
bam = sh("find %s -maxdepth 3 -name ivm_t1_vs_TREU927.sorted.bam | head -1" % BASE, 60).split("\n")[0]
tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]; ix = {k: i for i, k in enumerate(tab[0])}
R = [r for r in tab[1:] if r[ix["classification"]] == "TRUE_DELETION"]; out = {}
for r in R:
    o = sh("samtools depth -a -r %s:%d-%d %s" % (r[ix["chrom"]], int(float(r[ix["gene_start"]])) + 1, int(float(r[ix["gene_end"]])), bam), 120).split("\n")
    dp = np.array([int(x.split("\t")[2]) for x in o if x.count("\t") == 2]); out[r[ix["locus_name"]].split("|")[-1]] = float((dp >= 1).mean()) if len(dp) else np.nan
v = np.array(list(out.values())); print("  IVM-t1 full BAM:", len(v), "loci | mean breadth %.2f | <0.1: %d | >=0.9: %d" % (np.nanmean(v), (v < .1).sum(), (v >= .9).sum()))
print("  per locus:", {k: round(x, 2) for k, x in out.items()})
print("\ndone")
