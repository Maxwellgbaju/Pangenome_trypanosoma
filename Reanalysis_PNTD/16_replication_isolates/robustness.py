import csv, subprocess
import numpy as np
from scipy.stats import fisher_exact
BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
IVMBAM = f"{BASE}/06_gene_loss_validation/ivm_t1_vs_TREU927.sorted.bam"
run = lambda cmd: subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout
lens = {l.split("\t")[1][3:]: int(l.split("\t")[2][3:]) for l in run(f"samtools view -H {IVMBAM}").splitlines() if l.startswith("@SQ")}
rows = list(csv.reader(open("allgene_absence_matrix.tsv"), delimiter="\t"))
iso = rows[0][5:]; N = len(iso); j = iso.index("IVM-t1")
G = [(r[0], r[1], int(r[2]), int(r[3]), int(r[4]), [int(x) for x in r[5:]]) for r in rows[1:]]

print("1) IVM-t1 absence along chr7 (NC_007280.1), 2.10 Mb to chromosome end:")
for g in G:
    if g[1] == "NC_007280.1" and g[2] >= 2100000:
        print(f"   {g[0]}\t{g[2]}\tIVM-t1_absent={g[5][j]}\tisolates_absent={g[4]}")

print("\n2) H1 excluding NT_ fragments (variable = absent in 1..%d of %d isolates):" % (N-2, N))
G2 = sorted([g for g in G if g[1] in lens and not g[1].startswith("NT_")], key=lambda g: (g[1], g[2]))
chroms = np.array([g[1] for g in G2]); idx = {c: np.where(chroms == c)[0] for c in dict.fromkeys(chroms)}
n_abs = np.array([g[4] for g in G2]); var = (n_abs >= 1) & (n_abs <= N-2); inv = n_abs == 0
rng = np.random.default_rng(1)
for T in (100000, 250000, 500000):
    near = np.array([min(g[2], lens[g[1]] - g[3]) < T for g in G2])
    tab = [[int((var & near).sum()), int((var & ~near).sum())], [int((inv & near).sum()), int((inv & ~near).sum())]]
    OR, p = fisher_exact(tab); obs = int((var & near).sum()); ge = 0
    for _ in range(2000):
        pv = var.copy()
        for c, ix in idx.items(): pv[ix] = np.roll(var[ix], int(rng.integers(len(ix))))
        ge += int((pv & near).sum() >= obs)
    print(f"   <{T//1000} kb: variable near/far={tab[0]}, invariant near/far={tab[1]}, OR={OR:.2f}, Fisher p={p:.2g}, shift-permutation p={(ge+1)/2001:.4f}")

print("\n3) IVM-t1 downsampled to ~10% of reads (about 49x):")
run(f"samtools view -b -s 7.10 {IVMBAM} > ivm_sub10.bam && samtools index ivm_sub10.bam")
rc = [l.split("\t") for l in run("samtools coverage ivm_sub10.bam").strip().split("\n")[1:]]
gm = sum(float(r[6]) * int(r[2]) for r in rc) / sum(int(r[2]) for r in rc)
def fr(extra):
    out = run(f"samtools bedcov {extra} genes.bed ivm_sub10.bam").strip().split("\n")
    return {l.split("\t")[3]: float(l.split("\t")[4]) / (int(l.split("\t")[2]) - int(l.split("\t")[1])) / gm for l in out}
a, q = fr(""), fr("-Q 10")
sub_abs = {g[0]: (a[g[0]] < 0.1 and q[g[0]] < 0.1) for g in G}
others = lambda g: sum(g[5]) - g[5][j]
print(f"   genome mean {gm:.1f}x; absent genes: full={sum(g[5][j] for g in G)}, downsampled={sum(sub_abs.values())}")
print(f"   private to IVM-t1: full={sum(1 for g in G if g[5][j]==1 and others(g)==0)}, downsampled={sum(1 for g in G if sub_abs[g[0]] and others(g)==0)} (next highest isolate, ABBA, has 31)")
