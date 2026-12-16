import re, glob, subprocess, random
import numpy as np
from scipy.stats import fisher_exact
BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
IVMBAM = f"{BASE}/06_gene_loss_validation/ivm_t1_vs_TREU927.sorted.bam"
run = lambda cmd: subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout

genes = []
for line in open(GFF):
    if line.startswith("#"): continue
    c = line.rstrip("\n").split("\t")
    if len(c) > 8 and c[2] == "gene":
        m = re.search(r"locus_tag=([^;]+)", c[8])
        if m: genes.append((c[0], int(c[3]) - 1, int(c[4]), m.group(1)))
open("genes.bed", "w").write("\n".join("\t".join(map(str, g)) for g in genes) + "\n")
bams = {b[:-4]: b for b in sorted(glob.glob("*.bam"))}
bams["IVM-t1"] = IVMBAM
lens = {l.split("\t")[1][3:]: int(l.split("\t")[2][3:]) for l in run(f"samtools view -H {IVMBAM}").splitlines() if l.startswith("@SQ")}

A, Q = {}, {}
for lab, bam in bams.items():
    rows = [l.split("\t") for l in run(f"samtools coverage {bam}").strip().split("\n")[1:]]
    gm = sum(float(r[6]) * int(r[2]) for r in rows) / sum(int(r[2]) for r in rows)
    for extra, store in (("", A), ("-Q 10", Q)):
        out = run(f"samtools bedcov {extra} genes.bed {bam}").strip().split("\n")
        store[lab] = np.array([float(l.split("\t")[4]) / (int(l.split("\t")[2]) - int(l.split("\t")[1])) / gm for l in out])
    print(f"mapped {lab}: genome mean {gm:.1f}x")
iso = list(bams)
absent = np.column_stack([(A[i] < 0.1) & (Q[i] < 0.1) for i in iso])
nabs = absent.sum(1)
with open("allgene_absence_matrix.tsv", "w") as o:
    o.write("gene\tchrom\tstart\tend\tn_absent\t" + "\t".join(iso) + "\n")
    for k, g in enumerate(genes):
        o.write(f"{g[3]}\t{g[0]}\t{g[1]}\t{g[2]}\t{nabs[k]}\t" + "\t".join(str(int(x)) for x in absent[k]) + "\n")

print("\nGenes absent per isolate (all / private to that isolate):")
for j, i in enumerate(iso): print(f"  {i}: {absent[:, j].sum()} / {(absent[:, j] & (nabs == 1)).sum()}")
n = len(iso)
print(f"\nGenes by number of isolates absent (of {n}): none={np.sum(nabs==0)}, 1={np.sum(nabs==1)}, 2-{n-2}={np.sum((nabs>=2)&(nabs<=n-2))}, >={n-1}={np.sum(nabs>=n-1)}")

near = np.array([min(g[1], lens[g[0]] - g[2]) < 250000 if g[0] in lens else False for g in genes])
var = (nabs >= 1) & (nabs <= n - 2); inv = nabs == 0
tab = [[np.sum(var & near), np.sum(var & ~near)], [np.sum(inv & near), np.sum(inv & ~near)]]
print(f"\nH1: variable genes near/far = {tab[0]}, invariant near/far = {tab[1]}, Fisher p = {fisher_exact(tab)[1]:.3g}")

lineages = [["OVI", "Dodola943_OVItype", "TeApND1_OVItype"], ["BoTat"], ["MU09_evansiA", "RoTat1.2_evansiA", "STIB805_evansiA"], ["MU10_evansiB", "IVM-t1"]]
pleo = [i for i in iso if i not in sum(lineages, [])]
def conv(order):
    pos = {name: k for k, name in enumerate(order)}
    sizes = [3, 1, 3, 2]; start = 0; la = []
    for s in sizes:
        la.append(absent[:, [pos[x] for x in order[start:start+s]]].all(1)); start += s
    pl = absent[:, [pos[x] for x in order[start:]]].any(1)
    return int(np.sum((np.sum(la, 0) >= 3) & ~pl))
obs = conv(sum(lineages, []) + pleo)
random.seed(1); perm = []
for _ in range(1000):
    o = iso[:]; random.shuffle(o); perm.append(conv(o))
print(f"H2: convergent-loss genes observed = {obs}; null mean = {np.mean(perm):.1f}; p = {(1 + sum(p >= obs for p in perm)) / 1001:.3f}")
