import csv, os, subprocess
import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu
BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
IVMBAM = f"{BASE}/06_gene_loss_validation/ivm_t1_ref.bam".replace("ivm_t1_ref.bam", "ivm_t1_vs_TREU927.sorted.bam")
POISSON = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
run = lambda cmd: subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout
# label: (SRA run, group, monomorphic?, genome-mean depth from the run log)
INFO = {
 "MU10_evansiB": ("SRR5307967", "evansi type B", "Mono", 108.8), "MU09_evansiA": ("SRR5307968", "evansi type A", "Mono", 86.7),
 "RoTat1.2_evansiA": ("SRR5307574", "evansi type A", "Mono", 40.4), "STIB805_evansiA": ("ERR005205", "evansi type A", "Mono", 44.8),
 "OVI": ("SRR5307575", "equiperdum OVI type", "Mono", 56.7), "Dodola943_OVItype": ("SRR5307573", "equiperdum OVI type", "Mono", 61.4),
 "TeApND1_OVItype": ("SRR5307572", "equiperdum OVI type", "Mono", 36.9), "BoTat": ("SRR5307576", "equiperdum BoTat", "Mono", 40.1),
 "Antat9013_brucei": ("SRR14194808", "T. b. brucei", "Pleo", 34.4), "STIB247_brucei": ("ERR005857", "T. b. brucei", "Pleo", 54.4),
 "EATRO2340_rhodesiense": ("ERR019097", "T. b. rhodesiense", "Pleo", 74.2), "EATRO3_rhodesiense": ("ERR019098", "T. b. rhodesiense", "Pleo", 39.7),
 "STIB900_rhodesiense": ("SRR3143433", "T. b. rhodesiense", "Pleo", 97.5), "ABBA_gambiense2": ("SRR5307969", "T. b. gambiense 2", "Pleo", 94.2),
 "STIB386_gambiense2": ("ERR022561", "T. b. gambiense 2", "Pleo", 82.1), "IVM-t1": ("SRR7910035", "evansi type B (typed equiperdum)", "Mono", 494.1)}
lens = {l.split("\t")[1][3:]: int(l.split("\t")[2][3:]) for l in run(f"samtools view -H {IVMBAM}").splitlines() if l.startswith("@SQ")}
rows = list(csv.reader(open("allgene_absence_matrix.tsv"), delimiter="\t"))
iso = rows[0][5:]; N = len(iso)
G = [(r[0], r[1], int(r[2]), int(r[3]), int(r[4]), np.array([int(x) for x in r[5:]])) for r in rows[1:]]
A = np.array([g[5] for g in G]); nabs = A.sum(1)

print("\nTABLE 1. Isolates, sequencing depth and gene absence relative to TREU927")
print(f"{'Isolate':<24}{'SRA run':<13}{'Group':<34}{'Type':<6}{'Depth':>7}{'Absent':>8}{'Private':>9}")
for k, i in enumerate(iso):
    sra, grp, ty, d = INFO[i]
    print(f"{i:<24}{sra:<13}{grp:<34}{ty:<6}{d:>6.1f}x{A[:, k].sum():>8}{int((A[:, k] == 1)[nabs == 1].sum()):>9}")
mono = [A[:, k].sum() for k, i in enumerate(iso) if INFO[i][2] == "Mono"]; pleo = [A[:, k].sum() for k, i in enumerate(iso) if INFO[i][2] == "Pleo"]
print(f"Monomorphic mean {np.mean(mono):.1f} (n={len(mono)}) vs pleomorphic {np.mean(pleo):.1f} (n={len(pleo)}); Mann-Whitney p={mannwhitneyu(mono, pleo)[1]:.3f}")

near20 = {"Tb927.7.7470","Tb927.7.7490","Tb927.7.7510","Tb927.7.7520","Tb927.7.7530","Tb927.8.480","Tb927.8.490","Tb927.8.500","Tb927.8.510","Tb927.8.520","Tb927.3.5700","Tb09.244.0810"}
ivm = {}
for line in open(POISSON):
    c = line.rstrip("\n").split("\t")
    if len(c) > 9 and c[9] == "TRUE_DELETION": ivm[c[0].split("|")[-1]] = float(c[5]) / 494.09
rep = {}
for r in csv.DictReader(open("replication_depth.tsv"), delimiter="\t"):
    rep.setdefault(r["locus"].split("|")[-1], []).append((float(r["frac_all"]), float(r["frac_mapq10"])))
print("\nTABLE 2. The 20 confirmed loci across 15 additional isolates (absent = depth <0.1 of genome mean in all-reads and MAPQ>=10 counts; present = >=0.5)")
print(f"{'Locus':<16}{'Position':<9}{'IVM-t1':>8}{'Absent':>8}{'Present':>9}{'Reduced':>9}  Category")
for loc in sorted(rep, key=lambda l: (l not in near20, l)):
    v = rep[loc]; ab = sum(1 for a, q in v if a < 0.1 and q < 0.1); pr = sum(1 for a, q in v if a >= 0.5); n = len(v)
    cat = "IVM-t1-restricted" if pr == n else ("broadly absent" if ab >= n - 1 else "variable")
    print(f"{loc:<16}{'<250kb' if loc in near20 else '>=250kb':<9}{ivm.get(loc, float('nan')):>8.2f}{ab:>8}{pr:>9}{n-ab-pr:>9}  {cat}")

G2 = sorted([g for g in G if g[1] in lens and not g[1].startswith("NT_")], key=lambda g: (g[1], g[2]))
n2 = np.array([g[4] for g in G2]); chroms = np.array([g[1] for g in G2]); idx = {c: np.where(chroms == c)[0] for c in dict.fromkeys(chroms)}
def nearflag(T): return np.array([min(g[2], lens[g[1]] - g[3]) < T for g in G2])
n250 = nearflag(250000)
print(f"\nTABLE 3. Genes by number of isolates absent (of {N}); nuclear chromosomes, NT_ fragments excluded (n={len(G2)})")
print(f"{'Class':<28}{'Genes':>7}{'Within 250 kb of end':>24}")
for name, m in (("Never absent", n2 == 0), ("Absent in 1 isolate", n2 == 1), (f"Absent in 2-{N-2}", (n2 >= 2) & (n2 <= N-2)), (f"Absent in >={N-1}", n2 >= N-1)):
    print(f"{name:<28}{int(m.sum()):>7}{int((m & n250).sum()):>10} ({100*(m & n250).sum()/max(m.sum(),1):.1f}%)")

print("\nTABLE 4. Variable genes (absent in 1..%d isolates) vs never-absent genes, by distance from chromosome end" % (N-2))
print(f"{'Window':<9}{'Var near/far':<16}{'Inv near/far':<16}{'OR':>7}{'Fisher p':>11}{'Shift-perm p':>14}")
var = (n2 >= 1) & (n2 <= N-2); inv = n2 == 0; rng = np.random.default_rng(1)
for T in (100000, 250000, 500000):
    nr = nearflag(T); t = [[int((var & nr).sum()), int((var & ~nr).sum())], [int((inv & nr).sum()), int((inv & ~nr).sum())]]
    OR, p = fisher_exact(t); obs = t[0][0]; ge = 0
    for _ in range(2000):
        pv = var.copy()
        for c, ix in idx.items(): pv[ix] = np.roll(var[ix], int(rng.integers(len(ix))))
        ge += int((pv & nr).sum() >= obs)
    print(f"<{T//1000} kb   {str(t[0]):<16}{str(t[1]):<16}{OR:>7.2f}{p:>11.2g}{(ge+1)/2001:>14.4f}")

genes7 = [g for g in G if g[1] == "NC_007280.1" and g[2] >= 2080000]
open("chr7.bed", "w").write("\n".join(f"{g[1]}\t{g[2]}\t{g[3]}\t{g[0]}" for g in genes7) + "\n")
with open("chr7_profile.tsv", "w") as o:
    o.write("gene\tstart\tisolate\tfrac_all\tfrac_mapq10\n")
    for lab, (sra, grp, ty, gm) in INFO.items():
        bam = IVMBAM if lab == "IVM-t1" else f"{lab}.bam"
        if not os.path.exists(bam): print("missing", bam); continue
        a = run(f"samtools bedcov chr7.bed {bam}").strip().split("\n"); q = run(f"samtools bedcov -Q 10 chr7.bed {bam}").strip().split("\n")
        for la, lq in zip(a, q):
            x, y = la.split("\t"), lq.split("\t"); L = int(x[2]) - int(x[1])
            o.write(f"{x[3]}\t{x[1]}\t{lab}\t{float(x[4])/L/gm:.3f}\t{float(y[4])/L/gm:.3f}\n")
print("\nWrote chr7_profile.tsv")
