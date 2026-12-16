import csv, glob
import numpy as np
P = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/"
mat = P + "Reanalysis_PNTD/16_replication_isolates/allgene_absence_matrix.tsv"
fa = sorted(glob.glob(P + "T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/*.fna"))[0]
L = {}
cur = None
for line in open(fa):
    if line[0] == ">":
        cur = line[1:].split()[0]
        L[cur] = 0
    else:
        L[cur] += len(line.strip())
rows = list(csv.reader(open(mat), delimiter="\t"))
head = rows[0]
data = [r for r in rows[1:] if len(r) > 5]
ni = head.index("n_absent")
iso = [x for x in head[ni + 1:] if x]
pleo = ["Antat9013_brucei", "STIB247_brucei", "EATRO2340_rhodesiense", "EATRO3_rhodesiense", "STIB900_rhodesiense", "ABBA_gambiense2", "STIB386_gambiense2"]
mono = [x for x in iso if x not in pleo]
genes = []
for r in data:
    if r[1].startswith("NC_") and L.get(r[1], 0) >= 1000000:
        genes.append((r[1], int(r[2]), int(r[3]), r))
print("nuclear genes:", len(genes))
def perm(counts, lo, hi, w, N=5000):
    by = {}
    for g, c in zip(genes, counts):
        by.setdefault(g[0], []).append((g[1], min(g[1], L[g[0]] - g[2]), 1 if lo <= c <= hi else 0))
    arrs = []
    obs = 0
    tot = 0
    for ch, v in by.items():
        v.sort()
        d = np.array([x[1] for x in v])
        ind = np.array([x[2] for x in v])
        near = d < w
        arrs.append((ind, near))
        obs += int(ind[near].sum())
        tot += int(ind.sum())
    rng = np.random.default_rng(1)
    k = 0
    for _ in range(N):
        s = 0
        for ind, near in arrs:
            s += int(np.roll(ind, int(rng.integers(len(ind))))[near].sum())
        if s >= obs:
            k += 1
    return tot, obs, (k + 1) / (N + 1)
allc = [int(g[3][ni]) for g in genes]
pi = [iso.index(x) for x in pleo]
mi = [iso.index(x) for x in mono]
pc = [sum(1 for k in pi if g[3][ni + 1 + k] == "1") for g in genes]
mc = [sum(1 for k in mi if g[3][ni + 1 + k] == "1") for g in genes]
for lab, cc, lo, hi in (("all 16 isolates (1 to 14)", allc, 1, 14), ("pleomorphic only (1 to 5 of 7)", pc, 1, 5), ("monomorphic only (1 to 7 of 9)", mc, 1, 7)):
    t, o, p = perm(cc, lo, hi, 250000)
    print(lab, "at 250 kb: variable genes", t, "; near the end", o, "; circular-shift p", round(p, 4))
print("genes absent in at least 15 isolates:")
for g in genes:
    if int(g[3][ni]) >= 15:
        print("  ", g[3][0], g[0], "absent in", g[3][ni], "; distance to nearest end (kb)", round(min(g[1], L[g[0]] - g[2]) / 1000))
print("done")
