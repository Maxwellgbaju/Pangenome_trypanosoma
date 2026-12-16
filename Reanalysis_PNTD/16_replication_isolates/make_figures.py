import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
POISSON = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
os.makedirs("figures", exist_ok=True)
LENS = {"NC_007276.1": 1653225, "NC_007277.1": 1590432, "NC_007278.1": 1608198, "NC_007279.1": 1618915,
        "NC_007280.1": 2205233, "NC_007281.1": 2481190, "NC_007282.1": 3057547, "NC_007283.1": 4054025,
        "NC_008409.1": 1064672, "NC_005063.2": 1193948}
ORDER = ["IVM-t1", "MU10_evansiB", "MU09_evansiA", "RoTat1.2_evansiA", "STIB805_evansiA", "OVI", "Dodola943_OVItype",
         "TeApND1_OVItype", "BoTat", "Antat9013_brucei", "STIB247_brucei", "EATRO2340_rhodesiense", "EATRO3_rhodesiense",
         "STIB900_rhodesiense", "ABBA_gambiense2", "STIB386_gambiense2"]
SHORT = {"IVM-t1": "IVM-t1", "MU10_evansiB": "MU10 (evansi B)", "MU09_evansiA": "MU09 (evansi A)", "RoTat1.2_evansiA": "RoTat1.2 (evansi A)",
         "STIB805_evansiA": "STIB805 (evansi A)", "OVI": "OVI", "Dodola943_OVItype": "Dodola943 (OVI type)", "TeApND1_OVItype": "TeAp-N-D1 (OVI type)",
         "BoTat": "BoTat", "Antat9013_brucei": "Antat 90.13", "STIB247_brucei": "STIB247", "EATRO2340_rhodesiense": "EATRO2340",
         "EATRO3_rhodesiense": "EATRO3", "STIB900_rhodesiense": "STIB900", "ABBA_gambiense2": "ABBA", "STIB386_gambiense2": "STIB386"}
NEAR20 = {"Tb927.7.7470", "Tb927.7.7490", "Tb927.7.7510", "Tb927.7.7520", "Tb927.7.7530", "Tb927.8.480", "Tb927.8.490",
          "Tb927.8.500", "Tb927.8.510", "Tb927.8.520", "Tb927.3.5700", "Tb09.244.0810"}
GREEN = "#1B7F3F"
def save(fig, name):
    fig.savefig(f"figures/{name}.png", dpi=300, bbox_inches="tight"); fig.savefig(f"figures/{name}.eps", format="eps", bbox_inches="tight"); plt.close(fig)

# ---------- Figure A: heatmap of the 20 confirmed loci ----------
rep = {}
for r in csv.DictReader(open("replication_depth.tsv"), delimiter="\t"):
    rep[(r["locus"].split("|")[-1], r["isolate"])] = (float(r["frac_all"]), float(r["frac_mapq10"]))
for line in open(POISSON):
    c = line.rstrip("\n").split("\t")
    if len(c) > 9 and c[9] == "TRUE_DELETION":
        f = float(c[5]) / 494.09; rep[(c[0].split("|")[-1], "IVM-t1")] = (f, f)
loci = sorted({k[0] for k in rep}, key=lambda l: (l not in NEAR20, l))
cls = lambda a, q: 0 if (a < 0.1 and q < 0.1) else (2 if a >= 0.5 else 1)
M = np.array([[cls(*rep[(l, i)]) for i in ORDER] for l in loci])
nn = sum(l in NEAR20 for l in loci)
fig, ax = plt.subplots(figsize=(9.5, 7.2))
ax.imshow(M, aspect="auto", cmap=ListedColormap(["#2b2b2b", "#e9a23b", "#eeeeee"]), vmin=0, vmax=2)
ax.set_xticks(range(len(ORDER))); ax.set_xticklabels([SHORT[i] for i in ORDER], rotation=60, ha="right", fontsize=8)
ax.set_yticks(range(len(loci))); ax.set_yticklabels(loci, fontsize=8)
ax.set_xticks(np.arange(-.5, len(ORDER), 1), minor=True); ax.set_yticks(np.arange(-.5, len(loci), 1), minor=True)
ax.grid(which="minor", color="white", lw=1.2); ax.tick_params(which="minor", length=0)
ax.axhline(nn - .5, color="black", lw=2); ax.axvline(.5, color="black", lw=2); ax.axvline(8.5, color="black", lw=2)
for x, t in ((0, "IVM-t1"), (4.5, "Other monomorphic"), (12.5, "Pleomorphic")):
    ax.text(x, -1.1, t, ha="center", fontsize=9, fontweight="bold")
ax.text(len(ORDER) - .35, nn / 2 - .5, "< 250 kb from\nchromosome end", rotation=270, va="center", ha="left", fontsize=8)
ax.text(len(ORDER) - .35, nn + (len(loci) - nn) / 2 - .5, "\u2265 250 kb from\nchromosome end", rotation=270, va="center", ha="left", fontsize=8)
ax.legend(handles=[Patch(color="#2b2b2b", label="Absent (<0.1 of genome mean)"), Patch(color="#e9a23b", label="Reduced"), Patch(color="#eeeeee", label="Present (\u22650.5)")],
          loc="upper center", bbox_to_anchor=(0.5, -0.27), ncol=3, fontsize=8, frameon=False)
ax.set_title("Read depth at the 20 confirmed loci across 16 isolates", fontsize=11, fontweight="bold", pad=24)
save(fig, "FigA_loci_heatmap")

# ---------- Figure B: genome-wide absence classes ----------
rows = list(csv.reader(open("allgene_absence_matrix.tsv"), delimiter="\t")); N = len(rows[0]) - 5
G2 = [(r[1], int(r[2]), int(r[3]), int(r[4])) for r in rows[1:] if r[1] in LENS]
nabs = np.array([g[3] for g in G2]); near = np.array([min(g[1], LENS[g[0]] - g[2]) < 250000 for g in G2])
cl = [("Never\nabsent", nabs == 0), ("Absent in\n1 isolate", nabs == 1), (f"Absent in\n2-{N-2} isolates", (nabs >= 2) & (nabs <= N - 2)), (f"Absent in\n\u2265{N-1} isolates", nabs >= N - 1)]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2))
cnt = [int(m.sum()) for _, m in cl]
a1.bar(range(4), [max(v, 1) for v in cnt], color="#7a8fa6"); a1.set_yscale("log"); a1.set_ylim(1, max(cnt) * 4)
for k, v in enumerate(cnt): a1.text(k, max(v, 1) * 1.15, f"{v:,}", ha="center", fontsize=9)
a1.set_xticks(range(4)); a1.set_xticklabels([n for n, _ in cl], fontsize=8); a1.set_ylabel("Genes (log scale)"); a1.set_title("A. Genes by number of isolates lacking them", fontsize=10, fontweight="bold")
pct = [100 * (m & near).sum() / max(m.sum(), 1) for _, m in cl]
a2.bar(range(4), pct, color=["#7a8fa6", "#d98c3f", "#d98c3f", "#7a8fa6"])
for k, (_, m) in enumerate(cl): a2.text(k, pct[k] + 1, f"{int((m & near).sum())}/{int(m.sum())}", ha="center", fontsize=8)
a2.axhline(100 * near.mean(), color="black", ls="--", lw=1); a2.text(3.45, 100 * near.mean() + 1.5, "all genes", ha="right", fontsize=8)
a2.set_xticks(range(4)); a2.set_xticklabels([n for n, _ in cl], fontsize=8); a2.set_ylim(0, max(pct) * 1.25 + 5)
a2.set_ylabel("% within 250 kb of a chromosome end"); a2.set_title("B. Proximity to chromosome ends", fontsize=10, fontweight="bold")
fig.text(0.5, -0.02, "Nuclear chromosomes only; chr11 scaffold fragments (no defined chromosome end) excluded.", ha="center", fontsize=8)
fig.subplots_adjust(bottom=0.2, wspace=0.3); save(fig, "FigB_absence_classes")

# ---------- Figure C: chr7 depth profile ----------
prof = {}
for r in csv.DictReader(open("chr7_profile.tsv"), delimiter="\t"):
    prof.setdefault(r["isolate"], []).append((int(r["start"]), float(r["frac_mapq10"])))
fig, ax = plt.subplots(figsize=(9.5, 4.2))
ax.axvspan(2.147506, 2.191514, color="#dcdcdc", zorder=0)
ax.text(2.1695, 3.95, "Tb927.7.7470 - 7530", ha="center", fontsize=8)
for iso_, pts in prof.items():
    if iso_ == "IVM-t1": continue
    pts.sort(); ax.plot([p[0] / 1e6 for p in pts], [min(p[1], 4) for p in pts], color="#a8a8a8", lw=0.8, zorder=1)
pts = sorted(prof["IVM-t1"]); ax.plot([p[0] / 1e6 for p in pts], [min(p[1], 4) for p in pts], color=GREEN, lw=2.4, marker="o", ms=3, zorder=3)
ax.axhline(1, color="black", ls="--", lw=0.8); ax.axvline(2.205233, color="black", lw=1.2)
ax.text(2.2045, 3.3, "chromosome\nend", rotation=90, ha="right", va="top", fontsize=8)
ax.set_ylim(0, 4.2); ax.set_xlim(2.08, 2.21)
ax.set_xlabel("Position on TREU927 chromosome 7 (Mb)"); ax.set_ylabel("Depth / genome mean (MAPQ \u2265 10)")
ax.legend(handles=[plt.Line2D([0], [0], color=GREEN, lw=2.4, label="IVM-t1"), plt.Line2D([0], [0], color="#a8a8a8", lw=1, label="15 other isolates")], loc="upper left", fontsize=8, frameon=False)
ax.set_title("Read depth along the terminal region of chromosome 7", fontsize=11, fontweight="bold")
fig.text(0.5, -0.03, "Values above 4 are shown at 4. Paralogous GRESAG4-family genes can inflate or deflate depth in other isolates.", ha="center", fontsize=8)
save(fig, "FigC_chr7_profile")
print("Saved to ./figures: FigA_loci_heatmap, FigB_absence_classes, FigC_chr7_profile (.png and .eps)")
