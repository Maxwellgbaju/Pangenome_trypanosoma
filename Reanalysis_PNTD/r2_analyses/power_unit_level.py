import os, numpy as np
from collections import defaultdict
BASE = os.environ.get("PW_BASE", "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD")
OUTDIR = os.environ.get("PW_OUT", BASE + "/08_rhs_dde_spatial")
MOBILE_BED = BASE + "/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
POISSON = BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
GFF = BASE + "/01_genomes_annotations/TREU927/TREU927.gff"
FNA = BASE + "/01_genomes_annotations/TREU927/TREU927.fna"
FRAG = {"NT_165288.1", "NT_165287.1"}
N = int(os.environ.get("PW_NULL", "10000"))
rng = np.random.default_rng(20261216)
L = {}
c, n = None, 0
for line in open(FNA):
    if line.startswith(">"):
        if c: L[c] = n
        c = line[1:].split()[0]; n = 0
    else:
        n += len(line.strip())
if c: L[c] = n
def rel_bin(chrom, pos, nb=10):
    if chrom in FRAG or chrom not in L: return None
    r = min(pos, L[chrom] - pos) / (L[chrom] / 2)
    return min(int(np.multiply(r, nb)), nb - 1)
pool = defaultdict(lambda: defaultdict(list))
for line in open(GFF):
    if line.startswith("#"): continue
    p = line.rstrip("\n").split("\t")
    if len(p) < 9 or p[2] != "gene": continue
    b = rel_bin(p[0], int(p[3]))
    if b is not None: pool[b][p[0]].append(int(p[3]))
feat = defaultdict(list)
for line in open(MOBILE_BED):
    p = line.strip().split("\t")
    if p[0] in FRAG or p[0] not in L: continue
    feat[p[0]].append((int(p[1]) + int(p[2])) // 2)
feat = {k: np.array(sorted(v)) for k, v in feat.items()}
def nearest(chrom, pos):
    f = feat.get(chrom)
    pos = np.asarray(pos)
    if f is None or len(f) == 0: return None
    i = np.searchsorted(f, pos)
    lo = f[np.clip(i - 1, 0, len(f) - 1)]
    hi = f[np.clip(i, 0, len(f) - 1)]
    return np.minimum(np.abs(pos - lo), np.abs(pos - hi))
rows = [l.rstrip("\n").split("\t") for l in open(POISSON)]
ix = {k: i for i, k in enumerate(rows[0])}
D = []
for r in rows[1:]:
    if r[ix["classification"]] == "TRUE_DELETION" and r[ix["chrom"]] in L and r[ix["chrom"]] not in FRAG:
        D.append((r[ix["chrom"]], int(float(r[ix["gene_start"]])), int(float(r[ix["gene_end"]]))))
D.sort()
print("deletion loci used:", len(D))
out = open(OUTDIR + "/power_analysis_UNITLEVEL.tsv", "w")
out.write("gap_bp\tn_units\tobs_ratio\tp\tnull_mean_bp\tnull_sd_bp\tcritical_bp\tpower_at_obs\tmin_detectable_ratio\n")
for gap in (25000, 50000, 250000):
    U = []
    for ch, s, e in D:
        if U and U[-1][0] == ch and s - U[-1][2] <= gap: U[-1][2] = max(U[-1][2], e)
        else: U.append([ch, s, e])
    units = []
    for ch, s, e in U:
        mid = (s + e) // 2
        b = rel_bin(ch, mid)
        if b is None or not pool[b].get(ch) or nearest(ch, mid) is None: continue
        units.append((ch, mid, b))
    obs = np.mean([float(nearest(ch, mid)) for ch, mid, b in units])
    cols = []
    for ch, mid, b in units:
        draws = rng.choice(np.array(pool[b][ch]), N)
        cols.append(nearest(ch, draws))
    null = np.mean(np.vstack(cols), axis=0)
    nm = float(null.mean()); sd = float(null.std())
    ratio = obs / nm
    p = (1 + int((null <= obs).sum())) / (N + 1)
    crit = float(np.sort(null)[N // 20])
    grid = sorted(set([round(x, 2) for x in np.arange(0.20, 1.0001, 0.01)] + [round(ratio, 3)]))
    pw = [(r, float(np.mean(np.multiply(null, r) <= crit))) for r in grid]
    mde = None
    for (r1, p1), (r2, p2) in zip(pw, pw[1:]):
        if p1 >= 0.80 > p2:
            mde = r1 + np.multiply((p1 - 0.80) / (p1 - p2), (r2 - r1)); break
    pw_obs = [q for r, q in pw if r == round(ratio, 3)][0]
    print("\nclustering gap %d bp: %d units (%d used)" % (gap, len(U), len(units)))
    print("  observed mean unit-to-feature distance %.0f bp | null mean %.0f bp (sd %.0f) | ratio %.3f | p = %.4f" % (obs, nm, sd, ratio, p))
    print("  critical value (alpha 0.05, one-tailed) %.0f bp" % crit)
    print("  power at the observed ratio %.3f | minimum detectable ratio at 80%% power: %s" % (pw_obs, ("%.3f" % mde) if mde else "not reached above 0.20"))
    print("  true_ratio: " + "  ".join("%.2f=%.2f" % (r, q) for r, q in pw if r in (0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)))
    out.write("%d\t%d\t%.4f\t%.4f\t%.0f\t%.0f\t%.0f\t%.3f\t%s\n" % (gap, len(U), ratio, p, nm, sd, crit, pw_obs, ("%.3f" % mde) if mde else "NA"))
out.close()
print("\nfeature-level S2 Fig values for comparison: observed ratio 0.789, power 1.00, minimum detectable ratio 0.90")
print("published unit-level test: ratio 0.54 to 0.55, p 0.014 to 0.019 (gaps 25 to 250 kb)")
print("saved:", OUTDIR + "/power_analysis_UNITLEVEL.tsv")
