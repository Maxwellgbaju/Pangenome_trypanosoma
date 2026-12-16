import os, re, csv, math, glob
import numpy as np
P = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/"
base = P + "Reanalysis_PNTD/"
mat = base + "16_replication_isolates/allgene_absence_matrix.tsv"
fa = sorted(glob.glob(P + "T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/*.fna"))[0]
gff = P + "T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/genomic.gff"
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
print("isolates:", len(iso), "pleo:", len([x for x in iso if x in pleo]), "mono:", len(mono), "genes:", len(data))
ogs = []
for d, dirs, files in os.walk(P):
    if "Orthogroups.tsv" in files:
        ogs.append(os.path.join(d, "Orthogroups.tsv"))
best = None
for p in ogs:
    n = sum(1 for _ in open(p)) - 1
    print("Orthogroups.tsv:", p.replace(P, ""), "rows:", n)
    if n == 7966:
        best = p
if best is None:
    print("no Orthogroups.tsv with 7,966 orthogroups found; stopping")
    raise SystemExit
oh = open(best).readline().rstrip("\n").split("\t")
def col(keys):
    for i, h in enumerate(oh):
        if any(k.lower() in h.lower() for k in keys):
            return i
    return None
it = col(["TREU927", "GCF_000002445"])
idl = col(["DAL972", "GCA_000210295"])
ii = col(["IVM", "GCA_003543875"])
print("columns used:", oh[it], "/", oh[idl], "/", oh[ii])
xpinfo = {}
for line in list(open(best))[1:]:
    c = line.rstrip("\n").split("\t")
    while len(c) < len(oh):
        c.append("")
    xps = re.findall(r"XP_\d+\.\d+", c[it])
    core = 1 if (c[it].strip() and c[idl].strip() and c[ii].strip()) else 0
    for x in xps:
        xpinfo[x] = (len(xps), core)
lt2xp = {}
for line in open(gff):
    if line.startswith("#"):
        continue
    t = line.split("\t")
    if len(t) < 9 or t[2] != "CDS":
        continue
    m1 = re.search("locus_tag=([^;\n]+)", t[8])
    m2 = re.search("protein_id=([^;\n]+)", t[8])
    if m1 and m2 and m1.group(1).upper() not in lt2xp:
        lt2xp[m1.group(1).upper()] = m2.group(1)
n_all = [int(r[ni]) for r in data]
print("absent in 0:", sum(1 for x in n_all if x == 0), "; 1:", sum(1 for x in n_all if x == 1), "; 2 to 14:", sum(1 for x in n_all if 2 <= x <= 14), "; 15 or more:", sum(1 for x in n_all if x >= 15))
absent = {i: 0 for i in iso}
private = {i: 0 for i in iso}
for r in data:
    for k, i in enumerate(iso):
        if r[ni + 1 + k] == "1":
            absent[i] += 1
            if int(r[ni]) == 1:
                private[i] += 1
print("absent per isolate: min", min(absent.values()), "max", max(absent.values()), "; private top:", "; ".join(i + "=" + str(private[i]) for i in sorted(private, key=private.get, reverse=True)[:3]))
G = []
matched = 0
for r in data:
    ch = r[1]
    if not ch.startswith("NC_") or L.get(ch, 0) < 1000000:
        continue
    dist = min(int(r[2]), L[ch] - int(r[3]))
    xp = lt2xp.get(r[0].upper())
    info = xpinfo.get(xp) if xp else None
    if info:
        matched += 1
        par, core, noog = info[0], info[1], 0
    else:
        par, core, noog = 1, 0, 1
    G.append((dist, int(r[ni]), r, par, core, noog))
print("nuclear genes:", len(G), "; with orthogroup info:", matched)
def woolf(a, b, c, d):
    if min(a, b, c, d) == 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    o = (a * d) / (b * c)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return round(o, 2), round(math.exp(math.log(o) - 1.96 * se), 2), round(math.exp(math.log(o) + 1.96 * se), 2)
def fit(X, y):
    b = np.zeros(X.shape[1])
    for _ in range(60):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
        W = p * (1 - p) + 1e-9
        H = X.T @ (X * W[:, None])
        step = np.linalg.solve(H, X.T @ (y - p))
        b = b + step
        if np.abs(step).max() < 1e-9:
            break
    return b, np.linalg.inv(H)
def pclass(p):
    return 1 if p == 1 else (2 if p == 2 else (3 if p <= 5 else 4))
for w in (100000, 250000, 500000):
    sel = [g for g in G if g[1] == 0 or 1 <= g[1] <= 14]
    a = sum(1 for g in sel if 1 <= g[1] <= 14 and g[0] < w)
    b = sum(1 for g in sel if 1 <= g[1] <= 14 and g[0] >= w)
    c = sum(1 for g in sel if g[1] == 0 and g[0] < w)
    d = sum(1 for g in sel if g[1] == 0 and g[0] >= w)
    print("TABLE 6 check", w // 1000, "kb: variable near/far", a, "/", b, "; never-absent near/far", c, "/", d, "; OR", woolf(a, b, c, d))
    if w == 500000:
        continue
    st = {}
    for g in sel:
        k = (pclass(g[3]), g[4], g[5])
        st.setdefault(k, [0, 0, 0, 0])
        v = 1 <= g[1] <= 14
        nr = g[0] < w
        st[k][0 if (v and nr) else (1 if v else (2 if nr else 3))] += 1
    num = 0
    den = 0
    for k, (a1, b1, c1, d1) in st.items():
        n1 = a1 + b1 + c1 + d1
        num += a1 * d1 / n1
        den += b1 * c1 / n1
    y = np.array([1.0 if 1 <= g[1] <= 14 else 0.0 for g in sel])
    X = np.array([[1.0, 1.0 if g[0] < w else 0.0, math.log(g[3]), float(g[4]), float(g[5])] for g in sel])
    bb, cov = fit(X, y)
    print("  paralog/orthogroup adjustment at", w // 1000, "kb: Mantel-Haenszel OR", round(num / den, 2), "; adjusted logistic OR", round(math.exp(bb[1]), 2), "(", round(math.exp(bb[1] - 1.96 * math.sqrt(cov[1][1])), 2), "to", round(math.exp(bb[1] + 1.96 * math.sqrt(cov[1][1])), 2), ")")
    sc = [g for g in sel if g[3] == 1 and g[5] == 0]
    a = sum(1 for g in sc if 1 <= g[1] <= 14 and g[0] < w)
    b = sum(1 for g in sc if 1 <= g[1] <= 14 and g[0] >= w)
    c = sum(1 for g in sc if g[1] == 0 and g[0] < w)
    d = sum(1 for g in sc if g[1] == 0 and g[0] >= w)
    print("  single-copy genes only at", w // 1000, "kb: variable near/far", a, "/", b, "; never-absent near/far", c, "/", d, "; OR", woolf(a, b, c, d))
w = 250000
for lab, grp, lo, hi in (("pleomorphic only", [x for x in iso if x in pleo], 1, 5), ("monomorphic only", mono, 1, 7)):
    idx = [iso.index(x) for x in grp]
    cnt = [sum(1 for k in idx if g[2][ni + 1 + k] == "1") for g in G]
    a = sum(1 for cc, g in zip(cnt, G) if lo <= cc <= hi and g[0] < w)
    b = sum(1 for cc, g in zip(cnt, G) if lo <= cc <= hi and g[0] >= w)
    c = sum(1 for cc, g in zip(cnt, G) if cc == 0 and g[0] < w)
    d = sum(1 for cc, g in zip(cnt, G) if cc == 0 and g[0] >= w)
    print(lab, "at 250 kb: variable near/far", a, "/", b, "; never-absent near/far", c, "/", d, "; OR", woolf(a, b, c, d))
print("done")
