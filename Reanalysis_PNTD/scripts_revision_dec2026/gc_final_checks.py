import os, re, csv, glob, math, shutil, subprocess
from urllib.parse import unquote
import numpy as np
P = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/"
R = P + "Reanalysis_PNTD/"
mat = R + "16_replication_isolates/allgene_absence_matrix.tsv"
G0 = P + "T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/"
fa = sorted(glob.glob(G0 + "*.fna"))[0]
gff = G0 + "genomic.gff"
rep = R + "08_rhs_dde_spatial/mobile_elements_genomewide.bed"
NP = 5000
rng = np.random.default_rng(20261210)
seq = {}
cur = None
for line in open(fa):
    if line[0] == ">":
        cur = line[1:].split()[0]
        seq[cur] = []
    else:
        seq[cur].append(line.strip().upper())
seq = {k: "".join(v) for k, v in seq.items()}
rows = list(csv.reader(open(mat), delimiter="\t"))
head = rows[0]
data = [r for r in rows[1:] if len(r) > 5]
ni = head.index("n_absent")
prod = {}
for line in open(gff):
    if line[0] == "#":
        continue
    t = line.split("\t")
    if len(t) < 9:
        continue
    m1 = re.search("locus_tag=([^;\n]+)", t[8])
    m2 = re.search("product=([^;\n]+)", t[8])
    if m1 and m2:
        prod.setdefault(m1.group(1).upper(), set()).add(unquote(m2.group(1)).lower())
def fam(g):
    s = " ".join(prod.get(g.upper(), []))
    if "variant surface glycoprotein" in s or "vsg" in s:
        return "VSG"
    if "esag" in s or "expression site-associated" in s or "gresag" in s or "adenylate cyclase" in s:
        return "ESAG"
    if "retrotransposon hot spot" in s:
        return "RHS"
    return "other"
fc = {}
for r in data:
    n = int(r[ni])
    if 1 <= n <= 14:
        k = fam(r[0])
        fc[k] = fc.get(k, 0) + 1
print("variable genes by product class (all genes):", fc, "; total", sum(fc.values()), "; earlier text: 107 VSG of 369")
A = []
for r in data:
    ch = r[1]
    n = int(r[ni])
    if ch.startswith("NC_") and len(seq.get(ch, "")) >= 1000000 and n <= 14:
        s = int(r[2])
        e = int(r[3])
        A.append((ch, s, e, n, min(s, len(seq[ch]) - e), fam(r[0])))
print("genes analysed (variable plus never-absent, ten nuclear chromosomes):", len(A), "; variable:", sum(1 for g in A if g[3] >= 1))
def woolf(a, b, c, d):
    if min(a, b, c, d) == 0:
        a, b, c, d = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    o = (a * d) / (b * c)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return o, math.exp(math.log(o) - 1.96 * se), math.exp(math.log(o) + 1.96 * se)
def count(sel, w):
    a = b = c = d = 0
    for g in sel:
        v = g[3] >= 1
        nr = g[4] < w
        if v and nr:
            a += 1
        elif v:
            b += 1
        elif nr:
            c += 1
        else:
            d += 1
    return a, b, c, d
def circ(sel, w):
    by = {}
    for g in sel:
        by.setdefault(g[0], []).append(g)
    arr = []
    for ch in by:
        v = sorted(by[ch], key=lambda x: x[1])
        arr.append((np.array([1 if x[3] >= 1 else 0 for x in v]), np.array([x[4] < w for x in v])))
    obs = sum(int(ind[mk].sum()) for ind, mk in arr)
    k = 0
    for _ in range(NP):
        s = 0
        for ind, mk in arr:
            s += int(np.roll(ind, int(rng.integers(1, len(ind))) if len(ind) > 1 else 0)[mk].sum())
        if s >= obs:
            k += 1
    return (k + 1) / (NP + 1)
def report(label, sel, w):
    a, b, c, d = count(sel, w)
    o, lo, hi = woolf(a, b, c, d)
    p = circ(sel, w)
    print(" ", label, "| within", w // 1000, "kb: variable near/far", a, "/", b, "; never-absent near/far", c, "/", d, "; OR", round(o, 2), "(", round(lo, 2), "to", round(hi, 2), "); circular-shift p", round(p, 4))
print("CHECK 1: removal of gene families (earlier text: 3.8 and 3.7 within 250 kb)")
report("all genes", A, 250000)
report("without VSG", [g for g in A if g[5] != "VSG"], 250000)
report("without VSG, ESAG/GRESAG and RHS", [g for g in A if g[5] == "other"], 250000)
print("CHECK 2: mappability (earlier text: 521,350 reads; 90.7% correct; 202, 167, 151 variable genes; OR 8.2, 10.0, 11.1)")
mm = shutil.which("minimap2") or "/home/msabms/my_conda/envs/cactus_env/bin/minimap2"
if not os.path.exists(mm):
    print("  minimap2 not found; mappability check skipped")
else:
    RC = str.maketrans("ACGTN", "TGCAN")
    reads = "/tmp/sim_reads.fa"
    nread = {}
    tot = 0
    with open(reads, "w") as f:
        for ch, s in seq.items():
            n = (len(s) - 100) // 50 + 1 if len(s) >= 100 else 0
            nread[ch] = n
            for i in range(n):
                x = s[50 * i: 50 * i + 100]
                if i % 2 == 1:
                    x = x.translate(RC)[::-1]
                f.write(">" + ch + "|" + str(50 * i) + "\n" + x + "\n")
            tot += n
    ok = {ch: np.zeros(nread[ch], dtype=int) for ch in seq}
    pr = subprocess.Popen([mm, "-ax", "sr", "-t", "8", fa, reads], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    good = 0
    for line in pr.stdout:
        if line[0] == "@":
            continue
        t = line.split("\t", 5)
        fl = int(t[1])
        if fl & 2304 or fl & 4:
            continue
        qn, st = t[0].rsplit("|", 1)
        st = int(st)
        if t[2] == qn and abs(int(t[3]) - 1 - st) <= 10 and int(t[4]) >= 10:
            ok[qn][st // 50] = 1
            good += 1
    pr.wait()
    print("  simulated reads", tot, "; correctly mapped", round(100.0 * good / tot, 1), "%")
    cs = {ch: np.concatenate([[0], np.cumsum(ok[ch])]) for ch in ok}
    MAP = []
    for g in A:
        lo = (g[1] - 1 + 49) // 50
        hi = min((g[2] - 100) // 50, nread[g[0]] - 1)
        if hi < lo:
            MAP.append(None)
        else:
            MAP.append((cs[g[0]][hi + 1] - cs[g[0]][lo]) / (hi - lo + 1))
    ev = [(g, m) for g, m in zip(A, MAP) if m is not None]
    near = [m < 0.9 for g, m in ev if g[4] < 250000]
    far = [m < 0.9 for g, m in ev if g[4] >= 250000]
    print("  genes with mappability below 0.9: near (under 250 kb)", round(100.0 * sum(near) / len(near), 1), "%; far", round(100.0 * sum(far) / len(far), 1), "% (earlier text: 22.9 and 13.4)")
    for thr in (0.5, 0.9, 0.99):
        sel = [g for g, m in ev if m >= thr]
        print("  mappability of at least", thr, ": genes", len(sel), "; variable", sum(1 for g in sel if g[3] >= 1))
        report("  ", sel, 250000)
        report("  ", sel, 100000)
print("CHECK 3: covariate model (earlier text: 5.42 and 10.74; unadjusted should equal the Table 6 values 5.22 and 10.77)")
if not os.path.exists(rep):
    c = glob.glob(R + "**/*mobile_elements*.bed", recursive=True)
    rep = c[0] if c else None
if rep is None:
    print("  repeat annotation bed not found; covariate model skipped")
else:
    print("  repeat bed used:", rep.replace(P, ""))
    rp = {k: np.zeros(len(v), dtype=bool) for k, v in seq.items()}
    for line in open(rep):
        c = line.split("\t")
        if len(c) > 2 and c[0] in rp:
            rp[c[0]][int(c[1]):int(c[2])] = True
    B = sorted(A, key=lambda x: (x[0], x[1]))
    chs = np.array([g[0] for g in B])
    y = np.array([1.0 if g[3] >= 1 else 0.0 for g in B])
    dist = np.array([g[4] for g in B])
    lg = np.array([math.log10(g[2] - g[1] + 1) for g in B])
    gc = np.array([(seq[g[0]][g[1] - 1:g[2]].count("G") + seq[g[0]][g[1] - 1:g[2]].count("C")) / (g[2] - g[1] + 1) for g in B])
    rf = np.array([rp[g[0]][g[1] - 1:g[2]].mean() for g in B])
    z = lambda v: (v - v.mean()) / v.std()
    def fit(X, yy):
        b = np.zeros(X.shape[1])
        for _ in range(30):
            p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30)))
            W = p * (1 - p) + 1e-9
            H = X.T @ (X * W[:, None])
            step = np.linalg.solve(H, X.T @ (yy - p))
            b = b + step
            if np.abs(step).max() < 1e-8:
                break
        return b, np.linalg.inv(H)
    idx = [np.where(chs == c)[0] for c in sorted(set(chs))]
    for w in (250000, 100000):
        nr = (dist < w).astype(float)
        for lab, cov in (("unadjusted", []), ("adjusted for gene length, GC content and repeat content", [z(lg), z(gc), z(rf)])):
            X = np.column_stack([np.ones(len(y)), nr] + cov)
            b, V = fit(X, y)
            se = math.sqrt(V[1, 1])
            txt = "  within " + str(w // 1000) + " kb, " + lab + ": OR " + str(round(math.exp(b[1]), 2)) + " (95% CI " + str(round(math.exp(b[1] - 1.96 * se), 2)) + " to " + str(round(math.exp(b[1] + 1.96 * se), 2)) + ")"
            if cov:
                k = 0
                for _ in range(NP):
                    ys = y.copy()
                    for ix in idx:
                        ys[ix] = np.roll(y[ix], int(rng.integers(1, len(ix))) if len(ix) > 1 else 0)
                    bp, _v = fit(X, ys)
                    if bp[1] >= b[1]:
                        k += 1
                txt += "; circular-shift p " + str(round((k + 1) / (NP + 1), 4))
            print(txt)
print("done")
