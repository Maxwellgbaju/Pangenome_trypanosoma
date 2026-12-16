import os, re, subprocess, collections, math
import numpy as np
BASE = os.environ.get("BASE", ".")
def sh(c): return subprocess.run(c, shell=True, capture_output=True, text=True).stdout
mat = os.environ.get("MAT") or sh("find %s -name allgene_absence_matrix.tsv | head -1" % BASE).strip()
fai = os.environ.get("FAI") or sh("ls %s/01_genomes_annotations/TREU927/*.fai | head -1" % BASE).strip()
ogf = os.environ.get("OGF") or sh("find %s -name Orthogroups.tsv | head -1" % BASE).strip()
print("matrix:", mat, "\nfai:", fai, "\northogroups:", ogf)
rows = [l.rstrip("\n").split("\t") for l in open(mat)]
hdr, data = rows[0], rows[1:]
low = [h.lower() for h in hdr]
def col(pats):
    for p in pats:
        for i, h in enumerate(low):
            if re.fullmatch(p, h): return i
    return None
ic = col([r"chrom(osome)?", r"chr", r"seqid", r"contig", r"scaffold"]); isr = col([r"start", r"gene_start", r"begin"])
ie = col([r"end", r"gene_end", r"stop"]); inab = col([r"n_absent", r"nabsent", r"n_abs"])
iprod = col([r"product", r"description", r"annotation", r"gene_product", r"desc"])
if None in (ic, isr, ie, inab):
    raise SystemExit("matrix columns not detected; header:\n%s\nfirst row:\n%s" % (hdr, "\t".join(data[0])))
ogr = [l.rstrip("\n").split("\t") for l in open(ogf)]
oh = ogr[0]
def ogcol(keys):
    for i, h in enumerate(oh):
        if any(k.lower() in h.lower() for k in keys): return i
    return None
it = ogcol(["TREU927", "GCF_000002445"]); idl = ogcol(["DAL972", "GCA_000210295"]); iiv = ogcol(["IVM", "GCA_003543875"])
if it is None: raise SystemExit("TREU927 column not found in Orthogroups.tsv; header: %s" % oh)
print("orthogroup columns used: TREU927=%s DAL972=%s IVM-t1=%s" % (oh[it], oh[idl] if idl is not None else None, oh[iiv] if iiv is not None else None))
def toks(s): return [t.strip() for t in s.split(",") if t.strip()]
def variants(x): return [x, re.sub(r"^(cds-|gene-|rna-)", "", x), re.sub(r"-p\d+$", "", x)]
og_of = {}; ogsize = {}; ogcore = {}
for r in ogr[1:]:
    r = r + [""] * (len(oh) - len(r))
    tl = toks(r[it]); core = bool(tl) and all(toks(r[j]) for j in (idl, iiv) if j is not None) if (idl is not None and iiv is not None) else None
    for t in tl:
        for v in variants(t): og_of.setdefault(v, r[0])
    ogsize[r[0]] = len(tl); ogcore[r[0]] = core
best = (0, None)
for j in range(len(hdr)):
    if j in (ic, isr, ie, inab): continue
    vals = [d[j] for d in data[:3000] if len(d) > j]
    ov = sum(1 for v in vals if v in og_of) / max(1, len(vals))
    if ov > best[0]: best = (ov, j)
by_id = best[0] >= 0.5
print("gene IDs match orthogroup IDs: %s (best column %s, match rate %.1f%%)" % (by_id, hdr[best[1]] if best[1] is not None else None, 100 * best[0]))
prot = collections.defaultdict(dict)
if not by_id:
    import gzip
    gff = os.environ.get("GFF") or sh("find %s/01_genomes_annotations/TREU927 \\( -name '*.gff' -o -name '*.gff3' -o -name '*.gff.gz' -o -name '*.gff3.gz' \\) | head -1" % BASE).strip()
    print("matching by coordinates to the annotation:", gff)
    if not gff: raise SystemExit("no GFF found under 01_genomes_annotations/TREU927; set GFF=/path/to/TREU927.gff and rerun")
    for l in (gzip.open(gff, "rt") if gff.endswith(".gz") else open(gff)):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS": continue
        m = re.search(r"protein_id=([^;]+)", f[8])
        if not m: continue
        pid = m.group(1); s_, e_ = int(f[3]), int(f[4]); d = prot[f[0]]
        d[pid] = (min(s_, d[pid][0]), max(e_, d[pid][1])) if pid in d else (s_, e_)
def get_og(r):
    if by_id: return og_of.get(r[best[1]])
    gs, ge = int(r[isr]), int(r[ie]); top = (0, None)
    for pid, (s_, e_) in prot.get(r[ic], {}).items():
        ov = min(e_, ge) - max(s_, gs) + 1
        if ov > top[0] and ov >= 0.5 * min(e_ - s_ + 1, ge - gs + 1): top = (ov, pid)
    return og_of.get(top[1]) if top[1] else None
L = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
fam = re.compile(r"VSG|variant surface|ESAG|GRESAG|expression site|RHS|retrotransposon hot", re.I)
G = []
for r in data:
    ch = r[ic]
    if not ch.startswith("NC_") or ch not in L: continue
    n = int(float(r[inab]))
    if not (n == 0 or 1 <= n <= 14): continue
    og = get_og(r); sz = ogsize.get(og, 1) if og else 1
    core = ogcore.get(og) if og else False
    G.append(dict(ch=ch, s=int(r[isr]), e=int(r[ie]), var=1 if n >= 1 else 0, par=1 if sz >= 2 else 0, core=(1 if core else 0) if core is not None else None,
                  fam=1 if (iprod is not None and fam.search(r[iprod])) else 0, og=bool(og)))
print("genes analysed: %d (variable %d, never absent %d); in an orthogroup: %d; paralog>=2: %d; core: %s" % (len(G), sum(g["var"] for g in G), sum(1 - g["var"] for g in G), sum(g["og"] for g in G), sum(g["par"] for g in G), sum(g["core"] or 0 for g in G)))
if sum(g["og"] for g in G) < 0.5 * len(G):
    raise SystemExit("fewer than half of the genes could be linked to an orthogroup; send me the first 3 lines of the GFF CDS records and this output")
def dist(g, how):
    Lc = L[g["ch"]]; s, e = g["s"], g["e"]
    return min(s, Lc - e) if how == "edge" else (min((s + e) / 2.0, Lc - (s + e) / 2.0) if how == "mid" else min(s, Lc - s))
tgt = (148, 174, 1012, 6211); use = "edge"; matched = False
for how in ("edge", "mid", "start"):
    vn = sum(1 for g in G if g["var"] and dist(g, how) <= 250000); nn = sum(1 for g in G if not g["var"] and dist(g, how) <= 250000)
    if (vn, sum(g["var"] for g in G) - vn, nn, sum(1 - g["var"] for g in G) - nn) == tgt: use = how; matched = True; break
print("distance definition: %s (%s Table 9 counts at 250 kb)" % (use, "reproduces" if matched else "does NOT reproduce; edge used, so counts may differ slightly from"))
def logit(X, y, iters=60):
    X = np.column_stack([np.ones(len(y)), X]); b = np.zeros(X.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-np.clip(X @ b, -30, 30))); W = p * (1 - p) + 1e-9
        H = X.T @ (X * W[:, None]) + 1e-6 * np.eye(X.shape[1])
        step = np.linalg.solve(H, X.T @ (y - p)); b = b + step
        if np.abs(step).max() < 1e-8: break
    se = np.sqrt(np.diag(np.linalg.inv(H))); return b, se
def orci(b, se, k): return "%.2f (%.2f-%.2f)" % tuple(math.exp(v) for v in (b[k], b[k] - 1.96 * se[k], b[k] + 1.96 * se[k]))
def mh(strata):
    num = den = 0.0; sv = []
    for a, b_, c, d in strata:
        n = a + b_ + c + d
        if n == 0: continue
        num += a * d / n; den += b_ * c / n
    if den == 0 or num == 0: return None
    R = num / den; S = [0, 0, 0, 0, 0]
    for a, b_, c, d in strata:
        n = a + b_ + c + d
        if n == 0: continue
        P = (a + d) / n; Q = (b_ + c) / n; Rr = a * d / n; Ss = b_ * c / n
        S[0] += P * Rr; S[1] += P * Ss + Q * Rr; S[2] += Q * Ss; S[3] += Rr; S[4] += Ss
    var = S[0] / (2 * S[3] ** 2) + S[1] / (2 * S[3] * S[4]) + S[2] / (2 * S[4] ** 2)
    return R, R * math.exp(-1.96 * math.sqrt(var)), R * math.exp(1.96 * math.sqrt(var))
y = np.array([g["var"] for g in G], float)
have_core = all(g["core"] is not None for g in G)
print("\nvariable share by class: paralog>=2 %.1f%% vs single %.1f%%" % (100 * np.mean([g["var"] for g in G if g["par"]]), 100 * np.mean([g["var"] for g in G if not g["par"]])))
if have_core: print("                         core %.1f%% vs non-core %.1f%%" % (100 * np.mean([g["var"] for g in G if g["core"]]), 100 * np.mean([g["var"] for g in G if not g["core"]])))
for w in (250000, 100000):
    near = np.array([1.0 if dist(g, use) <= w else 0.0 for g in G])
    par = np.array([g["par"] for g in G], float)
    print("\n== window <%d kb (near vs far), variable vs never-absent ==" % (w // 1000))
    print("share near ends: paralog>=2 %.1f%% vs single %.1f%%" % (100 * near[par == 1].mean(), 100 * near[par == 0].mean()))
    b, se = logit(near[:, None], y); b0 = b[1]; print("M0 near only                      OR %s" % orci(b, se, 1))
    b, se = logit(np.column_stack([near, par]), y); print("M1 + paralog                      OR %s   (log-OR change %+.0f%%)" % (orci(b, se, 1), 100 * (b[1] - b0) / b0))
    if have_core:
        core = np.array([g["core"] for g in G], float)
        b, se = logit(np.column_stack([near, core]), y); print("M2 + core orthogroup              OR %s   (log-OR change %+.0f%%)" % (orci(b, se, 1), 100 * (b[1] - b0) / b0))
        b, se = logit(np.column_stack([near, par, core]), y); print("M3 + paralog + core               OR %s   (log-OR change %+.0f%%)" % (orci(b, se, 1), 100 * (b[1] - b0) / b0))
        keys = [(p, c) for p in (0, 1) for c in (0, 1)]
        ogm = np.array([g["og"] for g in G], bool)
        b, se = logit(np.column_stack([near, par, core])[ogm], y[ogm]); print("M3 on genes in an orthogroup only (%d genes) OR %s" % (ogm.sum(), orci(b, se, 1)))
        st = []
        for p, c in keys:
            idx = [i for i, g in enumerate(G) if g["par"] == p and g["core"] == c]
            a = sum(1 for i in idx if near[i] and y[i]); b_ = sum(1 for i in idx if near[i] and not y[i]); cc = sum(1 for i in idx if not near[i] and y[i]); d = sum(1 for i in idx if not near[i] and not y[i])
            st.append((a, b_, cc, d))
            print("  stratum paralog=%d core=%d: variable near/far %d/%d, never near/far %d/%d" % (p, c, a, cc, b_, d))
        r = mh(st); print("Mantel-Haenszel OR across paralog x core strata: %s" % ("%.2f (%.2f-%.2f)" % r if r else "not estimable"))
        if iprod is not None:
            nf = np.array([1 - g["fam"] for g in G], bool)
            Xn = np.column_stack([near, par, core])[nf]; b, se = logit(Xn, y[nf]); print("M3 excluding VSG/ESAG/RHS-annotated genes (%d genes) OR %s" % (nf.sum(), orci(b, se, 1)))
print("\ndone")
