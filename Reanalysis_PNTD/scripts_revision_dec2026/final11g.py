import os, numpy as np, pandas as pd
BASE = os.environ["BASE"]
print("== [K3] infer the miniprot-audit proximity threshold (text: DAL972 15 of 234 candidate hits = 6.4% at an end or gap; background 2.1%; IVM-t1 11 hits all >=21 kb from an end and 63 kb from a gap)")
for g, ncand in (("DAL972", 348), ("IVM-t1", 1538)):
    d = pd.read_csv(BASE + "/17_miniprot_audit/%s_audit.tsv" % g, sep="\t")
    for c in ("dist_seq_end", "dist_gap"): d[c] = pd.to_numeric(d[c], errors="coerce")
    d["m"] = d[["dist_seq_end", "dist_gap"]].min(axis=1)
    hit = ~d["class"].astype(str).str.upper().str.contains("NO_HIT")
    print("\n  %s: %d rows; first queries %s; last queries %s; hits %d" % (g, len(d), list(d["query"][:3]), list(d["query"][-3:]), hit.sum()))
    cand, bg = d.iloc[:ncand], d.iloc[ncand:]; hc, hb = hit.iloc[:ncand], hit.iloc[ncand:]
    print("  hits among first %d rows: %d | among the rest: %d" % (ncand, hc.sum(), hb.sum()))
    print("  threshold (bp) | candidate hits within | % | background hits within | %")
    for T in (1000, 2000, 5000, 10000, 20000, 25000, 50000, 100000):
        a = int((cand.m[hc] < T).sum()); b = int((bg.m[hb] < T).sum())
        print("  %9d | %4d | %5.1f | %4d | %5.1f" % (T, a, 100 * a / max(1, hc.sum()), b, 100 * b / max(1, hb.sum())))
    print("  smallest distance to an end or gap among candidate hits:", d.m[:ncand][hc].nsmallest(5).round(0).tolist())
print("\ndone")
