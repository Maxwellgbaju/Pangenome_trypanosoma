import os, numpy as np, pandas as pd
BASE = os.environ["BASE"]
for g, ncand in (("DAL972", 348), ("IVM-t1", 1538)):
    d = pd.read_csv(BASE + "/17_miniprot_audit/%s_audit.tsv" % g, sep="\t")
    for c in ("dist_seq_end", "dist_gap"): d[c] = pd.to_numeric(d[c], errors="coerce")
    d["m"] = d[["dist_seq_end", "dist_gap"]].min(axis=1)
    print("\n== %s | 'class' values: %s | 'miniprot' values: %s" % (g, d["class"].value_counts().to_dict(), d["miniprot"].value_counts().to_dict()))
    hit = ~d["miniprot"].astype(str).str.upper().str.contains("NO_HIT"); hc, hb = hit.iloc[:ncand], hit.iloc[ncand:]; c, b = d.iloc[:ncand], d.iloc[ncand:]
    print("  candidate hits %d | background hits %d" % (hc.sum(), hb.sum()))
    print("  cut-off (bp) | candidate hits within | %  | background within | %")
    for T in (1000, 2000, 5000, 10000, 20000, 25000, 50000):
        a = int((c.m[hc] < T).sum()); bb = int((b.m[hb] < T).sum())
        print("  %9d | %4d of %d | %5.1f | %4d of %d | %5.1f" % (T, a, hc.sum(), 100 * a / hc.sum(), bb, hb.sum(), 100 * bb / hb.sum()))
    print("  nearest candidate hit to an end: %.0f bp | to a gap: %.0f bp" % (c.dist_seq_end[hc].min(), c.dist_gap[hc].min()))
print("\ndone")
