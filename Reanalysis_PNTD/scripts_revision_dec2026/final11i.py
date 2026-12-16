import os, numpy as np, pandas as pd
BASE = os.environ["BASE"]
for g, cc in (("DAL972", "DAL972_CANDIDATE"), ("IVM-t1", None)):
    d = pd.read_csv(BASE + "/17_miniprot_audit/%s_audit.tsv" % g, sep="\t")
    for c in ("dist_seq_end", "dist_gap"): d[c] = pd.to_numeric(d[c], errors="coerce")
    d["m"] = d[["dist_seq_end", "dist_gap"]].min(axis=1); d["hit"] = ~d["miniprot"].astype(str).str.upper().str.contains("NO_HIT")
    cand = d[d["class"] == cc] if cc else d[d["class"].isin(["PRESENT", "PARTIAL_DISRUPTION", "TRUE_DELETION"])]; bg = d[d["class"] == "BACKGROUND"]
    ch, bh = cand[cand.hit], bg[bg.hit]
    print("\n== %s: candidates %d, with a hit %d (text: DAL972 348 and 234) | background %d, with a hit %d" % (g, len(cand), len(ch), len(bg), len(bh)))
    print("  cut-off (bp) | candidate hits within | %  | background hits within | %")
    for T in (1000, 2000, 3000, 5000, 10000, 20000, 25000, 50000):
        a = int((ch.m < T).sum()); b = int((bh.m < T).sum())
        print("  %9d | %4d of %d | %5.1f | %4d of %d | %5.1f" % (T, a, len(ch), 100 * a / len(ch), b, len(bh), 100 * b / len(bh)))
    if cc is None:
        t = d[(d["class"] == "TRUE_DELETION") & d.hit]; print("  IVM-t1 deletion hits: %d | nearest to a sequence end %.0f bp | to a gap %.0f bp (text: 11 hits, >= 21 kb and 63 kb)" % (len(t), t.dist_seq_end.min(), t.dist_gap.min()))
print("\ndone")
