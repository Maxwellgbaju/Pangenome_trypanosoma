import os, re, subprocess
import numpy as np, pandas as pd
BASE = os.environ["BASE"]; snp = BASE + "/13_genomewide_snp_tree"; G = BASE + "/01_genomes_annotations"
def sh(c, t=60):
    try: return subprocess.run("timeout %d %s" % (t, c), shell=True, capture_output=True, text=True, timeout=t + 5).stdout.strip()
    except Exception: return ""
print("== [K2] miniprot audit: distance to sequence end / gap by feature class")
for g in ("IVM-t1", "DAL972"):
    d = pd.read_csv(BASE + "/17_miniprot_audit/%s_audit.tsv" % g, sep="\t")
    for c in ("dist_seq_end", "dist_gap"): d[c] = pd.to_numeric(d[c], errors="coerce")
    print("  %s: dist_seq_end non-missing %d, dist_gap non-missing %d of %d rows" % (g, d.dist_seq_end.notna().sum(), d.dist_gap.notna().sum(), len(d)))
    print("  class counts:", d["class"].value_counts().to_dict())
    print(d.groupby("feature")[["dist_seq_end", "dist_gap"]].agg(["count", "min", "max"]).round(0).to_string())
print("\n== [M2] minimap2 preset recovery with and without --secondary=no (DAL972, stored PAF has 211 records)")
print("  minimap2 version:", sh("minimap2 --version"))
ref = sh("ls %s/TREU927/*.fna | head -1" % G); qf = G + "/DAL972/DAL972.fna"; stored = snp + "/DAL972_vs_TREU927.paf"
key = lambda l: tuple(l.split("\t")[:11])
S = [l for l in open(stored) if l.count("\t") > 10]; SK = {key(l) for l in S}
print("  stored: %d records; tags on first record: %s" % (len(S), " ".join(x[:2] for x in S[0].split("\t")[12:])))
for pr in ("asm5", "asm10", "asm20"):
    for opt in ("", "--secondary=no"):
        o = "/tmp/mm_%s%s.paf" % (pr, "_nosec" if opt else "")
        if not os.path.exists(o): sh("minimap2 -cx %s %s --cs -t 8 %s %s > %s 2>/dev/null" % (pr, opt, ref, qf, o), 900)
        if not os.path.exists(o): print("  ", pr, opt, "no output"); continue
        N = [l for l in open(o) if l.count("\t") > 10]; NK = {key(l) for l in N}
        print("  %-6s %-15s records %4d | records shared with stored %4d | stored records not reproduced %3d | tags %s" % (pr, opt or "(default)", len(N), len(SK & NK), len(SK - NK), " ".join(x[:2] for x in N[0].split("\t")[12:])))
print("\ndone")
