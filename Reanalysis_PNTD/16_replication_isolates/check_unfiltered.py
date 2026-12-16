import csv, statistics as s
rows = list(csv.DictReader(open("replication_depth.tsv"), delimiter="\t"))
iso, loc, a, q = [], [], {}, {}
for r in rows:
    i = r["isolate"]; l = r["locus"].split("|")[-1]
    if i not in iso: iso.append(i)
    if l not in loc: loc.append(l)
    a[(l, i)] = float(r["frac_all"]); q[(l, i)] = float(r["frac_mapq10"])
print("locus\tmedian_all_reads\tmedian_mapq10")
for l in loc:
    print(f"{l}\t{s.median(a[(l,i)] for i in iso):.2f}\t{s.median(q[(l,i)] for i in iso):.2f}")
