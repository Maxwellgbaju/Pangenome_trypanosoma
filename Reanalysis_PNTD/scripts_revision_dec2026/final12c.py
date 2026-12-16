import os, re, glob
BASE = os.environ["BASE"]; G = BASE + "/01_genomes_annotations/TREU927/"; CHR = "NC_007280.1"; BP = 2145757
gff = (glob.glob(G + "*.gff*") or [""])[0]; genes = []
for l in open(gff):
    f = l.rstrip("\n").split("\t")
    if len(f) > 8 and f[2] == "gene" and f[0] == CHR:
        genes.append((int(f[3]), int(f[4]), f[6], (re.search(r"ID=gene-([^;]+)|ID=([^;]+)", f[8]).group(1) or re.search(r"ID=([^;]+)", f[8]).group(1)), (re.search(r"description=([^;]+)", f[8]) or [0, ""])[1][:34]))
genes.sort()
near = [g for g in genes if g[1] > BP - 40000 and g[0] < BP + 40000]
print("== genes within 40 kb of the telomere junction %s:%d (strand, start-end, id, description)" % (CHR, BP))
for i, g in enumerate(near):
    tag = ""
    if i and near[i-1][2] != g[2]:
        kind = "DIVERGENT (- then +)" if near[i-1][2] == "-" else "CONVERGENT (+ then -)"
        tag = "   <-- %s strand switch between %s and %s; junction midpoint %d (%+d bp from the break)" % (kind, near[i-1][3], g[3], (near[i-1][1] + g[0]) // 2, (near[i-1][1] + g[0]) // 2 - BP)
    print("  %s %9d-%9d %-16s %s%s" % (g[2], g[0], g[1], g[3], g[4], tag))
left = [g for g in genes if g[1] < BP]; right = [g for g in genes if g[0] > BP]
inside = [g for g in genes if g[0] <= BP <= g[1]]
print("  break lies inside a gene:", inside if inside else "no; intergenic")
print("  last gene before the break: %s (%s) ends %d, %d bp before it; first gene after: %s (%s) starts %d, %d bp after it" % (left[-1][3], left[-1][2], left[-1][1], BP - left[-1][1], right[0][3], right[0][2], right[0][0], right[0][0] - BP))
print("\ndone")
