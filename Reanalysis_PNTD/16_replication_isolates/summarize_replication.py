import csv
BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
POISSON = f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"

rows = list(csv.DictReader(open("replication_depth.tsv"), delimiter="\t"))
isolates, loci, d = [], [], {}
for r in rows:
    iso, loc = r["isolate"], r["locus"].split("|")[-1]
    if iso not in isolates: isolates.append(iso)
    if loc not in loci: loci.append(loc)
    d[(loc, iso)] = float(r["frac_mapq10"])
print(f"Isolates in output: {len(isolates)} (expected 15); rows: {len(rows)} (expected 300)")

ivm = {}
for line in open(POISSON):
    c = line.rstrip("\n").split("\t")
    if len(c) > 9 and c[9] == "TRUE_DELETION":
        ivm[c[0].split("|")[-1]] = float(c[5]) / 494.09

with open("replication_pivot.tsv", "w") as out:
    hdr = ["locus", "IVM-t1(ref)"] + isolates
    out.write("\t".join(hdr) + "\n")
    print("\t".join(h[:9] for h in hdr))
    for loc in loci:
        vals = [f"{ivm.get(loc, float('nan')):.2f}"] + [f"{d.get((loc, i), float('nan')):.2f}" for i in isolates]
        out.write("\t".join([loc] + vals) + "\n")
        print("\t".join([loc[:14]] + vals))

print("\nLoci with depth < 10% of genome mean, per isolate:")
for i in isolates:
    n = sum(1 for l in loci if d.get((l, i), 1) < 0.10)
    print(f"  {i}: {n}/20")
