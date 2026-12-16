import csv
near = {"Tb927.7.7470","Tb927.7.7490","Tb927.7.7510","Tb927.7.7520","Tb927.7.7530",
        "Tb927.8.480","Tb927.8.490","Tb927.8.500","Tb927.8.510","Tb927.8.520",
        "Tb927.3.5700","Tb09.244.0810"}   # <250 kb from chromosome end (earlier verified distances)
by = {}
for r in csv.DictReader(open("replication_depth.tsv"), delimiter="\t"):
    by.setdefault(r["locus"].split("|")[-1], []).append((float(r["frac_all"]), float(r["frac_mapq10"])))
rows = []
for loc, v in by.items():
    ab = sum(1 for a, q in v if a < 0.1 and q < 0.1)
    pr = sum(1 for a, q in v if a >= 0.5)
    cat = "IVM-t1-restricted" if ab <= 1 else ("broadly absent" if ab >= 14 else "variable")
    rows.append((("near" if loc in near else "far"), loc, len(v), ab, pr, len(v)-ab-pr, cat))
print("group\tlocus\tn_isolates\tabsent\tpresent\treduced\tcategory")
for r in sorted(rows): print("\t".join(map(str, r)))
def tab(cat):
    a = sum(1 for r in rows if r[0]=="near" and r[6]==cat); b = sum(1 for r in rows if r[0]=="near" and r[6]!=cat)
    c = sum(1 for r in rows if r[0]=="far" and r[6]==cat);  d = sum(1 for r in rows if r[0]=="far" and r[6]!=cat)
    print(f"\n{cat}: near {a}/{a+b}, far {c}/{c+d}")
    try:
        from scipy.stats import fisher_exact
        print("Fisher exact p =", fisher_exact([[a,b],[c,d]])[1])
    except ImportError:
        print("scipy not available; counts only")
tab("IVM-t1-restricted"); tab("broadly absent")
