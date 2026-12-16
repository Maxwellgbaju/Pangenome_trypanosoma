import os, re, gzip, csv, subprocess
SAM = "/home/msabms/my_conda/envs/cactus_env/bin/samtools"
root = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/"
base = root + "Reanalysis_PNTD/"
rep = base + "16_replication_isolates/"
acc = {"MU09":"SRR5307968","RoTat1.2":"SRR5307574","STIB805":"ERR005205","MU10":"SRR5307967","OVI":"SRR5307575","Dodola943":"SRR5307573","TeApND1":"SRR5307572","BoTat":"SRR5307576","Antat9013":"SRR14194808","STIB247":"ERR005857","EATRO2340":"ERR019097","EATRO3":"ERR019098","STIB900":"SRR3143433","ABBA":"SRR5307969","STIB386":"ERR022561"}
evansi = ["MU09", "RoTat1.2", "STIB805", "MU10"]
six = ["Tb927.7.7470", "Tb927.7.7490", "Tb927.7.7510", "Tb927.7.7520", "Tb927.7.7530", "Tb927.8.480"]
def norm(s):
    return re.sub("[^a-z0-9]", "", s.lower())
rows = list(csv.DictReader(open(rep + "replication_depth.tsv"), delimiter="\t"))
loci = []
isolates = []
for r in rows:
    if r["locus"] not in loci:
        loci.append(r["locus"])
    if r["isolate"] not in isolates:
        isolates.append(r["isolate"])
print("loci:", len(loci), "isolates in depth file:", len(isolates))
bams = []
for d, dirs, files in os.walk(base):
    for f in files:
        if f.endswith(".bam"):
            p = os.path.join(d, f)
            bams.append((p, os.path.getsize(p)))
print("bam files found:", len(bams))
def pick(keys, exclude):
    best = None
    for p, sz in bams:
        n = norm(os.path.basename(p))
        full = norm(p)
        if any(x in n for x in exclude):
            continue
        if any(norm(k) in n for k in keys) or any(norm(k) in full for k in keys):
            if best is None or sz > best[1]:
                best = (p, sz)
    return best
chosen = {}
for iso in isolates:
    keys = [iso]
    if iso in acc:
        keys.append(acc[iso])
    chosen[iso] = pick(keys, ["self", "sub10", "mapq"])
chosen["IVM-t1"] = pick(["SRR7910035", "ivm"], ["self", "sub10", "mapq", "sub"])
for k, v in chosen.items():
    print("bam", k, "->", (v[0].replace(root, ""), round(v[1] / 1e9, 1)) if v else "NOT FOUND")
gff = None
for d, dirs, files in os.walk(root):
    for f in files:
        if f.endswith((".gff", ".gff3", ".gff.gz", ".gff3.gz")) and "000002445" in os.path.join(d, f):
            p = os.path.join(d, f)
            if gff is None or os.path.getsize(p) > os.path.getsize(gff):
                gff = p
print("gff:", gff.replace(root, "") if gff else "NOT FOUND")
coords = {}
if gff:
    op = gzip.open if gff.endswith(".gz") else open
    with op(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 9 or t[2] != "gene":
                continue
            a = t[8].lower()
            for l in loci:
                if l in coords:
                    continue
                if re.search("(?<![0-9a-z.])" + re.escape(l.lower()) + "(?![0-9])", a):
                    coords[l] = (t[0], int(t[3]), int(t[4]))
print("loci with coordinates:", len(coords), "missing:", [l for l in loci if l not in coords])
def breadth(bam, c, s, e):
    r = subprocess.run([SAM, "depth", "-a", "-r", c + ":" + str(s) + "-" + str(e), bam], capture_output=True, text=True)
    lines = [x for x in r.stdout.split("\n") if x]
    if not lines:
        return None
    return sum(1 for x in lines if int(x.split("\t")[2]) >= 1) / len(lines)
res = {}
names = isolates + ["IVM-t1"]
for iso in names:
    if not chosen.get(iso):
        continue
    for l in loci:
        if l in coords:
            c, s, e = coords[l]
            res[(iso, l)] = breadth(chosen[iso][0], c, s, e)
out = rep + "breadth_20loci_16isolates.tsv"
with open(out, "w") as fh:
    fh.write("isolate\tlocus\tbreadth\n")
    for (iso, l), v in res.items():
        fh.write(iso + "\t" + l + "\t" + ("NA" if v is None else str(round(v, 3))) + "\n")
print("written:", out.replace(root, ""), "rows:", len(res))
print("--- IVM-t1 breadth per locus")
print("; ".join(l + "=" + ("NA" if res.get(("IVM-t1", l)) is None else str(round(res[("IVM-t1", l)], 2))) for l in loci))
print("--- mean breadth over the 20 loci per isolate (15 others)")
means = {}
for iso in isolates:
    v = [res[(iso, l)] for l in loci if res.get((iso, l)) is not None]
    if v:
        means[iso] = sum(v) / len(v)
if means:
    lo = min(means, key=means.get)
    hi = max(means, key=means.get)
    print("lowest", lo, round(means[lo], 2), "; highest", hi, round(means[hi], 2))
print("--- minimum breadth of the six loci across the 15 isolates")
sixfound = [l for l in loci if l.lower() in [x.lower() for x in six]]
v = [res[(iso, l)] for iso in isolates for l in sixfound if res.get((iso, l)) is not None]
print("loci used:", sixfound, "; minimum:", round(min(v), 3) if v else "NA")
print("--- Tb927.3.5700 isolates with breadth below 0.1 (of 15):", sum(1 for iso in isolates if res.get((iso, "Tb927.3.5700")) is not None and res[(iso, "Tb927.3.5700")] < 0.1))
print("--- loci with breadth below 0.1 in all four evansi isolates, and number of the other 11 isolates also below 0.1")
for l in loci:
    ev = [res.get((iso, l)) for iso in evansi]
    if all(x is not None and x < 0.1 for x in ev):
        oth = sum(1 for iso in isolates if iso not in evansi and res.get((iso, l)) is not None and res[(iso, l)] < 0.1)
        print(l, "other isolates below 0.1:", oth)
