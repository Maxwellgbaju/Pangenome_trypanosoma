import os, re, gzip, csv, subprocess
SAM = "/home/msabms/my_conda/envs/cactus_env/bin/samtools"
root = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/"
base = root + "Reanalysis_PNTD/"
rep = base + "16_replication_isolates/"
six = ["tb927.7.7470", "tb927.7.7490", "tb927.7.7510", "tb927.7.7520", "tb927.7.7530", "tb927.8.480"]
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
short = {}
prot = {}
for l in loci:
    parts = l.split("|")
    short[l] = parts[-1]
    prot[l] = parts[1] if len(parts) > 2 else ""
bams = []
for d, dirs, files in os.walk(base):
    for f in files:
        if f.endswith(".bam"):
            p = os.path.join(d, f)
            bams.append((p, os.path.getsize(p)))
print("isolates:", isolates)
print("all bam names:", sorted(set(os.path.basename(p) for p, s in bams)))
def pick(iso):
    k = norm(iso)
    exact = [(p, s) for p, s in bams if norm(os.path.basename(p)[:-4]) == k]
    if exact:
        return max(exact, key=lambda x: x[1])
    sub = [(p, s) for p, s in bams if k in norm(os.path.basename(p)) and "self" not in p.lower() and "sub10" not in p.lower()]
    if len(sub) >= 1 and iso != "OVI":
        return max(sub, key=lambda x: x[1])
    return None
chosen = {}
for iso in isolates:
    chosen[iso] = pick(iso)
chosen["IVM-t1"] = (base + "06_gene_loss_validation/ivm_t1_vs_TREU927.sorted.bam", 1)
for k, v in chosen.items():
    print("bam", k, "->", v[0].replace(root, "") if v else "NOT FOUND")
gff = root + "T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/genomic.gff"
coords = {}
cds = {}
with open(gff) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        if len(t) < 9:
            continue
        a = t[8]
        if t[2] == "gene":
            for l in loci:
                if l in coords:
                    continue
                if re.search("(?<![0-9A-Za-z.])" + re.escape(short[l]) + "(?![0-9])", a):
                    coords[l] = (t[0], int(t[3]), int(t[4]), "gene")
        elif t[2] == "CDS":
            m = re.search("protein_id=([^;]+)", a)
            if m:
                c = cds.get(m.group(1))
                s = int(t[3])
                e = int(t[4])
                if c is None:
                    cds[m.group(1)] = (t[0], s, e)
                else:
                    cds[m.group(1)] = (c[0], min(c[1], s), max(c[2], e))
for l in loci:
    if l not in coords and prot[l] in cds:
        c = cds[prot[l]]
        coords[l] = (c[0], c[1], c[2], "cds")
print("loci with coordinates:", len(coords), "of", len(loci), "; via cds fallback:", [short[l] for l in loci if l in coords and coords[l][3] == "cds"], "; missing:", [short[l] for l in loci if l not in coords])
def breadth(bam, c, s, e):
    r = subprocess.run([SAM, "depth", "-a", "-r", c + ":" + str(s) + "-" + str(e), bam], capture_output=True, text=True)
    lines = [x for x in r.stdout.split("\n") if x]
    if not lines:
        return None
    return sum(1 for x in lines if int(x.split("\t")[2]) >= 1) / len(lines)
res = {}
for iso in isolates + ["IVM-t1"]:
    if not chosen.get(iso):
        continue
    for l in loci:
        if l in coords:
            c, s, e, how = coords[l]
            res[(iso, l)] = breadth(chosen[iso][0], c, s, e)
out = rep + "breadth_20loci_16isolates.tsv"
with open(out, "w") as fh:
    fh.write("isolate\tlocus\tbreadth\n")
    for (iso, l), v in res.items():
        fh.write(iso + "\t" + short[l] + "\t" + ("NA" if v is None else str(round(v, 3))) + "\n")
print("written:", out.replace(root, ""), "rows:", len(res))
print("--- IVM-t1 breadth per locus")
print("; ".join(short[l] + "=" + ("NA" if res.get(("IVM-t1", l)) is None else str(round(res[("IVM-t1", l)], 2))) for l in loci))
print("--- mean breadth over the 20 loci per isolate (15 others)")
means = {}
for iso in isolates:
    v = [res[(iso, l)] for l in loci if res.get((iso, l)) is not None]
    if v:
        means[iso] = sum(v) / len(v)
for iso in sorted(means, key=means.get):
    print(iso, round(means[iso], 2))
sixl = [l for l in loci if short[l].lower() in six]
v = [res[(iso, l)] for iso in isolates for l in sixl if res.get((iso, l)) is not None]
print("--- minimum breadth of the six loci across the 15 isolates:", round(min(v), 3) if v else "NA", "; loci used:", len(sixl))
t = [l for l in loci if short[l] == "Tb927.3.5700"]
if t:
    print("--- Tb927.3.5700 isolates with breadth below 0.1 (of 15):", sum(1 for iso in isolates if res.get((iso, t[0])) is not None and res[(iso, t[0])] < 0.1))
ev = [iso for iso in isolates if "evansi" in iso.lower()]
print("--- evansi isolates:", ev)
for l in loci:
    x = [res.get((iso, l)) for iso in ev]
    if x and all(y is not None and y < 0.1 for y in x):
        oth = sum(1 for iso in isolates if iso not in ev and res.get((iso, l)) is not None and res[(iso, l)] < 0.1)
        print("below 0.1 in all four evansi:", short[l], "; other isolates below 0.1 (of 11):", oth)
