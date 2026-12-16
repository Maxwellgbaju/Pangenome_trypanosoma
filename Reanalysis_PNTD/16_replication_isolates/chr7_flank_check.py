import re, glob, subprocess
BASE = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD"
GFF = f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
FAA = f"{BASE}/01_genomes_annotations/TREU927/TREU927.faa"
IVM = glob.glob(f"{BASE}/01_genomes_annotations/IVM-t1/*.fna")[0]
LEFT, RIGHT, FLANK, CHRLEN = "Tb927.7.7470", "Tb927.7.7530", 8, 2205233
genes, l2p = [], {}
for line in open(GFF):
    if line.startswith("#"): continue
    c = line.rstrip("\n").split("\t")
    if len(c) < 9: continue
    lt = re.search(r"locus_tag=([^;]+)", c[8])
    if not lt: continue
    if c[2] == "gene": genes.append((c[0], int(c[3]), int(c[4]), lt.group(1)))
    elif c[2] == "CDS":
        p = re.search(r"protein_id=([^;]+)", c[8])
        if p: l2p.setdefault(lt.group(1), p.group(1))
chrom = next(g[0] for g in genes if g[3] == LEFT)
cg = sorted((g for g in genes if g[0] == chrom), key=lambda g: g[1])
iL = next(i for i, g in enumerate(cg) if g[3] == LEFT)
iR = next(i for i, g in enumerate(cg) if g[3] == RIGHT)
groups = [("left_flank", cg[max(0, iL-FLANK):iL]), ("cluster", cg[iL:iR+1]), ("right_flank", cg[iR+1:iR+1+FLANK])]
seqs, name, buf = {}, None, []
for line in open(FAA):
    if line.startswith(">"):
        if name: seqs[name] = "".join(buf)
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
if name: seqs[name] = "".join(buf)
with open("chr7_region.faa", "w") as o:
    for grp, gl in groups:
        for g in gl:
            if g[3] in l2p: o.write(f">{g[3]}\n{seqs[l2p[g[3]]]}\n")
out = subprocess.run(f"miniprot -t8 --gff {IVM} chr7_region.faa", shell=True, capture_output=True, text=True).stdout
best = {}
for line in out.splitlines():
    c = line.split("\t")
    if len(c) > 8 and c[2] == "mRNA":
        idn = float(re.search(r"Identity=([0-9.]+)", c[8]).group(1)); t = re.search(r"Target=(\S+)", c[8]).group(1)
        if t not in best or idn > best[t][0]: best[t] = (idn, c[0], int(c[3]))
print("group\tlocus\tTREU927_start\tbest_IVM_hit\tidentity")
for grp, gl in groups:
    for g in gl:
        if g[3] not in l2p: continue
        b = best.get(g[3])
        print(f"{grp}\t{g[3]}\t{g[1]}\t" + (f"{b[1]}:{b[2]}\t{b[0]:.3f}" if b else "no_hit\t-"))
print(f"\nLast annotated gene on {chrom}: {cg[-1][3]}, ends {CHRLEN - cg[-1][2]} bp from the chromosome end")
