import os, re, glob, subprocess, collections, random
BASE = os.environ["BASE"]; G = BASE + "/01_genomes_annotations"
def sh(c, t=600):
    try: return subprocess.run("timeout %d %s" % (t, c), shell=True, capture_output=True, text=True, timeout=t + 5).stdout.strip()
    except Exception: return ""
bam = sh("find %s -maxdepth 3 -name ivm_t1_vs_TREU927.sorted.bam | head -1" % BASE, 90).split("\n")[0]
L = {}; h = None
for l in open(G + "/TREU927/TREU927.fna"):
    if l[0] == ">": h = l[1:].split()[0]; L[h] = 0
    else: L[h] += len(l.strip())
tab = [l.rstrip("\n").split("\t") for l in open(BASE + "/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]; ix = {k: i for i, k in enumerate(tab[0])}
rows = [r for r in tab[1:] if r[ix["chrom"]] in L]; dele = [r for r in rows if r[ix["classification"]] == "TRUE_DELETION"]
random.seed(7); ctrl = random.sample([r for r in rows if r[ix["classification"]] not in ("TRUE_DELETION", "PARTIAL_DISRUPTION") and r[ix["chrom"]] in L], 20)
TEL = re.compile(r"(TTAGGG){3,}|(CCCTAA){3,}")
def screen(r):
    c = r[ix["chrom"]]; s = int(float(r[ix["gene_start"]])); e = int(float(r[ix["gene_end"]])); a, b = max(1, s - 10000), min(L[c], e + 10000)
    cnt = collections.Counter(); n = 0
    for l in sh("samtools view -F 0x100 %s %s:%d-%d" % (bam, c, a, b)).split("\n"):
        f = l.split("\t")
        if len(f) < 10: continue
        pos = int(f[3]); ops = re.findall(r"(\d+)([MIDNSHP=X])", f[5])
        if not ops: continue
        rl = sum(int(x) for x, o in ops if o in "MDN=X"); n += 1
        if ops[0][1] == "S" and int(ops[0][0]) >= 24 and TEL.search(f[9][:int(ops[0][0])]): cnt[("L", pos)] += 1
        if ops[-1][1] == "S" and int(ops[-1][0]) >= 24 and TEL.search(f[9][-int(ops[-1][0]):]): cnt[("R", pos + rl - 1)] += 1
    best = cnt.most_common(1)[0] if cnt else None
    d = min(s, L[c] - e)
    return "%-16s %-12s dist_to_chrom_end %8d | telomere-clipped reads: %s" % (r[ix["locus_name"]].split("|")[-1][:16], c, d, ("%d at %s:%d (%s)" % (best[1], c, best[0][1], best[0][0])) if best and best[1] >= 5 else "none (max %d)" % (best[1] if best else 0))
print("== [T] telomere-repeat soft-clips within 10 kb of each of the 20 depth-supported deletions")
for r in dele: print("  " + screen(r), flush=True)
print("\n== [T-control] same screen on 20 random loci with normal depth")
for r in ctrl: print("  " + screen(r), flush=True)
print("\ndone")
