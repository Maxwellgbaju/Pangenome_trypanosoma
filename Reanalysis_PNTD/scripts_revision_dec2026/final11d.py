import os, re, glob, subprocess, hashlib
import numpy as np
BASE = os.environ["BASE"]; snp = BASE + "/13_genomewide_snp_tree"
def sh(c, t=60):
    try: return subprocess.run("timeout %d %s" % (t, c), shell=True, capture_output=True, text=True, timeout=t + 5).stdout.strip()
    except Exception: return ""
print("== [E] IQ-TREE record (command, model, sites)")
print(sh("grep -m10 -E '^Command|Input data|constant sites|Parsimony|Model of substitution|Alignment has|Best-fit|ASC' %s/core_genome_snp_tree.iqtree" % snp))
print("\n== [F] pairwise SNP differences over the core alignment")
names, seqs = [], []
for l in open(snp + "/core_snp_alignment.fasta"):
    if l[0] == ">": names.append(l[1:].strip()); seqs.append([])
    else: seqs[-1].append(l.strip())
A = np.array([list("".join(s)) for s in seqs]); n = len(names); print("  taxa:", names, "| sites:", A.shape[1])
D = np.array([[int((A[i] != A[j]).sum()) for j in range(n)] for i in range(n)])
print("  %-12s" % "" + "".join("%11s" % x[:10] for x in names))
for i in range(n): print("  %-12s" % names[i][:12] + "".join("%11d" % D[i, j] for j in range(n)))
print("  differences from TREU927 as % of sites:", {names[j][:10]: round(100 * D[names.index("TREU927"), j] / A.shape[1], 1) for j in range(n) if "TREU927" in names})
print("\n== [G] bases aligned to TREU927 per genome (sum of R lines in each paftools call file)")
for v in sorted(glob.glob(snp + "/*_variants.vcf")): print("  %-24s %s bp" % (os.path.basename(v), sh("awk '$1==\"R\"{s+=$4-$3} END{print s}' %s" % v, 120)))
print("\n== [H] 17_miniprot_audit folder and thresholds")
print(sh("ls %s/17_miniprot_audit | head -30" % BASE).replace("\n", "  "))
fl = [f for f in glob.glob(BASE + "/17_miniprot_audit/*") if f.endswith((".py", ".sh", ".sbatch")) and os.path.getsize(f) < 300000]
k = 0
for f in fl:
    for i, l in enumerate(open(f, errors="replace")):
        if re.search(r"(?i)near_end|dist|gap|flank|[0-9]{4,}\s*(#|\)|,)|THRESH|--min|\bend\b.*<", l) and k < 16: print("   %s:%d: %s" % (os.path.basename(f), i + 1, l.strip()[:170])); k += 1
print("\n== [I] minimap2 preset recovery: re-run Lister427 vs TREU927, compare with the stored PAF")
ref = sh("find %s/01_genomes_annotations -maxdepth 3 -name '*.fna' | grep -i TREU927 | head -1" % BASE, 60)
qry = sh("find %s/01_genomes_annotations -maxdepth 3 -name '*.fna' | grep -i Lister | head -1" % BASE, 60)
stored = snp + "/Lister427_vs_TREU927.paf"; md = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
if ref and qry and os.path.exists(stored) and sh("which minimap2"):
    print("  ref:", os.path.basename(ref), "| query:", os.path.basename(qry), "| stored lines:", sh("wc -l < " + stored), "| stored md5", md(stored)[:10])
    for pr in ("asm5", "asm10", "asm20"):
        o = "/tmp/mm_%s.paf" % pr; sh("minimap2 -cx %s --cs -t 8 %s %s > %s 2>/dev/null" % (pr, ref, qry, o), 900)
        if os.path.exists(o): print("  %-6s lines %s | md5 %s | identical to stored: %s | first line tags: %s" % (pr, sh("wc -l < " + o), md(o)[:10], md(o) == md(stored), " ".join(sh("head -1 " + o).split("\t")[12:16])))
else: print("  inputs or minimap2 not found:", ref, qry, sh("which minimap2"))
print("\ndone")
