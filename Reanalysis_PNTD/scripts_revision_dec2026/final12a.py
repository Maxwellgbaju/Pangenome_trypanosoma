import os, re, glob, subprocess, collections
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
BASE = os.environ["BASE"]; G = BASE + "/01_genomes_annotations"; CHR = "NC_007280.1"
def sh(c, t=300):
    try: return subprocess.run("timeout %d %s" % (t, c), shell=True, capture_output=True, text=True, timeout=t + 5).stdout.strip()
    except Exception: return ""
print("== [P] pseudogene overlay: IVM-t1 annotation class of each miniprot hit, by candidate class")
d = pd.read_csv(BASE + "/17_miniprot_audit/IVM-t1_audit.tsv", sep="\t"); h = d[~d["miniprot"].astype(str).str.upper().str.contains("NO_HIT")]
print("  annotation values:", h["annotation"].value_counts().to_dict())
tab = pd.crosstab(h["class"], h["annotation"]); print(tab.to_string())
psd = [c for c in tab.columns if "pseudo" in str(c).lower()]
if psd:
    p = psd[0]; frac = (tab[p] / tab.sum(axis=1)).round(3); print("  pseudogene fraction by class:", frac.to_dict())
    bgrow = tab.loc["BACKGROUND"]; 
    for cl in ("TRUE_DELETION", "PARTIAL_DISRUPTION", "PRESENT"):
        if cl in tab.index:
            a = [[int(tab.loc[cl, p]), int(tab.loc[cl].sum() - tab.loc[cl, p])], [int(bgrow[p]), int(bgrow.sum() - bgrow[p])]]
            print("  %-19s pseudogene %d of %d vs background %d of %d | Fisher p = %.3g" % (cl, a[0][0], sum(a[0]), a[1][0], sum(a[1]), fisher_exact(a)[1]))
t = d[d["class"] == "TRUE_DELETION"][["query", "miniprot", "identity", "qcov", "annotation"]]; print("  the 20 depth-supported deletions:"); print(t.to_string(index=False))

print("\n== [B] chromosome 7 breakpoints: soft-clipped reads in ivm_t1_vs_TREU927.sorted.bam")
bam = sh("find %s -maxdepth 3 -name ivm_t1_vs_TREU927.sorted.bam | head -1" % BASE, 90).split("\n")[0]
def clips(region):
    out = []
    for l in sh("samtools view -F 0x100 %s %s" % (bam, region), 600).split("\n"):
        f = l.split("\t")
        if len(f) < 10: continue
        pos = int(f[3]); cg = f[5]; seq = f[9]; ops = re.findall(r"(\d+)([MIDNSHP=X])", cg)
        if not ops: continue
        rl = sum(int(n) for n, o in ops if o in "MDN=X")
        if ops[0][1] == "S" and int(ops[0][0]) >= 20: out.append(("L", pos, seq[:int(ops[0][0])]))
        if ops[-1][1] == "S" and int(ops[-1][0]) >= 20: out.append(("R", pos + rl - 1, seq[-int(ops[-1][0]):]))
    return out
def cons(seqs, rev=False):
    L = max(len(s) for s in seqs); out = ""
    for i in range(L):
        c = collections.Counter(s[i] for s in seqs if len(s) > i) if not rev else collections.Counter(s[-1 - i] for s in seqs if len(s) > i)
        b, n = c.most_common(1)[0]
        if n < 0.6 * sum(c.values()) or sum(c.values()) < 3: break
        out += b
    return out[::-1] if rev else out
res = {}
for nm, reg in (("left edge of the low-depth region", CHR + ":2140000-2152000"), ("right side, 7530 to chromosome end", CHR + ":2185000-2205233")):
    C = clips(reg); cnt = collections.Counter((s, p) for s, p, q in C)
    print("  %s: %d clipped reads (>=20 bp); top clip positions (side, position, reads): %s" % (nm, len(C), [(s, p, n) for (s, p), n in cnt.most_common(5)]))
    if cnt:
        (s, p), n = cnt.most_common(1)[0]; seqs = [q for ss, pp, q in C if ss == s and pp == p]
        c = cons(seqs, rev=(s == "L")); res[nm] = (s, p, n, c); print("    main breakpoint: %s:%d clipped on the %s side by %d reads; consensus of clipped sequence (%d bp): %s" % (CHR, p, "right" if s == "R" else "left", n, len(c), c[:90]))
print("\n== [B2] where does the clipped sequence match? (blastn-short against TREU927 and IVM-t1)")
if sh("which blastn"):
    gff = (glob.glob(G + "/TREU927/*.gff*") or [""])[0]; genes = []
    if gff:
        for l in open(gff):
            f = l.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "gene": genes.append((f[0], int(f[3]), int(f[4]), (re.search(r"ID=([^;]+)", f[8]) or [0, "?"])[1], (re.search(r"description=([^;]+)", f[8]) or [0, ""])[1][:40]))
    def gene_at(c, s, e):
        return ";".join("%s %s" % (x[3], x[4]) for x in genes if x[0] == c and x[1] <= e and x[2] >= s)[:90]
    for nm, (s, p, n, c) in res.items():
        if len(c) < 20: print("  %s: consensus only %d bp, too short" % (nm, len(c))); continue
        open("/tmp/clip.fa", "w").write(">clip\n%s\n" % c)
        for g, fa in (("TREU927", G + "/TREU927/TREU927.fna"), ("IVM-t1", G + "/IVM-t1/IVM-t1.fna")):
            o = sh("blastn -task blastn-short -query /tmp/clip.fa -subject %s -outfmt '6 sseqid sstart send pident length' -max_target_seqs 50 2>/dev/null | sort -k5,5nr | head -6" % fa, 400)
            print("  %s clip vs %s (best hits: contig, start, end, identity %%, length):" % (nm, g)); [print("     ", x + ("  | " + gene_at(*(x.split("\t")[0], min(int(x.split("\t")[1]), int(x.split("\t")[2])), max(int(x.split("\t")[1]), int(x.split("\t")[2])))) if g == "TREU927" else "")) for x in o.split("\n") if x]
        ref = "".join(l.strip() for l in sh("samtools faidx %s/TREU927/TREU927.fna %s:%d-%d" % (G, CHR, p - 100, p + 100), 60).split("\n")[1:])
        open("/tmp/win.fa", "w").write(">win\n%s\n" % ref)
        o = sh("blastn -task blastn -query /tmp/win.fa -subject %s/TREU927/TREU927.fna -outfmt '6 sseqid sstart send pident length' -max_target_seqs 50 2>/dev/null | awk '$5>=90 && $4>=90'" % G, 400)
        print("  %s: 201 bp of reference around the breakpoint has %d other >=90%% identity copies in TREU927: %s" % (nm, max(0, len(o.split("\n")) - 1 if o else 0), [x.split("\t")[0] + ":" + x.split("\t")[1] for x in o.split("\n")[:6] if x]))
else: print("  blastn not found; send the clip consensus above and I will search it another way")
print("\ndone")
