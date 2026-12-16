import os, re, glob, subprocess, hashlib
import numpy as np
BASE = os.environ["BASE"]; snp = BASE + "/13_genomewide_snp_tree"; G = BASE + "/01_genomes_annotations"
def sh(c, t=60):
    try: return subprocess.run("timeout %d %s" % (t, c), shell=True, capture_output=True, text=True, timeout=t + 5).stdout.strip()
    except Exception: return ""
print("== [J] the SNP tree itself (which branch carries 0.226?)")
print(open(snp + "/core_genome_snp_tree.treefile").read().strip()[:600])
print("\n== [K] miniprot audit table: end / gap / distance columns")
for g in ("IVM-t1", "DAL972"):
    f = BASE + "/17_miniprot_audit/%s_audit.tsv" % g; L = [l.rstrip("\n").split("\t") for l in open(f)]; h = L[0]; rows = L[1:]
    print("  %s: %d rows | columns: %s" % (g, len(rows), ", ".join(h)[:400]))
    for j, c in enumerate(h):
        if re.search(r"(?i)end|gap|dist|near|edge", c):
            vals = [r[j] for r in rows if len(r) > j]
            try: x = np.array([float(v) for v in vals if v not in ("", "NA", "None")]); print("    %-22s numeric: min %g median %g max %g" % (c, x.min(), np.median(x), x.max()))
            except Exception: print("    %-22s values: %s" % (c, dict(zip(*np.unique(vals, return_counts=True)))))
print("\n== [L] why OVI aligns over only 9.9 Mb: PAF records and the paftools.js call length / mapq filters")
for g in ("OVI", "IVM-t1"):
    p = snp + "/%s_vs_TREU927.paf" % g; R = [l.split("\t") for l in open(p) if l.count("\t") > 10]
    rt = float(sh("awk '$1==\"R\"{s+=$4-$3} END{print s}' %s/%s_variants.vcf" % (snp, g), 120) or 0)
    q = {}; [q.setdefault(r[0], int(r[1])) for r in R]
    print("  %s: %d alignment records, %d query contigs in the PAF (%.1f Mb), R-line total %.2f Mb" % (g, len(R), len(q), sum(q.values()) / 1e6, rt / 1e6))
    for qq in (0, 5, 20, 60):
        print("    mapq>=%-2d ref span (Mb) for alignment length >= 1k / 10k / 50k / 100k: %s" % (qq, " / ".join("%.2f" % (sum(int(r[8]) - int(r[7]) for r in R if int(r[10]) >= L and int(r[11]) >= qq) / 1e6) for L in (1000, 10000, 50000, 100000))))
print("\n== [M] minimap2 preset recovery on whichever genome FASTA is found")
print("  genome folders:", sh("ls %s" % G).replace("\n", "  "))
ref = sh("ls %s/TREU927/*.fna | head -1" % G); mm = sh("which minimap2"); done = False
for g in ("Lister427", "DAL972", "IVM-t1", "EATRO1125", "OVI"):
    qf = sh("find %s -maxdepth 2 -iname '*%s*' \\( -name '*.fna' -o -name '*.fa' -o -name '*.fasta' -o -name '*.fna.gz' -o -name '*.fa.gz' \\) | head -1" % (G, g), 60)
    stored = snp + "/%s_vs_TREU927.paf" % g
    print("  %-10s fasta: %s" % (g, qf or "not found"))
    if qf and not done and os.path.exists(stored) and mm:
        done = True; md = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
        print("  using", g, "| stored lines", sh("wc -l < " + stored), "md5", md(stored)[:10])
        for pr in ("asm5", "asm10", "asm20"):
            o = "/tmp/mm_%s.paf" % pr; sh("minimap2 -cx %s --cs -t 8 %s %s > %s 2>/dev/null" % (pr, ref, qf, o), 900)
            if os.path.exists(o): print("  %-6s lines %s | identical to stored: %s | first-line tags: %s" % (pr, sh("wc -l < " + o), md(o) == md(stored), " ".join(sh("head -1 " + o).split("\t")[12:16])))
print("\ndone")
