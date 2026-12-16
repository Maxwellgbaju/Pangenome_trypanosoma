import os, re, shutil, subprocess, sys, math
import numpy as np
from collections import defaultdict
BASE = os.environ.get("PW_BASE", "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD")
TG = BASE + "/01_genomes_annotations/TREU927/"
FNA = TG + "TREU927.fna"
GFF = TG + "TREU927.gff"
WORK = BASE + "/div_sim_tmp"
OUT = os.environ.get("PW_OUT", BASE + "/08_rhs_dde_spatial")
FRAG = {"NT_165288.1", "NT_165287.1"}
COV = int(os.environ.get("DIV_COV", "20"))
RL = 100
T = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))
DRY = os.environ.get("DIV_DRY") == "1"
MM = shutil.which("minimap2") or "/home/msabms/my_conda/envs/cactus_env/bin/minimap2"
ST = shutil.which("samtools") or "samtools"
NEAR = 250000
SCEN = [("control_0pct", 0.0, 0.0), ("uniform_1pct", 0.01, 0.01), ("uniform_2pct", 0.02, 0.02),
        ("uniform_5pct", 0.05, 0.05), ("terminal_5pct_interior_1pct", 0.01, 0.05)]
rng = np.random.default_rng(20261216)
ACGT = np.array([65, 67, 71, 84], dtype=np.uint8)
LUT = np.full(256, 255, dtype=np.uint8)
for i, b in enumerate(ACGT): LUT[b] = i
COMP = bytes.maketrans(b"ACGTN", b"TGCAN")

def read_genome():
    g, c, parts = {}, None, []
    for line in open(FNA):
        if line.startswith(">"):
            if c: g[c] = np.frombuffer("".join(parts).upper().encode(), dtype=np.uint8).copy()
            c = line[1:].split()[0]; parts = []
        else:
            parts.append(line.strip())
    if c: g[c] = np.frombuffer("".join(parts).upper().encode(), dtype=np.uint8).copy()
    return g

def mutate(arr, r_int, r_term):
    n = len(arr)
    pos = np.arange(n)
    term = np.minimum(pos, n - 1 - pos) < NEAR
    rate = np.where(term, r_term, r_int)
    idx = np.nonzero(rng.random(n) < rate)[0]
    code = LUT[arr[idx]]
    keep = code < 4
    idx, code = idx[keep], code[keep]
    new = (code + rng.integers(1, 4, len(idx))) % 4
    out = arr.copy()
    out[idx] = ACGT[new]
    return out, len(idx)

def simulate_reads(genome, path):
    total = 0
    with open(path, "wb") as fh:
        k = 0
        for c, arr in genome.items():
            n = len(arr)
            if n < RL + 1: continue
            m = int(np.multiply(n, COV) // RL)
            s = arr.tobytes()
            st = rng.integers(0, n - RL + 1, m)
            rv = rng.random(m) < 0.5
            buf = []
            for a, r in zip(st.tolist(), rv.tolist()):
                q = s[a:a + RL]
                if r: q = q.translate(COMP)[::-1]
                buf.append(b">r" + str(k).encode() + b"\n" + q + b"\n")
                k += 1
            fh.write(b"".join(buf)); total += m
    return total

def genes_from_gff(lens):
    G = []
    for line in open(GFF):
        if line.startswith("#"): continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "gene" or p[0] in FRAG or p[0] not in lens: continue
        a = p[8]
        m = re.search(r"locus_tag=([^;]+)", a) or re.search(r"Name=([^;]+)", a) or re.search(r"ID=([^;]+)", a)
        G.append((m.group(1) if m else "NA", p[0], int(p[3]), int(p[4])))
    return G

def pct(x, y):
    return np.multiply(100.0, x) / y

def mul(x, y):
    return float(np.multiply(x, y))

def evaluate(G, depth, gmean, lens):
    rows = []
    for (gid, c, s, e), d in zip(G, depth):
        frac = (d / (e - s + 1)) / gmean
        dist = max(0, min(s, lens[c] - e))
        rows.append((gid, c, s, e, frac, frac < 0.1, dist < NEAR))
    a = sum(1 for r in rows if r[5] and r[6]); n1 = sum(1 for r in rows if r[6])
    b = sum(1 for r in rows if r[5] and not r[6]); n2 = sum(1 for r in rows if not r[6])
    c_, d_ = n1 - a, n2 - b
    corr = 0.5 if min(a, b, c_, d_) == 0 else 0.0
    orr = mul(a + corr, d_ + corr) / mul(b + corr, c_ + corr)
    se = math.sqrt(1 / (a + corr) + 1 / (b + corr) + 1 / (c_ + corr) + 1 / (d_ + corr))
    return rows, a, n1, b, n2, orr, math.exp(math.log(orr) - mul(1.96, se)), math.exp(math.log(orr) + mul(1.96, se))

def run(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        print("COMMAND FAILED:", cmd[:120]); print(r.stderr[-400:]); sys.exit(1)
    return r.stdout

if __name__ == "__main__":
    os.makedirs(WORK, exist_ok=True)
    genome = read_genome()
    lens = {c: len(a) for c, a in genome.items()}
    G = genes_from_gff(lens)
    print("contigs %d | genes evaluated (chromosome fragments excluded) %d | coverage %dx, read length %d" % (len(genome), len(G), COV, RL), flush=True)
    only = os.environ.get("DIV_ONLY")
    gbed = WORK + "/genes.bed"
    with open(gbed, "w") as f:
        for gid, c, s, e in G: f.write("%s\t%d\t%d\t%s\n" % (c, s - 1, e, gid))
    cbed = WORK + "/contigs.bed"
    with open(cbed, "w") as f:
        for c, n in lens.items(): f.write("%s\t0\t%d\n" % (c, n))
    summ = open(OUT + "/divergence_sim_summary.tsv", "w")
    summ.write("scenario\tmutated_fraction\tabsent_genes\tabsent_pct\tnear_absent\tnear_total\tfar_absent\tfar_total\todds_ratio\tor_low\tor_high\n")
    det = open(OUT + "/divergence_sim_absent_genes.tsv", "w")
    det.write("scenario\tgene\tchrom\tstart\tend\tdepth_fraction\n")
    print("\nscenario                        mutated  absent(<0.1)  near 250 kb      far            odds ratio (95% CI)", flush=True)
    for name, ri, rt in SCEN:
        if only and name not in only.split(","): continue
        mut, nmut = {}, 0
        for c, a in genome.items():
            mut[c], k = mutate(a, ri, rt); nmut += k
        tot = sum(lens.values())
        rd = WORK + "/reads_" + name + ".fa"
        nreads = simulate_reads(mut, rd)
        if DRY:
            print("%-30s %6.3f%%  reads %d (DRY RUN: mapping skipped)" % (name, pct(nmut, tot), nreads)); os.remove(rd); continue
        bam = WORK + "/sim_" + name + ".bam"
        run("%s -ax sr -t %d %s %s 2>/dev/null | %s sort -@ 4 -o %s -" % (MM, T, FNA, rd, ST, bam))
        run("%s index %s" % (ST, bam))
        gm = sum(float(l.split("\t")[3]) for l in run("%s bedcov %s %s" % (ST, cbed, bam)).strip().split("\n")) / tot
        dep = [float(l.split("\t")[4]) for l in run("%s bedcov %s %s" % (ST, gbed, bam)).strip().split("\n")]
        rows, a, n1, b, n2, orr, lo, hi = evaluate(G, dep, gm, lens)
        na = a + b
        print("%-30s %6.3f%%  %5d (%4.1f%%)  %4d / %5d  %4d / %5d   %.1f (%.1f to %.1f)  [mean depth %.1fx]" % (name, pct(nmut, tot), na, pct(na, len(G)), a, n1, b, n2, orr, lo, hi, gm), flush=True)
        summ.write("%s\t%.5f\t%d\t%.2f\t%d\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\n" % (name, nmut / tot, na, pct(na, len(G)), a, n1, b, n2, orr, lo, hi))
        for r in rows:
            if r[5]: det.write("%s\t%s\t%s\t%d\t%d\t%.4f\n" % (name, r[0], r[1], r[2], r[3], r[4]))
        if not os.environ.get("DIV_KEEP"):
            for fpath in (rd, bam, bam + ".bai"):
                if os.path.exists(fpath): os.remove(fpath)
    summ.close(); det.close()
    print("\nfor comparison, the 16-isolate data: 322 variable genes of 7,554 (4.3%) on the ten nuclear chromosomes, odds ratio 5.2 within 250 kb;")
    print("mean absent genes per isolate 98.9 (pleomorphic) and 119.8 (monomorphic) of 9,314")
    print("saved:", OUT + "/divergence_sim_summary.tsv and divergence_sim_absent_genes.tsv")
