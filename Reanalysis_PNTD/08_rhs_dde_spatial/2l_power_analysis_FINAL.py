#!/usr/bin/env python3
import os,random
from collections import defaultdict
BASE=os.environ.get("PW_BASE","/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD")
OUTDIR=os.environ.get("PW_OUT",f"{BASE}/08_rhs_dde_spatial")
MOBILE_BED=f"{BASE}/08_rhs_dde_spatial/mobile_elements_genomewide.bed"
IVM_POISSON_TSV=f"{BASE}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv"
TREU_GFF=f"{BASE}/01_genomes_annotations/TREU927/TREU927.gff"
CHR11_FRAGMENTS={"NT_165288.1","NT_165287.1"}
N_NULL_DRAWS=int(os.environ.get("PW_NULL","10000")); N_POWER_SIMS=int(os.environ.get("PW_SIMS","10000")); ALPHA=0.05
random.seed(20261209)
chrom_lengths={}
with open(f"{BASE}/01_genomes_annotations/TREU927/TREU927.fna") as f:
    chrom,length=None,0
    for line in f:
        if line.startswith(">"):
            if chrom: chrom_lengths[chrom]=length
            chrom=line[1:].split()[0]; length=0
        else: length+=len(line.strip())
    if chrom: chrom_lengths[chrom]=length
def rel_bin(chrom,pos,n_bins=10):
    if chrom in CHR11_FRAGMENTS: return None
    L=chrom_lengths.get(chrom)
    if not L: return None
    rel=min(pos,L-pos)/(L/2)
    return min(int(rel*n_bins),n_bins-1)
gene_pool_by_bin=defaultdict(lambda: defaultdict(list))
with open(TREU_GFF) as f:
    for line in f:
        if line.startswith("#"): continue
        cols=line.rstrip("\n").split("\t")
        if len(cols)<9 or cols[2]!="gene": continue
        b=rel_bin(cols[0],int(cols[3]))
        if b is not None: gene_pool_by_bin[b][cols[0]].append(int(cols[3]))
mobile_entries=[]
with open(MOBILE_BED) as f:
    for line in f:
        cols=line.strip().split("\t")
        if cols[0] in CHR11_FRAGMENTS: continue
        pos=(int(cols[1])+int(cols[2]))//2
        b=rel_bin(cols[0],pos)
        if b is not None: mobile_entries.append((cols[0],pos,b))
target_by_chrom=defaultdict(list)
with open(IVM_POISSON_TSV) as f:
    next(f)
    for line in f:
        parts=line.strip().split("\t")
        if parts[9]=="TRUE_DELETION": target_by_chrom[parts[1]].append((int(parts[2])+int(parts[3]))//2)
def nearest_dist(entries,target_map):
    d=[]
    for chrom,pos,_ in entries:
        pool=target_map.get(chrom,[])
        if pool: d.append(min(abs(pos-p) for p in pool))
    return d
def one_null_draw():
    perm=[]
    for chrom,pos,b in mobile_entries:
        pool=gene_pool_by_bin[b].get(chrom,[])
        if pool: perm.append((chrom,random.choice(pool),b))
    d=nearest_dist(perm,target_by_chrom)
    return sum(d)/len(d) if d else None
n_targets=sum(len(v) for v in target_by_chrom.values())
print(f"Fixed target set size (n): {n_targets} | mobile elements (chr11 fragments excluded): {len(mobile_entries)}",flush=True)
null_draws=sorted(v for v in (one_null_draw() for _ in range(N_NULL_DRAWS)) if v is not None)
critical=null_draws[int(ALPHA*len(null_draws))]; null_mean=sum(null_draws)/len(null_draws)
obs=nearest_dist(mobile_entries,target_by_chrom); obs_mean=sum(obs)/len(obs); obs_ratio=obs_mean/null_mean
print(f"Null draws: {len(null_draws)} | null mean {null_mean:,.0f} bp | critical value (alpha=0.05, one-tailed) {critical:,.0f} bp")
print(f"Observed mean distance {obs_mean:,.0f} bp | ratio {obs_ratio:.3f} | p = {sum(1 for x in null_draws if x<=obs_mean)/len(null_draws):.4f}")
ratios=sorted(set([0.50,0.60,0.70,0.75]+[round(0.80+0.01*i,2) for i in range(21)]+[round(obs_ratio,3)]))
res=[]
for r in ratios:
    sim=[random.choice(null_draws)*r for _ in range(N_POWER_SIMS)]
    res.append((r,sum(sim)/len(sim),sum(1 for x in sim if x<=critical)/N_POWER_SIMS))
mde=None
for (r1,_,p1),(r2,_,p2) in zip(res,res[1:]):
    if p1<0.80<=p2: mde=r2-(p2-0.80)/(p2-p1)*(r2-r1); break
if mde is None:
    for (r1,_,p1),(r2,_,p2) in zip(res,res[1:]):
        if p1>=0.80>p2: mde=r1+(p1-0.80)/(p1-p2)*(r2-r1); break
pw_obs=[p for r,_,p in res if r==round(obs_ratio,3)][0]
print("true_ratio  power"); [print(f"{r:<10}  {p:.3f}") for r,_,p in res if r in (0.5,0.6,0.7,0.75,0.8,0.85,0.9,0.95,1.0) or r==round(obs_ratio,3)]
print(f"Minimum detectable ratio at 80% power: {mde:.3f}" if mde else "80% power not reached")
print(f"Power at the observed ratio ({obs_ratio:.3f}): {pw_obs:.3f}")
with open(f"{OUTDIR}/power_analysis_results_EXCLUDING_chr11frag.tsv","w") as f:
    f.write("true_ratio\tsimulated_h1_mean_bp\tpower\n")
    for r,m,p in res: f.write(f"{r}\t{m:.1f}\t{p}\n")
    f.write(f"#observed_ratio\t{obs_ratio:.4f}\t{pw_obs}\n#minimum_detectable_ratio\t{mde}\t0.80\n#null_mean_bp\t{null_mean:.1f}\t#critical_bp\t{critical:.1f}\n")
print(f"Saved to: {OUTDIR}/power_analysis_results_EXCLUDING_chr11frag.tsv")
