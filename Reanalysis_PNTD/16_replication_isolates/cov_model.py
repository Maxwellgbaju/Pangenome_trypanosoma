import os,re,csv,glob,collections
import numpy as np
P=os.environ.get("CM_P","/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/")
R=P+"Reanalysis_PNTD/"
MAT=os.environ.get("CM_MAT",R+"16_replication_isolates/allgene_absence_matrix.tsv")
FA=os.environ.get("CM_FA") or sorted(glob.glob(P+"T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/*.fna"))[0]
REP=os.environ.get("CM_REP",R+"08_rhs_dde_spatial/mobile_elements_genomewide.bed")
NPERM=int(os.environ.get("CM_NPERM","5000")); rng=np.random.default_rng(20261209)
seq={};cur=None
for l in open(FA):
    if l[0]==">": cur=l[1:].split()[0]; seq[cur]=[]
    else: seq[cur].append(l.strip().upper())
seq={k:"".join(v) for k,v in seq.items()}
rep={k:np.zeros(len(v),bool) for k,v in seq.items()}
for l in open(REP):
    c=l.split("\t")
    if len(c)>2 and c[0] in rep: rep[c[0]][int(c[1]):int(c[2])]=True
rows=list(csv.reader(open(MAT),delimiter="\t"))[1:]
G=[]
for r in rows:
    ch=r[1]; s=int(r[2]); e=int(r[3]); n=int(r[4])
    if not ch.startswith("NC_") or len(seq.get(ch,""))<1e6: continue
    sq=seq[ch][s-1:e]
    if not sq: continue
    gc=(sq.count("G")+sq.count("C"))/len(sq)
    G.append((ch,s,e,n,np.log10(e-s+1),gc,rep[ch][s-1:e].mean(),min(s,len(seq[ch])-e)))
G.sort(key=lambda x:(x[0],x[1]))
ch=np.array([g[0] for g in G]); var=np.array([1<=g[3]<=14 for g in G],float)
Lg=np.array([g[4] for g in G]); GC=np.array([g[5] for g in G]); RP=np.array([g[6] for g in G]); dist=np.array([g[7] for g in G])
z=lambda v:(v-v.mean())/v.std()
print(f"genes on the 10 nuclear chromosomes: {len(G)} | variable (absent in 1 to 14 isolates): {int(var.sum())}")
print(f"covariate means: log10 length {Lg.mean():.2f}, GC {GC.mean():.3f}, repeat fraction {RP.mean():.3f}")
def fit(X,y,it=25):
    b=np.zeros(X.shape[1])
    for _ in range(it):
        eta=np.clip(X@b,-30,30); p=1/(1+np.exp(-eta)); W=p*(1-p)+1e-9
        H=X.T@(X*W[:,None]); step=np.linalg.solve(H,X.T@(y-p)); b=b+step
        if np.abs(step).max()<1e-8: break
    return b,np.linalg.inv(X.T@(X*W[:,None]))
idx=[np.where(ch==c)[0] for c in sorted(set(ch))]
def shifted(y):
    o=y.copy()
    for ix in idx: o[ix]=np.roll(y[ix],int(rng.integers(1,len(ix))))
    return o
def model(label,near,covs):
    X=np.column_stack([np.ones(len(var)),near]+covs)
    b,V=fit(X,var); se=np.sqrt(V[1,1]); orr=np.exp(b[1]); lo,hi=np.exp(b[1]-1.96*se),np.exp(b[1]+1.96*se)
    k=0
    for _ in range(NPERM):
        bp,_=fit(X,shifted(var)); k+= bp[1]>=b[1]
    print(f"  {label}: OR {orr:.2f} (95% CI {lo:.2f} to {hi:.2f}), circular-shift p = {(k+1)/(NPERM+1):.4f}",flush=True)
for d in (100000,250000):
    near=(dist<=d).astype(float)
    print(f"within {d//1000} kb of a chromosome end ({int(near.sum())} genes, {int(var[near==1].sum())} variable):",flush=True)
    model("unadjusted",near,[])
    model("adjusted for gene length, GC content and repeat content",near,[z(Lg),z(GC),z(RP)])
    model("adjusted for the same plus squared terms",near,[z(Lg),z(GC),z(RP),z(Lg)**2,z(GC)**2,z(RP)**2])
