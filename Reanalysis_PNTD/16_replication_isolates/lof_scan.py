import re,os,sys,glob,subprocess,itertools,collections
import numpy as np
from multiprocessing import Pool
P=os.environ.get("LOF_P","/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/")
R=P+"Reanalysis_PNTD/16_replication_isolates/"
SAM=os.environ.get("LOF_SAM","/home/msabms/my_conda/envs/cactus_env/bin/samtools")
GFF=os.environ.get("LOF_GFF",P+"T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/genomic.gff")
FA=os.environ.get("LOF_FA") or sorted(glob.glob(P+"T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/*.fna"))[0]
OUT=os.environ.get("LOF_OUT",R)
NPROC=int(os.environ.get("LOF_NPROC","8"))
names="MU10_evansiB MU09_evansiA RoTat1.2_evansiA STIB805_evansiA OVI Dodola943_OVItype TeApND1_OVItype BoTat Antat9013_brucei STIB247_brucei EATRO2340_rhodesiense EATRO3_rhodesiense STIB900_rhodesiense ABBA_gambiense2 STIB386_gambiense2".split()
iso={n:R+n+".bam" for n in names}
iso["IVM-t1"]=P+"Reanalysis_PNTD/06_gene_loss_validation/ivm_t1_vs_TREU927.sorted.bam"
lin={"evA":["MU09_evansiA","RoTat1.2_evansiA","STIB805_evansiA"],"evB":["MU10_evansiB","IVM-t1"],"OVItype":["OVI","Dodola943_OVItype","TeApND1_OVItype"],"BoTat":["BoTat"],
     "brucei":["Antat9013_brucei","STIB247_brucei"],"rhod":["EATRO2340_rhodesiense","EATRO3_rhodesiense","STIB900_rhodesiense"],"gamb2":["ABBA_gambiense2","STIB386_gambiense2"]}
MONO4=["evA","evB","OVItype","BoTat"]; LNAMES=list(lin)
COMP=str.maketrans("ACGT","TGCA"); STOPS={"TAA","TAG","TGA"}
seq={};cur=None
for l in open(FA):
    if l[0]==">": cur=l[1:].split()[0]; seq[cur]=[]
    else: seq[cur].append(l.strip().upper())
seq={k:"".join(v) for k,v in seq.items()}
gid={};gname=[];strand={};iv=collections.defaultdict(list)
for l in open(GFF):
    if l[0]=="#": continue
    c=l.rstrip("\n").split("\t")
    if len(c)<9 or c[2]!="CDS": continue
    m=re.search(r"locus_tag=([^;]+)",c[8]) or re.search(r"Parent=([^;]+)",c[8])
    k=m.group(1)
    if k not in gid: gid[k]=len(gid); gname.append(k); strand[gid[k]]=c[6]
    iv[gid[k]].append((c[0],int(c[3]),int(c[4])))
G=len(gid)
size=collections.defaultdict(int)
for g,l in iv.items():
    for ch,s,e in l: size[ch]=max(size[ch],e+1)
arr={ch:np.full(n,-1,dtype=np.int32) for ch,n in size.items()}
cidx={ch:np.full(n,-1,dtype=np.int32) for ch,n in size.items()}
cseq={};npos=np.zeros(G,int)
for g,l in iv.items():
    l=sorted(set(l),key=lambda x:(x[0],x[1]))
    s_="";pos=[]
    for ch,s,e in l:
        s_+=seq[ch][s-1:e]; pos+=[(ch,p) for p in range(s,e+1)]
    if strand[g]=="-":
        s_=s_.translate(COMP)[::-1]; pos=pos[::-1]
    cseq[g]=s_; npos[g]=len(pos)
    for i,(ch,p) in enumerate(pos): arr[ch][p]=g; cidx[ch][p]=i
bed="/tmp/lof_cds.bed"
with open(bed,"w") as f:
    for g,l in iv.items():
        for ch,s,e in l: f.write(f"{ch}\t{s-1}\t{e}\n")
DEL=str.maketrans("","",".,")
def parse(b):
    b=re.sub(r"\^.|\$","",b)
    if not b.translate(DEL): return None,None
    L=collections.Counter(); ind=collections.Counter(); i=0; n=len(b)
    while i<n:
        ch=b[i]
        if ch in "+-":
            k=i+1
            while b[k].isdigit(): k+=1
            ln=int(b[i+1:k]); ind[(ch,ln)]+=1; i=k+ln; continue
        if ch in "ACGTacgt": L[ch.upper()]+=1
        i+=1
    return L,ind
def scan(item):
    name,bam=item
    hit=np.zeros(G,int); alts=collections.defaultdict(list); fs=np.zeros(G,bool)
    cmd=[SAM,"mpileup","-B","-q","20","-Q","20","-d","100000","-l",bed,"-f",FA,bam]
    p=subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True)
    for line in p.stdout:
        c=line.rstrip("\n").split("\t")
        if len(c)<5: continue
        d=int(c[3])
        if d<8: continue
        ch=c[0]; pos=int(c[1]); g=arr[ch][pos]
        if g<0: continue
        hit[g]+=1
        L,ind=parse(c[4])
        if L is None: continue
        if ind:
            top=max(ind.items(),key=lambda x:x[1])
            if top[1]>=0.8*d and top[0][1]%3!=0: fs[g]=True
            if sum(ind.values())>=0.5*d: continue
        ref=c[2].upper()
        for b,n in L.items():
            if b!=ref and n>=0.8*d:
                i=int(cidx[ch][pos]); alts[g].append((i,b if strand[g]=="+" else b.translate(COMP)))
    p.wait()
    sg=np.zeros(G,bool); sl=np.zeros(G,bool)
    for g,al in alts.items():
        cs=cseq[g]; nc=len(cs)//3; mut={}
        for i,b in al: mut.setdefault(i//3,list(cs[(i//3)*3:(i//3)*3+3]))[i%3]=b
        for c_,cod in mut.items():
            new="".join(cod); old=cs[c_*3:c_*3+3]
            if len(old)<3 or new==old: continue
            if new in STOPS and old not in STOPS and c_<nc-1: sg[g]=True
            if c_==0 and old=="ATG" and new!="ATG": sl[g]=True
    ana=hit>=0.8*npos
    return name,ana,(sg|sl|fs),(sg,sl,fs)
if __name__=="__main__":
    print("CDS-bearing genes:",G,flush=True)
    with Pool(NPROC) as pool: res={r[0]:r for r in pool.map(scan,iso.items())}
    names_=list(iso); ana=np.array([res[n][1] for n in names_]); lof=np.array([res[n][2]&res[n][1] for n in names_])
    print("coverage rule met per isolate (genes):",ana.sum(1).min(),"to",ana.sum(1).max())
    print("genes with a homozygous loss-of-function change per isolate:",lof.sum(1).min(),"to",lof.sum(1).max())
    print("  stop-gain / start-loss / frameshift (gene-isolate pairs):",
          int(sum((res[n][3][0]&res[n][1]).sum() for n in names_)),int(sum((res[n][3][1]&res[n][1]).sum() for n in names_)),int(sum((res[n][3][2]&res[n][1]).sum() for n in names_)))
    idx={n:i for i,n in enumerate(names_)}
    def conv(testable,label):
        sub=[i for i in range(G) if testable[i]]
        sel=np.array(sub,int)
        aff={l:np.all([lof[idx[i]][sel] for i in lin[l] if i in idx],axis=0) for l in lin}
        anyl={l:np.any([lof[idx[i]][sel] for i in lin[l] if i in idx],axis=0) for l in lin}
        counts=[]
        for mono in itertools.combinations(LNAMES,4):
            pleo=[l for l in LNAMES if l not in mono]
            na=np.sum([aff[l] for l in mono],axis=0); np_=np.sum([anyl[l] for l in pleo],axis=0)
            counts.append(int(((na>=3)&(np_==0)).sum()))
        obs=counts[list(itertools.combinations(LNAMES,4)).index(tuple(MONO4))]
        counts=np.array(counts)
        print(f"[{label}] genes tested: {len(sub)} | observed genes: {obs} | null mean {counts.mean():.2f}, max {counts.max()}, assignments >= observed: {(counts>=obs).sum()} of 35, p = {(counts>=obs).mean():.3f}")
        if obs:
            na=np.sum([aff[l] for l in MONO4],axis=0); np_=np.sum([anyl[l] for l in LNAMES if l not in MONO4],axis=0)
            print("   genes:",[gname[sel[j]] for j in np.where((na>=3)&(np_==0))[0]][:10])
    conv(ana.all(0),"analysed in all 16 isolates")
    conv(np.all([np.any([ana[idx[i]] for i in lin[l] if i in idx],axis=0) for l in lin],axis=0),"analysed in at least one isolate of every lineage")
    with open(OUT+"lof_scan_results.tsv","w") as f:
        f.write("gene\tn_isolates_analysed\tn_isolates_lof\t"+"\t".join(names_)+"\n")
        for g in range(G): f.write(gname[g]+f"\t{ana[:,g].sum()}\t{lof[:,g].sum()}\t"+"\t".join(("L" if lof[j][g] else ("." if ana[j][g] else "NA")) for j in range(len(names_)))+"\n")
    print("per-gene table written:",OUT+"lof_scan_results.tsv")
