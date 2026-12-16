import re,itertools,csv,collections,os
import numpy as np
P=os.environ.get("LOF_P","/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/")
D=os.environ.get("LOF_D",P+"Reanalysis_PNTD/16_replication_isolates/")
GFF=os.environ.get("LOF_GFF",P+"T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/genomic.gff")
rows=list(csv.reader(open(D+"lof_scan_results.tsv"),delimiter="\t")); hdr=rows[0]; rows=rows[1:]
iso=hdr[3:]; gene=[r[0] for r in rows]; M=np.array([r[3:] for r in rows])
lin={"evA":["MU09_evansiA","RoTat1.2_evansiA","STIB805_evansiA"],"evB":["MU10_evansiB","IVM-t1"],"OVItype":["OVI","Dodola943_OVItype","TeApND1_OVItype"],"BoTat":["BoTat"],
     "brucei":["Antat9013_brucei","STIB247_brucei"],"rhod":["EATRO2340_rhodesiense","EATRO3_rhodesiense","STIB900_rhodesiense"],"gamb2":["ABBA_gambiense2","STIB386_gambiense2"]}
MONO4=("evA","evB","OVItype","BoTat"); LN=list(lin); ix={n:i for i,n in enumerate(iso)}
lof=(M=="L"); test=~(M=="NA").any(1)
print("per-isolate genes with a loss-of-function change (analysed genes only):")
print("  "+", ".join(f"{n} {int(lof[:,ix[n]].sum())}" for n in iso))
prod={}
for l in open(GFF):
    if l[0]=="#": continue
    c=l.rstrip("\n").split("\t")
    if len(c)>8 and c[2]=="CDS":
        m=re.search(r"locus_tag=([^;]+)",c[8]); p=re.search(r"product=([^;]+)",c[8])
        if m and p: prod[m.group(1)]=p.group(1)
FAM=re.compile(r"variant surface|VSG|ESAG|GRESAG|expression site|retrotransposon hot|RHS|invariant surface|ISG|procyclin|trans-sialidase|adenylate cyclase|mucin|MASP|surface",re.I)
excl=np.array([bool(FAM.search(prod.get(g,""))) for g in gene])
def run(sel,label):
    s=np.where(sel)[0]
    aff={l:np.all([lof[s][:,ix[i]] for i in lin[l]],axis=0) for l in lin}
    anyl={l:np.any([lof[s][:,ix[i]] for i in lin[l]],axis=0) for l in lin}
    res={}
    for need in (3,2,4):
        cnt=[]
        for mono in itertools.combinations(LN,4):
            na=np.sum([aff[l] for l in mono],axis=0); npl=np.sum([anyl[l] for l in LN if l not in mono],axis=0)
            cnt.append(int(((na>=need)&(npl==0)).sum()))
        cnt=np.array(cnt); obs=cnt[list(itertools.combinations(LN,4)).index(MONO4)]
        res[need]=(obs,cnt.mean(),cnt.max(),(cnt>=obs).mean())
    print(f"[{label}] genes {len(s)} | >=3 lineages: obs {res[3][0]}, null mean {res[3][1]:.2f}, max {res[3][2]}, p {res[3][3]:.3f} | >=2 lineages: obs {res[2][0]}, null mean {res[2][1]:.2f}, max {res[2][2]}, p {res[2][3]:.3f} | all 4 lineages: obs {res[4][0]}, null mean {res[4][1]:.2f}, max {res[4][2]}")
run(test,"analysed in all 16 isolates")
run(test&~excl,"same, VSG/ESAG/RHS/repeat/surface families removed ("+str(int((test&excl).sum()))+" genes)")
