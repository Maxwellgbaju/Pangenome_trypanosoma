import os,re,csv,itertools,collections
import numpy as np
P=os.environ.get("FC_P","/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/")
R=P+"Reanalysis_PNTD/"
MAT=os.environ.get("FC_MAT",R+"16_replication_isolates/allgene_absence_matrix.tsv")
GFF=os.environ.get("FC_GFF",P+"T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/genomic.gff")
norm=lambda s:re.sub(r"[^a-z0-9.]","",s.lower())
rows=list(csv.reader(open(MAT),delimiter="\t")); hdr=rows[0]; rows=rows[1:]
iso=hdr[5:21]; gene=[r[0] for r in rows]; A=np.array([[int(x) for x in r[5:21]] for r in rows]).astype(bool)
ix={n:i for i,n in enumerate(iso)}
lin={"evA":["MU09_evansiA","RoTat1.2_evansiA","STIB805_evansiA"],"evB":["MU10_evansiB","IVM-t1"],"OVItype":["OVI","Dodola943_OVItype","TeApND1_OVItype"],"BoTat":["BoTat"],
     "brucei":["Antat9013_brucei","STIB247_brucei"],"rhod":["EATRO2340_rhodesiense","EATRO3_rhodesiense","STIB900_rhodesiense"],"gamb2":["ABBA_gambiense2","STIB386_gambiense2"]}
LN=list(lin); MONO4=("evA","evB","OVItype","BoTat")
gn={norm(g):i for i,g in enumerate(gene)}
prod={};go=collections.defaultdict(set)
for l in open(GFF):
    if l[0]=="#": continue
    c=l.rstrip("\n").split("\t")
    if len(c)<9 or c[2] not in ("CDS","gene","mRNA","pseudogene"): continue
    m=re.search(r"locus_tag=([^;]+)",c[8])
    if not m or norm(m.group(1)) not in gn: continue
    i=gn[norm(m.group(1))]
    p=re.search(r"product=([^;]+)",c[8])
    if p and i not in prod: prod[i]=p.group(1)
    for t in re.findall(r"GO:\d{7}",c[8]): go[i].add(t)
print(f"genes in matrix: {len(gene)} | with product text: {len(prod)} | with GO terms: {len(go)}")
def test(groups,label):
    names=[k for k,v in groups.items() if len(v)>=2]
    aff=np.zeros((len(names),7),bool); anyl=np.zeros((len(names),7),bool)
    for a,k in enumerate(names):
        mem=groups[k]
        for b,l in enumerate(LN):
            cols=[ix[i] for i in lin[l]]
            aff[a,b]=A[np.ix_(mem,cols)].all(1).any(); anyl[a,b]=A[np.ix_(mem,cols)].any()
    cnt=[];combs=list(itertools.combinations(range(7),4))
    for mono in combs:
        pl=[b for b in range(7) if b not in mono]
        cnt.append(int(((aff[:,list(mono)].sum(1)>=3)&(~anyl[:,pl].any(1))).sum()))
    cnt=np.array(cnt); obs=cnt[combs.index(tuple(LN.index(m) for m in MONO4))]
    print(f"[{label}] groups with >=2 genes: {len(names)} | observed groups: {obs} | null mean {cnt.mean():.2f}, max {cnt.max()}, p = {(cnt>=obs).mean():.3f}")
    if obs:
        mono=list(LN.index(m) for m in MONO4); pl=[b for b in range(7) if b not in mono]
        hit=np.where((aff[:,mono].sum(1)>=3)&(~anyl[:,pl].any(1)))[0]; print("   groups:",[names[h] for h in hit][:8])
fam=collections.defaultdict(list)
for i,p in prod.items():
    q=re.sub(r",? ?putative","",p,flags=re.I).strip()
    if re.search(r"hypothetical|conserved|unspecified|uncharacterized|unknown",q,re.I): continue
    fam[q.lower()].append(i)
test(fam,"family level: genes sharing the same annotated product")
pw=collections.defaultdict(list)
for i,ts in go.items():
    for t in ts: pw[t].append(i)
pw={k:v for k,v in pw.items() if 3<=len(v)<=300}
if pw: test(pw,"pathway level: genes sharing a GO term, 3 to 300 genes")
else: print("[pathway level] no GO terms in the annotation file; not run")
