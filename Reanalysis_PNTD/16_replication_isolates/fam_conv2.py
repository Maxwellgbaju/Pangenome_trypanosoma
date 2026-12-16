exec(open("fam_conv.py").read().split("def test")[0])
fam=collections.defaultdict(list)
for i,p in prod.items():
    q=re.sub(r",? ?putative","",p,flags=re.I).strip()
    if re.search(r"hypothetical|conserved|unspecified|uncharacterized|unknown",q,re.I): continue
    fam[q.lower()].append(i)
names=[k for k,v in fam.items() if len(v)>=2]
aff=np.zeros((len(names),7),bool)
for a,k in enumerate(names):
    for b,l in enumerate(LN): aff[a,b]=A[np.ix_(fam[k],[ix[i] for i in lin[l]])].all(1).any()
combs=list(itertools.combinations(range(7),4)); obsi=combs.index(tuple(LN.index(m) for m in MONO4))
B=[];C=[]
for mono in combs:
    pl=[b for b in range(7) if b not in mono]; nm=aff[:,list(mono)].sum(1)
    B.append(int(((nm>=3)&(~aff[:,pl].any(1))).sum())); C.append(int((nm>=3).sum()))
for lab,v in (("B: affected in >=3 monomorphic lineages and in no pleomorphic lineage",B),("C: affected in >=3 monomorphic lineages",C)):
    v=np.array(v); print(f"[{lab}] families tested {len(names)} | observed {v[obsi]} | null mean {v.mean():.2f}, max {v.max()}, p = {(v>=v[obsi]).mean():.3f}")
nm=aff[:,[LN.index(m) for m in MONO4]].sum(1); print("   families by number of monomorphic lineages affected (0 to 4):",[int((nm==k).sum()) for k in range(5)])
if (nm>=3).any(): print("   families affected in >=3 monomorphic lineages:",[names[j] for j in np.where(nm>=3)[0]][:8])
