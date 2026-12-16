import os, re, glob
P = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/"
R = P + "Reanalysis_PNTD/"
G0 = P + "T_Brucei_Data/ncbi_dataset/data/GCF_000002445.2/"
og = R + "03_orthology_orthofinder/input_proteomes/OrthoFinder/Results_core3_20260730/Orthogroups/Orthogroups.tsv"
CH7 = "NC_007280.1"
IV7 = "CM010678.1"
def attrs(a):
    d = {}
    for kv in a.strip().split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d
def load(gffpath):
    m = {}
    for line in open(gffpath, errors="ignore"):
        if line[0] == "#":
            continue
        t = line.split("\t")
        if len(t) < 9 or t[2] != "CDS":
            continue
        d = attrs(t[8])
        for k in ("protein_id", "locus_tag", "Name", "ID", "Parent"):
            if k in d:
                v = d[k]
                m.setdefault(v, t[0])
                if v.startswith("cds-"):
                    m.setdefault(v[4:], t[0])
    return m
tre = load(G0 + "genomic.gff")
cands = []
for base in (P + "Phase2", P + "T_Brucei_Data", R, P + "Phase3", P + "Final_Specialist_Analysis"):
    for f in glob.glob(base + "/**/*.gff", recursive=True) + glob.glob(base + "/**/*.gff3", recursive=True):
        if os.path.getsize(f) > 300000000:
            continue
        txt = open(f, errors="ignore").read(3000000)
        if "IVM-t1" in f and "Target=" not in txt[:200000]:
            cands.append(f)
print("IVM-t1 annotation candidates:", [c.replace(P, "") for c in cands][:5])
if not cands:
    print("no IVM-t1 annotation file containing", IV7, "found; stopping")
    raise SystemExit
ivm = load(cands[0])
print("annotation used:", cands[0].replace(P, ""), "; CDS keys:", len(ivm))
rows = [l.rstrip("\n").split("\t") for l in open(og)]
head = rows[0]
def col(keys):
    for i, h in enumerate(head):
        if any(k.lower() in h.lower() for k in keys):
            return i
it = col(["TREU927", "GCF_000002445"])
idl = col(["DAL972", "GCA_000210295"])
ii = col(["IVM", "GCA_003543875"])
print("columns:", head[it], "/", head[idl], "/", head[ii])
def toks(s):
    return [x for x in re.split(r",\s*", s.strip()) if x]
res = {"TREU927 1 and IVM-t1 1": [0, 0, 0, {}], "TREU927 1, DAL972 1 and IVM-t1 1": [0, 0, 0, {}]}
unmapped = []
for r in rows[1:]:
    while len(r) < len(head):
        r.append("")
    a = toks(r[it])
    b = toks(r[ii])
    c = toks(r[idl])
    if len(a) != 1 or len(b) != 1:
        continue
    if tre.get(a[0]) != CH7:
        continue
    sq = ivm.get(b[0]) or ivm.get(b[0].split(".")[0])
    if sq is None:
        unmapped.append(b[0])
    for key, ok in (("TREU927 1 and IVM-t1 1", True), ("TREU927 1, DAL972 1 and IVM-t1 1", len(c) == 1)):
        if ok:
            v = res[key]
            v[0] += 1
            if sq is None:
                v[1] += 1
            else:
                v[3][sq] = v[3].get(sq, 0) + 1
                if sq == IV7:
                    v[2] += 1
for key, v in res.items():
    top = sorted(v[3].items(), key=lambda x: -x[1])[:4]
    print(key, ": chromosome 7 genes", v[0], "; IVM-t1 gene not found in annotation", v[1], "; on", IV7, v[2], "(", round(100.0 * v[2] / max(v[0], 1), 1), "% ); top sequences", top)
if unmapped:
    print("sample unmapped IVM-t1 ids:", unmapped[:3], "; sample annotation keys:", list(ivm)[:3])
print("done")
