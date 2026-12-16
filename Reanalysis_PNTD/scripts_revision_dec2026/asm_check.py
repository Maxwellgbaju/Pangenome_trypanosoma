import os, re, gzip
root = "/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/"
acc = {"TREU927":"GCF_000002445","DAL972":"GCA_000210295","IVM-t1":"GCA_003543875","EATRO1125":"GCA_019096175","Lister427":"GCA_964036035","OVI":"GCF_001457755"}
found = {}
for d, dirs, files in os.walk(root):
    for f in files:
        if f.endswith((".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz")):
            for g, a in acc.items():
                if a in f or a in d:
                    found.setdefault(g, []).append(os.path.join(d, f))

def read(p):
    op = gzip.open if p.endswith(".gz") else open
    seqs = {}
    name = None
    with op(p, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}

def n50(lengths):
    lengths = sorted(lengths, reverse=True)
    half = sum(lengths) / 2
    c = 0
    for l in lengths:
        c += l
        if c >= half:
            return l

print("genome; seqs; scaffold N50 Mb; contig N50 Mb; gaps >=10N; gap runs >=1N; telomere ends strand-specific; telomere ends either strand; file")
for g in acc:
    if g not in found:
        print(g, "NO FASTA FOUND")
        continue
    p = max(found[g], key=os.path.getsize)
    seqs = read(p)
    lens = {k: len(v) for k, v in seqs.items()}
    contigs = []
    g10 = 0
    g1 = 0
    for s in seqs.values():
        parts = re.split("N{10,}", s)
        contigs += [len(x) for x in parts if len(x) > 0]
        g10 += len(re.findall("N{10,}", s))
        g1 += len(re.findall("N+", s))
    if g in ("TREU927", "DAL972", "IVM-t1"):
        names = sorted(lens, key=lens.get, reverse=True)[:11]
    else:
        names = [k for k in lens if lens[k] >= 1000000]
    tsp = 0
    tany = 0
    for k in names:
        s = seqs[k]
        left = s[:20000]
        right = s[-20000:]
        lsp = re.search("(CCCTAA){5,}", left) is not None
        rsp = re.search("(TTAGGG){5,}", right) is not None
        lany = lsp or re.search("(TTAGGG){5,}", left) is not None
        rany = rsp or re.search("(CCCTAA){5,}", right) is not None
        tsp += int(lsp) + int(rsp)
        tany += int(lany) + int(rany)
    n = 2 * len(names)
    print(g, len(seqs), round(n50(list(lens.values())) / 1e6, 2), round(n50(contigs) / 1e6, 2), g10, g1, str(tsp) + " of " + str(n), str(tany) + " of " + str(n), os.path.basename(p), sep="; ")
