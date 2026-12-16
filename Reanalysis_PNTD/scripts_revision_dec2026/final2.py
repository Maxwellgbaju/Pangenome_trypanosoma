import os, collections
B = os.environ["BASE"]; G = f"{B}/01_genomes_annotations"
desc = {}
for l in open(f"{G}/TREU927/TREU927.faa"):
    if l.startswith(">"):
        p = l[1:].rstrip("\n").split(None, 1); desc[p[0]] = (p[1] if len(p) > 1 else "")[:70]
print("IVM-t1 TRUE_DELETION genes: best miniprot hit anywhere in the IVM-t1 assembly")
print(f"{'query':14s}{'class':10s}{'ident':>6s}{'qcov':>6s}{'fs':>3s}{'ps':>3s}  {'hit':28s}{'annotation':22s} description")
for l in open(f"{B}/17_miniprot_audit/IVM-t1_audit.tsv"):
    c = l.rstrip("\n").split("\t")
    if c[1] != "TRUE_DELETION": continue
    hit = f"{c[7]}:{c[8]}-{c[9]}" if c[7] != "-" else "-"
    print(f"{c[0]:14s}{c[2]:10s}{float(c[3]):6.2f}{float(c[4]):6.2f}{c[5]:>3s}{c[6]:>3s}  {hit:28s}{c[10]:22s} {desc.get(c[0], '')}")
print("\nClass labels in the Poisson table (columns with <=8 distinct values):")
rows = [l.rstrip("\n").split("\t") for l in open(f"{B}/06_gene_loss_validation/gene_loss_classification_POISSON.tsv")]
for i, n in enumerate(rows[0]):
    v = collections.Counter(r[i] for r in rows[1:] if len(r) > i)
    if len(v) <= 8: print(f"  {n}: {dict(v)}")
