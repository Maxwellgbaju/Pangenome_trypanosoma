import re

TSV = "gene_loss_classification_POISSON.tsv"
FAA = "../01_genomes_annotations/TREU927/TREU927.faa"
OUT = "candidate_deletion_proteins.faa"

target_ids = set()
with open(TSV) as f:
    next(f)
    for line in f:
        parts = line.strip().split("\t")
        if parts[9] == "TRUE_DELETION":
            xp_id = parts[0].split("|")[1]
            target_ids.add(xp_id)

print(f"Target protein IDs: {len(target_ids)}")

with open(FAA) as f, open(OUT, "w") as out:
    write = False
    for line in f:
        if line.startswith(">"):
            header_id = line[1:].split()[0]
            write = header_id in target_ids
        if write:
            out.write(line)

print(f"Written to: {OUT}")
