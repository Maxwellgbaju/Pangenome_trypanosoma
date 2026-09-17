#!/bin/bash

# ============================================================
# 03_genome_size_and_gene_count_summary.sh
#
# Compute assembly lengths and annotated gene counts directly
# from FASTA and GFF annotation files.
#
# Outputs
# -------
# genome_size_and_gene_count_summary.tsv
#
# Genomes
# -------
# TREU927
# DAL972
# IVM-t1
# ============================================================

set -euo pipefail

BASE="/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/01_genomes_annotations"

OUTPUT="genome_size_and_gene_count_summary.tsv"

echo -e "Genome\tAssembly_length_bp\tAnnotated_genes" > "${OUTPUT}"

echo "=== Real genome lengths (bp) ==="

for genome in TREU927 DAL972 IVM-t1
do

    fasta="${BASE}/${genome}/${genome}.fna"
    gff="${BASE}/${genome}/${genome}.gff"

    if [[ ! -f "${fasta}" ]]
    then
        echo "${genome}: FASTA not found"
        continue
    fi

    if [[ ! -f "${gff}" ]]
    then
        echo "${genome}: GFF not found"
        continue
    fi

    genome_length=$(
        grep -v '^>' "${fasta}" |
        tr -d '\n' |
        wc -c
    )

    gene_count=$(
        awk -F'\t' '$3=="gene"' "${gff}" |
        wc -l
    )

    printf "%-10s %'d bp | %d genes\n" \
        "${genome}" \
        "${genome_length}" \
        "${gene_count}"

    echo -e \
        "${genome}\t${genome_length}\t${gene_count}" \
        >> "${OUTPUT}"

done

echo
echo "Summary written to:"
echo "${OUTPUT}"