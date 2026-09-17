#!/usr/bin/env bash

# ==============================================================================
# 01_initialize_project_structure.sh
#
# Initialize the clean rebuild of the Reanalysis_PNTD project.
#
# This script:
#   • Creates all stage directories
#   • Creates MANIFEST.tsv
#   • Creates project README
#   • Establishes the repository structure used throughout the study
#
# Outputs
# -------
# 00_setup/MANIFEST.tsv
# 00_setup/README.md
# Stage directory hierarchy
# ==============================================================================

set -euo pipefail

# ------------------------------------------------------------------------------
# Stage directories
# ------------------------------------------------------------------------------

STAGES=(
    "00_setup"
    "01_genomes_annotations"
    "02_qc_busco"
    "03_orthology_orthofinder"
    "04_pangenome_matrix"
    "05_spatial_stats"
    "06_gene_loss_validation"
    "07_dnds_selection"
    "08_rhs_dde_spatial"
    "09_structural_modeling"
    "10_figures_supplementary"
    "logs"
    "scripts"
)

for stage in "${STAGES[@]}"
do
    mkdir -p "${stage}"
    echo "Created: ${stage}/"
done

# ------------------------------------------------------------------------------
# Manifest
# ------------------------------------------------------------------------------

MANIFEST="00_setup/MANIFEST.tsv"

if [[ ! -f "${MANIFEST}" ]]
then

    printf \
        "timestamp\tstage\tcommand\tinput\toutput\tnotes\n" \
        > "${MANIFEST}"

    echo "Created: ${MANIFEST}"
fi

# ------------------------------------------------------------------------------
# README
# ------------------------------------------------------------------------------

README="00_setup/README.md"

if [[ ! -f "${README}" ]]
then

cat > "${README}" << 'EOF'
# Reanalysis_PNTD — Clean Rebuild

Rebuilt analysis pipeline for the PNTD resubmission.

This workflow supersedes the original:

    Trypanosoma_Pangenome_Project_05_07_2026

which remains untouched as an archival reference.

---

## Genomes

### Reference

TREU927
GCA_000002445.1
GCF_000002445.2

### Human-restricted specialist

DAL972
GCA_000210295.1
GCF_000210295.1

### Equine-restricted specialist

IVM-t1
GCA_003543875.1

### Validation genome

EATRO1125
GCA_019096175.1

(Genome FASTA only)

---

## Raw reads

IVM-t1

SRX4746139
SRR7910035

Illumina MiSeq
BioProject PRJNA477427

---

## Repository organization

Each numbered folder corresponds to a Materials and Methods section.

Each stage should contain:

    inputs/
    outputs/
    scripts
    NOTES.md

with complete documentation of software versions,
parameters and decisions.

---

## MANIFEST.tsv

Append-only execution log containing:

    timestamp
    stage
    command
    input
    output
    notes

The manifest acts as the primary provenance record for:

    Methods writing
    Code submission
    Data deposition
    Reproducibility auditing

EOF

    echo "Created: ${README}"

fi

# ------------------------------------------------------------------------------
# Display structure
# ------------------------------------------------------------------------------

echo
echo "Project scaffold complete."
echo

find . \
    -maxdepth 1 \
    -type d \
    | sort