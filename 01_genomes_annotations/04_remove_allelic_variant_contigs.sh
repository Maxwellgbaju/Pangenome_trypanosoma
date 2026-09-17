#!/bin/bash

# ==============================================================================
# 04_remove_allelic_variant_contigs.sh
#
# Generate genome assemblies with allelic-variant contigs removed.
#
# Part of:
# Müller et al.
# "Genome organization and DNA accessibility control antigenic variation
# in trypanosomes"
#
# Requirements
# ------------
# Python 3.6+
# pyfastaq
#
# Inputs
# ------
# HGAP3_Tb427v9.fasta
# HGAP3_Tb427v9_joined_A_fork.fasta
# HGAP3_Tb427v9_joined_B_fork.fasta
# HGAP3_Tb427v9_allelic_variants_list.txt
#
# Outputs
# -------
# *_without_allelic_variants.fasta
#
# ==============================================================================

set -euo pipefail

source /work/project/ladsie_003/python_venv/bin/activate

# ------------------------------------------------------------------------------
# Main
# ------------------------------------------------------------------------------

main() {

    set_variables

    create_folders

    link_genomes

    remove_allelic_variants
}

# ------------------------------------------------------------------------------
# Variables
# ------------------------------------------------------------------------------

set_variables() {

    INPUT_FOLDER="input"

    OUTPUT_FOLDER="output"

    GENOME_SOURCE="../.."

    GENOME_FILE="HGAP3_Tb427v9.fasta"

    GENOME_FILE_JOINED_A="HGAP3_Tb427v9_joined_A_fork.fasta"

    GENOME_FILE_JOINED_B="HGAP3_Tb427v9_joined_B_fork.fasta"

    ALLELIC_VARIANTS_NAME_LIST="HGAP3_Tb427v9_allelic_variants_list.txt"
}

# ------------------------------------------------------------------------------
# Setup
# ------------------------------------------------------------------------------

create_folders() {

    mkdir -p \
        "${INPUT_FOLDER}" \
        "${OUTPUT_FOLDER}"
}

# ------------------------------------------------------------------------------
# Link source assemblies
# ------------------------------------------------------------------------------

link_genomes() {

    ln -sf \
        "${GENOME_SOURCE}/${GENOME_FILE}" \
        "${INPUT_FOLDER}/${GENOME_FILE}"

    ln -sf \
        "${GENOME_SOURCE}/${GENOME_FILE_JOINED_A}" \
        "${INPUT_FOLDER}/${GENOME_FILE_JOINED_A}"

    ln -sf \
        "${GENOME_SOURCE}/${GENOME_FILE_JOINED_B}" \
        "${INPUT_FOLDER}/${GENOME_FILE_JOINED_B}"
}

# ------------------------------------------------------------------------------
# Remove allelic variants
# ------------------------------------------------------------------------------

remove_allelic_variants() {

    for GENOME in \
        "${GENOME_FILE}" \
        "${GENOME_FILE_JOINED_A}" \
        "${GENOME_FILE_JOINED_B}"
    do

        echo
        echo "Processing ${GENOME}"

        BASENAME="${GENOME%.fasta}"

        WRAPPED_OUTPUT="${OUTPUT_FOLDER}/${BASENAME}_without_allelic_variants_wrapped.fasta"

        FINAL_OUTPUT="${OUTPUT_FOLDER}/${BASENAME}_without_allelic_variants.fasta"

        #
        # Remove contigs listed as allelic variants
        #

        fastaq filter \
            --ids_file "${INPUT_FOLDER}/${ALLELIC_VARIANTS_NAME_LIST}" \
            -v \
            "${INPUT_FOLDER}/${GENOME}" \
            "${WRAPPED_OUTPUT}"

        #
        # Remove wrapping introduced by pyfastaq
        #

        awk '
            /^>/ {
                printf("\n%s\n",$0)
                next
            }
            {
                printf("%s",$0)
            }
            END {
                printf("\n")
            }
        ' "${WRAPPED_OUTPUT}" \
        | sed '1d' \
        > "${FINAL_OUTPUT}"

        echo "Generated:"
        echo "  ${FINAL_OUTPUT}"

    done
}

# ------------------------------------------------------------------------------
# Execute workflow
# ------------------------------------------------------------------------------

main