#!/bin/bash
#SBATCH --job-name=codeml_dnds
#SBATCH --partition=tier3
#SBATCH --account=malariarna
#SBATCH --time=04:00:00
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --array=1-5615
#SBATCH --output=logs/codeml_%A_%a.out
#SBATCH --error=logs/codeml_%A_%a.err

set -u

BASE="/shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/07_dnds_selection"
GENE_LIST="${BASE}/gene_list.txt"

mkdir -p logs

GENE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$GENE_LIST")
if [ -z "$GENE" ]; then
    echo "No gene found for array index ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

GENE_DIR="${BASE}/paml_runs/${GENE}"
cd "$GENE_DIR" || exit 1

codeml m1a.ctl > m1a.log 2>&1
codeml m2a.ctl > m2a.log 2>&1

echo "Done: ${GENE}"
