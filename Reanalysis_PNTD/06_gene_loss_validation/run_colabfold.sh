#!/bin/bash
#SBATCH --job-name=colabfold_structures
#SBATCH --partition=tier3
#SBATCH --account=malariarna
#SBATCH --gres=gpu:1
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --output=colabfold_%j.out
#SBATCH --error=colabfold_%j.err

export PATH="/home/msabms/localcolabfold/localcolabfold/colabfold-conda/bin:$PATH"
export LD_LIBRARY_PATH="/home/msabms/localcolabfold/localcolabfold/colabfold-conda/lib:$LD_LIBRARY_PATH"

cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/06_gene_loss_validation

colabfold_batch --num-recycle 3 --num-models 1 --amber --compile-mode fast \
  structural_targets_for_colabfold.fasta colabfold_output/
