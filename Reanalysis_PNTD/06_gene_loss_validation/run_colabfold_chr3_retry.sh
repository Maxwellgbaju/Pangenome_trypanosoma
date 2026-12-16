#!/bin/bash
#SBATCH --job-name=colabfold_chr3_retry
#SBATCH --partition=tier3
#SBATCH --account=malariarna
#SBATCH --gres=gpu:1
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --output=colabfold_chr3_retry_%j.out
#SBATCH --error=colabfold_chr3_retry_%j.err

export PATH="/home/msabms/localcolabfold/localcolabfold/colabfold-conda/bin:$PATH"
export LD_LIBRARY_PATH="/home/msabms/localcolabfold/localcolabfold/colabfold-conda/lib:$LD_LIBRARY_PATH"

cd /shared/rc/malariarna/Trypanosoma_Pangenome_Project_05_07_2026/Reanalysis_PNTD/06_gene_loss_validation

echo ">Chr3pseudogene_Tb927.3.5700_TREU927_reference" > chr3_ref_only.fasta
grep -A1 "Chr3pseudogene_Tb927.3.5700_TREU927_reference" all_structural_targets_confirmed.txt | tail -1 >> chr3_ref_only.fasta

colabfold_batch --num-recycle 6 --num-models 5 --amber --compile-mode fast \
  chr3_ref_only.fasta colabfold_output_chr3_retry/
