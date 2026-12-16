# Reanalysis_PNTD — Clean Rebuild

Rebuilt analysis pipeline for the PNTD resubmission. Supersedes the
original Trypanosoma_Pangenome_Project_05_07_2026 pipeline (retained
untouched, one level up, as archival reference only — do not build on it).

## Genomes (source of truth — untouched original NCBI files)
- TREU927   : GCA_000002445.1 / GCF_000002445.2 (reference backbone)
- DAL972    : GCA_000210295.1 / GCF_000210295.1 (human-restricted specialist)
- IVM-t1    : GCA_003543875.1                    (equine-restricted specialist)
- EATRO1125 : GCA_019096175.1                    (validation only, genome FASTA only)

## Raw reads
- IVM-t1: SRX4746139 / SRR7910035 (Illumina MiSeq, PRJNA477427) —
  downloaded to IVM-t1_raw_reads/ at project root, gzip in progress.

## Stage directories
Numbered to match the rebuilt Materials and Methods sections (3.1-3.14).
Each stage folder should contain: its own input/output subfolders, the
exact script(s) used (also mirrored in scripts/), and a stage-level NOTES.md
documenting tool versions and parameters actually used.

## MANIFEST.tsv
Append-only log of every meaningful command run across all stages.
This becomes the basis for the Methods write-up and the code/data
deposit required by PLOS -- keep it honest and current as we go.
