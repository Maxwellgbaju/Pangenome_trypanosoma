# Reproducibility package: Trypanosoma brucei complex gene-content variation (CSBJ-D-26-01265)

Contents: analysis scripts, intermediate tables, protein-level audit tables, the 16-isolate presence/absence results,
orthogroup tables, alignments and trees. Raw reads are not included; run accessions are listed in the manuscript.

Software versions: samtools 1.11; minimap2 2.30-r1287 (2.21 for the replication analysis); miniprot 0.18-r281;
BLAST+ 2.17.0; MAFFT v7.526; HMMER 3.4; IQ-TREE 3.1.2; BUSCO v5.8.3; ruptures 1.1.10; OrthoFinder with default settings.

Folders: Reanalysis_PNTD/<numbered step>/ holds the scripts and outputs of each analysis step.
Project/ holds the original orthology, BUSCO, tree and VSG output.
MANIFEST.tsv lists every file with its size and SHA-256 checksum.

Code repository: https://github.com/Maxwellgbaju/Pangenome_trypanosoma.git
Archive DOI: https://doi.org/10.5281/zenodo.25107106

Round-2 additions (CSBJ-D-26-01265): Reanalysis_PNTD/r2_analyses/ holds power_unit_level.py (unit-level power, seed 20261216) and divergence_sim.py (substitution-divergence simulation, seed 20261216) with their result tables. Software used: 2.21-r1071; samtools 1.11.
