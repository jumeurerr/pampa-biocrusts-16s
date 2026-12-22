# pampa-biocrusts-16s
16S rRNA amplicon sequencing analysis scripts for "Biocrusts and Subcrust Soils Harbor Compositionally Distinct Prokaryotic Communities in Brazilian Pampean Sandy Grasslands".

# Prokaryotic Communities of Brazilian Pampean Biocrusts

R scripts and bioinformatics workflow supporting the manuscript:
**"Biocrusts and Subcrust Soils Harbor Compositionally Distinct Prokaryotic Communities in Brazilian Pampean Sandy Grasslands"**

## Files
- `main_manuscript.R` – Complete 16S rRNA amplicon analysis pipeline (R 4.3.3), organized in the order of the Results: data import and rarefaction, sequencing stats (Table S2), sampling sufficiency (Fig. S1), Cyanobacteriota reannotation with CyanoSeq v1.3, beta diversity (PERMANOVA, PERMDISP, PCoA; Fig. 3, Table S3), alpha diversity (Fig. 4, Table S4), taxonomic resolution and composition (Fig. 5, Table S5, Supplementary Data 1), cyanobacterial composition (Fig. 6), differential abundance with ALDEx2 (Fig. 7, Table S6), and core microbiome analyses (Fig. 8, Fig. S2, Tables S7–S8).
- `check_reproduction.R` – Automated verification script to run in the same R session immediately after `main_manuscript.R`, comparing computed values against those reported in the manuscript and supplementary tables.
  
## Raw Data Availability
Raw 16S rRNA gene sequencing data are deposited in the NCBI Sequence Read Archive under BioProject **PRJNA1521511**, and Sanger sequences of bacterial isolates are available in GenBank under accession numbers **QB278338–QB278343**.

## How to Run
1. Edit the input directory paths (`dir_gg2` and `dir_cyanoseq`) at the top of `main_manuscript.R` to point to your local outputs from `nf-core/ampliseq` (Greengenes2) and the BLASTn search against CyanoSeq v1.3.
2. Run `main_manuscript.R` (outputs are saved to `results/`).
3. Run `check_reproduction.R` in the same session to verify exact reproduction of the key reported statistics.

## Main Packages Used
- `phyloseq`, `vegan`, `ALDEx2`, `tidyverse`, `ggplot2`, `pheatmap`
