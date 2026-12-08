# SFNH_Apple_Microbiome

Data and R code for:

Indong RA, Hong J-K, Park JM, Lyou ES, Lee TK, Lee JI.
**Bacterial richness and community dispersion covary with *Caenorhabditis elegans* abundance in a decomposing apple microbiome.**
*Environmental Microbiome* (revised manuscript, December 2026).

Raw 16S rRNA gene and fungal ITS amplicon reads: NCBI Sequence Read Archive, BioProject
[PRJNA1535416](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1535416).

## Repository layout

```
data/                     input tables (see below)
R/                        one script per figure or table of the paper
R/helpers/                shared functions sourced by the scripts
output/                   created when a script is run (not part of the repository)
SFNH_Apple_Microbiome.Rproj
```

## Data

| File | Content |
|---|---|
| `metadata.csv` | One row per sample: sample ID, setup (`ES_Number`: ES1, ES2, ES3), collection day (`Collection_day`: 12D, 15D, 18D, 21D), pot (`Pot_Replicate`), compartment (`As` apple, `Ss` soil surface, `Sd` deep soil), treatment (nematode-inoculated or uninoculated control), nematode counts (`worm`, and by stage `L1_L2`, `L3_L4`, `Adult`, with proportions) and sequencing index primers. |
| `bac_counts_rarefied14000.csv` | Bacterial ASV counts (16S rRNA gene), all samples rarefied to 14,000 reads. Rows are ASVs, columns are samples. |
| `bac_counts_clean.csv` | The same ASV table before rarefaction (for reference; not read by the scripts). |
| `bac_taxonomy.csv` | Taxonomy of each bacterial ASV (`Taxon`, `Confidence`). |
| `bac_abundance_class.csv` | Abundance classes defined across all 144 samples (apple and soil), as in the original submission. Read by `AM_helpers.R` but not used in any figure or table of the revised paper, whose classes are defined across the 48 apple samples and computed by the scripts (`classify_asv()` in `MAIN_helpers.R`). |
| `its_counts_rarefied14000_apple.csv` | Fungal ITS ASV counts of the apple samples, rarefied to 14,000 reads. |
| `its_metadata_apple.csv` | Metadata of the apple ITS samples, including sequencing depth. |
| [TO ADD] | Original nematode count sheet (Excel). |

Nematode counts are numbers per pot compartment. A recorded zero means that no nematode was seen in the counted subsamples, i.e. fewer than about 33 nematodes (the detection limit), not confirmed absence.

A **cell** is one setup on one collection day: three nematode-inoculated pots and one uninoculated control pot.

## Scripts

Each script runs on its own and reproduces one figure or table of the paper.

| Script | Produces |
|---|---|
| (none) | Fig. 1, study design (drawn in BioRender) |
| `R/Fig2.R` | Fig. 2, nematode abundance and developmental stages |
| `R/Fig3.R` | Fig. 3, bacterial richness and nematode abundance (A abundance classes, B partial correlations, C within- and between-cell models, D uninoculated controls) |
| `R/Fig4.R` | Fig. 4, community dispersion and nematode abundance |
| `R/Fig5.R` | Fig. 5, inoculum and apple composition, genera and families |
| `R/FigS1.R` | Fig. S1, nematodes per pot (apple and soil) |
| `R/FigS2.R` | Fig. S2, community composition (PCoA) and PERMANOVA, including the within- and between-cell tests |
| `R/FigS3.R` | Fig. S3, each uninoculated control beside the three inoculated apples of its cell |
| `R/FigS4.R` | Fig. S4, tests for convergence toward a common composition |
| `R/FigS5.R` | Fig. S5, fungi in the apple and bacteria in the soil |
| `R/TableS1.R` | Table S1A (rare vs non-rare richness), S1B (sensitivity analyses), S1C (number of PCoA axes) |
| `R/TableS2.R` | Table S2, genera behind the higher dispersion of nematode-rich apples |

Helpers in `R/helpers/`: `MAIN_helpers.R` (data loading, abundance classes, partial correlations, permutations), `AM_helpers.R` (the same for Fig. S4 and Table S1C), `helpers_extra.R` (per-apple metrics, mixed-model and PERMANOVA helpers) and `ms_theme.R` (figure size and text style).

## How to run

1. Install R (≥ 4.4.3) and the packages:

```r
install.packages(c("tidyverse", "patchwork", "scales", "vegan", "lme4", "lmerTest",
                   "glmmTMB", "DHARMa", "permute", "MASS", "emmeans", "FSA", "ggtext"))
```

2. Open `SFNH_Apple_Microbiome.Rproj` in RStudio (or set the working directory to this folder).
3. Run the script for the figure or table you want, for example:

```r
source("R/Fig3.R")
```

Results are written to `output/Tables` (statistics), `output/Figures` (individual panels) and
`output/manuscript_figures` (figures at the journal size, PDF and 600 dpi TIFF).
Permutation tests use fixed random seeds; P values from permutations can differ slightly between R versions.
Run times range from about one minute (Fig. 2, S1, S3, S5, Table S2) to 10-20 minutes (Fig. 4, Fig. S4, Table S1).

## From raw reads to the ASV tables

Raw reads are in the NCBI Sequence Read Archive (BioProject PRJNA1535416). They were processed in QIIME 2 (version 2024.5) before the analyses in this repository:

- Primers were removed with Cutadapt (16S rRNA gene V4-V5: 515F/926R; fungal ITS1: ITS5/ITS2).
- ASVs were inferred with DADA2. Truncation lengths were chosen from the per-base quality profiles: 300 bp (forward) and 300 bp (reverse) for 16S, 284 bp and 225 bp for ITS. Maximum expected errors 2, truncation quality score 2, minimum overlap for merging 12 bp, chimeras removed with the consensus method; all other settings at their defaults.
- Taxonomy was assigned with a scikit-learn naive Bayes classifier against SILVA 138 (16S) and UNITE version 9 (ITS).

Bacterial ASVs not assigned to Bacteria, and mitochondrial and chloroplast ASVs, were removed.
No prevalence or minimum-read filter was applied, because rare taxa are the subject of the study.
Samples were rarefied to 14,000 reads; fungal samples with fewer than 5,000 reads were removed, and all retained samples had more than 14,000 reads.

## Abundance classes

ASVs are classified across the 48 apple samples (`classify_asv()` in `R/helpers/MAIN_helpers.R`): rare, never above 0.1% relative abundance in any sample; conditionally rare/abundant, below 0.1% in some samples where detected and at least 1% in others; abundant, at least 1% in every sample where detected; moderate, all others.

## License

MIT
