# Microeukaryotic functional responses to PAHs in the East China Sea

Code and data for the manuscript
*"Sediment eDNA reveals functionally differentiated microeukaryotic patterns along a polycyclic aromatic hydrocarbon gradient in the East China Sea"* (Feng et al.).

The analyses and figures of the manuscript and its supplement are computed from the
files in `data/`. The exceptions are listed under *Not covered by this repository*.

## Repository layout

```
data/        Start data set (see below)
Code/        Scripts; functions.R is the engine sourced by all R scripts
run_all.R    Runs all R scripts in order
figures/     Figures (PDF and/or PNG)
results/     Statistics behind the figures, tables and text, as CSV
```

| Script | Figures and tables |
| --- | --- |
| `functions.R` | Engine: reads and checks `data/`, rarefies, selects the core, builds the core trophic objects |
| `Analysis_MainText.Rmd` | Figs. 2 (panels), 3, 4, 5 |
| `Fig6_NCM.R` | Fig. 6, Sloan neutral community model |
| `Fig7_CommunityAssembly.R` | Fig. 7, specificity-occupancy, niche breadth, NST |
| `SI_analyses.R` | Fig. S4; Tables S2, S3, S4 (diversity); original partial RDA; leave-one-station-out check |
| `SI_covariates.R` | Tables S5 and S6: PAH fractions, all environmental variables, variation partitioning |
| `SI_sensitivity.R` | Table S4 (core shares); genus-level labels only (incl. niche breadth); dominant mixotroph genera removed |
| `SI_assembly_checks.R` | Equal station numbers for specialists, simulated neutral cores, NST by PAH group (run after `Fig7_CommunityAssembly.R`) |
| `plot_FigS2_S3.py` | Figs. S2 and S3 (run after `SI_analyses.R`) |

## Data

| File | Content |
| --- | --- |
| `ENdata_MicroEU_ECS_fmp20261229.csv` | 29 stations: coordinates, grain size, TOC, TON, C/N, depth, salinity, temperature, 16 PAHs, total (`sum_PAH`) and HMW (4-6 ring) PAHs in ng g⁻¹ dry weight. PAH concentrations and sediment properties are those reported by Yuan et al. (2026, https://doi.org/10.1016/j.apgeochem.2026.106806); please cite that paper when using them |
| `MicroEU_ECS_OTU_fmp0806.csv` | 7,469 18S OTUs x 29 stations, read counts after quality control (station 30 was excluded before this table because only 959 reads remained after cleaning) |
| `OTU_representative_sequences_7469.fasta` | Representative sequences (18S rRNA gene V9 region) of the 7,469 OTUs, IDs as in the OTU table |
| `TableS_OTU_metadata_functional.csv` | One row per OTU: SILVA 138.1 taxonomy as assigned by BLAST+ (`phylum_ori`) and curated phylum, occupancy statistics of the unrarefied table and the core flag (`is_core`) |
| `TableS_core_OTU241_functional.csv` | The 241 core OTUs (must agree with `is_core`; checked by the engine) with their curated genus-level trophic mode (`primary_trophic_mode`, with confidence and source) |

Trophic modes are curated at genus level and stored once, in the core table; the
analysis code never assigns them. The curation covers 137 genera, which carry
79.6% of the reads. Figures that describe the core community (Fig. 2c, 3-5, 7)
use these labels directly; Fig. 6 extends them to every OTU of an annotated
genus, which is done inside `Fig6_NCM.R`. OTUs from genera without a curated
label take no part in the function-group analyses. Groups are autotrophs,
heterotrophs (including Euglenozoa) and mixotrophs.

## Requirements

R >= 4.4 and the packages

```r
install.packages(c("here", "vegan", "ggplot2", "patchwork", "geosphere", "scales",
                   "RColorBrewer", "minpack.lm", "Hmisc", "NST", "data.table",
                   "rmarkdown", "knitr"))
remotes::install_github("Hy4m/linkET")
```

Knitting the Rmd needs pandoc, which ships with RStudio. Figs. S2 and S3 need Python 3
with numpy, pandas and matplotlib.

The files in `figures/` and `results/` were produced with R 4.4.3, vegan 2.7-1, ggplot2 4.0.3,
patchwork 1.3.2, linkET 0.1.0, NST 3.1.10, minpack.lm 1.2-4 and Hmisc 5.2-3, and with
Python 3.14, numpy 2.4, pandas 3.0 and matplotlib 3.10.

## Reproduce

```r
source("run_all.R")      # or: Rscript run_all.R
```

```sh
python Code/plot_FigS2_S3.py
```

Paths are resolved with `here` from the repository root (`.here` file), so the
scripts run from any working directory inside the repository. Each script can also
be run on its own, except for the two run orders noted in the table above. Rarefaction and all permutation tests use `set.seed(123)`.
The whole run takes about 15 minutes (the NST randomizations are the slowest step).

## Not covered by this repository

- Fig. 1 (sampling map) and the final panel layout of Fig. 2 were assembled in Adobe
  Illustrator; the panels of Fig. 2 are produced here.
- Fig. S1 (rarefaction curves) was made with Mothur from the sequence data.
- Sequence processing before the OTU table is described in the manuscript; the data set
  starts from the OTU table.
