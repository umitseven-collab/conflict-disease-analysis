# Armed conflict and reported disease outbreaks: replication code

Seven U, Martinez Juarez L. *Armed conflict and the composition of WHO-reported infectious disease outbreaks: a global country-year analysis, 1996–2024.* Accepted for publication in *Conflict and Health*.

This repository contains the R code for the analysis of 236 countries and territories (6,756 country-years). The outcome is the reporting of disease categories, not disease incidence.

## Data

Create a `data/` folder in the project directory and place the following files in it:

| File | Source |
| --- | --- |
| `disease_outbreaks_HDX.xlsx` | WHO Disease Outbreak News, compiled by Torres Munguía et al. ([HDX](https://data.humdata.org/dataset/global-pandemic-and-epidemic-outbreaks)) |
| `UcdpPrioConflict_v25_1.csv` | [UCDP/PRIO Armed Conflict Dataset v25.1](https://ucdp.uu.se/downloads/) |
| `wdi_cache.csv` | Original [World Development Indicators](https://data.worldbank.org/) snapshot, 1995–2024 |

The datasets are not included in this repository. Use the original WDI cache rather than downloading updated values. Its original download date was not recorded.

Reference input MD5 checksums:

| File | MD5 |
| --- | --- |
| WHO workbook | `b80776f5363b87809157e6dde94b01ee` |
| UCDP CSV | `dbada5039c3e1a4d893f1b9990f97bcc` |
| WDI cache | `4d976f65513f4ed3fb3df4ddfa38184b` |

## Running the analysis

The reference analysis used R 4.4.3 and fixest 0.14.0 on Windows 11.

Open `conflict-disease-analysis.Rproj` in RStudio or set the working directory to the project folder. Install the required packages:

```r
install.packages(c(
  "readxl", "readr", "dplyr", "tidyr", "stringr", "purrr",
  "tibble", "countrycode", "fixest", "nnet", "broom",
  "ggplot2", "scales"
))
```

Run the analysis:

```r
source("conflict_disease_analysis.R")
```

The country bootstrap uses 1,999 replicates and is the slowest part of the analysis. Each run overwrites existing outputs with the same filenames.

## Outputs

All results are saved in the `outputs/` folder, including descriptive statistics, regression results, sensitivity analyses, false discovery rate adjustments, bootstrap estimates, Figures 1 and 2, and model diagnostics.

The numbered sections of the script identify the corresponding analyses. Input checksums and software versions are saved in `input_manifest.csv` and `sessionInfo.txt`.

## Reproducibility

Use the reference data and software versions for exact replication. The simplified script checks the sample and multiple-testing counts against the accepted article, but numerical equivalence with the archived analysis has not yet been verified by a complete rerun. The statistical methods are described in the article and its supplementary material.

## Citation

Please cite the article and the exact software release used. See [CITATION.cff](CITATION.cff) and the [Zenodo archive](https://doi.org/10.5281/zenodo.21000848) (all-versions DOI). The original v1.0.0 release has DOI [10.5281/zenodo.21000849](https://doi.org/10.5281/zenodo.21000849); it does not identify the revised code.

## Licence

The code is released under the [MIT Licence](LICENSE). Input datasets retain their respective licences; the WHO/HDX data are licensed under CC BY-NC-SA 3.0 IGO.
