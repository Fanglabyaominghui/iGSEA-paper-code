# iGSEA manuscript analysis code

This repository contains the analysis and figure-generation code associated
with the iGSEA manuscript.

## Contents

| File | Purpose |
| --- | --- |
| `fig1code.R` | Figure 1 directional CDF schematics and example enrichment outputs. |
| `igsea.R` | Main benchmarking and analysis workflow used during method evaluation. |
| `fig4code.R` | Single-cell analysis and plotting for drug-tolerant persister state transitions (Figure 4). |
| `fig5code.R` | R workflow for spatial transcriptomic analysis (Figure 5). |
| `fig5.html` | Exported Python notebook used for spatial transcriptomic analysis (Figure 5). |
| `fig6code.R` | Prostate tumor lineage-plasticity analysis and plotting (Figure 6). |

## Requirements

- R 4.5 or later for the R scripts.
- Python and the packages documented in `fig5.html` for the exported
  spatial-analysis notebook.
- The iGSEA R package is available at
  [Fanglabyaominghui/iGSEA](https://github.com/Fanglabyaominghui/iGSEA):

```r
remotes::install_github("Fanglabyaominghui/iGSEA")
```

## Reproducibility notes

The scripts preserve the paths and parameters used for the manuscript
analyses. Several scripts contain machine-specific absolute paths and expect
externally downloaded single-cell or spatial datasets. Update the input,
output, and resource paths before running on another system.

## Citation

Please cite the accompanying iGSEA manuscript when using this code.

## Archival DOI

- Current GitHub release: `v1.0.1`
- Archived version 1.0.0: [10.5281/zenodo.24744260](https://doi.org/10.5281/zenodo.24744260)
- All versions: [10.5281/zenodo.24744259](https://doi.org/10.5281/zenodo.24744259)

## License

GPL-3.
