# Measures and Models of Non-Monotonic Dependence

Code for the paper:

McNeil, A. J., Nešlehová, J. G. and Smith, A. D. (2026). Measures and Models of Non-Monotonic Dependence.

The three scripts reproduce the figures in the paper and its Supplementary Material, and print numbers quoted in the text.

| Script | Contents |
|---|---|
| `main_examples.R` | Basis functions, uniform-distribution-preserving transformations, bounds and stochastic inversion (Sections 2-4 and the Supplementary Material) |
| `support_sets_for_bounds.R` | Support sets of the copulas that attain the bounds |
| `data_analyses.R` | Analysis of the four simulated datasets (Sections 1 and 5) |

## Requirements

R with the packages `copula` and `corrplot` from CRAN, and `udp` and `basiscor` from GitHub:

```r
install.packages(c("copula", "corrplot", "remotes"))
remotes::install_github("ajmcneil/udp")
remotes::install_github("ajmcneil/basiscor")
```

The code was developed with `udp` 0.1.1 and `basiscor` 1.1.5.

## Running the code

From this directory:

```sh
Rscript main_examples.R
Rscript support_sets_for_bounds.R
Rscript data_analyses.R
```

The scripts are independent of one another. Figures are written to `Figures` and `Figures_Supplement`; the environment variables `NMD_FIGDIR` and `NMD_SUPPFIGDIR` change these locations. If `pdfcrop` (part of TeX Live) is available, it is used to trim the margins of the first figure.
