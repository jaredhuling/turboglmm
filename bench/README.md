# Reproduction of the results in the vignettes

This folder contains the scripts of the simulation studies and comparisons, and the folder `results` contains their stored results. The vignettes are compiled from these results. The folder is not part of the installed package.

## Accuracy vignette

The [Makefile](Makefile) runs every study of the vignette *Robustness, convergence, and accuracy*. The package has to be installed first.

```sh
git clone https://github.com/jaredhuling/turboglmm.git
R CMD INSTALL turboglmm
cd turboglmm/bench
make all OUT=new CORES=4
make compare OUT=new
```

`make all` writes new results to the folder `new`, and `make compare` prints the entries that differ from the stored results. Without `OUT`, the files in `results` are replaced, and `make vignette` then compiles the vignette from them. `CORES` is the number of processes. A single study is run with its name, for example `make search OUT=new`.

| Name | Section of the vignette | Size |
|:---|:---|:---|
| `published` | Agreement on published data sets | 48 models, of which 47 are used |
| `profile` | The approximate and the exact likelihood; Approximations with several maxima | 2 examples |
| `search` | Informative data that are difficult to fit | 510 data sets |
| `robustness` | Data with little information | 1,000 data sets, of which 996 are used |
| `maxima` | Approximations with several maxima | 4,000 data sets |
| `links` | Links and dispersion parameters that cause difficulties | 500 data sets |
| `parts` | Random effects for zero inflation and dispersion | 400 data sets, of which 398 are used |
| `curves` | One curve for each group | 1,400 simulated data sets and 8 data sets of R |
| `laplace` | Accuracy of the Laplace approximation | 6,000 data sets |
| `crossed` | Crossed random effects | 800 data sets |
| `separation` | Separation | 300 data sets |
| `forum` | Problems posted in public forums | 23 questions |
| `tests` | Error rates of tests | 1,000 data sets for each design |
| `messages` | Reliability of the messages about p-values | 300 designs with 2,000 data sets each. It requires about 11 hours of processor time and is not part of `make all` |

### Requirements

* The R packages that are listed in [accuracy_versions.csv](results/accuracy_versions.csv) with the versions that were used. `make versions OUT=new` prints the installed versions and the names of missing packages. A C++ compiler is required for `crossed`.
* [Julia](https://julialang.org) for `robustness`. The versions of its packages are recorded in `julia/Manifest.toml`, and they are installed automatically.
* Python 3, `curl`, and an internet connection for `forum`.

### Differences between runs

Each simulated data set has its own seed. Other package versions or another computer can nevertheless lead to small numerical differences, so that a count can change if a fit is close to a limit. The forum data are downloaded from the original questions and compared with `study/forum/checksums.csv`, because their authors can change or remove them. The script `study/forum/search.sh` documents how the questions were found. Its results depend on the number of votes and change over time.

## Other vignettes

The scripts `study/speed_*.R` belong to the speed vignette, and `survey.R` belongs to the vignette on survey weights. The comments at the beginning of each script describe how it is run.

## Vignette on Cox models

The script `study/cox_groups.R` compares *turboglmm* and *coxme* in 3,000 simulated data sets. Its arguments are the number of data sets for each design, the number of processes, and the file for the results.

```sh
Rscript study/cox_groups.R 1000 4 results/cox_groups.rds
```

## Applications on the website

The articles in `vignettes/articles` are part of the website and not of the package. The folder `gallery` contains the scripts for results that are not computed when the website is built. The script for the article on recurrent infections simulates 500 trials and takes about half a minute.

```sh
cd gallery/recurrent-infections && Rscript run.R
```

For the article on national soccer teams, `data.R` downloads a fixed version of the [international results](https://github.com/martj42/international_results) collected by Mart Jürisoo (license CC0-1.0) and stores the matches used in the article. The script `tournaments.R` predicts 17 tournaments and takes less than a minute.

```sh
cd gallery/soccer && Rscript data.R && Rscript tournaments.R
```

For the article on Catholic and public schools, `standard_errors.R` compares the standard errors with the variation of the estimates in 1,000 simulated data sets and takes about three minutes.

```sh
cd gallery/schools && Rscript standard_errors.R
```

For the article on verbal aggression, `correction.R` compares the estimates with and without the correction of the Laplace approximation in 200 simulated data sets and takes about six minutes. The script `thresholds.R` compares the coefficients of two logistic models, one for each threshold of the ordered answers, and takes about two minutes.

```sh
cd gallery/verbal-aggression && Rscript correction.R && Rscript thresholds.R
```
