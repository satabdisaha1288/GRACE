# 📊 GRaph Adaptive horseshoe for Compositional REgression (GRACE)

R code for **GRACE**, a Bayesian regression method for **high-dimensional compositional predictors** with an example in microbiome studies.

## 🔍 Overview

GRACE is a log-contrast regression that

- keeps the **sum-to-zero constraint** of the coefficients through a linear reparameterization;
- shrinks the coefficients with a **graph-structured global-local prior**: taxa that are linked in the graph tend to be kept or dropped together;
- treats the **supplied graph as a starting point**: every edge weight is random, its prior is centred on the supplied graph, and the edge prior says how far that graph is trusted;
- is fitted with a **Gibbs sampler with elliptical slice sampling** (in C++).

The same model can be fitted **without a graph**. So one can ask what a supplied graph is worth. The supplied auxiliary graph helps when it overlaps with the relationships between the predictors and the outcome.
## 📂 Contents

- `Code/GRACE/`: the R package (sampler, edge priors, simulated data, metrics, help pages, tests)
- `Code/Run-Sampler-Prediction-Results.R`: prediction, estimation and selection of taxa with four choices of the graph
- `Code/Run-Sampler-Graph-Results.R`: recovery of the outcome-relevant modules
- `Results/`: tables and figures that the two scripts have written

## 🛠️ Installation

R 4.1 or later and a C++ compiler are needed (Windows: Rtools; Mac: the Xcode command line tools and the GNU Fortran compiler from <https://mac.r-project.org/tools/>).

```r
install.packages(c("Rcpp", "RcppArmadillo", "igraph", "gtools", "PRROC"))
install.packages("Code/GRACE", repos = NULL, type = "source")     # from the main folder of this repository
```

or directly from GitHub:

```r
remotes::install_github("satabdisaha1288/GRACE", subdir = "Code/GRACE")
```

## 🧪 Data simulation

`simulate_grace()` makes one data set. The scripts use the simplest setting of the paper: **100 taxa, no zero inflation, signal-to-noise ratio 5**, 200 training and 200 test samples. Twelve taxa affect the outcome. They form two modules:

- taxa 18 to 23 with **positive** coefficients,
- taxa 40 to 45 with **negative** coefficients.

The same data are analysed with different supplied graphs:

| Graph | What it is |
|---|---|
| `high` | 5 of the 6 members of each module are right |
| `hub` | the true graph, distorted around nodes with many edges |
| `low` | 1 of the 6 members of each module is right |
| `none` | GRACE without a graph |

The scripts use the seeds of the paper, so these are the data sets of its first replicates.

## 📜 Run the example

From the main folder of the repository. The numbers are the replicates and the fits that run side by side (more than one at a time needs Mac or Linux).

```
Rscript Code/Run-Sampler-Prediction-Results.R 3 2
Rscript Code/Run-Sampler-Graph-Results.R 1 2
```

On two cores they took 12 and 7 minutes. One fit with 100 taxa takes 2 to 4 minutes, and a few seconds without a graph.

**1. Prediction, estimation and selection** (strong edge prior; means over 3 replicates)

| Graph | Prediction error | Estimation error | MCC of selection |
|---|---|---|---|
| High overlap | 2.08 | 0.66 | 0.985 |
| Hub | 2.09 | 0.70 | 0.985 |
| Low overlap | 2.15 | 0.86 | 0.942 |
| No graph | 2.14 | 0.85 | 0.943 |

![Prediction error, estimation error and MCC of selection for four choices of the graph](Results/prediction_results.png)

Each grey point is one replicate, and a grey line joins the fits to the same data. The black bars are the means over the 3 replicates, which are the numbers in the table. Three replicates show the pattern only; the paper uses 30.

**2. Recovery of the two modules** (weak edge prior; replicate 1; MCC at the best cutoff)

| Graph | Supplied graph alone | Learned graph |
|---|---|---|
| High overlap | 0.66 | 0.86 |
| Hub | 0.52 | 0.82 |
| Low overlap | 0.00 | 0.61 |

![Supplied and learned graphs for the three supplied graphs](Results/graph_results.png)

Top: edge weights of the supplied graph, divided by the largest one. Bottom: posterior probability that an edge is present and joins two relevant taxa. The boxes are the two true modules. Links between the two modules also get a high probability when the supplied graph is wrong: the outcome teaches mainly which taxa are relevant, and less how they are grouped.

## 🧾 Your own data

```r
library(GRACE)
# X: samples x taxa, log relative abundances (no zeros); y: outcome; W: taxa x taxa, non-negative similarities
fit <- grace(X, y, W, prior = "strong", edge_blocks = 20, interweave = TRUE, slow_modes = 60, cores = 2)
summary(fit)                              # coefficients, intervals, selected taxa, R-hat
which(fit$selected)                       # selected taxa
predict(fit, X_new)
pip_matrix(fit, type = "relevant")        # learned graph

fit0 <- grace(X, y, W, prior = "none")    # the same model without a graph
```

- `prior` says how far the supplied graph is trusted: `"strong"` most, `"moderate"` less, `"weak"` least; see `?edge_prior` for all choices. With `"strong"` the graph must be connected; `connect_graph()` can join its parts.
- Covariates go into `Z`. Counts with zeros can be turned into log abundances with `calibrate_counts()`.
- A taxon is selected when it is shrunk by less than half and the posterior probability that its coefficient has the other sign is at most 0.10.
- `cores = 2` runs the two chains side by side (Mac and Linux).
- Check `print(fit)`: R-hat should be below 1.1. If it is not, use longer chains (`n_iter`, `burn`).

## 📖 Citation

If you use this code, please cite:

Saha, S. and Peterson, C. B. (2026). Graph-Adaptive Horseshoe for Compositional Regression. [arXiv:2608.17858](https://arxiv.org/abs/2608.17858).

```bibtex
@article{saha2026graph,
  title={Graph-Adaptive Horseshoe for Compositional Regression},
  author={Saha, Satabdi and Peterson, Christine B},
  journal={arXiv preprint arXiv:2608.17858},
  year={2026}
}
```


## 📬 Contact

For questions or collaborations, reach out to [Satabdi Saha](mailto:ssaha27@buffalo.edu)
