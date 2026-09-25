# bibdplan: planning comparisons of educational technologies with balanced incomplete block designs

Code, data and R package for the article *Comparing Educational Technologies When Each Learner Can Use Only a Few: Balanced Incomplete Block Designs, Power, and the R Package bibdplan* (Oliveira, Henning, Oliveira and Bustillos; submitted).

When each learner, or each class, can use only *k* of *v* educational technologies, a balanced incomplete block design (BIBD) lets every pair of technologies be compared equally often. The package `bibdplan` builds such designs with the position of use balanced (or with all orders within each block), computes the exact precision of every pairwise comparison and the power of the test for technologies, simulates studies under fatigue, carry-over and dropout, recommends a design for a stated scenario, and analyses the scores.

## Install the package

```r
install.packages("crossdes")
install.packages("bibdplan_0.1.0.tar.gz", repos = NULL, type = "source")
library(bibdplan)
```

The source of the package is in `bibdplan/` (R CMD check: Status OK). `tutorial.R` walks through a full example; `tutorial.out` is its output.

## Reproduce the article

R >= 4.1 with the packages `lme4` and `crossdes`. Run from this folder:

| Script | What it reproduces | Time |
|---|---|---|
| `bibd_elearning.R` | power of the BIBD(7,7,3,3,1); analysis of the real data (`martins2017_data.csv`) | < 1 min |
| `nested_power.R` | power with learners nested in classes, checked by Monte Carlo | ~5 min |
| `efficiency_exact.R` | exact check of the efficiency against a between-learner design | seconds |
| `balance_small_n.R`, `few_units_power.R` | balance and exact power with few classes | ~1 min |
| `design_comparison.R` | simulation study, BIBD(7,7,3,3,1) -> `sweep_results.csv` | ~7 min on 18 cores |
| `design_comparison_v5.R` | simulation study, BIBD(5,10,6,3,3) -> `sweep_results_v5.csv` | ~11 min on 18 cores |
| `fatigue_sensitivity.R` | sensitivity of the strong-fatigue result -> `fatigue_sensitivity.csv` | ~4 min |
| `design_comparison_summary.R` | the numbers quoted from each sweep (see the header for arguments) | seconds |
| `tutorial.R` | the tutorial listings and outputs | ~2 min |

The simulation results are included as CSV files, so the summaries can be checked without rerunning the simulations. `verify_all.py` and `verify_brm.py` check every number printed in the manuscript against these outputs (they take the manuscript source as argument). In the scripts the fatigue slope is called `delta`; in the article it is called phi.

## Data

`martins2017_data.csv` holds the 300 scores (student, mathematics domain, percentage correct) listed in Annex IV of Martins, J. E. L. V. F. (2017), *Planos em blocos incompletos equilibrados e aplicações na educação*, Master's thesis, Universidade Aberta, http://hdl.handle.net/10400.2/6263. Each of 100 ninth-grade students answered three of five domains in a BIBD with repeated blocks. The scores are anonymous and were published in the thesis; please cite the thesis when using them.

## License

MIT (see `LICENSE`).
