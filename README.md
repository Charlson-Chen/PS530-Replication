# Taiwan Recognition and Chinese Development Finance in Africa

PS 530 · Fall 2026 · University of Illinois Urbana-Champaign

This R replication examines Table 1, columns 2 and 3, of [Dreher et al. (2018), Apples and Dragon Fruits](https://doi.org/10.1093/isq/sqx052). It compares ODA and OOF/vague commitments across 644 recipient-years in 50 countries. The extension tracks four recognition changes and refits the fixed-effects model after omitting each recipient in turn.

## Reproduce the analysis

1. Download the supplementary materials from the linked article and extract `dragon_fruits.dta`. Place it beside `replication.R`. The original data are not redistributed here.
2. Install R and run `install.packages("haven")` once in R.
3. From the repository root, run the following in a terminal.

```sh
Rscript --vanilla replication.R dragon_fruits.dta results
```

The script regenerates the CSV tables, figures and R session information in `results/`. Use another output directory to preserve the supplied results.

## Reading the results

- `table1.csv` contains the paired replication estimates. `specifications.csv` compares adjustment choices and the cross-outcome contrast.
- `D7_slope.csv` reconstructs the appendix estimate using its own auxiliary regression. `oda_models.csv` keeps the Table 1 DAC residual fixed across adjusted models.
- `trajectories.csv` and `all_omissions.csv` document the timing and influence checks. The annual observations cannot establish the order of diplomatic and financing decisions.

![Recorded log ODA by outcome year for four switching recipients](results/paths.png)

Orange points indicate recognition in the prior year. The dashed line marks the first outcome year with a change in lagged recognition.
