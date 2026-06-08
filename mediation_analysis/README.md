# Figure 5A Exploratory Temperature Mediation Analysis

This folder contains the R code used to reproduce the exploratory temperature mediation analysis.

The analysis tests whether group-associated intestinal temperature shifts are associated with microbiome beta-diversity deviation from a reference-group day centroid. Temperature is matched at the group/day/ZT level, not by one-to-one animal identity, so the result should be described as exploratory and hypothesis-supporting rather than confirmatory causal mediation.

## Inputs

The script expects two CSV files:

1. Beta-diversity PCoA scores with columns:
   `sample_id`, `day`, `group`, `zt`, `PCoA1`, `PCoA2`

2. Temperature summary with columns:
   `day`, `group`, `zt`, `mean`

Temperature days may be encoded as `Day1`, `Day28`, `Day48`; these are converted to `1d`, `28d`, `48d`.

## Run

```bash
Rscript mediation_analysis/figure5A_temperature_mediation_exploratory.R \
  --beta-scores path/to/figure2A_beta_pcoa_3day_scores.csv \
  --temperature-summary path/to/figure3A_temperature_final_zt_summary.csv \
  --outdir results/figure5A_mediation
```

Optional arguments:

- `--n-boot 500`
- `--seed 20260608`

## Outputs

- `figure5A_temperature_mediation_exploratory_summary.csv`
- `figure5A_temperature_mediation_exploratory_sample_table.csv`
- `figure5A_temperature_mediation_exploratory.png`
- `figure5A_temperature_mediation_exploratory.svg`
