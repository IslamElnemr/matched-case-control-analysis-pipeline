# Matched Case-Control Study: Comparison and Logistic Regression Pipeline (R)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25097497.svg)](https://doi.org/10.5281/zenodo.25097497)

A reproducible R workflow for a **1:1 matched case-control study** (`n = 130`; 65 cases, 65 controls) with skewed laboratory outcomes and a rare binary outcome. It is demonstrated on thyroid function, thyroid autoimmunity and thyroid ultrasound findings in inflammatory bowel disease (IBD) versus healthy controls.

> **Data notice:** Synthetic data modelled on a real clinical research project; original data withheld for confidentiality.
>
> `R/00_generate_synthetic_data.R` simulates cases and controls from two separate Gaussian copulas built only from aggregate parameters, so the groups can differ in spread as well as in location. Controls are then paired to cases on sex and nearest age. Abnormal flags and thyroid function patterns are derived from fixed reference ranges.

---

## Statistical methods demonstrated

| Step | Methods |
| :--- | :--- |
| Group comparisons | Wilcoxon rank-sum test with Hodges-Lehmann location shift and 95% CI; Fisher's exact test (Monte Carlo for multi-level patterns) |
| Adjusted location differences | Median (quantile) regression adjusted for age with bootstrap standard errors (`quantreg`) |
| Rare binary outcome | Logistic regression (unadjusted, age-adjusted, age- and sex-adjusted) with profile-likelihood CIs; events-per-variable check; Firth penalised logistic regression (`logistf`) |
| Matched design | Conditional logistic regression on matched sets (`survival::clogit`) and exact McNemar test on discordant pairs |
| Subgroups | Findings by IBD subtype with Fisher's exact test |
| Figures | 300-dpi boxplots on a log scale, prevalence bars with Wilson CIs, forest plot comparing odds ratios across models |

---

## Repository structure

```text
matched-case-control-analysis-pipeline/
├── run_all.R                         # Runs the full pipeline
├── R/
│   ├── 00_install_packages.R
│   ├── 00_generate_synthetic_data.R  # data/synthetic_matched_case_control_n130.csv
│   ├── 01_statistical_analysis.R     # Tables 1-6
│   ├── 02_generate_figures.R         # Figures 1-3
│   ├── utils_synthetic.R             # Gaussian-copula simulator
│   └── utils_stats.R                 # Formatting helpers
├── data/
└── output/ (tables/, figures/)
```

## Quick start

```r
source("R/00_install_packages.R")  # first time only
source("run_all.R")
```

Tested with R 4.6. Required packages: `dplyr`, `tidyr`, `ggplot2`, `scales`, `quantreg`, `logistf`, `survival`.

---

## Sample outputs (synthetic data)

### Thyroid laboratory values by group
![Thyroid laboratory values](output/figures/Figure1_thyroid_labs_by_group.png)

### Odds ratios across models
![Odds ratio models](output/figures/Figure3_odds_ratio_models.png)

---

## Author

**Islam Elsayed Elnemr**, MBBCh, M.Sc., FCCS
- ORCID: [0000-0002-4415-7304](https://orcid.org/0000-0002-4415-7304)
- GitHub: [github.com/IslamElnemr](https://github.com/IslamElnemr)

## How to cite

See [`CITATION.cff`](CITATION.cff).

## License

MIT License. See [LICENSE](LICENSE).
