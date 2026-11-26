# Sparse non-Gaussian dynamic Bayesian networks for realized variance forecasting

CSE 5830 — Probabilistic Graphical Models | Fall 2026

This project studies sparse temporal graphical structure learning and probabilistic forecasts for daily realized variance, using Gamma and lognormal conditional distributions. It compares simulated graph recovery and empirical predictive performance against persistence, HAR and independent autoregressive benchmarks.

## Data and experiment design

- Ten assets: AAPL, AMZN, GLD, JPM, MSFT, NVDA, SPY, TLT, WMT, XOM.
- One-minute Parquet OHLCV input from the HF Data Library / IEX feed. See the provider's documentation and usage terms before redistribution: https://hfdatalibrary.com/pages/docs
- Sample: 2022-03-07 to 2026-11-18; 1,182 scheduled trading sessions. Five-minute previous-tick realized variance (scaled by 10,000), regular trading session only. Profile C is primary; missing dates remain in the trading-day index. The 2024-12-23 feed outage is excluded from RV estimation, not removed from the calendar.
- Chronological split: training through 2024-12-30 (709 sessions), validation through 2025-12-09 (236), test through 2026-11-18 (237).
- Horizons: 1 and 5 trading days (endpoint RV, not cumulative RV). The primary test comparisons use the same 220 eligible origins per horizon. Expanding fits update every 20 scheduled sessions.
- Model parameters are fitted on available history only; lag order and relative lambda are chosen using validation, not test outcomes. The expanding-window and M7 extensions and final robustness checks were motivated by the original test results and are exploratory.

## Models

| ID | Specification |
|---|---|
| M0 | Persistence |
| M1 | Classical HAR-RV |
| M2 | Lognormal HAR-RV |
| M3 | Gamma HAR-RV |
| M4 | Independent Gamma autoregression |
| M5 | Dense Gamma DBN |
| M6 | Sparse Gamma DBN |
| M7 | Sparse lognormal DBN |

The DBNs use lagged log RV, source-asset coefficient groups, unpenalized own-asset groups and `grpnet` group lasso. Candidate lag orders are 1, 3, 5, 10. Stability is assessed on the log-scale companion matrix. The empirical graph represents lagged predictive associations, not causal effects.

## Environment

Original environment reported: R 4.6.2, Apple Silicon macOS; arrow 26.0.1.1, data.table 1.18.6.1, grpnet 1.2, lubridate 1.9.5. Exact versions may not be available on other systems. `scripts/00_setup.R` installs missing packages only and prints session information; it is not a lockfile. Capture a local `renv.lock` if exact dependency management is desired.

Run all commands from the repository root. Place the ten files named `<TICKER>_clean_1min.parquet` in `data/raw/`. The raw files and large generated outputs are intentionally not versioned; obtain data separately with appropriate permissions. Do not commit credentials or private datasets.

## Reproduction order

Run in a terminal with Rscript available, from the project root:

```sh
Rscript scripts/00_setup.R
Rscript scripts/01_data_preprocessing.R
Rscript scripts/01_data_preprocessing_v2.R
Rscript scripts/02_exploratory_data_analysis_fixed.R
Rscript scripts/03_simulation_study.R
Rscript scripts/03b_simulation_sparsity.R
Rscript scripts/03c_simulation_expanded.R
Rscript scripts/04_empirical_model_selection.R
Rscript scripts/05_empirical_test_forecasting.R
Rscript scripts/06_empirical_expanding_window.R
Rscript scripts/07_network_analysis.R
Rscript scripts/08_sparse_lognormal_dbn.R
Rscript -e 'source("scripts/07_network_analysis.R"); network_analysis("results/empirical/M0_M7_extension/test_expanding_20sessions", "M7", "figures/network/M7")'
Rscript scripts/09_robustness_analysis.R
```

The initial strict preprocessing run provides the overlap check used by the revised preprocessing. Use the corrected EDA script, not the earlier draft. The expanded simulation uses 120 independent runs and checkpointing. Existing output directories may be overwritten by rerunning their corresponding scripts; preserve copies of any completed experiments you need to keep. Script 09 writes to a new robustness directory. Script 08 appends M7 to copies of the existing results, leaving M0–M6 files unchanged.

## Repository layout

```text
R/gamma_dbn_functions.R   reusable estimation, simulation, forecasting
scripts/                 numbered experiments and setup
 data/raw/               local input (ignored)
 data/processed/         generated panel (ignored)
 results/                generated scores, models, diagnostics (ignored)
 figures/                generated plots (ignored)
 report/                 future LaTeX, bibliography and curated figures/tables
```

## Output locations

- `results/simulation/expanded_v1_r10_s2000/`: expanded simulation summaries.
- `results/empirical/validation/`, `test_fixed/`, `test_expanding_20sessions/`: original M0–M6 experiments.
- `results/empirical/M0_M7_extension/`: combined M0–M7 outputs.
- `figures/network/M6/` and `figures/network/M7/`: directed networks and selection stability.
- `results/empirical/robustness_v1/`: GLD intraday audit, matched-lag and nine-asset refits, paired HAC tests, shared graph, signed lag heatmaps.

## Interpretation and limitations

The original-scale predictive mean for nonlinear recursive HAR is simulated and its theoretical existence has not been established. Gamma DBN multi-step means are checked analytically. Fixed versus expanding fits differ in available data; the final robustness script includes a frozen development fit (training plus validation) to help distinguish data accumulation from subsequent updates. Five-day forecasts overlap, and assets are dependent; paired comparisons aggregate losses by origin and use HAC uncertainty. The nine-asset robustness experiment retains the original test dates, while training and validation may use more valid rows. Selection frequencies across overlapping expanding windows are not independent evidence of graph recovery. The final robustness script is prepared but must be executed and verified locally before claiming its results.

## Versioning

Keep code, methodology, and the eventual report under Git. Curate small approved summary tables and final plots into `report/` as needed, subject to data-provider terms. Large raw data, generated predictions, checkpoint objects and intermediate graphics remain local. Choose a license only after confirming course and data-provider requirements.
