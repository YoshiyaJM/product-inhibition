# Product Inhibition in Template Replication

C++ simulation and numerical-analysis codes, archived numerical inputs, and Jupyter notebooks accompanying the manuscript **“Lower Error Threshold: Excessive Accuracy Leads to Product Inhibition in Template Replication.”**

## Contents

- `src/`: classical quasispecies model, quasispecies model with product inhibition, explicit polymerization model, ideal proofreading, decoupled-error calculation, and threshold extraction.
- `data/`: numerical inputs used by the plotting notebooks (including `data/e/` for classical Eigen-model data).
- `plotting/`: Jupyter notebooks for main-text and supplementary figures, plus a sweep-analysis notebook for regenerating the maximum-accuracy summaries.

## Requirements

- C++17 compiler
- GNU Scientific Library (GSL) headers/libraries for the two product-inhibition solvers and the decoupled-error solver
- Python 3 with NumPy, Pandas, Matplotlib, and Jupyter Notebook

## Build

```sh
make                 # all six C++ programs (requires GSL)
make standalone      # EigenRun, extract_Ac_thresholds, kpinf_Ac_thresholds; no GSL
```

Executables are generated under `bin/` (excluded from version control).

## Reproduce figures from archived data

From the repository root:

```sh
python3 -m pip install -r requirements.txt
cd plotting
jupyter notebook
```

Run `main_text_figures_clean.ipynb` and `supplemental_figures_S2_S3_S4.ipynb` to reproduce the figures.

## Model I solver and maximum-accuracy summaries

The deterministic Model I solver does not require a random seed. For example, from the repository root:

```sh
./bin/qsm_pi_N_v7 3 1.0 100.0 0.0
```

Arguments are `L kf kr Delta_start`; the solver sweeps Delta from the starting value to below 5 in steps of 0.01. The archived `qsmpiL*_K100` files use the four-argument form. Historical `para_*` data were generated separately; see `docs/figure_code_index.md`.

Open `plotting/analyze_testL_K100.ipynb` and run all cells with `XP = 0.5`, then with `XP = 0.9`, to regenerate the two `data/max_accuracy_summary_*.csv` files from the archived forward-continuation sweeps. The notebook also produces exploratory plots, which are not the final manuscript figures.
