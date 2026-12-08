# Figure–data–code index

| Manuscript figure | Plotting cell | Data files | Main generating code |
| --- | --- | --- | --- |
| Fig. 2(a) | `main_text_figures_clean.ipynb`: cell 3 | `para_L{3,6,9}_kr_100`, `e/eigenL{3,6,9}` | `qsm_pi_N_v7.cpp` / historical QSM solver (see note), `EigenRun.cpp` |
| Fig. 2(b) | Main notebook cell 3 | Theory expressions in notebook | Analytical |
| Fig. 3(a) | Main notebook cell 4 | `kprL9_*_K100`, `kp_xp_*_L9`, `kpredL9`, `e/eigenL9` | `kpr-pi_N_v11_scaled_damped_newton.cpp`, various historical comparison solvers |
| Fig. 3(b) | Main notebook cell 4 | `kpinf_thresholds`, `max_accuracy_summary_*.csv` | `kpinf_Ac_thresholds.cpp`; `plotting/analyze_testL_K100.ipynb` (maximum-accuracy CSVs) |
| Fig. S1 | `supplemental_figures_S2_S3_S4.ipynb`: cell 2 | `qsmpiL*_K100` | `qsm_pi_N_v7.cpp` (verify exact historical settings) |
| Fig. S4 | Supplement notebook cell 3 | `testL*_*_K100` | `kpr-pi_N_v11_scaled_damped_newton.cpp` |
| Fig. S2 | Supplement notebook cell 4 | `mu_binding_mu_error_L{3,6,9}_K100.dat` | `qsm_pi_mu_binding_mu_error_heatmap.cpp` |

Cell numbers are one-based, including Markdown cells. The main notebook produces `Fig2_main.pdf` and `Fig3_main.pdf`; the supplemental notebook produces `FigS1_heatmap_modelI_grayscale.pdf`, `FigS2_decoupled_binding_copying_heatmaps_L3_L6_L9.pdf`, and `FigS4_heatmap_modelII_grayscale.pdf`. Numerical runs in `para_*` and `qsmpi*` differ; do not assume one generator exactly reproduces both without validation.
