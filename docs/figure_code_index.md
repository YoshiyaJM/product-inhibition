# Figure–data–code index

| Manuscript figure | Plotting cell | Data files | Main generating code |
| --- | --- | --- | --- |
| Fig. 2(a) | `main_text_figures_clean.ipynb`: cell 2 | `para_L{3,6,9}_kr_100`, `e/eigenL{3,6,9}` | `qsm_pi_N_v7.cpp` / historical QSM solver (see note), `EigenRun.cpp` |
| Fig. 2(b) | Main notebook cell 2 | Theory expressions in notebook | Analytical |
| Fig. 3(a) | Main notebook cell 3 | `kprL9_*_K100`, `kp_xp_*_L9`, `kpredL9`, `e/eigenL9` | `kpr-pi_N_v11_scaled_damped_newton.cpp`, various historical comparison solvers |
| Fig. 3(b) | Main notebook cell 3 | `kpinf_thresholds`, `max_accuracy_summary_*.csv` | `kpinf_Ac_thresholds.cpp`, `extract_Ac_thresholds.cpp` |
| Supplement Model I | `supplemental_figures_S2_S3_S4.ipynb`: cell 2 | `qsmpiL*_K100` | `qsm_pi_N_v7.cpp` (verify exact historical settings) |
| Supplement Model II | Supplement notebook cells 4–7 | `testL*_*_K100` | `kpr-pi_N_v11_scaled_damped_newton.cpp` |
| Supplement decoupled errors | Supplement notebook cell 14 | `mu_binding_mu_error_L{3,6,9}_K100.dat` | `qsm_pi_mu_binding_mu_error_heatmap.cpp` |

The names in some notebook comments are historical and should be matched to the final manuscript independently. Numerical runs in `para_*` and `qsmpi*` differ; do not assume one generator exactly reproduces both without validation.
