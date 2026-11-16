CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
GSL_LIBS ?= -lgsl -lgslcblas -lm
BIN_DIR := bin

.PHONY: all clean standalone
all: $(BIN_DIR)/EigenRun $(BIN_DIR)/qsm_pi_N_v7 $(BIN_DIR)/kpr-pi_N_v11_scaled_damped_newton $(BIN_DIR)/qsm_pi_mu_binding_mu_error_heatmap $(BIN_DIR)/extract_Ac_thresholds $(BIN_DIR)/kpinf_Ac_thresholds

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BIN_DIR)/EigenRun: src/EigenRun.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@
$(BIN_DIR)/qsm_pi_N_v7: src/qsm_pi_N_v7.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< $(GSL_LIBS) -o $@
$(BIN_DIR)/kpr-pi_N_v11_scaled_damped_newton: src/kpr-pi_N_v11_scaled_damped_newton.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< $(GSL_LIBS) -o $@
$(BIN_DIR)/qsm_pi_mu_binding_mu_error_heatmap: src/qsm_pi_mu_binding_mu_error_heatmap.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< $(GSL_LIBS) -o $@
$(BIN_DIR)/extract_Ac_thresholds: src/extract_Ac_thresholds.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@
$(BIN_DIR)/kpinf_Ac_thresholds: src/kpinf_Ac_thresholds.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

standalone: $(BIN_DIR)/EigenRun $(BIN_DIR)/extract_Ac_thresholds $(BIN_DIR)/kpinf_Ac_thresholds
clean:
	rm -rf $(BIN_DIR)
