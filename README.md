---
output:
  html_document: default
  pdf_document: default
---
# Replication Package for "Sliced $L^p$ Distributional Balancing"

This repository contains the replication code and simulation outputs for the manuscript.

> **CRITICAL NOTE ON REPRODUCTION:**
> All scripts should be executed with the R working directory set to this package root directory (`Replication_Package/`).

## 1. System and Software Requirements

### 1.1 R Environment & Package Versions
- **R Version**: >= 4.4.1
- **C++ Compiler**: A C++11 (or newer) compiler with **OpenMP** multi-threading support enabled.
- **R Packages**: All packages are available on CRAN. Below are the tested package versions:
  - *Rcpp* (1.1.2)
  - *RcppParallel* (5.1.11.2)
  - *Matrix* (1.7.5)
  - *WeightIt* (2.0.0)
  - *osqp* (1.0.0)
  - *DoubleML* (1.0.2)
  - *data.table* (1.17.8)
  - *dplyr* (1.2.0)
  - *foreach* (1.5.2)
  - *doParallel* (1.0.17)
  - *doRNG* (1.8.6.3)
  - *hal9001* (0.4.6)
  - *SuperLearner* (2.0.40)
  - *earth* (5.3.6)
  - *xgboost* (3.2.1.1)
  - *caret* (7.0.1)
  - *moonboot* (2.0.1)

To install missing dependencies:
```R
cran_packages <- c(
  "Rcpp", "RcppParallel", "Matrix", "WeightIt", "osqp", "DoubleML",
  "data.table", "dplyr", "foreach", "doParallel", "doRNG",
  "hal9001", "SuperLearner", "earth", "xgboost", "caret", "moonboot"
)
install.packages(setdiff(cran_packages, installed.packages()[, "Package"]))
```

## 2. Directory Structure
```R
Replication_Package/
├── README.md
│
├── Core/                                  # Core methodology and dependency engines
│   ├── SLDB.R                             # Proposed SLDB estimator and inference routines
│   ├── swweight.cpp                       # C++ engine for Sliced L_p distance balancing
│   ├── competitors.R                      # Benchmark weighting methods (IPW, CBPS, SKB, GKB, EB)
│   ├── RBF_kernel_C_parallel.cpp          # Parallel RBF kernel computation for SKB
│   ├── utils.R                            # Helper utility functions for SKB
│   └── SuperLearner.R                     # SuperLearner wrapper and base learners for AIPW
│
├── Data_Code/                             # Real data analysis (Section 6, Table 3)
│   ├── data_IPW_CBPS_SKB.R                # Empirical estimation: IPW, CBPS, SKB
│   ├── data_EBAL.R                        # Empirical estimation: Entropy Balancing (EBAL)
│   ├── data_GKB_EB_SLDB.R                 # Empirical estimation: GKB, EB, SLDB
│   ├── data_HAL.R                         # Empirical estimation: HAL-IPW
│   └── data_AIPW.R                        # Empirical estimation: AIPW
│
├── Sim_Code/                              # Simulation drivers (Section 5 & Appendix D)
│   ├── sim_group1.R                       # Simulation driver for IPW, CBPS, SKB, GKB, EB, SLDB
│   ├── sim_group2_AIPW.R                  # Simulation driver for AIPW
│   ├── sim_group2_EBAL.R                  # Simulation driver for Entropy Balancing (EBAL)
│   └── sim_group2_HAL.R                   # Simulation driver for HAL-IPW
│
├── Sim_Results_Raw/                       # Aggregated raw outputs, summaries, and outlier logs
│   ├── group1_main.csv                    # Raw replication outputs for group 1 (main DGP)
│   ├── group1_stress.csv                  # Raw replication outputs for group 1 (stress-test DGP)
│   ├── group2_main.csv                    # Raw replication outputs for group 2 (main DGP)
│   ├── group2_stress.csv                  # Raw replication outputs for group 2 (stress-test DGP)
│
└── Sim_Results_Summary/                   # Summary script to reproduce simulation tables
    └── make_tables.R                      # Generates summary_*.csv and Outlier_log_*.csv in Sim_Results_Raw/
```

## 3. Instructions for Reproduction
### 3.1 Reproduce Simulation Studies (Tables 1–2 and Appendix D)
Full Monte Carlo simulations ($1000$ replications across $n \in \{1000, 2000, 4000\}$) were executed on the Open Science Pool (OSPool). 
Pre-aggregated replication-level CSVs (`group1_*.csv` and `group2_*.csv`) are stored in `Sim_Results_Raw/`. 
To reproduce all simulation summary tables (`summary_main.csv`, `summary_stress.csv`) and 5-MAD outlier logs (`Outlier_log_main.csv`, `Outlier_log_stress.csv`), 
run from the package root directory:
```R
source("Sim_Results_Summary/make_tables.R")
```
To run individual simulation replications, each script in `Sim_Code/` accepts two command-line arguments: `<process_id>` (0-indexed grid row) and `<dgp_type>` (main or stress, defaulting to main). 
For example, to run the first replication under each design from the terminal:
```Bash
Rscript Sim_Code/sim_group1.R 0 main
Rscript Sim_Code/sim_group1.R 0 stress
```

### 3.2 Reproduce Real Data Analysis (Section 6, Table 3)
The 401(k) dataset is loaded directly via `DoubleML::fetch_401k()` within the scripts; no separate download is required.
To reproduce Table 3, run all five scripts in `Data_Code/` from the package root directory:
```R
source("Data_Code/data_IPW_CBPS_SKB.R")
source("Data_Code/data_EBAL.R")
source("Data_Code/data_GKB_EB_SLDB.R")
source("Data_Code/data_HAL.R")
source("Data_Code/data_AIPW.R")
```
Results are printed to the console.

## 4.Contact
For inquiries regarding code and data reproducibility, please contact Haoran Zhang (haoran32@illinois.edu).