## Output File Mapping (Repository ↔ Manuscript)

All tables and figures were generated directly by `run_all.R` (which calls `R00_config_and_data.R`, `R01_pipeline_and_models.R`, and `R02_tables_and_figures.R`) and saved under `revision_outputs/`. Filenames are kept exactly as written by the scripts to preserve full reproducibility.

### Tables (`revision_outputs/`)

| Repository File | Manuscript Reference | Description |
| :--- | :--- | :--- |
| `Table1_Overall_Test_Performance.csv` | *(Update to final Table #)* | Overall test-set performance metrics across models |
| `Table1B_Paired_Comparisons_SVR.csv` | *(Update to final Table #)* | Paired statistical comparisons against SVR |
| `Table2_Subgroup_Performance.csv` | *(Update to final Table #)* | Subgroup performance breakdown |
| `Table3A_GBM_Tuning_Audit.csv` | *(Update to final Table #)* | GBM hyperparameter tuning audit |
| `Table3B_RF_Importance_Stability.csv` | *(Update to final Table #)* | Random Forest feature importance stability |
| `Table3C_Birth_Anchor_Sensitivity.csv` | *(Update to final Table #)* | Birth-weight anchor sensitivity analysis |
| `Table3D_LOCO_Validation.csv` | *(Update to final Table #)* | Leave-one-country-out (LOCO) validation results |

### Figures (`revision_outputs/figures/`)

| Repository File | Manuscript Reference | Description |
| :--- | :--- | :--- |
| `Figure1_Sample_Flow_Classic` | Fig. 1 | Cohort sample-flow diagram |
| `Figure2_Trajectories_By_Country` | Fig. 2 | Observed child weight trajectories by country |
| `Figure3_Predicted_vs_Observed` | Fig. 3 | Predicted vs. observed body weight |
| `Figure4_RF_Importance_Stability` | Fig. 4 | Random Forest variable importance stability |
| `Figure5_SVR_Residuals` | Fig. 5 | SVR residual diagnostics |
| `Figure6_SVR_Partial_Dependence` | Fig. 6 | SVR partial dependence plots |

### Additional Archived Files

* `revision_outputs/session_info.txt`: R version, operating system, and package versions used for the run.
* `revision_outputs/cache/`: Saved intermediate `.rds` objects (`cv_gbm_preds.rds`, `main_objects.rds`, `table3b_rf.rds`, `table3d_loco.rds`) included to support auditability without re-running the full (~10-hour) pipeline.

### Reproducibility Note

`run_all.R` completed cleanly with two non-fatal warnings logged in the R console:
1. A `predict.gam` factor-level warning for `Other_Rare` not appearing in the original training fit.
2. A `ggplot2` 4.0.0 deprecation notice for `geom_errorbarh()` (replaced by `geom_errorbar(..., orientation = "y")` in newer versions).
