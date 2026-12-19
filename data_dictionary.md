# Data dictionary

| File | Columns | Notes |
|---|---|---|
| results/r12_api_audit.csv | rsid, variant_id, n_total, n_shown, n_blank, pct_shown, p_min, p_max_shown | Interface audit, FinnGen R12 |
| results/r11_vs_r12.csv | release, variant, n_endpoints, n_shown, pct_shown, p_min_shown, p_max_shown | Interface audit, R11 vs R12 |
| results/blank_validation_summary.csv | n_sampled, n_p_gt_005, min_p, max_p, median_p | 12 masked endpoints recovered from raw summary statistics |
| results/panel79_index_vs_null.csv | per-variant panel counts; `direction` = protective/risk split among visible soft-tissue endpoints | Table 2 |
| results/panel_by_sensitivity.csv | variant, n_tests, n_nominal, bh_survivors, by_survivors, c_m, soft/cartilage counts and direction split | Panel-level BH vs BY |
| results/by_sensitivity.csv | variant, n_tests, n_displayed, bh_survivors, bh_pct, by_survivors, by_pct, c_m | Phenome-wide BH vs BY |
| results/phenome_soft_q.csv | family, n_tests, n_visible, min_q | 60 soft-tissue family (within-family) and the 2,464-endpoint family |
| results/unscreened_comparator.csv | endpoint, tissue_class, rsid, beta, se, OR, p, nominal, direction | 79-endpoint panel for rs9657048 |
| results/simulation.tsv | scenario grid (n_endpoints, n_classes, rho, P_ge3..P_ge6) | Figure 4 |
| results/full_phenome_summary.csv | counts for the 2,469-endpoint extraction (rs143383) | Section 3.8 |
| results/panel79_effectsize.csv | median abs log OR, all vs visible | Legacy (v1.0); not used in v1.1 analyses |
| results/phenome_effectsize_check.csv | scope, n, median abs effect, all vs visible | Sanity check of the effect-size medians (Section 3.8) |
| manuscript/Table_S1_masked_validation.tsv | 12 sampled masked endpoints and their raw p-values | Table S1 |
| manuscript/Table_S2a_index_variant.tsv | 79 endpoints for rs4252548: class, OR, CI, p, FDR | Table S2a |
| manuscript/Table_S2b_negative_control.tsv | 79 endpoints for rs2470187 | Table S2b |
| manuscript/Table_S3_soft60_family.tsv | 60 soft-tissue endpoints for rs4252548: OR, CI, p, adjusted p (2,464), q (60), direction | Table S3 |
