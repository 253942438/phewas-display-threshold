# Data dictionary

| File | Columns | Notes |
|---|---|---|
| results/r12_api_audit.csv | rsid, variant_id, n_total, n_shown, n_blank, pct_shown, p_min, p_max_shown | Interface audit, FinnGen R12 |
| results/r11_vs_r12.csv | release, variant, n_endpoints, n_shown, pct_shown, p_min_shown, p_max_shown | Interface audit, R11 vs R12 |
| results/blank_validation_summary.csv | n_sampled, n_p_gt_005, min_p, max_p, median_p | 12 masked endpoints recovered from raw summary statistics |
| results/panel79_index_vs_null.csv | variant-level counts of nominal and FDR-significant endpoints | Table 2 |
| results/panel79_effectsize.csv | median abs log OR, all vs visible | Section 3.3 |
| results/simulation.tsv | scenario grid for the two-stage simulation | Figure 4 |
| results/full_phenome_summary.csv | counts for the 2,469-endpoint extraction | Section 3.8 |
