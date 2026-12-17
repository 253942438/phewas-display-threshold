# phewas-display-threshold

Code and derived results for the manuscript:

> **Display thresholds in a public GWAS browser inflate apparent tissue-specific signals in phenome-wide scans: a quantitative audit of FinnGen PheWeb**

## What the study does

1. Audits the FinnGen PheWeb JSON interface (`/api/variant/{chr}-{pos}-{ref}-{alt}`) and shows that endpoints with p > 0.05 are returned with their effect estimates masked.
2. Recovers the true p-values of 12 randomly masked endpoints from the raw summary statistics (12/12 > 0.05).
3. Re-runs a 79-endpoint musculoskeletal panel for an index variant and a frequency-matched negative control (rs2470187), showing that a variant with no known association reproduces the same "tissue-concordant" pattern.
4. Simulates the two-stage workflow (significance filter + post hoc subgrouping) to quantify its effective type I error.
5. Extracts rs143383 from all 2,469 FinnGen R12 endpoints: 261 are nominally significant, of which 46 (17.6%) survive Benjamini-Hochberg correction.

## Data sources (not redistributed here)

- FinnGen R12 summary statistics: `https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/` (per-endpoint `.gz` + `.tbi`; retrieved with tabix index and HTTP range requests).
- FinnGen PheWeb JSON API: `https://r12.finngen.fi/api/variant/` and `https://r11.finngen.fi/api/variant/`.
- The 79-endpoint panel definition is described in the manuscript; endpoint codes are listed in `results/panel79_index_vs_null.csv` and the supplementary tables.

We do not redistribute FinnGen summary statistics; users must obtain them from the source above and follow the FinnGen terms of use.

## Reproduce

```bash
pip install -r requirements.txt
python scripts/24_dir3_variant_audit.py        # Table 1
python scripts/23_dir3_blank_validation.py     # Table S1
python scripts/26_dir3_null_panel.py           # negative-control extraction (long; needs network)
python scripts/27_dir3_null_compare.py         # Table 2
python scripts/31_full_phenome_extract.py      # 2,469-endpoint extraction (≈1 h, resumable)
python scripts/33_full_phenome_analysis.py     # Section 3.8 numbers
python scripts/32_dir3_simulation.py           # Figure 4
python scripts/29_dir3_figures.py              # Figures 1-3
```

Each script writes its outputs next to itself; `results/` holds the exact CSVs used for the numbers reported in the manuscript.

## License

Code: MIT. Derived result files: CC BY 4.0.
