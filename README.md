# phewas-display-threshold

Code and derived results for:

> **Display thresholds in a public GWAS browser inflate apparent tissue-specific signals in phenome-wide scans: a quantitative audit of FinnGen PheWeb**

Release **v1.2**. All versions are archived under the concept DOI `10.5281/zenodo.25338615`; the version DOI is listed on the release page.

## What the study does

1. Audits the FinnGen PheWeb JSON interface (`/api/variant/{chr}-{pos}-{ref}-{alt}`) and shows that
   endpoints with *p* > 0.05 are returned with their effect estimates masked (2,470 endpoints; 5.0-10.6%
   retain an estimate).
2. Recovers the true *p*-values of 12 randomly sampled masked endpoints from the raw summary statistics
   (12/12 > 0.05).
3. Benchmarks a **pre-specified 79-endpoint** musculoskeletal panel for an index variant (rs4252548)
   against two comparators: one **pre-screened** for null-likeness (rs2470187) and one **unscreened,
   frequency-matched** control (rs9657048). Across the single 79-endpoint family, 21 associations survive
   Benjamini-Hochberg correction (20 cartilage/bone, 1 soft tissue) and 14 survive Benjamini-Yekutieli;
   the seven visible soft-tissue associations split 4 protective / 3 risk-increasing.
4. Simulates the two-stage workflow (significance filter + post hoc subgrouping) to quantify its
   effective type I error (0.007-0.22 at 79 endpoints across the 2-5 class grid; 1.0 for rho <= 0.2 at
   phenome scale).
5. Extracts rs143383 from all 2,469 FinnGen R12 endpoints: 261 are nominally significant, of which 46
   (17.6%) survive Benjamini-Hochberg and 28 (10.7%) survive Benjamini-Yekutieli. For rs4252548 the
   corresponding figures are 8/132 (6.1%) and 7/132 (5.3%).

## What changed from v1.0

- Added the dependence-robust **Benjamini-Yekutieli** correction for every test family
  (`scripts/36_by_sensitivity.py`, `scripts/40_verify_review_flags.py`).
- Corrected the composition of the 21 panel-level survivors (20 cartilage/bone + 1 soft tissue under the
  single 79-endpoint family; the earlier "21/21 cartilage, 0/58 soft tissue" was a within-class
  correction, now reported only as a sensitivity analysis).
- Corrected the direction split of the visible soft-tissue associations (4 protective / 3 risk-increasing,
  previously reported as 6/7 protective).
- Documented the 60-endpoint soft-tissue family (`manuscript/Table_S3_soft60_family.tsv`); its smallest adjusted *p* is 0.51 across the 2,464-endpoint family and 0.32 within the 60 endpoints alone.
- Rebuilt Figure 2 under the single-family correction and removed the "negative control" label.
- Replaced the mis-specified "smallest q" for the 60-endpoint family with the adjusted *p* under the
  2,464-endpoint family (0.51; within-family value is 0.32).

## Data sources (not redistributed)

- FinnGen R12 summary statistics: `https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/`
  (per-endpoint `.gz` + `.tbi`; retrieved with tabix index and HTTP range requests).
- FinnGen PheWeb JSON API: `https://r12.finngen.fi/api/variant/` and `https://r11.finngen.fi/api/variant/`.
- Endpoint definitions: the 79-endpoint panel is listed endpoint by endpoint in
  `manuscript/Table_S2a_index_variant.tsv` and `manuscript/Table_S2b_negative_control.tsv`; the
  60-endpoint soft-tissue family in `manuscript/Table_S3_soft60_family.tsv`.

FinnGen summary statistics are not redistributed here; obtain them from the source and follow the
FinnGen terms of use.

## Layout

```
scripts/     analysis and verification scripts (Python 3.12; only matplotlib is required)
results/     every derived table cited in the manuscript
manuscript/  supplementary tables (S1, S2a, S2b, S3)
data/        README explaining the three external inputs and where to place them
```

## Reproduce

```bash
pip install -r requirements.txt
```

Scripts expect the project layout (`data/...`, `manuscript/...`, `results/...`) and write their outputs
into `results/`. The three external inputs are described in `data/README.md`; the rs4252548 phenome-wide
table can also be pointed to with the environment variable `FINNGEN_RS4252548_PHENOME`.

```bash
python scripts/24_dir3_variant_audit.py      # Table 1 (needs network)
python scripts/23_dir3_blank_validation.py   # Table S1
python scripts/27_dir3_null_compare.py       # Table 2 panel counts
python scripts/31_full_phenome_extract.py    # 2,469-endpoint extraction (~1 h, resumable)
python scripts/33_full_phenome_analysis.py   # Section 3.8 numbers
python scripts/36_by_sensitivity.py          # BH vs BY for both phenome-wide families
python scripts/40_verify_review_flags.py     # panel-level BH/BY and direction split
python scripts/42_fig2_rebuild.py            # Figure 2 (single 79-endpoint family)
python scripts/43_verify_round5.py           # the two soft-tissue survivors in the 46
python scripts/44_panel_direction_fix.py     # direction column + 60-family adjusted p
python scripts/46_unscreened_comparator.py   # unscreened comparator (5/79)
python scripts/47_refs_ledger_check.py       # reference ledger coverage
python scripts/48_build_table_s3.py          # Table S3 (60 soft-tissue endpoints)
python scripts/32_dir3_simulation.py         # Figure 4
python scripts/29_dir3_figures.py            # Figures 1 and 3
```

Expected key outputs: 46/28 survivors for rs143383, 8/7 for rs4252548, 21 (20+1) and 14 for the
79-endpoint family, 5/79 for the unscreened comparator.

## License

Code: MIT. Derived result files: CC BY 4.0.
