# External inputs

This repository does not redistribute FinnGen data. Three files are needed to re-run the scripts.

| File | Used by | Where to get it |
|---|---|---|
| `data/raw/dir3_out/full_phenome/rs143383_phenome.tsv` | `36_by_sensitivity.py` | rs143383 extracted from the FinnGen R12 summary statistics (`scripts/31_full_phenome_extract.py`) |
| `data/raw/dir3_out/full_phenome_2469.tsv` | `36, 40, 43, 44, 48` | rs4252548 extracted from the same release; can be set with `FINNGEN_RS4252548_PHENOME` |
| `data/raw/dir3_out/nullpanel_random/*.tsv` | `46_unscreened_comparator.py` | one file per endpoint, the unscreened comparison variant rs9657048 |

Column conventions are those of the FinnGen summary-statistics release files. `scripts/31_full_phenome_extract.py`
documents the extraction (tabix index + HTTP range requests) and is resumable.
