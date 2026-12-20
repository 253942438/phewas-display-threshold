# Changelog

## v1.3 - 2026-12-20

- **Cross-deployment comparison** (`scripts/63`, `66`; Figure 5): of the five public PheWeb deployments,
  the three that responded (UKB-TOPMed, UKB-SAIGE, FinMetSeq) return every phenotype with its statistic
  (1,419/1,419, 1,403/1,403, 64/64; largest p = 1.0), whereas FinnGen returns 5.0-10.6%. The threshold is
  a deployment-level configuration choice. UKB-Neale was unavailable (HTTP 503) and the MGI BioVU
  dataset does not carry these variants.

## v1.2 - 2026-12-20

Adds three analyses that answer "is the test family really made of independent tests, and was this a
one-off snapshot?":

- **Endpoint dependence quantified** (`scripts/55`, `56`): 156 of the 2,469 endpoints are strict
  code-level children of another endpoint (83 parents, maximum depth 2); in 23 of those 156 pairs the
  child has more cases than its parent; ten endpoints explicitly encode an osteoarthritis definition
  whose case counts sum to 403,213 records drawn from a shared pool.
- **Reconstruction cost measured**: extracting one variant across all 2,469 endpoints took 810.3 minutes
  of wall-clock (about 20 s per endpoint, eight threads, including index downloads and retries).
- **Third release audited** (`scripts/58`): FinnGen R13 (2,754 endpoints) shows the same rule — 5.6% to
  11.0% of endpoints carry an estimate and the largest displayed p-value is 0.0498.
- Discussion recommendations condensed into **Table 3**, a reporting checklist.

## v1.1 - 2026-12-19

Numbers changed relative to v1.0; the conclusions are unchanged in direction.

- **Benjamini-Yekutieli (BY)** added for every family: rs143383 46 -> 28 survivors (17.6% -> 10.7%),
  rs4252548 8 -> 7 (6.1% -> 5.3%), 79-endpoint panel 21 -> 14.
- **Panel composition corrected**: under the single pre-specified 79-endpoint family the 21 survivors are
  20 cartilage/bone + 1 soft tissue (M13_CALCIFICTEND, q = 0.048). The previous "21/21 cartilage and 0/58
  soft tissue" reflected a within-class correction, which is now reported only as a sensitivity analysis.
- **Soft-tissue direction corrected**: 4 protective / 3 risk-increasing (previously "6 of 7 protective").
- **Two soft-tissue endpoints among the 46 rs143383 survivors are now disclosed** (meniscus derangement,
  trigger finger; both risk-increasing), so the claim is "no protective soft-tissue cluster survived".
- **60-endpoint soft-tissue family** documented (Table S3); its adjusted p under the 2,464-endpoint family
  is 0.51 (the earlier value of 0.51 was correct but had been described as a within-60 quantity; that
  within-family value is 0.32).
- Figure 2 rebuilt under the single-family correction.

## v1.0 - 2026-12-17

First release (DOI 10.5281/zenodo.25338616).
