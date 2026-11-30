# Pre-registered plan: independent replication of the false-BP4 increase on truly unassayed BRCA1 regions (written 2026-11-30 ~17:12Z; the FINAL test, approved by Sambhaji 17:07Z)

## Independent dataset
Dace et al. (Nat Genet 2026; medRxiv 2025 doi 10.1101/2025.08.11.25333423) BRCA1 SGE in HAP1, processed file data/processed/brca1_dace2025_hap1_missense_protein.tsv (from github.com/phoebedace/BRCA1_SGE_HAP1_HMEC commit 37fc69b, MIT). Only variants in regions NEVER assayed in the training data (Findlay 2018 benchmark covers residues 1–101 and 1631–1855): exons 6, 10, 11, 12 (residues 101–1452, excluding the 3 exon-6 variants at residues already in the benchmark). Before writing this plan only label counts were inspected (no predictions): 1,688 new-region variants, 59 LoF, 1,571 Neutral, 58 Intermediate/mixed.
Labels: dace_hap1_class "LoF" = 1, "Neutral" = 0; Intermediate and mixed classes excluded. Primary set excludes variants with dace_spliceai_max ≥ 0.2 (splice-disrupting; outside missense-predictor scope); sensitivity includes them.

## Model, thresholds (unchanged)
LightGBM, F2 (primary) and F1 features as in run_benchmark.py (relpos computed with the benchmark maximum position 1855), seeds 1–5. Thresholds derived exactly as before on random-split (R) out-of-fold predictions of the Findlay BRCA1 benchmark. Deployment model: trained on all 1,697 benchmark BRCA1 variants with the same seed, then applied to the Dace new-region variants. AlphaMissense from data/raw/alphamissense (official release).

## Single primary endpoint
False-BP4 rate = fraction of LoF variants receiving any BP4 (BP4 supporting threshold). Claimed = rate among Findlay LoF variants under an independent random split R' (seed s mod 5 + 1), as in the noise control. Realised = rate among Dace new-region LoF variants. Both averaged over seeds 1–5 (F2).
SUCCESS (replication) if realised − claimed > 0 with residue-cluster bootstrap 95% CI (1000 resamples of Dace LoF residues and Findlay LoF residues, seed 1) excluding 0. "Doubling" is called replicated only if additionally realised/claimed ≥ 1.5. Otherwise NOT replicated; reported as such.

## Secondary (reported regardless)
S1 Leakage-specificity control: the same claimed vs realised false-BP4 rates for zero-shot AlphaMissense at its own Findlay-derived BP4 supporting threshold. Difference-in-differences (F2 − AlphaMissense) with the same bootstrap; if AlphaMissense rises as much as F2, the increase reflects region shift rather than leakage, and will be stated so.
S2 F1 features. S3 including splice-disrupting variants. S4 false-PP3 rate among Neutral variants (claimed vs realised). S5 realised likelihood ratios at all six levels on Dace new regions.
No further tests after this one.
