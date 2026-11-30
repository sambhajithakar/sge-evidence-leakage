# Pre-registered analysis plan: does residue-level leakage inflate ACMG/AMP evidence strength? (written 2026-11-30, before any computation)

## Question
Supervised predictors trained on MAVE/SGE data (e.g. FuncVEP, Nat Genet 2026) are being proposed as sources of PP3/BP4 evidence and to impute unassayed regions. Their score thresholds for evidence strength are calibrated on cross-validated predictions. We ask: when calibration uses random-split cross-validation (residue leakage), how much is the claimed ACMG/AMP evidence strength overstated relative to what the same thresholds deliver on residues/regions the model has never seen?

Literature check (2026-11-30): Shang, Badonyi & Marsh 2026 (bioRxiv 10.64898/2026.03.27.714777) introduced mean evidence strength (MES) but did not study split leakage. Vieira/Lin/Wilke 2026, Zhang 2026, Protify, Arnoult 2026, Havlasek 2026 (10.64898/2026.10.30.763022) study leakage/benchmarks with AUROC, not evidence strength. No 2025–2026 paper found that measures leakage-induced overstatement of ACMG evidence strength.

## Data and models (frozen, unchanged)
- 106_curr_bioinf/leakbench/data/benchmark_6genes.tsv (16,698 SGE missense variants; BAP1, BARD1, BRCA1, BRCA2, RAD51C, TP53), sha256 in data/SHA256SUMS. cls 1 = SGE loss of function (pathogenic proxy), 0 = functional.
- Same LightGBM, features and split functions as run_benchmark.py. Primary feature set F2 (with AlphaMissense; realistic); F1 secondary.
- Out-of-fold (OOF) predictions for splits R (random), G (residue-grouped) and B (contiguous block = unassayed region), seeds 1–5.

## Evidence calibration (prior-free, OddsPath-style; Tavtigian 2018 likelihood-ratio cut-offs)
- PP3 levels: supporting LR+ ≥ 2.08, moderate ≥ 4.33, strong ≥ 18.7. LR+(t) = P(score ≥ t | cls 1) / P(score ≥ t | cls 0).
- BP4 levels: supporting LR− ≤ 1/2.08, moderate ≤ 1/4.33, strong ≤ 1/18.7. LR−(t) = P(score ≤ t | cls 1) / P(score ≤ t | cls 0).
- Continuity correction +0.5 on each count. A threshold is admissible only if ≥ 10 variants fall on the evidence side.
- For each level, the developer threshold is the most permissive admissible threshold that meets the cut-off on the derivation predictions (lowest t for PP3, highest t for BP4), searched over the unique score values.

## Primary analysis (F2)
For each gene, seed and level (6 levels): derive the threshold on R predictions ("claimed" calibration), then apply that threshold to B predictions of the same seed and compute the realized LR. Primary endpoint: realized evidence level under B vs claimed level.
- P1: proportion of (gene × level) cells, among cells claimable under R in seed 1, whose realized B level is below the claimed level (realized level = highest level whose cut-off the realized LR meets; 0 if none). Pre-declared positive if > 50% of cells are downgraded AND the pooled log10 LR shortfall (claimed cut-off vs realized, averaged over seeds, oriented so positive = weaker than claimed) has a residue-cluster bootstrap 95% CI excluding 0 (1000 resamples, seed 1 predictions, thresholds held fixed).
- Null result is reported as null.

## Secondary (all reported regardless of result)
- S1: same as primary with G instead of B (unseen residues within assayed regions).
- S2: false-evidence rates at the R-derived thresholds: fraction of variants receiving any BP4 that are SGE loss of function (false BP4, clinically the dangerous error), and fraction receiving any PP3 that are functional, as estimated under R vs realized under B.
- S3: evidence yield. Points: PP3 supporting/moderate/strong = +1/+2/+4; BP4 = −1/−2/−4. Mean absolute points per variant and the share of variants receiving ≥ moderate evidence when thresholds are calibrated honestly on B predictions vs on R predictions (each evaluated on its own predictions).
- S4: zero-shot AlphaMissense comparator: calibrate on all variants (no training, so no split); report its yield and compare with supervised F2 under B.
- S5: F1 feature set, same analyses.

## Outputs
108_evidence_leakage/out/: per-cell table (gene, seed, level, threshold, claimed LR, realized LR under G and B), summary log. Script: scripts/evidence_leakage.py. This plan is hashed (sha256) before the script is run.
