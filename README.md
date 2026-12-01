# sge-evidence-leakage

Code, analysis plans and results for:

Thakar SB, Ghorpade PN. *Machine Learning Evaluation Bias: Residue-Level Leakage and Region Shift Overstate Clinical Variant Evidence Strength.* Manuscript submitted for publication, 2026.

The study asks how the choice of cross-validation split changes the ACMG/AMP computational evidence strength (PP3/BP4 likelihood ratios) that supervised variant effect predictors appear to provide. It uses saturation genome editing (SGE) data for 16,698 missense substitutions in BAP1, BARD1, BRCA1, BRCA2, RAD51C and TP53, ClinVar classifications, and an independent BRCA1 SGE data set (Dace et al.).

## Contents
| Path | What it is |
|---|---|
| `leakbench/run_benchmark.py` | LightGBM benchmark with random, residue-grouped and contiguous-block five-fold cross-validation; AUROC inflation, residue-cluster bootstrap, sign test, DerSimonian–Laird pooling |
| `leakbench/leakcheck.py` | Leakage checker: residues and identical substitutions shared between training and test folds; `positive_control()` builds a leaked split that must be flagged. `python -m leakbench.leakcheck variants.tsv --fold-col fold` |
| `tests/leaky_example.tsv` | Deliberately leaky example for the checker |
| `build/` | Pre-registered plan for the split comparison (with SHA-256), input loader (`t2_split_inflation.py`), freezing and table scripts |
| `results/` | Per-gene AUROC and inflation results and run log |
| `evidence/plans/` | Pre-registered plans for the evidence-strength analysis, ClinVar validation and independent replication (with SHA-256 checksums) and the post hoc noise-control note |
| `evidence/scripts/` | `evidence_leakage.py`, `posthoc_noise_control.py`, `clinvar_validation.py`, `dace_replication.py` |
| `evidence/clinvar/` | ClinVar extract retrieved 30 November 2026 (compact format described in its README) |
| `evidence/out/` | All result tables and summaries reported in the manuscript |

## Input data (not redistributed)
The frozen benchmark table (`data/benchmark_6genes.tsv`; checksum in `data/SHA256SUMS`) combines published SGE functional classes with AlphaMissense scores. Several SGE source repositories carry no licence, and AlphaMissense is CC BY-NC-SA 4.0, so the table is not redistributed here. It is rebuilt from the SGE class table produced by the companion repository https://github.com/sambhajithakar/sge-splicing-blind-spot (Zenodo 10.5281/zenodo.24680275) with `build/t2_split_inflation.py` and `build/freeze_input.py`; `sha256sum -c data/SHA256SUMS` confirms an identical rebuild. Sources: Findlay et al. 2018 (BRCA1), Huang et al. 2025 (BRCA2), Waters et al. 2024 (BAP1), Olvera-León et al. 2024 (RAD51C), Funk et al. 2025 (TP53), Woo et al. 2025 preprint (BARD1), AlphaMissense (Cheng et al. 2023; https://storage.googleapis.com/dm_alphamissense/). Independent replication: Dace et al., https://github.com/phoebedace/BRCA1_SGE_HAP1_HMEC (commit 37fc69b, MIT).

## Reproduction
    bash run_all.sh                       # six-gene split benchmark (about 2.5 min on 4 CPUs)
    python evidence/scripts/evidence_leakage.py data/benchmark_6genes.tsv leakbench/run_benchmark.py evidence/out
    python evidence/scripts/posthoc_noise_control.py data/benchmark_6genes.tsv leakbench/run_benchmark.py evidence/scripts/evidence_leakage.py evidence/out
    python evidence/scripts/clinvar_validation.py data/benchmark_6genes.tsv leakbench/run_benchmark.py evidence/scripts/evidence_leakage.py evidence/clinvar/clinvar_compact_2026-11-30.txt evidence/out
    python evidence/scripts/dace_replication.py data/benchmark_6genes.tsv leakbench/run_benchmark.py evidence/scripts/evidence_leakage.py <dace_missense.tsv> <AlphaMissense_aa_substitutions.tsv.gz> evidence/out

Software: Python 3.13, LightGBM 4.7.0, scikit-learn 1.9.1, NumPy 2.5.3, pandas 3.0.5, SciPy 1.18.1 (`requirements.txt`). Re-running from the frozen input reproduced the original run to a maximum absolute difference of 5.2 × 10^-6.

## Licences
Code: MIT (`LICENSE`). Plans, result tables and summaries: CC BY-NC-SA 4.0, because they include values derived from AlphaMissense. ClinVar data are in the public domain.

## Use of a large language model
Claude (Anthropic) was used under the authors' direction to write and run the analysis code; the authors take responsibility for the content.
