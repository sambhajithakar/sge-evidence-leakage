# Analysis plan: new pre-specified tests for the BRCA1 GNN/RAG evaluation paper
Written 30 Nov 2026 before any outcome below was computed. Approved by Sambhaji (decision card, option "1 + 2").
Purpose: add genuinely new, non-splicing evidence to the GNN/RAG evaluation paper. Results will be reported whatever their direction. No splicing variables (SpliceAI, RNA score) are used, to avoid overlap with the Human Genetics splicing manuscript.

## Test 1 – Does model uncertainty flag hypomorphic (cell-type-discordant) BRCA1 variants?
Background: Dace et al. 2026 (Nat Genet) report that nearly half of HAP1 loss-of-function variants score neutral in HMECs and behave as hypomorphs.
Data: Model C (GNN, struct+annot) out-of-fold P0 conformal outputs (26_Uncertainty_Calibration/out/gnn_C_struct_annot_intervals.tsv, unchanged since Oct 2026); Dace HMEC class (data/processed/brca1_dace2025_hmec_missense_protein.tsv, column hmec_class; repo commit 37fc69b).
Groups (single-label rows only): H = "HAP1 LoF, HMEC neutral" (hypomorph candidates); C = "Concordant LoF". Rows with multiple labels are excluded.
Primary endpoint: normalised 90% interval width w = nhi90 − nlo90 of Model C.
Primary test: one-sided Mann–Whitney U, H > C, alpha 0.05. Effect size: AUROC of w for H vs C with 2,000 bootstrap 95% CI.
Secondary (pre-specified, reported regardless):
 S1. Same test for LightGBM (lgbm_seqevo_intervals.tsv).
 S2. Does uncertainty add beyond the HAP1 score magnitude? Logistic regression H vs C on the Findlay HAP1 score (score column) with and without w; likelihood-ratio test.
 S3. p_lof (Model C) H vs C (two-sided Mann–Whitney) and AlphaMissense score H vs C (two-sided), to show whether point predictors also separate the groups.
 S4. Extended group: H' = H plus "HAP1 intermediate, HMEC neutral" vs C (one-sided, same endpoint).
Interpretation rule: claim "uncertainty flags hypomorphs" only if the primary test is significant AND S2 shows added information (LRT p < 0.05). If primary is significant but S2 is not, report that uncertainty mainly tracks weaker HAP1 effects.

## Test 2 – How much do random (variant-level) splits inflate supervised performance across SGE genes?
Data: SGE binary classes for BAP1, BARD1, BRCA1, RAD51C, TP53 (102_new_novelty/out/s3_snv_scored.tsv, column cls; 1 = loss of function) and BRCA2 (data/processed/brca2_functional_calls_protein.tsv, column huang2025_hap1). Collapse to unique protein substitutions (mean class; drop substitutions with conflicting SNV classes, i.e. mean strictly between 0 and 1). Drop rows with missing class.
Features (primary set F1, no zero-shot predictor): one-hot reference and alternative amino acid, BLOSUM62, Grantham distance, hydropathy/volume/charge differences, relative position (pos / max pos in gene). Secondary set F2 = F1 + AlphaMissense score.
Model: LightGBM classifier, fixed hyper-parameters (n_estimators 300, learning_rate 0.05, num_leaves 15, min_child_samples 20, subsample 0.8, colsample_bytree 0.8), seeds 1–5.
Splits (5-fold each): R = random variant-level (StratifiedKFold); G = residue-grouped (GroupKFold by residue); B = contiguous position blocks (5 equal blocks of residues).
Metric: out-of-fold AUROC, averaged over 5 seeds.
Primary quantity: inflation I = AUROC(R) − AUROC(G) with F1, per gene; 95% CI from 1,000 residue-cluster bootstrap resamples of OOF predictions (seed 1).
Primary test: sign test across the 6 genes (one-sided, I > 0) plus random-effects pooled mean inflation (DerSimonian–Laird) with 95% CI.
Secondary: I with F2; AUROC(G) − AUROC(B); comparison with AlphaMissense zero-shot AUROC (no training, so no split dependence).
Leakage tool: package the checks used (residue overlap between train/test, duplicate substitution detection, positive-control leak test) as a standalone module leakcheck.py, and run it on each split; the positive control (deliberately leaked split) must be flagged.

## Reporting
Exact numbers, CIs and p-values in out/; deviations from this plan listed explicitly. No further tests are added after seeing results without labelling them post hoc.
