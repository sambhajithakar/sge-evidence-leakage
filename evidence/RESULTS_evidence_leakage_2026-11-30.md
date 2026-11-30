# Results: residue-level leakage overstates ACMG/AMP evidence strength (2026-11-30)
Plan: ANALYSIS_PLAN_evidence_leakage.md (sha256 effd125b8b80…45ac, hashed 16:52Z before computing). Outputs: out/summary.txt, out/cells.tsv, out/yield.tsv; post-hoc control: POSTHOC_NOTE_noise_control.md, out/posthoc_summary.txt.

## Primary (pre-registered, F2 = features + AlphaMissense; R-calibrated thresholds applied to block hold-out B)
- Downgraded cells: 32/35 (91%). Mean log10 LR shortfall 0.149 (residue-cluster bootstrap 95% CI 0.102–0.160). Pre-declared criterion met: POSITIVE.
- Secondary G (unseen residues): 29/35 downgraded; shortfall 0.062 (0.006–0.071).

## Post-hoc winner's-curse control (NOT pre-registered; added because thresholds sit at the cut-off by construction)
- Independent random split R' gives shortfall 0.012 (F2) and 0.008 (F1); 47–52% of cells "downgrade" from noise alone.
- Leakage-attributable shortfall (B − R'): F2 positive in 6/6 genes (sign p 0.016), mean 0.134 log10 = LR overstated ×1.36. G − R': 6/6, ×1.13.
- F1 (no AlphaMissense): B − R' 6/6, ×3.04; G − R' ×1.57.

## Clinical consequences
- False BP4 (SGE loss-of-function variants that receive BP4) at R-derived supporting thresholds: F2 16.8% claimed vs 19.5% on unassayed regions; F1 16.8% vs 24.5%. BRCA1 BP4_Moderate (F2): 6.6% → 12.6%; BAP1 6.0% → 11.2%.
- PP3_Strong claimed (LR 18.7) realised on unassayed regions (F2): 9.0 (BRCA2), 9.2 (TP53), 12.5 (BARD1), 13.1 (RAD51C), 14.1 (BRCA1), 16.7 (BAP1) = Moderate only.
- Honest evidence yield (thresholds calibrated on B predictions): F1 share of variants with ≥ Moderate evidence 60.7% claimed (R) → 6.8% (B). F2 55.5% (R) vs 58.8% (B), mean |points| 1.92 vs 1.79: with AlphaMissense as a feature, honest yield is preserved but no better than zero-shot AlphaMissense alone (mean |points| 1.41–2.22, ≥ Moderate 54–66%).

## Honest limitations
- SGE loss of function is a proxy for pathogenicity, not ClinVar truth; LR cut-offs are prior-free OddsPath-style (Tavtigian 2018), not acmgscaler local posterior calibration.
- F2 effect is modest (×1.36); the large effect (×3) is in the sequence-only model.
- The winner's-curse control was added after seeing results.

# ClinVar validation (pre-registered: ANALYSIS_PLAN_clinvar_validation.md, sha256 0545724c…, hashed 17:00Z before retrieval)
Data: 1,007 ≥2-star P/LP or B/LB missense records (NCBI E-utilities via the researcher's browser, 2026-11-30 17:02Z; clinvar/README.md). Matched to the benchmark: 515 variants (413 P/LP, 102 B/LB; BRCA1 167, BRCA2 116, TP53 192, BAP1 16, BARD1 13, RAD51C 11). SGE–ClinVar agreement 94–100%, so ClinVar is partly informed by SGE; pre-SGE subset (last evaluated before the gene's SGE publication): 115 variants (77 P/LP, 38 B/LB).
- PRIMARY (F2, mean leakage-attributable log10 shortfall over 6 levels): 0.017, bootstrap 95% CI −0.121 to 0.116 → NULL as pre-declared. Reason: on unassayed regions the F2 scores shift downward, so BP4 evidence becomes much weaker (shortfall 0.23–0.34 log10 at every BP4 level) while PP3 thresholds become stricter (PP3 Strong LR rises 18.6 → 97.8 because fewer variants reach it); the two directions cancel in the pre-specified average.
- Secondary (i), pre-registered — false benign evidence: ClinVar P/LP variants that receive any BP4 rise from 118/413 (29%, new random split R') to 203/413 (49%) on unassayed regions (F2). Pre-SGE subset: 19/77 (25%) → 34/77 (45%). B/LB receiving PP3: 38 → 45 of 102.
- Secondary (iii) F1: clinical shortfall 0.601 (all 6 levels weaker on B); pre-SGE 0.575. P/LP receiving BP4: 140 → 290 of 413 (34% → 70%).
- Secondary (v) zero-shot AlphaMissense at its SGE-derived thresholds: clinical LR PP3 Strong 47.6, BP4 Moderate 0.10; P/LP receiving any BP4 105/409 (26%).
Honest reading: against clinical truth, the overall evidence-strength average for the AlphaMissense-augmented model is null, but the clinically dangerous error (pathogenic variants receiving benign evidence) is confirmed and nearly doubles; for the sequence-only model all evidence levels are overstated.

# FINAL independent replication: Dace 2026 BRCA1 SGE, regions never assayed in training (pre-registered: ANALYSIS_PLAN_dace_replication.md, sha256 b9ab4836…, hashed 17:09Z)
Note on the metric: here false-BP4 = share of LoF variants that receive any BP4 (sensitivity-type), as defined in this plan; the SGE-analysis S2 figures above were the share of BP4-receiving variants that are LoF.
- 1,627 new-region variants (exons 6, 10, 11, 12; 59 LoF); primary set excludes SpliceAI ≥ 0.2 (49 LoF remain).
- PRIMARY (F2): false-BP4 claimed under random-split calibration 47.5% (Findlay LoF, R') vs realised 88.6% on Dace new-region LoF; ratio 1.87; seed-1 difference 0.371 (95% CI 0.265–0.461). Pre-declared criteria met: REPLICATED, including ≥1.5× ("near doubling").
- S1 leakage-specificity control: zero-shot AlphaMissense shows the same rise (46.3% → 87.8%, ratio 1.89). Difference-in-differences F2 − AlphaMissense −0.040 (95% CI −0.120 to 0.036). So on truly new regions the increase is NOT specific to leakage; it reflects a region shift that affects supervised and zero-shot predictors alike (BP4 thresholds calibrated in assayed, domain-rich regions do not transfer to unassayed regions).
- S2 F1: 45.4% → 100%; false-PP3 among Neutral falls (F2 46.7% → 34.0%).
- S3 including splice variants: F2 47.5% → 90.5%.
- S5 realised LRs on new regions (F2): BP4 supporting 0.89 (claimed ≤ 0.48), BP4 moderate 0.63 (claimed ≤ 0.23); PP3 levels hold (2.6, 6.6, 25.1).
Honest reading: the near-doubling of false-benign evidence on unassayed regions replicates in an independent assay, but on these new regions it is driven by region shift, which the zero-shot comparator suffers equally; the leakage-specific part is supported by the within-variant SGE and ClinVar comparisons (R' vs block), not by this replication. No further tests (per plan).
