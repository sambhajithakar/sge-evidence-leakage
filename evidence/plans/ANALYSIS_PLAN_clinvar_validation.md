# Pre-registered plan: ClinVar validation of leakage-induced evidence overstatement (written 2026-11-30 ~17:05Z, before ClinVar data are retrieved)

## Question
Does the evidence overstatement found against SGE labels (ANALYSIS_PLAN_evidence_leakage.md) also hold against clinical truth (ClinVar expert/multi-submitter classifications)?

## ClinVar truth set
- Retrieved via NCBI E-utilities (esearch + esummary, db=clinvar) in the researcher's browser, genes BAP1, BARD1, BRCA1, BRCA2, RAD51C, TP53; retrieval date recorded.
- Keep germline classification Pathogenic, Likely pathogenic, Pathogenic/Likely pathogenic (label 1) or Benign, Likely benign, Benign/Likely benign (label 0). Conflicting/VUS excluded.
- Review status ≥ 2 stars: "criteria provided, multiple submitters, no conflicts", "reviewed by expert panel", "practice guideline".
- Single amino-acid substitution (missense) matched to the frozen benchmark by gene, protein position, reference and alternate residue (protein_change field). Unmatched variants dropped.
- Circularity sensitivity (secondary): keep only classifications with last-evaluated date before the gene's SGE publication (BRCA1 2018-09-12; BAP1 2024; RAD51C 2024; TP53 2025; BRCA2 2025; BARD1 2025, using Jan 1 of the year when only year is known).

## Predictions and thresholds (unchanged from the evidence-leakage analysis)
Same frozen benchmark, LightGBM, F2 (primary) and F1, seeds 1–5, out-of-fold predictions under R (random), B (block) and R' (independent random split, seed s mod 5 + 1, noise control, now pre-registered). PP3/BP4 thresholds derived on SGE labels from R predictions exactly as before.

## Endpoints
- Clinical LR at each threshold computed with ClinVar labels (same formulas, +0.5 continuity correction), pooled across the 6 genes (each gene's thresholds applied to its own variants, counts summed over genes for each level and seed).
- Primary (F2): leakage-attributable clinical shortfall = mean over levels and seeds of [log10 LR_R' − log10 LR_B] oriented so positive = weaker evidence on unassayed regions (for BP4, sign flipped). 95% CI from 1000 bootstrap resamples of ClinVar variants clustered by residue (seed 1). Positive if CI lower bound > 0. Null otherwise; reported either way.
- Secondary: (i) number and % of ClinVar P/LP variants that receive any BP4 under R vs B (dangerous false benign); B/LB receiving any PP3; (ii) per-gene results where ≥ 10 P/LP and ≥ 10 B/LB; (iii) F1; (iv) circularity sensitivity; (v) AlphaMissense zero-shot clinical LRs at its own SGE-derived thresholds for reference.
- If fewer than 50 P/LP or 50 B/LB matched variants overall, the validation is declared underpowered and reported descriptively only.
