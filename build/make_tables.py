"""Per-gene table (markdown) from per_gene_results.tsv."""
import sys, pandas as pd
T = pd.read_csv(sys.argv[1], sep="\t"); L = []
for fs, lab in (("F1", "F1: sequence/physicochemical features"), ("F2", "F2: F1 + AlphaMissense score")):
    t = T[T.fs == fs]
    L += [f"### {lab}", "", "| Gene | n | LoF | Residues | AUROC random | AUROC residue-grouped | AUROC block | Inflation (95% CI) | AlphaMissense zero-shot |", "|---|---|---|---|---|---|---|---|---|"]
    for r in t.itertuples():
        L.append(f"| {r.gene} | {r.n} | {r.n_lof} | {r.n_res} | {r.AUC_R:.3f} | {r.AUC_G:.3f} | {r.AUC_B:.3f} | {r.infl:+.3f} ({r.infl_lo:.3f} to {r.infl_hi:.3f}) | {r.AM_zeroshot:.3f} |")
    L.append("")
L.append("Inflation = AUROC(random split) - AUROC(residue-grouped split); 95% CI from 1,000 residue-cluster bootstrap resamples.")
open(sys.argv[2], "w").write("\n".join(L) + "\n"); print("\n".join(L))
