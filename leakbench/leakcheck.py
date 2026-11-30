"""leakcheck: detect train/test leakage in variant-effect benchmarks.

Library use:
    check_split(train_df, test_df, residue_col="pos", sub_col="sub", gene_col=None)
    check_folds(df, fold_col="fold", ...)  -> per-fold report
    positive_control(df)                   -> must return True (deliberately leaked split)

Command line:
    python -m leakbench.leakcheck variants.tsv --fold-col fold [--gene-col gene]
A TSV with one row per variant, a residue column, a substitution column and a fold
column (test fold id). Exit code 1 if any fold shares residues or substitutions
between train and test.
"""
import argparse, sys
import pandas as pd

def _keys(df, col, gene_col):
    return set(zip(df[gene_col], df[col])) if gene_col else set(df[col])

def check_split(tr, te, residue_col="pos", sub_col="sub", gene_col=None):
    r = _keys(tr, residue_col, gene_col) & _keys(te, residue_col, gene_col)
    s = _keys(tr, sub_col, gene_col) & _keys(te, sub_col, gene_col)
    return {"shared_residues": len(r), "duplicate_substitutions": len(s), "leak": bool(r or s)}

def check_folds(df, fold_col="fold", residue_col="pos", sub_col="sub", gene_col=None):
    rows = []
    for k in sorted(df[fold_col].unique()):
        te, tr = df[df[fold_col] == k], df[df[fold_col] != k]
        rows.append(dict(fold=k, n_test=len(te), **check_split(tr, te, residue_col, sub_col, gene_col)))
    return pd.DataFrame(rows)

def positive_control(df, residue_col="pos", sub_col="sub", gene_col=None):
    """Deliberately leaked split: test = random half, train = all rows. Must be flagged."""
    te = df.sample(frac=0.5, random_state=0)
    return check_split(df, te, residue_col, sub_col, gene_col)["leak"]

def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("tsv"); a.add_argument("--fold-col", default="fold")
    a.add_argument("--residue-col", default="pos"); a.add_argument("--sub-col", default="sub")
    a.add_argument("--gene-col", default=None)
    o = a.parse_args(argv)
    df = pd.read_csv(o.tsv, sep="\t")
    rep = check_folds(df, o.fold_col, o.residue_col, o.sub_col, o.gene_col)
    print(rep.to_string(index=False))
    print("positive control flagged:", positive_control(df, o.residue_col, o.sub_col, o.gene_col))
    leak = bool(rep.leak.any()); print("LEAK DETECTED" if leak else "no residue/substitution leakage")
    return 1 if leak else 0

if __name__ == "__main__":
    sys.exit(main())
