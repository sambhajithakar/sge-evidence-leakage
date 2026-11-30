"""Freeze the 6-gene benchmark input exactly as the pre-registered Test 2 script built it."""
import sys
R, t2, out = sys.argv[1], sys.argv[2], sys.argv[3]
src = open(t2).read().split("D = load(); rows")[0]
sys.argv = ["x", R, sys.argv[4]]
g = {}; exec(compile(src, t2, "exec"), g)
D = g["load"]()
D = D.reset_index(drop=True)  # keep original row order so fold assignment reproduces exactly
D[["gene", "pos", "ref", "alt", "sub", "cls", "am"]].to_csv(out, sep="\t", index=False)
print(D.groupby("gene").agg(n=("cls", "size"), n_lof=("cls", "sum"), n_res=("pos", "nunique")))
