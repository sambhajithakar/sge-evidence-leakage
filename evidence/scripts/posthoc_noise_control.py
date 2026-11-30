import sys, numpy as np, pandas as pd
bench, rb, ev, outdir = sys.argv[1:5]
src = open(rb).read().split("D = load(); rows")[0]; sys.argv = [rb, bench]; ns = {"__file__": rb}; exec(src, ns)
evs = open(ev).read().split("D = load(); cells")[0].split("feats, splits, oof, load = ")[1].split("\n", 1)[1]; exec(evs, ns)
feats, splits, oof, load, derive, lr_pos, lr_neg, shortfall, level_of = [ns[k] for k in "feats splits oof load derive lr_pos lr_neg shortfall level_of".split()]
D = load(); rows = []
for gene, Dg in D.groupby("gene"):
    Dg = Dg.reset_index(drop=True); y = Dg.cls.values.astype(int)
    for fs, wam in (("F2", True), ("F1", False)):
        X = feats(Dg, wam); PR = {s: oof(X, y, splits(Dg, y, "R", s), s) for s in range(1, 6)}
        for s in range(1, 6):
            th = derive(PR[s], y); s2 = s % 5 + 1
            for (d, l), t in th.items():
                if t is None: continue
                r, n = (lr_pos if d == "PP3" else lr_neg)(PR[s2], y, t)
                rows.append(dict(gene=gene, fs=fs, seed=s, dir=d, level=l, LR_Rprime=r, short_Rprime=shortfall(d, l, r), lev_Rprime=level_of(d, r), claimed_lev=["sup","mod","str"].index(l)+1))
T = pd.DataFrame(rows); T.to_csv(f"{outdir}/posthoc_noise_control.tsv", sep="\t", index=False)
C = pd.read_csv(f"{outdir}/cells.tsv", sep="\t"); M = C.merge(T, on=["gene","fs","seed","dir","level","claimed_lev"])
with open(f"{outdir}/posthoc_summary.txt", "w") as fh:
    for fs in ("F2", "F1"):
        m = M[M.fs == fs]; g = m.groupby(["gene","dir","level"])[["short_Rprime","short_G","short_B"]].mean()
        line = (f"{fs}: mean log10 shortfall R'={g.short_Rprime.mean():.3f} G={g.short_G.mean():.3f} B={g.short_B.mean():.3f}; "
                f"downgraded (all seeds) R'={(m.lev_Rprime<m.claimed_lev).mean():.3f} G={(m.lev_G<m.claimed_lev).mean():.3f} B={(m.lev_B<m.claimed_lev).mean():.3f}; "
                f"cells where B shortfall > R' shortfall: {(g.short_B>g.short_Rprime).sum()}/{len(g)}; G > R': {(g.short_G>g.short_Rprime).sum()}/{len(g)}")
        print(line); fh.write(line+"\n")
        # per-gene leakage-attributable shortfall
        pg = m.groupby("gene")[["short_Rprime","short_G","short_B"]].mean(); pg["B_minus_Rp"] = pg.short_B-pg.short_Rprime; pg["G_minus_Rp"] = pg.short_G-pg.short_Rprime
        print(pg.round(3).to_string()); fh.write(pg.round(3).to_string()+"\n")
        from scipy.stats import binomtest
        for k in ("B_minus_Rp","G_minus_Rp"):
            kk = int((pg[k] > 0).sum()); bt = binomtest(kk, len(pg), .5, alternative="greater").pvalue
            l2 = f"  {k}: positive in {kk}/{len(pg)} genes, sign p={bt:.4f}, mean={pg[k].mean():.3f} (LR factor {10**pg[k].mean():.2f})"; print(l2); fh.write(l2+"\n")
