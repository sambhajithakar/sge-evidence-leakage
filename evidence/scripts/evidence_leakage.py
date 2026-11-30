"""Pre-registered (ANALYSIS_PLAN_evidence_leakage.md, sha256 effd125b...) evidence-strength leakage analysis.
Usage: python scripts/evidence_leakage.py <benchmark_6genes.tsv> <run_benchmark.py> <outdir>"""
import sys, numpy as np, pandas as pd
bench, rb, outdir = sys.argv[1:4]
src = open(rb).read().split("D = load(); rows")[0]
sys.argv = [rb, bench]; ns = {"__file__": rb}; exec(src, ns)
feats, splits, oof, load = ns["feats"], ns["splits"], ns["oof"], ns["load"]
CUT = {"sup": 2.08, "mod": 4.33, "str": 18.7}; PTS = {"sup": 1, "mod": 2, "str": 4}; LEV = ["sup", "mod", "str"]
def lr_pos(s, y, t):
    a = (s >= t); return ((a & (y == 1)).sum() + .5) / ((y == 1).sum() + .5) / (((a & (y == 0)).sum() + .5) / ((y == 0).sum() + .5)), a.sum()
def lr_neg(s, y, t):
    a = (s <= t); return ((a & (y == 1)).sum() + .5) / ((y == 1).sum() + .5) / (((a & (y == 0)).sum() + .5) / ((y == 0).sum() + .5)), a.sum()
def derive(s, y):
    th = {}; u = np.unique(s)
    for l in LEV:
        tp = None
        for t in u:  # lowest admissible t
            r, n = lr_pos(s, y, t)
            if n >= 10 and r >= CUT[l]: tp = t; break
        tn = None
        for t in u[::-1]:  # highest admissible t
            r, n = lr_neg(s, y, t)
            if n >= 10 and r <= 1 / CUT[l]: tn = t; break
        th[("PP3", l)] = tp; th[("BP4", l)] = tn
    return th
def level_of(direction, r):
    k = 0
    for i, l in enumerate(LEV):
        if (direction == "PP3" and r >= CUT[l]) or (direction == "BP4" and r <= 1 / CUT[l]): k = i + 1
    return k
def shortfall(direction, l, r):
    return np.log10(CUT[l]) - np.log10(r) if direction == "PP3" else np.log10(r) - np.log10(1 / CUT[l])
def points(s, th):
    p = np.zeros(len(s))
    for l in LEV:
        if th[("PP3", l)] is not None: p = np.where(s >= th[("PP3", l)], PTS[l], p)
    q = np.zeros(len(s))
    for l in LEV:
        if th[("BP4", l)] is not None: q = np.where(s <= th[("BP4", l)], -PTS[l], q)
    return np.where((p > 0) & (q < 0), 0, p + q)
D = load(); cells = []; yields = []; boots = {}
for gene, Dg in D.groupby("gene"):
    Dg = Dg.reset_index(drop=True); y = Dg.cls.values.astype(int)
    am = Dg.am.values; ok = ~np.isnan(am); tha = derive(am[ok], y[ok]); pa = points(am[ok], tha)
    yields.append(dict(gene=gene, fs="AM_zeroshot", split="none", seed=0, mean_abs_pts=np.abs(pa).mean(), frac_ge_mod=(np.abs(pa) >= 2).mean(), frac_any=(pa != 0).mean()))
    for fs, wam in (("F2", True), ("F1", False)):
        X = feats(Dg, wam)
        for seed in range(1, 6):
            P = {k: oof(X, y, splits(Dg, y, k, seed), seed) for k in "RGB"}
            thR = derive(P["R"], y)
            for k in "RGB":
                thk = thR if k == "R" else derive(P[k], y); pk = points(P[k], thk)
                yields.append(dict(gene=gene, fs=fs, split=k, seed=seed, mean_abs_pts=np.abs(pk).mean(), frac_ge_mod=(np.abs(pk) >= 2).mean(), frac_any=(pk != 0).mean()))
            for (d, l), t in thR.items():
                if t is None: continue
                f = lr_pos if d == "PP3" else lr_neg
                rec = dict(gene=gene, fs=fs, seed=seed, dir=d, level=l, thr=t)
                for k in "RGB":
                    r, n = f(P[k], y, t); sel = (P[k] >= t) if d == "PP3" else (P[k] <= t)
                    rec[f"LR_{k}"] = r; rec[f"n_{k}"] = int(n); rec[f"lev_{k}"] = level_of(d, r); rec[f"short_{k}"] = shortfall(d, l, r)
                    rec[f"false_{k}"] = ((y[sel] == 0).mean() if d == "PP3" else (y[sel] == 1).mean()) if sel.sum() else np.nan
                rec["claimed_lev"] = LEV.index(l) + 1; cells.append(rec)
            if fs == "F2" and seed == 1: boots[gene] = (Dg.pos.values, y, P, thR)
C = pd.DataFrame(cells); Y = pd.DataFrame(yields)
C.to_csv(f"{outdir}/cells.tsv", sep="\t", index=False); Y.to_csv(f"{outdir}/yield.tsv", sep="\t", index=False)
# primary bootstrap: residue-cluster resampling within gene, thresholds fixed, mean shortfall over all claimable cells (seed 1, F2)
rng = np.random.default_rng(1); bs = {"B": [], "G": []}
for _ in range(1000):
    for k in "BG":
        v = []
        for gene, (pos, y, P, thR) in boots.items():
            u = np.unique(pos); idx = {r: np.where(pos == r)[0] for r in u}; s = np.concatenate([idx[r] for r in rng.choice(u, len(u))])
            for (d, l), t in thR.items():
                if t is None: continue
                r, _ = (lr_pos if d == "PP3" else lr_neg)(P[k][s], y[s], t); v.append(shortfall(d, l, r))
        bs[k].append(np.mean(v))
pd.set_option("display.width", 250)
with open(f"{outdir}/summary.txt", "w") as fh:
    def w(x): print(x); fh.write(str(x) + "\n")
    for fs in ("F2", "F1"):
        c = C[C.fs == fs]; c1 = c[c.seed == 1]
        w(f"=== {fs} ===")
        for k in "BG":
            down = (c1[f"lev_{k}"] < c1.claimed_lev).mean()
            ms = c.groupby(["gene", "dir", "level"])[f"short_{k}"].mean()
            w(f"[{'primary' if (fs=='F2' and k=='B') else 'secondary'}] split {k}: cells claimable under R (seed1)={len(c1)}; downgraded={down:.3f} ({(c1[f'lev_{k}'] < c1.claimed_lev).sum()}/{len(c1)}); mean log10 shortfall (seed-avg)={ms.mean():.3f}")
            if fs == "F2":
                b = np.array(bs[k]); w(f"   bootstrap 95% CI of mean shortfall (seed1, fixed thresholds): {np.percentile(b,2.5):.3f} to {np.percentile(b,97.5):.3f}")
        w("-- per gene x level (seed-averaged): realized LR under R, G, B; levels; false rates")
        g = c.groupby(["gene", "dir", "level"]).agg(n_seeds=("seed", "size"), LR_R=("LR_R", "mean"), LR_G=("LR_G", "mean"), LR_B=("LR_B", "mean"), lev_R=("lev_R", "mean"), lev_G=("lev_G", "mean"), lev_B=("lev_B", "mean"), false_R=("false_R", "mean"), false_B=("false_B", "mean"), n_R=("n_R", "mean"), n_B=("n_B", "mean"))
        w(g.round(3).to_string())
        w("-- S2 false-evidence rates, pooled over genes/seeds (any level = supporting threshold)")
        s = c[c.level == "sup"].groupby("dir")[["false_R", "false_G", "false_B"]].mean(); w(s.round(3).to_string())
        w("-- S3 evidence yield (thresholds calibrated on each split's own predictions; R = claimed)")
        y_ = Y[Y.fs == fs].groupby(["split"])[["mean_abs_pts", "frac_ge_mod", "frac_any"]].mean(); w(y_.round(3).to_string())
        w(Y[Y.fs == fs].groupby(["gene", "split"])[["mean_abs_pts", "frac_ge_mod"]].mean().unstack().round(3).to_string())
    w("-- S4 AlphaMissense zero-shot yield"); w(Y[Y.fs == "AM_zeroshot"][["gene", "mean_abs_pts", "frac_ge_mod", "frac_any"]].round(3).to_string(index=False))
