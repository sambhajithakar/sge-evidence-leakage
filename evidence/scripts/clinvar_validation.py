"""Pre-registered ClinVar validation (ANALYSIS_PLAN_clinvar_validation.md, sha256 0545724c...)."""
import sys, re, numpy as np, pandas as pd
bench, rb, ev, cvf, outdir = sys.argv[1:6]
src = open(rb).read().split("D = load(); rows")[0]; sys.argv = [rb, bench]; ns = {"__file__": rb}; exec(src, ns)
evs = open(ev).read().split("D = load(); cells")[0].split("feats, splits, oof, load = ")[1].split("\n", 1)[1]; exec(evs, ns)
feats, splits, oof, load, derive = [ns[k] for k in "feats splits oof load derive".split()]
CUT = {"sup": 2.08, "mod": 4.33, "str": 18.7}; LEV = ["sup", "mod", "str"]
G = dict(a="BAP1", b="BARD1", c="BRCA1", d="BRCA2", e="RAD51C", f="TP53"); SGEY = dict(BRCA1=2018, BAP1=2024, RAD51C=2024, TP53=2025, BRCA2=2025, BARD1=2025)
rec = []
for t in open(cvf).read().split():
    m = re.match(r"^([a-f])([A-Z])(\d+)([A-Z])([01])([MEP])(\d\d)$", t); rec.append(dict(gene=G[m[1]], ref=m[2], pos=float(m[3]), alt=m[4], lab=int(m[5]), rev=m[6], yr=2000 + int(m[7])))
R = pd.DataFrame(rec); agg = R.groupby(["gene", "pos", "ref", "alt"]).agg(lab_min=("lab", "min"), lab_max=("lab", "max"), yr=("yr", "max"), nrec=("lab", "size")).reset_index()
conflict = (agg.lab_min != agg.lab_max).sum(); agg = agg[agg.lab_min == agg.lab_max].rename(columns={"lab_min": "lab"}).drop(columns="lab_max")
D = load(); out = []; per = {}; log = []
log.append(f"ClinVar records {len(R)}; unique variants {len(agg)+conflict}; internally conflicting dropped {conflict}")
for gene, Dg in D.groupby("gene"):
    Dg = Dg.reset_index(drop=True); y = Dg.cls.values.astype(int)
    cv = Dg.reset_index().merge(agg[agg.gene == gene], on=["gene", "pos", "ref", "alt"], how="inner")
    idx = cv["index"].values; lab = cv.lab.values; pre = (cv.yr < SGEY[gene]).values
    log.append(f"{gene}: matched {len(cv)} (P/LP {int(lab.sum())}, B/LB {int((1-lab).sum())}); pre-SGE {int(pre.sum())} (P/LP {int(lab[pre].sum())}); SGE-ClinVar agreement {np.mean(y[idx]==lab):.3f}")
    am = Dg.am.values; ok = ~np.isnan(am); tha = derive(am[ok], y[ok])
    for fs, wam in (("F2", True), ("F1", False)):
        X = feats(Dg, wam); PR = {s: oof(X, y, splits(Dg, y, "R", s), s) for s in range(1, 6)}
        for s in range(1, 6):
            PB = oof(X, y, splits(Dg, y, "B", s), s); th = derive(PR[s], y); s2 = s % 5 + 1
            per[(gene, fs, s)] = dict(idx=idx, lab=lab, pre=pre, pos=Dg.pos.values[idx], th=th, R=PR[s][idx], Rp=PR[s2][idx], B=PB[idx])
    per[(gene, "AM", 0)] = dict(idx=idx, lab=lab, pre=pre, pos=Dg.pos.values[idx], th=tha, A=am[idx])
def counts(entries, key, d, l, sel=None):
    a1 = a0 = n1 = n0 = 0
    for e in entries:
        t = e["th"][(d, l)]
        if t is None: continue
        s = e[key]; lab = e["lab"]; m = np.ones(len(lab), bool) if sel is None else e[sel]
        m = m & ~np.isnan(s); f = (s >= t) if d == "PP3" else (s <= t)
        a1 += (f & m & (lab == 1)).sum(); a0 += (f & m & (lab == 0)).sum(); n1 += (m & (lab == 1)).sum(); n0 += (m & (lab == 0)).sum()
    return a1, a0, n1, n0
def LR(c): a1, a0, n1, n0 = c; return ((a1 + .5) / (n1 + .5)) / ((a0 + .5) / (n0 + .5))
def short(d, lrRp, lrB): return np.log10(lrRp) - np.log10(lrB) if d == "PP3" else np.log10(lrB) - np.log10(lrRp)
rows = []
for fs in ("F2", "F1"):
    for sel in (None, "pre"):
        for s in range(1, 6):
            E = [per[(g, fs, s)] for g in SGEY]
            for d in ("PP3", "BP4"):
                for l in LEV:
                    c = {k: counts(E, k, d, l, sel) for k in ("R", "Rp", "B")}
                    rows.append(dict(fs=fs, subset="all" if sel is None else "preSGE", seed=s, dir=d, level=l, **{f"LR_{k}": LR(v) for k, v in c.items()},
                        **{f"hit1_{k}": int(v[0]) for k, v in c.items()}, **{f"hit0_{k}": int(v[1]) for k, v in c.items()}, n1=int(c["R"][2]), n0=int(c["R"][3]), short=short(d, LR(c["Rp"]), LR(c["B"]))))
T = pd.DataFrame(rows); T.to_csv(f"{outdir}/clinvar_cells.tsv", sep="\t", index=False)
for d in ("PP3", "BP4"):
    for l in LEV:
        c = counts([per[(g, "AM", 0)] for g in SGEY], "A", d, l); log.append(f"AM zero-shot {d} {l}: clinical LR {LR(c):.3f} (hits P/LP {c[0]}, B/LB {c[1]}; n {c[2]}/{c[3]})")
rng = np.random.default_rng(1); bs = []
E1 = [per[(g, "F2", 1)] for g in SGEY]
for _ in range(1000):
    Eb = []
    for e in E1:
        u = np.unique(e["pos"]); ix = {r: np.where(e["pos"] == r)[0] for r in u}; k = np.concatenate([ix[r] for r in rng.choice(u, len(u))]) if len(u) else np.array([], int)
        Eb.append(dict(th=e["th"], lab=e["lab"][k], R=e["R"][k], Rp=e["Rp"][k], B=e["B"][k]))
    bs.append(np.mean([short(d, LR(counts(Eb, "Rp", d, l)), LR(counts(Eb, "B", d, l))) for d in ("PP3", "BP4") for l in LEV]))
with open(f"{outdir}/clinvar_summary.txt", "w") as fh:
    def w(x): print(x); fh.write(str(x) + "\n")
    for x in log: w(x)
    for fs in ("F2", "F1"):
        for sub in ("all", "preSGE"):
            t = T[(T.fs == fs) & (T.subset == sub)]; w(f"=== {fs} {sub}: n P/LP={t.n1.iloc[0]}, B/LB={t.n0.iloc[0]}; mean clinical shortfall (R' vs B, log10) = {t.short.mean():.3f}; cells weaker on B: {(t.short>0).mean():.3f}")
            g = t.groupby(["dir", "level"])[["LR_R", "LR_Rp", "LR_B", "hit1_R", "hit1_Rp", "hit1_B", "hit0_R", "hit0_Rp", "hit0_B", "short"]].mean(); w(g.round(3).to_string())
            if fs == "F2" and sub == "all": w(f"[PRIMARY] bootstrap 95% CI (seed 1, residue clusters): {np.percentile(bs,2.5):.3f} to {np.percentile(bs,97.5):.3f}; seed-1 point {T[(T.fs=='F2')&(T.subset=='all')&(T.seed==1)].short.mean():.3f}")
            sb = t[(t.dir == "BP4") & (t.level == "sup")]; sp = t[(t.dir == "PP3") & (t.level == "sup")]
            w(f"  false BP4 (P/LP receiving any BP4), mean over seeds: R {sb.hit1_R.mean():.1f}, R' {sb.hit1_Rp.mean():.1f}, B {sb.hit1_B.mean():.1f} of {sb.n1.iloc[0]}; false PP3 (B/LB receiving any PP3): R {sp.hit0_R.mean():.1f}, R' {sp.hit0_Rp.mean():.1f}, B {sp.hit0_B.mean():.1f} of {sp.n0.iloc[0]}")
