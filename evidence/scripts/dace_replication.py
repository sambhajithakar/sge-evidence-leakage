"""Pre-registered final replication (ANALYSIS_PLAN_dace_replication.md, sha256 b9ab4836...)."""
import sys, numpy as np, pandas as pd, lightgbm as lgb
bench, rb, ev, dace, amf, outdir = sys.argv[1:7]
src = open(rb).read().split("D = load(); rows")[0]; sys.argv = [rb, bench]; ns = {"__file__": rb}; exec(src, ns)
evs = open(ev).read().split("D = load(); cells")[0].split("feats, splits, oof, load = ")[1].split("\n", 1)[1]; exec(evs, ns)
feats, splits, oof, load, derive, lr_pos, lr_neg, PRM = [ns[k] for k in "feats splits oof load derive lr_pos lr_neg P".split()]
LEV = ["sup", "mod", "str"]
F = load(); F = F[F.gene == "BRCA1"].reset_index(drop=True); y = F.cls.values.astype(int)
A = pd.read_csv(amf, sep="\t", comment="#"); A = A[A.uniprot_id == "P38398"]; amd = dict(zip(A.protein_variant, A.am_pathogenicity))
Dc = pd.read_csv(dace, sep="\t"); fres = set(F.pos.astype(int))
Dc = Dc[~Dc.SGE_region.isin(["exon 5", "exon 17"]) & ~Dc.aa_pos.isin(fres)]
Dc = Dc[Dc.dace_hap1_class.isin(["LoF", "Neutral"])].copy(); Dc["cls"] = (Dc.dace_hap1_class == "LoF").astype(int)
Dc["am"] = [amd.get(f"{r}{p}{a}", np.nan) for r, p, a in zip(Dc.aa_ref, Dc.aa_pos, Dc.aa_alt)]
Dc = Dc.rename(columns={"aa_pos": "pos", "aa_ref": "ref", "aa_alt": "alt"})[["pos", "ref", "alt", "cls", "am", "dace_spliceai_max"]].reset_index(drop=True); Dc["pos"] = Dc.pos.astype(float)
log = [f"Dace new-region variants (LoF/Neutral): {len(Dc)}; LoF {Dc.cls.sum()}; splice>=0.2: {(Dc.dace_spliceai_max>=0.2).sum()} (LoF {Dc[Dc.dace_spliceai_max>=0.2].cls.sum()}); AM missing {Dc.am.isna().sum()}"]
ALL = pd.concat([F[["pos", "ref", "alt", "am"]], Dc[["pos", "ref", "alt", "am"]]], ignore_index=True); nF = len(F)
res = {}; rows = []
for fs, wam in (("F2", True), ("F1", False)):
    XA = feats(ALL, wam); X, XD = XA[:nF], XA[nF:]
    PR = {s: oof(X, y, splits(F, y, "R", s), s) for s in range(1, 6)}
    for s in range(1, 6):
        th = derive(PR[s], y); s2 = s % 5 + 1
        pd_ = lgb.LGBMClassifier(random_state=s, **PRM).fit(X, y).predict_proba(XD)[:, 1]
        res[(fs, s)] = dict(th=th, Rp=PR[s2], D=pd_)
am = F.am.values; ok = ~np.isnan(am); tha = derive(am[ok], y[ok])
def rate(score, lab, t, which, mask=None):
    m = np.ones(len(lab), bool) if mask is None else mask
    m = m & ~np.isnan(score)
    if which == "fBP4": sel = m & (lab == 1); return np.mean(score[sel] <= t), sel.sum()
    sel = m & (lab == 0); return np.mean(score[sel] >= t), sel.sum()
yd = Dc.cls.values; nos = (Dc.dace_spliceai_max < 0.2).values
with open(f"{outdir}/dace_summary.txt", "w") as fh:
    def w(x): print(x); fh.write(str(x) + "\n")
    for x in log: w(x)
    for fs in ("F2", "F1"):
        for lab_, mask in (("primary (splice<0.2)", nos), ("incl. splice", None)):
            c = [rate(res[(fs, s)]["Rp"], y, res[(fs, s)]["th"][("BP4", "sup")], "fBP4")[0] for s in range(1, 6)]
            r = [rate(res[(fs, s)]["D"], yd, res[(fs, s)]["th"][("BP4", "sup")], "fBP4", mask) for s in range(1, 6)]
            cp = [rate(res[(fs, s)]["Rp"], y, res[(fs, s)]["th"][("PP3", "sup")], "fPP3")[0] for s in range(1, 6)]
            rp = [rate(res[(fs, s)]["D"], yd, res[(fs, s)]["th"][("PP3", "sup")], "fPP3", mask)[0] for s in range(1, 6)]
            w(f"[{fs} {lab_}] false-BP4 claimed (Findlay LoF, R') {np.mean(c):.3f} vs realised (Dace new-region LoF, n={r[0][1]}) {np.mean([x[0] for x in r]):.3f}; ratio {np.mean([x[0] for x in r])/np.mean(c):.2f} | false-PP3 claimed {np.mean(cp):.3f} vs realised {np.mean(rp):.3f}")
            for d in ("PP3", "BP4"):
                for l in LEV:
                    v = [(lr_pos if d == "PP3" else lr_neg)(res[(fs, s)]["D"][mask if mask is not None else slice(None)], yd[mask if mask is not None else slice(None)], res[(fs, s)]["th"][(d, l)])[0] for s in range(1, 6) if res[(fs, s)]["th"][(d, l)] is not None]
                    w(f"    S5 {d} {l}: realised LR on Dace new regions (mean over seeds) {np.mean(v):.3f}")
    ca, _ = rate(am, y, tha[("BP4", "sup")], "fBP4"); ra, na = rate(Dc.am.values, yd, tha[("BP4", "sup")], "fBP4", nos)
    w(f"[S1 AlphaMissense zero-shot] false-BP4 claimed (Findlay) {ca:.3f} vs realised (Dace new LoF, n={na}) {ra:.3f}; ratio {ra/ca:.2f}")
    # bootstrap seed 1, F2, primary mask
    e = res[("F2", 1)]; t = e["th"][("BP4", "sup")]; ta = tha[("BP4", "sup")]
    fl = np.where(y == 1)[0]; dl = np.where((yd == 1) & nos)[0]; fp = F.pos.values; dp = Dc.pos.values
    fu = np.unique(fp[fl]); du = np.unique(dp[dl]); fi = {r: fl[fp[fl] == r] for r in fu}; di = {r: dl[dp[dl] == r] for r in du}
    rng = np.random.default_rng(1); diff = []; did = []
    for _ in range(1000):
        a = np.concatenate([fi[r] for r in rng.choice(fu, len(fu))]); b = np.concatenate([di[r] for r in rng.choice(du, len(du))])
        d1 = np.mean(e["D"][b] <= t) - np.mean(e["Rp"][a] <= t); diff.append(d1)
        aa = a[~np.isnan(am[a])]; bb = b[~np.isnan(Dc.am.values[b])]
        did.append(d1 - (np.mean(Dc.am.values[bb] <= ta) - np.mean(am[aa] <= ta)))
    p1 = np.mean(e["D"][dl] <= t) - np.mean(e["Rp"][fl] <= t)
    w(f"[PRIMARY bootstrap, F2 seed 1] realised − claimed false-BP4 = {p1:.3f}, 95% CI {np.percentile(diff,2.5):.3f} to {np.percentile(diff,97.5):.3f}")
    w(f"[S1 difference-in-differences F2 − AlphaMissense] 95% CI {np.percentile(did,2.5):.3f} to {np.percentile(did,97.5):.3f}, median {np.median(did):.3f}")
