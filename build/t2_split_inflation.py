import sys, re, numpy as np, pandas as pd, lightgbm as lgb
from sklearn.model_selection import StratifiedKFold, GroupKFold
from sklearn.metrics import roc_auc_score
from scipy.stats import binomtest, norm
sys.path.insert(0, sys.argv[2]); import leakcheck
R = sys.argv[1]
A3 = dict(Ala="A",Arg="R",Asn="N",Asp="D",Cys="C",Gln="Q",Glu="E",Gly="G",His="H",Ile="I",Leu="L",Lys="K",Met="M",Phe="F",Pro="P",Ser="S",Thr="T",Trp="W",Tyr="Y",Val="V")
AA = "ARNDCQEGHILKMFPSTWYV"
B62 = """A 4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
R -1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
N -2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
D -2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
C 0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
E -1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
G 0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
H -2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
L -1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
K -1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
M -1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
F -2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
S 1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
T 0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
V 0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4"""
B = {r.split()[0]: dict(zip(AA, map(int, r.split()[1:]))) for r in B62.split("\n")}
KD = dict(A=1.8,R=-4.5,N=-3.5,D=-3.5,C=2.5,Q=-3.5,E=-3.5,G=-0.4,H=-3.2,I=4.5,L=3.8,K=-3.9,M=1.9,F=2.8,P=-1.6,S=-0.8,T=-0.7,W=-0.9,Y=-1.3,V=4.2)
VOL = dict(A=88.6,R=173.4,N=114.1,D=111.1,C=108.5,Q=143.8,E=138.4,G=60.1,H=153.2,I=166.7,L=166.7,K=168.6,M=162.9,F=189.9,P=112.7,S=89.0,T=116.1,W=227.8,Y=193.6,V=140.0)
CH = dict(R=1,K=1,H=0.1,D=-1,E=-1)
# Grantham: composition, polarity, volume formula
GC = dict(A=0,R=.65,N=1.33,D=1.38,C=2.75,Q=.89,E=.92,G=.74,H=.58,I=0,L=0,K=.33,M=0,F=0,P=.39,S=1.42,T=.71,W=.13,Y=.2,V=0)
GP = dict(A=8.1,R=10.5,N=11.6,D=13,C=5.5,Q=10.5,E=12.3,G=9,H=10.4,I=5.2,L=4.9,K=11.3,M=5.7,F=5.2,P=8,S=9.2,T=8.6,W=5.4,Y=6.2,V=5.9)
GV = dict(A=31,R=124,N=56,D=54,C=55,Q=85,E=83,G=3,H=96,I=111,L=111,K=119,M=105,F=132,P=32.5,S=32,T=61,W=170,Y=136,V=84)
def grantham(a, b): return (1.833*(GC[a]-GC[b])**2 + 0.1018*(GP[a]-GP[b])**2 + 0.000399*(GV[a]-GV[b])**2) ** 0.5 * 50.723
def load():
    S = pd.read_csv(f"{R}/102_new_novelty/out/s3_snv_scored.tsv", sep="\t").dropna(subset=["cls"])
    m = S.hgvs_p.str.extract(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})")
    S["ref"], S["pos"], S["alt"] = m[0].map(A3), pd.to_numeric(m[1]), m[2].map(A3)
    m1 = S.hgvs_p.str.extract(r"p\.([A-Z])(\d+)([A-Z])$"); one = S["ref"].isna() & m1[0].notna()
    S.loc[one, "ref"], S.loc[one, "pos"], S.loc[one, "alt"] = m1[0][one], pd.to_numeric(m1[1][one]), m1[2][one]
    print(S.dropna(subset=["ref"]).groupby("gene").size().to_dict())
    S = S.dropna(subset=["ref", "alt", "pos"])
    G = S.groupby(["gene", "pos", "ref", "alt"]).agg(cls=("cls", "mean"), am=("am", "mean")).reset_index()
    Bd = pd.read_csv(f"{R}/data/processed/brca2_functional_calls_protein.tsv", sep="\t")
    Bd = Bd[Bd.huang2025_hap1.isin([0, 2])]
    Bd = pd.DataFrame(dict(gene="BRCA2", pos=Bd.aa_pos, ref=Bd.aa_ref, alt=Bd.aa_alt, cls=(Bd.huang2025_hap1 == 2).astype(float), am=Bd.am_pathogenicity))
    D = pd.concat([G, Bd], ignore_index=True)
    n0 = len(D); D = D[(D.cls == 0) | (D.cls == 1)]; print(f"dropped {n0-len(D)} conflicting substitutions")
    D = D[D.ref.isin(list(AA)) & D.alt.isin(list(AA))].copy(); D["sub"] = D.ref + D.pos.astype(int).astype(str) + D.alt
    return D
def feats(D, with_am):
    X = pd.DataFrame(index=D.index)
    for a in AA: X["wt_"+a] = (D.ref == a).astype(int); X["mt_"+a] = (D.alt == a).astype(int)
    X["blosum"] = [B[a][b] for a, b in zip(D.ref, D.alt)]; X["grantham"] = [grantham(a, b) for a, b in zip(D.ref, D.alt)]
    X["d_kd"] = D.alt.map(KD) - D.ref.map(KD); X["d_vol"] = D.alt.map(VOL) - D.ref.map(VOL)
    X["d_ch"] = D.alt.map(lambda x: CH.get(x, 0)) - D.ref.map(lambda x: CH.get(x, 0)); X["relpos"] = D.pos / D.pos.max()
    if with_am: X["am"] = D.am
    return X.values
P = dict(n_estimators=300, learning_rate=0.05, num_leaves=15, min_child_samples=20, subsample=0.8, subsample_freq=1, colsample_bytree=0.8, verbose=-1)
def oof(X, y, folds, seed):
    p = np.zeros(len(y))
    for tr, te in folds:
        m = lgb.LGBMClassifier(random_state=seed, **P).fit(X[tr], y[tr]); p[te] = m.predict_proba(X[te])[:, 1]
    return p
def splits(D, y, kind, seed):
    if kind == "R": return list(StratifiedKFold(5, shuffle=True, random_state=seed).split(D, y))
    if kind == "G":
        res = D.pos.unique(); rng = np.random.default_rng(seed); perm = dict(zip(res, rng.permutation(len(res)) % 5))
        f = D.pos.map(perm).values; return [(np.where(f != k)[0], np.where(f == k)[0]) for k in range(5)]
    q = pd.qcut(D.pos.rank(method="dense"), 5, labels=False).values
    return [(np.where(q != k)[0], np.where(q == k)[0]) for k in range(5)]
def cluster_boot(D, y, pa, pb, n=1000, seed=1):
    rng = np.random.default_rng(seed); res = D.pos.values; u = np.unique(res); idx = {r: np.where(res == r)[0] for r in u}; v = []
    for _ in range(n):
        s = np.concatenate([idx[r] for r in rng.choice(u, len(u))])
        if y[s].min() != y[s].max(): v.append(roc_auc_score(y[s], pa[s]) - roc_auc_score(y[s], pb[s]))
    return np.array(v)
D = load(); rows = []
for gene, Dg in D.groupby("gene"):
    Dg = Dg.reset_index(drop=True); y = Dg.cls.values.astype(int)
    lc_pos = leakcheck.positive_control(Dg)
    for fs, am in (("F1", False), ("F2", True)):
        X = feats(Dg, am); res = {}; preds = {}
        for kind in "RGB":
            aucs = []
            for seed in range(1, 6):
                fo = splits(Dg, y, kind, seed); p = oof(X, y, fo, seed); aucs.append(roc_auc_score(y, p))
                if seed == 1:
                    preds[kind] = p
                    lk = [leakcheck.check_split(Dg.iloc[a], Dg.iloc[b]) for a, b in fo]
                    res[kind+"_shared_res"] = sum(l["shared_residues"] for l in lk); res[kind+"_dup"] = sum(l["duplicate_substitutions"] for l in lk)
            res[kind] = np.mean(aucs)
        bs = cluster_boot(Dg, y, preds["R"], preds["G"])
        am_auc = roc_auc_score(y[~np.isnan(Dg.am.values)], Dg.am.values[~np.isnan(Dg.am.values)])
        rows.append(dict(gene=gene, fs=fs, n=len(Dg), n_lof=int(y.sum()), n_res=Dg.pos.nunique(), AUC_R=res["R"], AUC_G=res["G"], AUC_B=res["B"], infl=res["R"]-res["G"], infl_lo=np.percentile(bs, 2.5), infl_hi=np.percentile(bs, 97.5), infl_se=bs.std(), G_minus_B=res["G"]-res["B"], AM_zeroshot=am_auc, R_shared_res=res["R_shared_res"], G_shared_res=res["G_shared_res"], B_shared_res=res["B_shared_res"], posctrl_flagged=lc_pos))
T = pd.DataFrame(rows); pd.set_option("display.width", 250); print(T.round(4).to_string(index=False))
T.to_csv(sys.argv[3], sep="\t", index=False)
for fs in ("F1", "F2"):
    t = T[T.fs == fs]; k = int((t.infl > 0).sum()); bt = binomtest(k, len(t), 0.5, alternative="greater")
    w = 1/t.infl_se**2; m = np.sum(w*t.infl)/w.sum(); Q = np.sum(w*(t.infl-m)**2); df = len(t)-1
    tau2 = max(0, (Q-df)/(w.sum()-np.sum(w**2)/w.sum())); ws = 1/(t.infl_se**2+tau2); mr = np.sum(ws*t.infl)/ws.sum(); se = ws.sum()**-0.5
    print(f"{fs}: inflation>0 in {k}/{len(t)} genes, sign test p={bt.pvalue:.4g}; DL pooled inflation={mr:.4f} ({mr-1.96*se:.4f} to {mr+1.96*se:.4f}), p={2*norm.sf(abs(mr/se)):.3g}, tau2={tau2:.5f}")
