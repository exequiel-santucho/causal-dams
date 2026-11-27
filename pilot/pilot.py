import sys, warnings
import numpy as np, pandas as pd
from statsmodels.stats.outliers_influence import variance_inflation_factor as vif
from tigramite import data_processing as pp
from tigramite.pcmci import PCMCI
from tigramite.independence_tests.parcorr import ParCorr

warnings.filterwarnings("ignore")
path = sys.argv[1]
raw = pd.read_csv(path, parse_dates=["DateTime"], na_values=["NaN"]).set_index("DateTime").sort_index()
raw = raw.rename(columns={"water level": "h", "temperature b": "T"})
raw = raw[~raw.index.duplicated()].asfreq("D")
raw["h"] = raw["h"].interpolate(limit=7)
raw["T"] = raw["T"].interpolate(limit=7)
WINS = [7, 15, 30, 60, 90]
for w in WINS:
    raw[f"T{w}"] = raw["T"].rolling(w, min_periods=int(.8 * w)).mean()
raw["h_lead60"] = raw["h"].shift(-60)
START = pd.Timestamp("2000-01-01")


def harm(ix):
    s = 2 * np.pi * ix.dayofyear.values / 365.25
    return np.c_[np.cos(s), np.sin(s), np.cos(2 * s), np.sin(2 * s)]


def design(d, hval=None, season=True, time=True, temp=None, extra=None):
    h = d["h"].values if hval is None else hval
    z = (h - H0) / HS
    X = [np.ones(len(d)), z, z**2, z**3, z**4]
    if season:
        X += list(harm(d.index).T)
    if time:
        t = (d.index - START).days.values / 365.25 + 1
        X += [t, np.log(t)]
    if temp:
        X.append(d[temp].values)
    if extra:
        X.append(d[extra].values)
    return np.column_stack(X)


def fit(d, **k):
    return np.linalg.lstsq(design(d, **k), d["y"].values, rcond=None)[0]


def ame(d, **k):
    b = fit(d, **k)
    e = .05
    return float(np.mean((design(d, d["h"].values + e, **k) - design(d, d["h"].values - e, **k)) @ b / (2 * e)))


def boot(d, fn, n=1000, seed=7):
    rng = np.random.default_rng(seed)
    yrs = d.index.year.unique().values
    groups = {y: d[d.index.year == y] for y in yrs}
    out = []
    for _ in range(n):
        out.append(fn(pd.concat([groups[y] for y in rng.choice(yrs, len(yrs))])))
    return np.percentile(np.array(out), [2.5, 97.5], axis=0), np.array(out)


def r2(d, **k):
    return 1 - np.var(d["y"].values - design(d, **k) @ fit(d, **k)) / np.var(d["y"].values)


for name in ["cb2", "cb3"]:
    d = raw[raw[name].notna()].rename(columns={name: "y"}).dropna(subset=["y", "h", "T", "T90", "h_lead60"])
    d = d[d.index >= START]
    H0, HS = d["h"].min(), d["h"].max() - d["h"].min()
    print(f"\n===== {name} n={len(d)} {d.index.min().date()}..{d.index.max().date()} sd_y={d.y.std():.3f} h[{d.h.min():.2f},{d.h.max():.2f}]")
    # --- HST
    X = design(d); b = fit(d)
    print("R2 HST", round(r2(d), 4), "| max VIF h-poly", round(max(vif(X, i) for i in range(1, 5)), 0))
    ci, _ = boot(d, fit, n=500)
    print("coef h1..h4 ", np.round(b[1:5], 2), " flips sign in CI:", [bool(ci[0, i] < 0 < ci[1, i]) for i in range(1, 5)])
    parts = {"H": X[:, 1:5] @ b[1:5], "S": X[:, 5:9] @ b[5:9], "T": X[:, 9:11] @ b[9:11]}
    vy = np.var(d.y.values)
    print("cov-share of var(y):", {k: round(float(np.cov(v, d.y.values)[0, 1] / np.cov(d.y.values)), 3) for k, v in parts.items()})
    print("corr(H part,S part)", round(np.corrcoef(parts["H"], parts["S"])[0, 1], 3), "corr(h,T90)", round(d.h.corr(d.T90), 3))
    # --- effect of +1 m under different adjustment sets
    specs = {
        "naive (solo h)": dict(season=False, time=False),
        "h+tiempo": dict(season=False, time=True),
        "HST (h+S+t)": dict(),
    }
    for w in WINS:
        specs[f"HTT (h+T{w}+t)"] = dict(season=False, temp=f"T{w}")
    specs["HST+T30"] = dict(temp="T30")
    specs["HST+T90"] = dict(temp="T90")
    for lab, k in specs.items():
        est = ame(d, **k)
        c, _ = boot(d, lambda x: ame(x, **k), n=400)
        print(f"  AME {lab:18s} {est:7.3f} mm/m  IC95 [{c[0]:.3f},{c[1]:.3f}]  R2={r2(d, **k):.4f}")
    # --- temperature anomaly with season fixed (same calendar day, warmer/colder year)
    for w in WINS:
        k = dict(temp=f"T{w}")
        idx = 11
        est = fit(d, **k)[idx]
        c, _ = boot(d, lambda x: fit(x, **k)[idx], n=400)
        print(f"  dY/dT{w:<3d}| season,h,t {est:7.3f} mm/C  IC95 [{c[0]:.3f},{c[1]:.3f}]")
    # --- negative control: future level
    k = dict(temp="T30", extra="h_lead60"); idx = 12
    est = fit(d, **k)[idx]
    c, _ = boot(d, lambda x: fit(x, **k)[idx], n=400)
    print(f"  Control negativo h(t+60d): {est:.3f} mm/m IC95 [{c[0]:.3f},{c[1]:.3f}]")

    # --- PCMCI+ on weekly anomalies
    w = raw[raw.index >= START].resample("W").agg({"h": "mean", "T": "mean", name: "mean"})
    w = w.loc[:d.index.max()]
    A = np.column_stack([harm(w.index), (w.index - START).days.values / 3652.5])
    A = np.c_[np.ones(len(w)), A]
    an = pd.DataFrame(index=w.index)
    for c_ in ["h", "T", name]:
        ok = w[c_].notna().values
        beta = np.linalg.lstsq(A[ok], w[c_].values[ok], rcond=None)[0]
        an[c_] = w[c_] - A @ beta
    arr = an.fillna(-999.).values
    df = pp.DataFrame(arr, var_names=["h", "T", name], missing_flag=-999.)
    pc = PCMCI(dataframe=df, cond_ind_test=ParCorr(significance="analytic"), verbosity=0)
    res = pc.run_pcmciplus(tau_min=0, tau_max=6, pc_alpha=0.01)
    print(f"  PCMCI+ weekly anomalies, valid y weeks={int(w[name].notna().sum())}/{len(w)}; links into {name} / implausible:")
    G, V, P = res["graph"], res["val_matrix"], res["p_matrix"]
    names = ["h", "T", name]
    for i in range(3):
        for j in range(3):
            for tau in range(7):
                if G[i, j, tau] not in ("", ) and (tau > 0 or i < j):
                    print(f"    {names[i]}(t-{tau}) {G[i,j,tau]} {names[j]}  r={V[i,j,tau]:.2f} p={P[i,j,tau]:.1e}")
