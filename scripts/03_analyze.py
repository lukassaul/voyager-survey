"""Run the full survey. Writes results/*.csv, results/summary.json, results/fig/*.png.

Analyses
  A  coverage map
  B  radial profiles + power-law fits (supersonic wind), |B| vs Parker
  C  per-regime statistics (supersonic / heliosheath / interstellar)
  D  periodicity: Lomb-Scargle per variable per regime with surrogate thresholds
  E  blind step detection (boundary / front candidates) vs known crossings
  F  Forbush-like GCR decreases + superposed epoch of field/plasma/particles
  G  superposed epoch around TS and HP crossings
  H  V1-V2 lagged cross-correlation (GCR, ACR)
  I  anomaly catalog (robust z) for every daily column
  J  wavelet spectrograms (GCR, |B|)
  K  sector polarity statistics vs distance
"""
import json
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from voyager import analysis as A, catalog, hapi  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
OUT = hapi.RESULTS_DIR
FIG = OUT / "fig"
FIG.mkdir(parents=True, exist_ok=True)
S = {"crossings": catalog.CROSSINGS, "known_gaps": catalog.KNOWN_GAPS}
CORE = ["ABS_B", "B_over_parker", "V", "protonDensity", "protonTemp", "Pdyn_nPa",
        "beta_p", "CRS_low", "CRS_high"]


def save(df, name):
    df.to_csv(OUT / f"{name}.csv", index=isinstance(df.index, pd.DatetimeIndex))


def fig(name):
    plt.tight_layout()
    plt.savefig(FIG / f"{name}.png", dpi=130)
    plt.close()


H = {sc: hapi.load_table(f"v{sc}_hourly") for sc in (1, 2)}
D = {sc: hapi.load_table(f"v{sc}_daily") for sc in (1, 2)}
for sc in (1, 2):
    D[sc]["regime"] = catalog.regime(sc, D[sc].index)
    H[sc]["regime"] = catalog.regime(sc, H[sc].index)

print("..", flush=True)
# ---------------------------------------------------------------- A coverage
cov = {sc: A.coverage(H[sc][[c for c in CORE if c in H[sc]]], "YS") for sc in (1, 2)}
fig_, ax = plt.subplots(2, 1, figsize=(12, 6), sharex=True)
for i, sc in enumerate((1, 2)):
    c = cov[sc]
    ax[i].imshow(c.T.values, aspect="auto", cmap="viridis", vmin=0, vmax=1,
                 extent=[c.index[0].year, c.index[-1].year + 1, len(c.columns), 0])
    ax[i].set_yticks(np.arange(len(c.columns)) + .5, c.columns, fontsize=7)
    ax[i].set_title(f"Voyager {sc}: hourly coverage fraction")
fig("A_coverage")
S["coverage_years"] = {sc: {c: float(cov[sc][c].mean()) for c in cov[sc]} for sc in (1, 2)}

print("..", flush=True)
# ---------------------------------------------------------------- B radial profiles
bins = np.arange(catalog.MIN_R_AU, 170, 2)
S["radial_fits"] = {}
fig_, ax = plt.subplots(2, 3, figsize=(14, 7))
for k, col in enumerate(["ABS_B", "protonDensity", "protonTemp", "V", "CRS_low", "CRS_high"]):
    a = ax.flat[k]
    for sc in (1, 2):
        h = H[sc]
        if col not in h:
            continue
        sw = h[h.regime == "supersonic"]
        prof = A.radial_profile(h[col], h.heliocentricDistance, bins)
        save(prof, f"B_radial_{col}_v{sc}")
        a.plot(prof.r_mid, prof["median"], label=f"V{sc}")
        a.fill_between(prof.r_mid, prof.q25, prof.q75, alpha=.2)
        if col in ("ABS_B", "protonDensity", "protonTemp") and sw[col].notna().sum() > 100:
            # fit beyond 1.5 AU and outside planetary encounter windows
            m = sw.heliocentricDistance >= catalog.MIN_R_AU   # encounters already masked
            S["radial_fits"][f"{col}_v{sc}"] = A.power_law_fit(
                sw.heliocentricDistance[m].values, sw[col][m].values)
    a.set_xscale("log"); a.set_yscale("log"); a.set_title(col); a.set_xlabel("r (AU)")
    a.legend()
fig("B_radial_profiles")

print("..", flush=True)
# ---------------------------------------------------------------- C regime stats
rows = []
for sc in (1, 2):
    for reg, g in H[sc].groupby("regime"):
        for col in CORE + ["BR", "BT", "BN"]:
            if col in g and g[col].notna().any():
                x = g[col].dropna()
                rows.append(dict(sc=sc, regime=reg, var=col, n=len(x), median=x.median(),
                                 q05=x.quantile(.05), q95=x.quantile(.95),
                                 mean=x.mean(), std=x.std()))
regime_stats = pd.DataFrame(rows)
save(regime_stats, "C_regime_stats")

print("..", flush=True)
# ---------------------------------------------------------------- D periodicity
import os
N_SURR = int(os.environ.get("VOYAGER_NSURR", 30))   # raise to 500+ for the final run
periods = np.geomspace(4, 8000, 400)
period_rows = []
named = {"solar rotation": 26.0, "half rotation": 13.0, "third rotation": 8.7,
         "1.3 yr": 475.0, "1 yr (Earth/ephemeris artefact check)": 365.25,
         "solar cycle": 4018.0}
fig_, ax = plt.subplots(len(CORE), 1, figsize=(10, 2.0 * len(CORE)), sharex=True)
for k, col in enumerate(CORE):
    for sc in (1, 2):
        d = D[sc]
        if col not in d:
            continue
        for reg in ("supersonic", "heliosheath", "interstellar"):
            y = d.loc[d.regime == reg, col].dropna()
            if len(y) < 200:
                continue
            if (y > 0).all():
                y = np.log(y)
            tt = (y.index - y.index[0]).days.values
            y = y - np.polyval(np.polyfit(tt, y.values, 1), tt)   # remove trend
            p = periods[periods < (y.index[-1] - y.index[0]).days / 3]
            P = A.lomb_scargle(y, p)
            thr = A.ls_false_alarm(y, p, n_shuffle=N_SURR)
            pk = P.nlargest(5)
            for per, pw in pk.items():
                period_rows.append(dict(sc=sc, regime=reg, var=col, period_days=per,
                                        power=pw, thr99=thr, significant=pw > thr))
            if reg == "supersonic":
                ax[k].loglog(P.index, P.values, label=f"V{sc}", lw=.8)
                ax[k].axhline(thr, ls=":", c="k", lw=.6)
    for v in named.values():
        ax[k].axvline(v, c="grey", lw=.4)
    ax[k].set_ylabel(col, fontsize=7)
ax[-1].set_xlabel("period (days)")
ax[0].legend()
fig("D_lomb_scargle_supersonic")
save(pd.DataFrame(period_rows), "D_periodicities")

print("..", flush=True)
# ---------------------------------------------------------------- E blind steps
step_rows = []
for sc in (1, 2):
    for col in ["CRS_low", "CRS_high", "ABS_B", "protonDensity", "V"]:
        d = D[sc]
        if col not in d or d[col].notna().sum() < 100:
            continue
        y = np.log10(d[col].where(d[col] > 0))
        st = A.detect_steps(y, window=27, k=8)
        st["sc"], st["var"] = sc, col
        step_rows.append(st)
steps = pd.concat(step_rows, ignore_index=True) if step_rows else pd.DataFrame()
if len(steps):
    for sc in (1, 2):
        for name, (t, r) in catalog.CROSSINGS[sc].items():
            m = steps.sc == sc
            dt = (steps.loc[m, "time"] - pd.Timestamp(t)).abs()
            S.setdefault("crossing_recovery", {})[f"V{sc}_{name}"] = {
                "nearest_step_days": float(dt.min().days) if len(dt) else None,
                "var": steps.loc[dt.idxmin(), "var"] if len(dt) else None}
save(steps, "E_step_candidates")

print("..", flush=True)
# ---------------------------------------------------------------- F Forbush-like
fd_rows, sea = [], {}
for sc in (1, 2):
    d = D[sc]
    if "CRS_high" not in d:
        continue
    g = d.CRS_high.where(d.CRS_high > 0).dropna().rolling("3D").median()
    fd = A.forbush_like(g, drop_frac=0.04)
    fd = fd[fd.depth > -0.5]          # deeper than 50% in days = instrument dropout
    fd["sc"] = sc
    fd_rows.append(fd)
    for col in ["CRS_high", "CRS_low", "ABS_B", "V", "protonDensity"]:
        if col in d:
            r = A.superposed_epoch(d[col] / d[col].rolling("60D").median(), fd.onset,
                                   pd.Timedelta("40D"), pd.Timedelta("80D"), "1D")
            if len(r):
                sea[(sc, col)] = r
                save(r, f"F_sea_forbush_{col}_v{sc}")
fds = pd.concat(fd_rows, ignore_index=True) if fd_rows else pd.DataFrame()
save(fds, "F_forbush_like_events")
S["forbush_counts"] = fds.groupby("sc").size().to_dict() if len(fds) else {}
if sea:
    fig_, ax = plt.subplots(1, 2, figsize=(12, 4))
    for (sc, col), r in sea.items():
        ax[sc - 1].plot(r.lag_days, r["median"], label=col)
    for i in (0, 1):
        ax[i].axvline(0, c="k", lw=.5); ax[i].set_title(f"V{i+1} SEA around GCR drops")
        ax[i].legend(fontsize=7); ax[i].set_xlabel("days from onset")
    fig("F_sea_forbush")

print("..", flush=True)
# ---------------------------------------------------------------- G crossings SEA
fig_, ax = plt.subplots(2, 2, figsize=(13, 7))
for sc in (1, 2):
    for j, (name, (t, r)) in enumerate(catalog.CROSSINGS[sc].items()):
        a = ax[sc - 1, j]
        win = D[sc][pd.Timestamp(t) - pd.Timedelta("730D"): pd.Timestamp(t) + pd.Timedelta("730D")]
        save(win.drop(columns="regime"), f"G_window_V{sc}_{name}")
        for col in ["ABS_B", "CRS_low", "CRS_high", "protonDensity"]:
            if col in win and win[col].notna().sum() > 20:
                y = win[col] / win[col].median()
                a.semilogy(win.index, y.rolling(7, min_periods=3).mean(), label=col, lw=.8)
        a.axvline(pd.Timestamp(t), c="k", ls="--")
        a.set_title(f"V{sc} {name} ({t}, {r} AU)"); a.legend(fontsize=7)
fig("G_crossings")

print("..", flush=True)
# ---------------------------------------------------------------- H V1-V2 xcorr
S["v1v2_xcorr"] = {}
for col in ["CRS_high", "CRS_low", "ABS_B"]:
    if col in D[1] and col in D[2]:
        hp = lambda x: (lambda l: l - l.rolling("365D", center=True, min_periods=90).median())(
            np.log(x.where(x > 0)))
        xc = A.lagged_xcorr(hp(D[1][col]), hp(D[2][col]), 400)
        save(xc, f"H_xcorr_{col}")
        if xc.r.notna().any():
            i = xc.r.idxmax()
            S["v1v2_xcorr"][col] = {"best_lag_days": int(xc.lag_days[i]), "r": float(xc.r[i])}

print("..", flush=True)
# ---------------------------------------------------------------- I anomalies
an_rows = []
for sc in (1, 2):
    d = D[sc][[c for c in CORE + ["BR", "BT", "BN"] if c in D[sc]]]
    for col in d:
        y = d[col]
        if (y.dropna() > 0).all():
            y = np.log10(y)
        if y.notna().sum() < 100:
            continue
        z = A.robust_z(y, 81)
        hits = z[z.abs() > 8]
        for t, v in hits.items():
            an_rows.append(dict(sc=sc, var=col, time=t, z=v, value=d[col][t]))
anom = pd.DataFrame(an_rows)
save(anom, "I_anomalies")
S["anomaly_counts"] = ({f"V{k[0]} {k[1]}": int(v) for k, v in anom.groupby(["sc", "var"]).size().items()}
                       if len(anom) else {})

print("..", flush=True)
# ---------------------------------------------------------------- J wavelets
wp = np.geomspace(8, 6000, 120)
for sc in (1, 2):
    for col in ["CRS_high", "ABS_B"]:
        if col not in D[sc] or D[sc][col].notna().sum() < 1000:
            continue
        y = np.log(D[sc][col].where(D[sc][col] > 0)).asfreq("1D")
        P, coi, gap = A.morlet_cwt(y, 1.0, wp)
        plt.figure(figsize=(12, 4))
        plt.pcolormesh(y.index, wp, np.log10(P + 1e-12), shading="auto", cmap="magma")
        plt.plot(y.index, np.clip(coi, wp[0], wp[-1]), c="w", lw=.8)
        plt.yscale("log"); plt.ylabel("period (days)")
        plt.title(f"V{sc} {col} Morlet wavelet power (log); white = cone of influence")
        fig(f"J_wavelet_{col}_v{sc}")

print("..", flush=True)
# ---------------------------------------------------------------- K sector polarity
S["polarity"] = {}
for sc in (1, 2):
    h = H[sc]
    if "polarity" not in h:
        continue
    p = h[["polarity", "heliocentricDistance"]].dropna()
    g = p.groupby(pd.cut(p.heliocentricDistance, np.arange(0, 170, 10)), observed=True)
    frac = g.polarity.apply(lambda x: (x > 0).mean())
    save(frac.rename("frac_outward").reset_index().astype(str), f"K_polarity_v{sc}")
    S["polarity"][sc] = {str(k): float(v) for k, v in frac.items()}

(OUT / "summary.json").write_text(json.dumps(S, indent=1, default=str))
print("done ->", OUT)
