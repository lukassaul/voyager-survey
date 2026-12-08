"""Analysis toolkit for the Voyager survey. Pure numpy/scipy/pandas.

Every function takes pandas objects indexed by time and returns plain
DataFrames/dicts so results can be written to JSON for the report and dashboard.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import signal, stats

AU_KM = 1.495978707e8
OMEGA_SUN = 2.865e-6  # rad/s, sidereal


# ---------------------------------------------------------------- coverage
def coverage(df, freq="YS"):
    """Fraction of non-NaN samples per column per period (counts-based)."""
    return df.notna().groupby(pd.Grouper(freq=freq)).mean()


def resample(df, rule="1D", min_count=1, how="mean"):
    g = df.resample(rule)
    out = getattr(g, how)()
    if min_count > 1:
        out[g.count() < min_count] = np.nan
    return out


# ---------------------------------------------------------------- radial profiles
def radial_profile(y, r, bins):
    """Median and IQR of y in heliocentric-distance bins (AU)."""
    d = pd.DataFrame({"y": y, "r": r}).dropna()
    d["bin"] = pd.cut(d.r, bins)
    g = d.groupby("bin", observed=True).y
    out = pd.DataFrame({"median": g.median(), "q25": g.quantile(.25),
                        "q75": g.quantile(.75), "n": g.size()})
    out["r_mid"] = [b.mid for b in out.index]
    return out.reset_index(drop=True)


def power_law_fit(r, y):
    """Fit y = A r^k in log space; returns k, A, k_stderr."""
    m = np.isfinite(r) & np.isfinite(y) & (r > 0) & (y > 0)
    res = stats.linregress(np.log(r[m]), np.log(y[m]))
    return {"k": res.slope, "A": float(np.exp(res.intercept)), "k_err": res.stderr,
            "n": int(m.sum())}


def parker_B(r_au, lat_deg, V_kms, B1=5.0):
    """Parker spiral |B| (nT) scaled from B1 at 1 AU (equatorial) to r, lat, V."""
    r = np.asarray(r_au, float)
    tan_psi = OMEGA_SUN * r * AU_KM * np.cos(np.radians(lat_deg)) / np.asarray(V_kms, float)
    tan1 = OMEGA_SUN * AU_KM / np.asarray(V_kms, float)
    Br = B1 / np.sqrt(1 + tan1 ** 2) / r ** 2
    return Br * np.sqrt(1 + tan_psi ** 2)


# ---------------------------------------------------------------- spectral
def lomb_scargle(y, periods_days, normalize=True):
    """Lomb-Scargle power for an unevenly sampled series (index = time)."""
    s = y.dropna()
    if len(s) < 10:
        return pd.Series(np.nan, index=periods_days)
    t = (s.index - s.index[0]).total_seconds().values / 86400.0
    v = s.values - s.values.mean()
    w = 2 * np.pi / np.asarray(periods_days)
    p = signal.lombscargle(t, v, w, normalize=normalize)
    return pd.Series(p, index=periods_days, name=y.name)


def ls_false_alarm(y, periods_days, n_shuffle=200, q=0.99, seed=0):
    """Max-power threshold from shuffled-value surrogates (keeps sampling)."""
    s = y.dropna()
    rng = np.random.default_rng(seed)
    t = (s.index - s.index[0]).total_seconds().values / 86400.0
    w = 2 * np.pi / np.asarray(periods_days)
    mx = []
    for _ in range(n_shuffle):
        v = rng.permutation(s.values)
        mx.append(signal.lombscargle(t, v - v.mean(), w, normalize=True).max())
    return float(np.quantile(mx, q))


def morlet_cwt(y, dt_days, periods_days, w0=6.0):
    """Continuous Morlet wavelet power on an evenly sampled series.

    NaNs are linearly interpolated (and reported as a mask) so gaps should be
    checked against the returned `gap` array before interpreting power.
    """
    gap = y.isna().values
    x = y.interpolate(limit_direction="both").values
    x = (x - np.nanmean(x)) / (np.nanstd(x) or 1)
    n = len(x)
    scales = np.asarray(periods_days) * (w0 + np.sqrt(2 + w0 ** 2)) / (4 * np.pi)
    f = np.fft.fftfreq(n, d=dt_days) * 2 * np.pi
    X = np.fft.fft(x)
    power = np.empty((len(scales), n))
    for i, s in enumerate(scales):
        psi = np.pi ** -0.25 * np.exp(-0.5 * (s * f - w0) ** 2) * (f > 0)
        psi *= np.sqrt(2 * np.pi * s / dt_days)
        power[i] = np.abs(np.fft.ifft(X * psi)) ** 2
    coi = np.minimum(np.arange(n), np.arange(n)[::-1]) * dt_days * np.sqrt(2) * \
        (4 * np.pi / (w0 + np.sqrt(2 + w0 ** 2)))
    return power, coi, gap


def welch_psd_segments(y, fs_hz, seg_len, min_valid=0.95):
    """Welch PSD averaged over contiguous, gap-free segments of a high-rate series."""
    v = y.values
    psds, f = [], None
    for i in range(0, len(v) - seg_len, seg_len):
        seg = v[i:i + seg_len]
        ok = np.isfinite(seg)
        if ok.mean() < min_valid:
            continue
        seg = pd.Series(seg).interpolate(limit_direction="both").values
        f, p = signal.welch(signal.detrend(seg), fs=fs_hz, nperseg=min(seg_len, 4096))
        psds.append(p)
    if not psds:
        return None
    P = np.array(psds)
    return pd.DataFrame({"f": f, "psd": np.median(P, 0), "n_seg": len(psds)})


def spectral_index(df_psd, fmin, fmax):
    m = (df_psd.f >= fmin) & (df_psd.f <= fmax) & (df_psd.psd > 0)
    res = stats.linregress(np.log10(df_psd.f[m]), np.log10(df_psd.psd[m]))
    return {"slope": res.slope, "err": res.stderr}


# ---------------------------------------------------------------- epochs / events
def superposed_epoch(y, epochs, before, after, step):
    """Superposed-epoch stats of series y around epoch times.

    before/after/step are Timedeltas. Returns mean/median/quartiles/n per lag.
    """
    lags = pd.timedelta_range(-before, after, freq=step)
    rows = []
    s = y.dropna()
    for e in pd.to_datetime(epochs):
        seg = s[e - before: e + after]
        if seg.empty:
            continue
        rel = (seg.index - e)
        idx = np.searchsorted(lags, rel)
        idx = np.clip(idx, 0, len(lags) - 1)
        rows.append(pd.Series(seg.values, index=idx).groupby(level=0).mean()
                    .reindex(range(len(lags))))
    if not rows:
        return pd.DataFrame()
    M = pd.concat(rows, axis=1)
    out = pd.DataFrame({"lag_days": lags.total_seconds() / 86400,
                        "mean": M.mean(1).values, "median": M.median(1).values,
                        "q25": M.quantile(.25, 1).values, "q75": M.quantile(.75, 1).values,
                        "n": M.notna().sum(1).values})
    return out


def robust_z(y, window):
    """Rolling robust z-score (median/MAD) for anomaly flagging."""
    med = y.rolling(window, center=True, min_periods=window // 3).median()
    mad = (y - med).abs().rolling(window, center=True, min_periods=window // 3).median()
    return (y - med) / (1.4826 * mad.replace(0, np.nan))


def detect_steps(y, window, k=6.0, min_sep=None):
    """Find abrupt level changes: difference of forward/backward rolling medians.

    Returns a DataFrame of candidate step times with size and significance.
    Used for boundary candidates (TS, HP, pressure fronts) and Forbush-like drops.
    """
    y = y.dropna()
    back = y.rolling(window, min_periods=window // 2).median()
    fwd = y[::-1].rolling(window, min_periods=window // 2).median()[::-1]
    d = fwd - back
    mad = 1.4826 * (d - d.median()).abs().median()
    score = d / (mad or np.nan)
    min_sep = min_sep or window
    peaks, _ = signal.find_peaks(np.abs(score.fillna(0).values), height=k, distance=min_sep)
    out = pd.DataFrame({"time": score.index[peaks], "step": d.values[peaks],
                        "score": score.values[peaks],
                        "before": back.values[peaks], "after": fwd.values[peaks]})
    out["ratio"] = out["after"] / out["before"]
    return out


def forbush_like(gcr, drop_frac=0.03, within="10D", recover_window="60D"):
    """Flag decreases of >= drop_frac in GCR intensity within `within`."""
    s = gcr.dropna()
    ref = s.rolling(within, closed="left").max()
    rel = s / ref - 1
    hits = rel[rel <= -drop_frac]
    if hits.empty:
        return pd.DataFrame(columns=["onset", "depth"])
    groups = (hits.index.to_series().diff() > pd.Timedelta(recover_window)).cumsum()
    ev = hits.groupby(groups.values).agg(["idxmin", "min"])
    return pd.DataFrame({"onset": ev["idxmin"].values, "depth": ev["min"].values})


def lagged_xcorr(a, b, max_lag_days, step="1D"):
    """Pearson correlation of a(t) vs b(t+lag) on a common daily grid."""
    A = a.resample(step).mean()
    B = b.resample(step).mean()
    idx = A.index.union(B.index)
    A, B = A.reindex(idx), B.reindex(idx)
    lags = np.arange(-max_lag_days, max_lag_days + 1)
    r = []
    for L in lags:
        x, y = A.values, np.roll(B.values, -L)
        if L > 0:
            y[-L:] = np.nan
        elif L < 0:
            y[:-L] = np.nan
        m = np.isfinite(x) & np.isfinite(y)
        r.append(np.corrcoef(x[m], y[m])[0, 1] if m.sum() > 30 else np.nan)
    return pd.DataFrame({"lag_days": lags, "r": r})


def structure_function(y, lags, order=2):
    """S_q(tau) = <|y(t+tau)-y(t)|^q> on an evenly sampled series."""
    v = y.values
    out = []
    for L in lags:
        d = v[L:] - v[:-L]
        d = d[np.isfinite(d)]
        out.append(np.mean(np.abs(d) ** order) if len(d) > 10 else np.nan)
    return pd.DataFrame({"lag": lags, f"S{order}": out})
