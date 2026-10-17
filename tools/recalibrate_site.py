#!/usr/bin/env python3
"""Recalibrate the published D-EEG normative models to a new site.

The age curves, sex effect and shape parameters (nu, tau) are kept as published.
For each measure, a location shift (mu) and a log-scale shift (sigma) are estimated
on your own controls by maximum a posteriori under the SHASHo2 likelihood. The prior
is the between-site spread of the training sites, so the estimate shrinks toward the
average site when you have few controls (the analogue of a random-intercept BLUP).

Runs locally. Nothing is uploaded.

Controls file, long format (same as the web tool), one row per control and measure:
    marker,value,age,sex            (sex: M/F)
or wide format, one row per control:
    age,sex,<marker1>,<marker2>,... (columns named like the models)

Usage:
    python tools/recalibrate_site.py --controls my_controls.csv --out site_offsets.csv
    python tools/recalibrate_site.py --controls my_controls.csv --score my_subjects.csv --out site_offsets.csv

--score takes the same format as --controls and writes <out>_scores.csv with
recalibrated z-scores and centiles (z = standardised SHASHo2 residual, N(0,1) under the model).
Requires numpy, pandas, scipy.
"""
import argparse, json, os
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import norm

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_MODELS = os.path.join(HERE, "..", "static", "data", "normative")


def shash_z(y, mu, sg, nu, tau):
    return np.sinh(tau * np.arcsinh((y - mu) / (sg * tau)) - nu)


def shash_loglik(y, mu, sg, nu, tau):
    w = (y - mu) / (sg * tau)
    r = tau * np.arcsinh(w) - nu
    z = np.sinh(r)
    return (-0.5 * z**2 - 0.5 * np.log(2 * np.pi) + np.log(np.cosh(r))
            - np.log(sg) - 0.5 * np.log1p(w**2))


def load_model(models_dir, marker):
    for root, _, files in os.walk(models_dir):
        if marker + ".json" in files:
            return json.load(open(os.path.join(root, marker + ".json")))
    return None


def curves_at(d, age, sex):
    """mu and sigma of the average-site curve, interpolated in log(age)."""
    a = np.asarray(d["age"], float)
    out = np.full(len(age), np.nan), np.full(len(age), np.nan)
    for s in ("m", "f"):
        k = (sex == s) & (age >= a[0]) & (age <= a[-1])
        for j, name in enumerate(("mu", "sigma")):
            out[j][k] = np.interp(np.log(age[k]), np.log(a), d[s][name])
    return out


def prior_sd(d):
    s_mu = float(d.get("site_sd") or 0.0)
    off = np.asarray(list((d.get("site_offsets_sigma") or {}).values()), float)
    s_sg = float(off.std(ddof=1)) if len(off) >= 3 else 0.0
    return s_mu, s_sg


def fit_site(y, mu, sg, nu, tau, s_mu, s_sg):
    def nll(p):
        a, b = p
        v = -shash_loglik(y, mu + a, sg * np.exp(b), nu, tau).sum()
        if s_mu > 0: v += a**2 / (2 * s_mu**2)
        if s_sg > 0: v += b**2 / (2 * s_sg**2)
        return v
    r = minimize(nll, [0.0, 0.0], method="Nelder-Mead",
                 options={"xatol": 1e-5, "fatol": 1e-8, "maxiter": 2000})
    return r.x[0], r.x[1], r.success


def read_table(path, norm_stats):
    t = pd.read_csv(path, sep=None, engine="python")
    t.columns = [c.strip().lower() if c.strip().lower() in
                 ("marker", "value", "age", "sex") else c.strip() for c in t.columns]
    if {"marker", "value", "age", "sex"} <= set(t.columns):
        long = t[["marker", "value", "age", "sex"]].copy()
        long["id"] = np.arange(len(long))
    else:
        keep = [c for c in t.columns if c in norm_stats]
        t = t.reset_index(drop=True).assign(id=lambda x: x.index)
        long = t.melt(id_vars=["id", "age", "sex"], value_vars=keep,
                      var_name="marker", value_name="value")
    long["sex"] = long["sex"].astype(str).str.strip().str.lower().str[0].map(
        {"f": "f", "m": "m", "1": "f", "0": "m"})
    for c in ("value", "age"):
        long[c] = pd.to_numeric(long[c], errors="coerce")
    return long.dropna(subset=["marker", "value", "age", "sex"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--controls", required=True)
    ap.add_argument("--score")
    ap.add_argument("--models", default=DEFAULT_MODELS)
    ap.add_argument("--out", default="site_offsets.csv")
    ap.add_argument("--min-n", type=int, default=20)
    a = ap.parse_args()

    ns = pd.read_csv(os.path.join(a.models, "norm_params.csv"))
    stats = {r.marker: (r["mean"], r["std"]) for _, r in ns.iterrows()}
    ctl = read_table(a.controls, stats)

    rows, shift = [], {}
    for marker, g in ctl.groupby("marker"):
        d = load_model(a.models, marker)
        if d is None or marker not in stats:
            print(f"skip {marker}: no published model"); continue
        m, s = stats[marker]
        age = g["age"].to_numpy(float); sex = g["sex"].to_numpy()
        mu, sg = curves_at(d, age, sex)
        ok = np.isfinite(mu)
        y = ((g["value"].to_numpy(float) - m) / s)[ok]
        if ok.sum() < a.min_n:
            print(f"skip {marker}: {ok.sum()} usable controls (< {a.min_n})"); continue
        s_mu, s_sg = prior_sd(d)
        if s_sg < 0.01:
            print(f"note {marker}: site spread of sigma in the model is ~0, sigma is left almost unchanged")
        da, db, conv = fit_site(y, mu[ok], sg[ok], d["nu"], d["tau"], s_mu, s_sg)
        shift[marker] = (da, db)
        z0 = shash_z(y, mu[ok], sg[ok], d["nu"], d["tau"])
        z1 = shash_z(y, mu[ok] + da, sg[ok] * np.exp(db), d["nu"], d["tau"])
        rows.append(dict(marker=marker, n=int(ok.sum()), d_mu=da, d_log_sigma=db,
                         z_mean_before=z0.mean(), z_sd_before=z0.std(ddof=1),
                         z_mean_after=z1.mean(), z_sd_after=z1.std(ddof=1),
                         prior_sd_mu=s_mu, prior_sd_log_sigma=s_sg, converged=conv))
    res = pd.DataFrame(rows)
    res.to_csv(a.out, index=False)
    print(f"{len(res)} measures recalibrated -> {a.out}")

    if a.score:
        sc = read_table(a.score, stats)
        parts = []
        for marker, g in sc.groupby("marker"):
            d = load_model(a.models, marker)
            if marker not in shift or d is None: continue
            m, s = stats[marker]
            age = g["age"].to_numpy(float); sex = g["sex"].to_numpy()
            mu, sg = curves_at(d, age, sex)
            da, db = shift[marker]
            z = shash_z((g["value"].to_numpy(float) - m) / s, mu + da, sg * np.exp(db), d["nu"], d["tau"])
            parts.append(g.assign(z=z, centile=100 * norm.cdf(z)))
        out = os.path.splitext(a.out)[0] + "_scores.csv"
        pd.concat(parts).to_csv(out, index=False)
        print(f"scores -> {out}")


if __name__ == "__main__":
    main()
