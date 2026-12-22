# -*- coding: utf-8 -*-
"""
coverage.py -- Do mqAnalysis.py's error bars and threshold fit mean what they claim?
Benjamin Krawciw, with Claude (Anthropic), Dec 2026

Simulates many runs of the protocol at the trial level (no circuit dynamics), with a
known threshold bias mu and jitter sigma_m, and passes each run through the same
functions the analysis uses (probit_fit, born_bins). Then checks:

  * the Born chi^2: its mean, and how often p < 0.05 when the Born rule holds
  * the pulls (p_hat - Born)/sigma: their spread (1 if the error bars are right)
  * the threshold fit: whether mu and sigma_m come back, and how often the
    68% interval covers the true mu
  * power: how often p < 0.05 when the circuit has a threshold bias mu != 0

Two phi grids:
  midpoint   the firmware's grid: phi sits at the cell centers, and the circuit
             uses exactly the logged value
  random     the error model's picture ("treat each phi value as one uniform draw
             w_c + U from its grid cell"): the circuit's effective hidden variable is
             uniform within its cell, while the log still records the cell center.
             If the error bars are right, the pulls have SD 1 and p < 0.05 in 5% of
             runs here.

Run:  python coverage.py   (about 10 minutes; prints a table)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'modelQubit'))
import mqAnalysis as mq  # noqa: E402

N_PHI, N_ANG = 30, 10
SIGMA_TRUE = 0.006           # jitter fitted on the 09-24-2026 log


def one_run(rng, grid, mu, sigma):
    h = 1.0 / N_PHI
    off = 0.5 * np.ones(N_PHI) if grid == 'midpoint' else rng.uniform(0, 1, N_PHI)
    w_cells = (np.arange(N_PHI) + off) * h
    D = np.arange(N_ANG) * (np.pi / 2) / (N_ANG - 1)
    w_log = (np.arange(N_PHI) + 0.5) * h          # what the firmware logs: cell centers
    W, DD = np.meshgrid(w_cells, D, indexing='ij')
    WL, _ = np.meshgrid(w_log, D, indexing='ij')
    wTrue, w, D = W.ravel(), WL.ravel(), DD.ravel()
    P = np.cos(D / 2) ** 2
    m = P - w                                     # margin as the analysis computes it
    up = rng.uniform(size=len(w)) < mq.normcdf((P - wTrue - mu) / sigma)
    o = up.astype(float)
    T = dict(w=w, P_born=P, margin=m, D=D, outcome=o,
             bin=np.rint(D / (mq.ANGLE_MAX / (N_ANG - 1))).astype(int),
             ambiguous=np.zeros(len(w), bool), ideal_up=(w < P).astype(float))
    probit = mq.probit_fit(m, o, rng, nBoot=100)
    B, chi2, dof, pval, _ = mq.born_bins(T, probit)
    pull = (B['p'] - B['P']) / B['sig']
    return dict(chi2=chi2, p=pval, pull=pull, mu=probit['mu'], sigma=probit['sigma'],
                muCI=probit['muCI'])


def study(grid, mu, n, seed):
    rng = np.random.default_rng(seed)
    R = [one_run(rng, grid, mu, SIGMA_TRUE) for _ in range(n)]
    chi2 = np.array([r['chi2'] for r in R])
    p = np.array([r['p'] for r in R])
    pull = np.concatenate([r['pull'] for r in R])
    pull = pull[np.isfinite(pull)]
    mus = np.array([r['mu'] for r in R])
    sg = np.array([r['sigma'] for r in R])
    cover = np.mean([r['muCI'][0] <= mu <= r['muCI'][1] for r in R])
    return dict(grid=grid, mu=mu, n=n, chi2=chi2.mean(), fail=np.mean(p < 0.05),
                pullSD=pull.std(), muHat=np.median(mus), muSD=mus.std(),
                sigHat=np.median(sg), cover=cover)


if __name__ == '__main__':
    rows = []
    grids = sys.argv[1:] or ['random', 'midpoint']
    for grid in grids:
        for mu in (0.0, 0.01, 0.02, 0.03, 0.05):
            n = 200 if mu == 0.0 else 100
            r = study(grid, mu, n, seed=int(1000 * mu) + (0 if grid == 'random' else 7))
            rows.append(r)
            print(f"{r['grid']:9s} mu={r['mu']:.2f}  n={r['n']:3d}  mean chi2={r['chi2']:5.1f} (10 dof)  "
                  f"p<0.05 in {100 * r['fail']:5.1f}%  pull SD={r['pullSD']:.2f}  "
                  f"mu_hat={r['muHat']:+.4f} (SD {r['muSD']:.4f})  sigma_hat={r['sigHat']:.4f}  "
                  f"68% CI covers mu in {100 * r['cover']:.0f}%", flush=True)
