# -*- coding: utf-8 -*-
"""
runValidation.py -- run mqAnalysis.py on simulated logs with known faults
Benjamin Krawciw, with Claude (Anthropic), Dec 2026

Part 1: the five scenario logs from validationLogs.py, through the full analysis
        (results/<name>/ holds summary.txt, trials.csv and the figures).
Part 2: repeats and sweeps, through the analysis functions only (no figures):
        withNoise with 10 seeds, wrongR for three resistor values, badMult for
        three offset scales. Prints one line per run.

Run:  python runValidation.py        (about 10 minutes)
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'modelQubit'))
import mqAnalysis as mq  # noqa: E402
import validationLogs as V  # noqa: E402

mq.OVERVIEW = False


def quick(path):
    """The analysis' checks without figures, with fewer bootstrap resamples."""
    rng = np.random.default_rng(mq.SEED)
    d = mq.load_log(path)
    trials, trialOf = mq.segment(d)
    T = mq.trial_table(d, trials)
    TH = mq.theta_transfer(d, trials, trialOf, rng)
    Robs = float(np.median(d['r'][trialOf >= 0]))
    TG = mq.tangential(d, trialOf, rng)
    probit = mq.probit_fit(T['margin'], T['outcome'], rng, nBoot=100)
    B, chi2, dof, pval, h = mq.born_bins(T, probit)

    def grade(key, val):
        lo, hi = mq.TOL[key]['max']
        if not lo <= val <= hi:
            return 'FAIL'
        lo, hi = mq.TOL[key]['typ']
        return 'PASS' if lo <= val <= hi else 'WARN'

    res = dict(a0=TH['rel'][0], b=TH['rel'][1], gphi=TH['rel'][2], R=Robs / mq.R_EQ - 1,
               g=TG['g'] / mq.G_DESIGN - 1, mu=probit['mu'], sigma=probit['sigma'],
               F0=TG['F0'], chi2=chi2, p=pval, agree=T['model_ok'].mean(),
               rms=float(np.sqrt(np.mean((B['p'] - B['P']) ** 2))))
    res['grades'] = {k: grade(k, res[k]) for k in ('a0', 'b', 'gphi', 'R', 'g', 'mu')}
    res['grades']['born'] = 'PASS' if pval >= mq.P_VALUE_MIN else 'FAIL'
    return res


def line(label, r):
    bad = [k for k, v in r['grades'].items() if v != 'PASS']
    flags = ', '.join(f'{k} {r["grades"][k]}' for k in bad) or 'all PASS'
    return (f'{label:22s} R {100 * r["R"]:+5.1f}%  g {100 * r["g"]:+5.1f}%  a0 {100 * r["a0"]:+5.1f}%  '
            f'mu {r["mu"]:+.3f}  sigma_m {r["sigma"]:.3f}  |F0| {np.hypot(*r["F0"]):.2f}/s  '
            f'agree {100 * r["agree"]:5.1f}%  rms {r["rms"]:.3f}  chi2 {r["chi2"]:5.1f} p {r["p"]:.3f}   '
            f'[{flags}]')


if __name__ == '__main__':
    logdir = os.path.join(HERE, 'logs')
    os.makedirs(logdir, exist_ok=True)
    part = sys.argv[1] if len(sys.argv) > 1 else 'all'

    if part in ('all', '1'):
        for k, name in enumerate(V.SCENARIOS):
            path = os.path.join(logdir, name + '.log')
            V.write_log(name, path, seed=k + 1)
            print(f'\n######## {name}')
            mq.main(path, os.path.join(HERE, 'results', name), 'none', 'gif')

    if part in ('all', '2'):
        tmp = os.path.join(logdir, 'sweep.log')
        print('\n######## repeats and sweeps')
        for seed in range(101, 111):
            V.write_log('withNoise', tmp, seed=seed)
            print(line(f'withNoise seed {seed}', quick(tmp)), flush=True)
        for r47 in (51e3, 56e3, 68e3):
            V.write_log('wrongR', tmp, seed=201, R2=V.radius_sq(r47))
            print(line(f'wrongR {r47 / 1e3:.0f}k', quick(tmp)), flush=True)
        for scale in (1.0, 2.0, 4.0):
            for seed in (301, 302):
                kw = dict(V.SCENARIOS['badMult'])
                kw['offsets'] = V.bad_offsets(np.random.default_rng(seed + 1000), scale)
                app = V.Apparatus(seed, **kw)
                lines = app.fullSuite()
                with open(tmp, 'w', newline='\n') as f:
                    f.write(V.HEADER.format(seed=seed) + '\n'.join(lines) + '\n')
                print(line(f'badMult x{scale:.0f} seed {seed}', quick(tmp)), flush=True)
        os.remove(tmp)
