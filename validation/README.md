# Validation of the analysis code

These scripts test `modelQubit/mqAnalysis.py` on simulated data where the right answer
is known. They were written by Benjamin Krawciw and Claude (Anthropic) in December 2026.
Because Claude also wrote much of the analysis code, this is not an independent review.
It checks what the code does against known inputs, not how it is written.

| File | What it does |
|---|---|
| `validationLogs.py` | Simulates the circuit and the fw v6 firmware and writes logs in the same format as a real run |
| `runValidation.py` | Part 1: runs the full analysis on five scenario logs. Part 2: repeats and sweeps |
| `coverage.py` | Trial-level Monte Carlo of the error bars and the threshold fit, through the analysis' own functions |
| `results/` | Analysis output for each scenario, `sweeps.txt` and `coverage.txt` |

Run from this folder: `python runValidation.py` (about 10 minutes) and `python coverage.py`
(about 20 minutes). The logs go to `logs/`, which is not tracked because the scripts
regenerate them from fixed seeds.

## Simulated circuit

In logged units (fractions of 5 V), with design values G = 10/47, g = 50/s, k = 250/s and R² = 14/19:

    theta = G (1 + x c + y s) - phi
    dx/dt = g theta c + k x (R² - r²) + F0x,   and likewise for y with s

The circuit is first order because its velocity stage has a 10 µs time constant. The
firmware is reproduced step by step: the 50 ms delays, about 4 ms to print each line,
the 250 ms phi settling, the 30-point midpoint grid in shuffled order, the axis set
relative to the last reading, 20 readings with the force on and 20 with it off, and
c = s = 0.0039 while the force is off.

The noisy scenarios add 8-bit c/s drive, 10-bit ADC quantization with 1.5 mV read noise
(in /5 V units: 0.0015), white noise on theta (0.02 per 1 ms step), and a constant drift
force F0 = (−0.05, +0.09)/s.

## Results

### 1. Five scenarios through the full analysis

| Scenario | Fault | What the analysis reported |
|---|---|---|
| control | none, noise-free | All PASS. θ transfer, R and F0 recovered exactly; χ² = 3.8, p = 0.96 |
| withNoise | noise and drift only | All PASS. F0 recovered as (−0.059, +0.077) vs (−0.05, +0.09); σ_m = 0.009; χ² = 4.1, p = 0.94 |
| wrongR | 56k in place of the 47k radial divider resistor | R FAIL (−6.8%), μ WARN; Born χ² still passes (p = 0.21) |
| badMult | AD633 offsets up to 2× the datasheet maximum | All PASS, but F0 = (+0.62, −1.03)/s, σ_m = 0.061 and model agreement 95% |
| wrongODE | force pulls toward the nearer pole and ignores φ | g FAIL (R² = 0.36), μ FAIL, Born χ² FAIL (p < 0.001), sign rule 86% |

### 2. Repeats and sweeps (`results/sweeps.txt`)

* withNoise, 10 seeds: all PASS every time; χ² from 3.0 to 6.3 (10 dof); μ within ±0.006.
* wrongR at 51k, 56k and 68k: the radius check fails for all three. The Born test fails only at 68k (R −14%).
* badMult at 1×, 2× and 4× the maximum offsets (two seeds each): every run is flagged (WARN or FAIL) by at least one check, usually μ or a0; the Born test fails in 3 of 6.

### 3. Error bars and threshold fit (`results/coverage.txt`)

300 trials per run, true jitter σ_m = 0.006:

| Grid | True μ | Runs | Mean χ² (10 dof) | p < 0.05 | Pull SD |
|---|---|---|---|---|---|
| midpoint (as run) | 0 | 200 | 4.8 | 0% | 0.69 |
| midpoint | 0.01 | 100 | 10.2 | 4% | 0.77 |
| midpoint | 0.02 | 100 | 31.9 | 94% | 0.84 |
| midpoint | 0.03 | 100 | 57.3 | 100% | 0.86 |
| random within cell | 0 | 200 | 7.7 | 1% | 0.88 |
| random within cell | 0.02 | 100 | 25.4 | 74% | 0.94 |

The fitted μ is unbiased in every case (median within 0.001 of the truth, spread about 0.004).

## Findings

1. **No bugs found.** On noise-free data the analysis recovers the θ transfer, radius
   and drift exactly, and the gain to within 3% (see 4). Each fault is flagged, as a
   WARN or FAIL, by at least one check.
2. **The error bars are conservative.** For the midpoint grid actually used, a correct
   circuit gives a mean χ² of 4.8 for 10 dof, and pulls with SD 0.69 rather than 1. The
   measured χ² = 7.2 fits this picture. Even under the error model's own assumption (φ
   uniform within each cell), the pulls have SD 0.88. So the bars overstate the
   uncertainty a little; they do not understate it.
3. **Power of the Born test.** A threshold bias of μ = 0.02 is detected in 94% of runs,
   μ = 0.01 in 4%. The measured μ = +0.009 is just below what the Born test alone can see,
   which is consistent with its passing. The threshold fit does see it (68% CI +0.006 to +0.012).
4. **The fitted g is biased low by about 3%.** On noise-free data with g = 50/s the fit
   returns 48.5/s; with g = 45.7/s it returns 44.6/s. The cause is the finite-difference
   fit over 54 ms samples while θ grows quickly during a collapse. The measured −8.6%
   therefore corresponds to a true gain about 6% below design, still inside the
   capacitor-tolerance band.
5. **Systematic faults widen the error bars.** When a fault makes the threshold depend on
   the axis direction (badMult, wrongR), the probit fit reports it as extra jitter σ_m,
   which enlarges the Born error bars and weakens the χ² test. In one 4× badMult run the
   ideal-model agreement was 71% and χ² still passed. The component checks (θ transfer,
   radius, gain, μ) catch these faults, so the Born test should be read together with
   them. The real data's σ_m = 0.006 matches the fault-free simulations (0.001–0.011), not
   the faulty ones (0.015–0.23).
6. **Ambiguous outcomes happen even on a perfect circuit.** Trials that start very close
   to the threshold collapse slowly and can still be between poles when the 1.1 s
   force-on window ends. The noise-free control run had 2 such trials, the real run 1.
7. **The drift force F0 has no pass/fail check.** In badMult it reached 1–5/s with no
   flag from 1c itself. The real F0 = 0.10/s matches the fault-free runs.
