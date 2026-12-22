# ModelQubit

Firmware, data, and analysis code for an analog electronic circuit that models
the projective measurement of a single qubit. They accompany the paper:

> B. Krawciw and J. P. Crutchfield, "Analog Explorations of Quantum State
> Collapse," [arXiv:2611.26889](https://arxiv.org/abs/2611.26889) (2026).

The circuit integrates a deterministic set of ODEs whose state (x, y) collapses
onto one of two opposite poles, ±(c, s), of a measurement axis. A hidden
variable φ, held fixed during each trial, decides which. When φ is uniformly
distributed, the outcome frequencies follow the Born rule. The paper describes
the model and gives the circuit diagrams.

## Contents

| Path | What it is |
|---|---|
| `modelQubit_09-24-2026_220244.log` | Raw serial log of the 300-trial run reported in the paper |
| `modelQubit/modelQubit/modelQubit.ino` | Arduino firmware (v6) that ran the trials and recorded the log |
| `modelQubit/mqAnalysis.py` | Main analysis: circuit checks, Born-rule statistics, figures, animations |
| `modelQubit/toleranceMC.py` | Monte Carlo of component tolerances |
| `modelQubit/snapshotFig.py` | Three-panel snapshot figure of one trial |
| `modelQubit/analysis_modelQubit_09-24-2026_220244/` | Output of `mqAnalysis.py` for this log |
| `circuitDebug/circuitDebug.ino` | Interactive serial console for testing the circuit by hand |
| `validation/` | Tests of the analysis on simulated logs with known faults (see its README) |

## Running the analysis

You need Python 3 with NumPy and Matplotlib. Run the scripts from the inner
`modelQubit` folder:

```
pip install -r requirements.txt
cd modelQubit
python mqAnalysis.py
```

This reads the log above and rewrites `summary.txt`, `trials.csv`, and three
figures in the analysis folder. It takes a few seconds. Animations that already
exist are not redrawn. Other options:

```
python mqAnalysis.py --anim none              # skip the per-trial animations
python mqAnalysis.py --anim 36,108            # animate particular trials
python mqAnalysis.py --out ../myOutput        # write somewhere else
python snapshotFig.py                         # trialSnapshots.pdf (trial 46)
python toleranceMC.py                         # print the tolerance bands
```

To analyze another recording, give its path: `python mqAnalysis.py path/to/file.log`.

## Log format

The log is plain text. It opens with a PuTTY banner and a line left over from
before the board reset. A firmware header and a line of column names follow, and
then the data as comma-separated rows. The last line is `# suite complete`.

Except for `t` and `on/off`, values are voltages divided by 5 V.

| Column | Meaning |
|---|---|
| `t (s)` | Time since the microcontroller started, in seconds |
| `c`, `s` | Commanded measurement axis, a unit vector |
| `on/off` | 1 while the measurement force is on, 0 while it is off |
| `theta` | Measured θ, whose sign decides the outcome |
| `phi` | Hidden variable φ, commanded rather than measured, after rounding to the PWM step actually delivered |
| `x`, `y` | Measured state |

While the force is off, `c` and `s` keep showing the last commanded axis, but
the circuit's axis inputs are parked near 0 V.

**Protocol.** The run opens with 20 force-off readings. Each trial then has 20
readings with the force on and 20 with it off, about 54 ms apart. There are 30
values of φ, visited in shuffled order. For each one, the axis is set at 10
angles, evenly spaced from 0 to 90°, relative to the current state.

## `trials.csv`

One row per trial, numbered from 0.

| Column | Meaning |
|---|---|
| `trial`, `t0` | Trial number and start time (s) |
| `D_deg`, `bin` | Angle between the new axis and the state before the force came on (degrees), and its angle bin (0-9) |
| `phi`, `w` | Hidden variable as logged, and rescaled to [0, 1] |
| `P_born` | Born probability, cos²(D/2) |
| `margin` | `P_born` − `w`; the ideal model gives "up" when this is positive |
| `theta0` | θ at the first force-on reading |
| `final_deg` | Angle between the final state and the axis (degrees) |
| `outcome` | 1 = up, 0 = down, 0.5 = collapse did not finish |
| `ideal_up` | Outcome predicted by the ideal model |
| `sign_ok`, `model_ok` | 1 if the outcome matches the sign of `theta0`, or the ideal model |

## Firmware

`modelQubit.ino` needs an ATmega328P board (Arduino Uno or Nano), because it
reconfigures Timer1 for the PWM on pins 9 and 10. Serial output is at 115200
baud. The run starts when the board powers up or resets, and stops after one
suite.

## Use of AI tools

Parts of the code were written or edited with the AI tools Cursor and Claude
(Anthropic), under the author's direction.

## License

- **Code** (`.py` and `.ino` files): MIT License. See [LICENSE](LICENSE).
- **Data** (the `.log` file, `trials.csv`, and `summary.txt`): dedicated to the
  public domain under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
- **Animations** (`.gif` files):
  [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
- **Figures** (`.pdf` files): these also appear in the paper. They are included
  for reference and are not covered by the licenses above. You can make your own
  plots from the data with `mqAnalysis.py`.

If you use any of this work, including the data, please cite the paper above.
