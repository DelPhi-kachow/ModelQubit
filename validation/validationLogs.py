# -*- coding: utf-8 -*-
"""
validationLogs.py -- Validation Log Generator
Benjamin Krawciw (started); finished with Claude (Anthropic), Dec 2026

This script generates dummy log files to run the analysis on, as a test of the
analysis. Each log is what the firmware (modelQubit.ino, fw v6) would print for a
simulated circuit, so mqAnalysis.py reads it exactly as it reads a real log.

The dummy files:
    control.log    a perfect hypothetical apparatus: design component values,
                   exact c/s drive, no noise, no ADC quantization
    withNoise.log  a correct apparatus with fixed noise: ADC quantization and
                   read noise, noise on theta, 8-bit c/s drive, a small drift force
    wrongR.log     as withNoise, but the 47k resistor in the radial divider is 56k,
                   so the state settles at a smaller radius
    badMult.log    as withNoise, but the AD633 multipliers have terrible trimming
                   (offsets about twice the datasheet maximum)
    wrongODE.log   as withNoise, but the circuit implements a different ODE: the
                   force pushes the state toward the nearer pole, ignoring phi

What the circuit computes (logged units, i.e. fractions of 5 V):
    theta = G (1 + x c + y s) - phi,                   G = 10/47
    dx/dt = g theta c + k x (R^2 - r^2) + F0x,         g = 50 /s, k = 250 /s
    dy/dt = g theta s + k y (R^2 - r^2) + F0y,         R^2 = 14/19
The circuit is first order: the velocity stage (1k in, 1k || 10 nF feedback) has a
10 us time constant, so it follows its input; the 1 MOhm x 10 nF position integrator
(tau = 10 ms) sets g = 2.5 V / (5 V * tau) = 50 /s. The radial gain follows from the
radial module's 25 V full scale: 12.5 V / (5 V * tau) = 250 /s. When the force is
off, the c/s drive sits at PWM 128, i.e. c = s = 2*128/255 - 1 = 0.0039.

Run:  python validationLogs.py            (writes validation/logs/*.log)
"""

import math
import os

import numpy as np

# Log file header (same as fw v6 prints; the PuTTY banner line is optional)
HEADER = ('=~=~=~=~=~=~=~=~=~=~=~= PuTTY log 2026.12.21 22:00:00 =~=~=~=~=~=~=~=~=~=~=~=\n'
          'Voltages are recorded as fractions of 5V (fw v6: theta = V_theta/5V, settled '
          'reads, unit axis, phi gain 0.5, c/s 31 kHz Sallen-Key, 30-point midpoint phi '
          'grid, shuffle seed {seed})\n'
          't (s), c, s, on/off, theta, phi, x, y\n')

# Firmware protocol (modelQubit.ino)
DT_MS = 50            # delay between readings
PRINT_MS = 4          # time to read and print one line at 115200 baud (real logs: 54 ms spacing)
SETTLE_MS = 50
PHI_SETTLE_MS = 250
N_PHI = 30
N_ANG = 10
N_READ = 20
C_OFF = 2.0 * 128.0 / 255.0 - 1.0

# Circuit design (logged units)
G = 10.0 / 47.0
R_EQ = math.sqrt(14.0 / 19.0)
PHI_MIN, PHI_MAX = G * (1 - R_EQ), G * (1 + R_EQ)
G_DESIGN = 50.0
K_RAD = 250.0
H = 1e-3              # integration step (s)


def radius_sq(r47=47e3):
    """Equilibrium r^2 from the radial module: (1 + 100k/5k) * 5 V * 10k/(r47 + 10k) / 25 V."""
    return 21.0 * 10e3 / (r47 + 10e3) / 5.0


class Apparatus:
    """A simulated circuit plus the firmware that drives and logs it."""

    def __init__(self, seed, noise=False, R2=14.0 / 19.0, offsets=None, wrongODE=False,
                 drift=(0.0, 0.0), phiGrid='midpoint'):
        self.rng = np.random.default_rng(seed)
        self.noise = noise
        self.R2 = R2
        self.off = offsets or {}
        self.wrongODE = wrongODE
        self.F0 = drift
        self.phiGrid = phiGrid
        self.sigRead = 0.0015 if noise else 0.0   # ADC read noise (x, y, theta)
        self.sigTheta = 0.02 if noise else 0.0     # white noise on theta per 1 ms step
        a = self.rng.uniform(0, 2 * np.pi)
        self.x, self.y = R_EQ * math.cos(a), R_EQ * math.sin(a)
        self.tms = 0.0
        self.c = self.s = 0.0                      # firmware variables (logged)
        self.on = False
        self.phi = 0.0
        self.lastX, self.lastY = self.x, self.y    # last values the firmware read
        self.lines = []

    # ---------------- circuit ----------------
    def drive(self, v):
        """Delivered c or s: 8-bit PWM code as measureOn() computes it (truncating)."""
        if not self.noise:
            return v
        return 2.0 * int(255.0 * (v + 1.0) / 2.0) / 255.0 - 1.0

    def theta(self, x, y, cd, sd):
        o = self.off
        th = G * (1 + x * cd + y * sd) - self.phi
        if o:   # AD633 offsets in the two theta multipliers (volts), see toleranceMC.py
            W1 = (5 * x + o['xi1']) * (5 * cd + o['ci1']) / 10 + o['oo1'] - 2.5 * x * cd
            W2 = (5 * y + o['xi2']) * (5 * sd + o['ci2']) / 10 + o['oo2'] - 2.5 * y * sd
            th += (2.0 / 23.5) * (W1 + W2)
        return th

    def deriv(self, x, y, cd, sd, eta):
        th = self.theta(x, y, cd, sd)
        o = self.off
        if self.wrongODE:
            drive = G * (x * cd + y * sd)        # pulls toward the nearer pole; ignores phi
        else:
            drive = th + eta
        if o:   # theta * c multipliers: input offset on theta and c, output offset
            fx = ((5 * drive + o['ti1']) * (5 * cd + o['tc1']) / 10 + o['to1']) / 0.05
            fy = ((5 * drive + o['ti2']) * (5 * sd + o['tc2']) / 10 + o['to2']) / 0.05
        else:
            fx, fy = G_DESIGN * drive * cd, G_DESIGN * drive * sd
        rad = K_RAD * (self.R2 - x * x - y * y)
        return fx + rad * x + self.F0[0], fy + rad * y + self.F0[1]

    def advance(self, ms):
        """Integrate the circuit for ms milliseconds (RK4 plus white noise on theta)."""
        cd = self.drive(self.c) if self.on else C_OFF
        sd = self.drive(self.s) if self.on else C_OFF
        n = int(round(ms * 1e-3 / H))
        x, y = self.x, self.y
        etas = (self.rng.normal(0, self.sigTheta, n) if self.sigTheta > 0
                else np.zeros(n))
        for i in range(n):
            e = etas[i]
            k1 = self.deriv(x, y, cd, sd, e)
            k2 = self.deriv(x + 0.5 * H * k1[0], y + 0.5 * H * k1[1], cd, sd, e)
            k3 = self.deriv(x + 0.5 * H * k2[0], y + 0.5 * H * k2[1], cd, sd, e)
            k4 = self.deriv(x + H * k3[0], y + H * k3[1], cd, sd, e)
            x += H / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            y += H / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        self.x, self.y = x, y
        self.tms += ms

    # ---------------- firmware ----------------
    def adc(self, v, lo, span):
        """Read v through a level shifter: raw = (v - lo)/span * 1023, back to v."""
        if not self.noise:
            return v
        v = v + self.rng.normal(0, self.sigRead)
        raw = min(1023, max(0, round((v - lo) / span * 1023)))
        return lo + span * raw / 1023

    def measure(self):
        cd = self.drive(self.c) if self.on else C_OFF
        sd = self.drive(self.s) if self.on else C_OFF
        th = self.adc(self.theta(self.x, self.y, cd, sd), -0.5, 1.25)
        x = self.adc(self.x, -1.0, 2.0)
        y = self.adc(self.y, -1.0, 2.0)
        self.lastX, self.lastY = x, y
        vals = (self.tms / 1000.0, self.c, self.s, float(self.on), th, self.phi, x, y)
        self.lines.append(''.join(f'{v:.4f}, ' for v in vals))
        self.advance(PRINT_MS)

    def measurements(self):
        for _ in range(N_READ):
            self.measure()
            self.advance(DT_MS)

    def setPhi(self, phiIn):
        code = min(255, max(0, int(round(255.0 * phiIn * 5.0 / 2.5))))
        self.phi = code / 255.0 * 0.5
        self.advance(PHI_SETTLE_MS)

    def setAxis_rel(self, ang):
        r = math.hypot(self.lastX, self.lastY)
        xn, yn = self.lastX / r, self.lastY / r
        self.c = xn * math.cos(ang) - yn * math.sin(ang)
        self.s = yn * math.cos(ang) + xn * math.sin(ang)

    def trial(self):
        self.on = True
        self.advance(SETTLE_MS)
        self.measurements()
        self.on = False
        self.advance(SETTLE_MS)
        self.measurements()

    def fullSuite(self):
        order = self.rng.permutation(N_PHI)
        self.on = False
        self.advance(SETTLE_MS)
        self.measurements()
        h = (PHI_MAX - PHI_MIN) / N_PHI
        for i in order:
            u = 0.5 if self.phiGrid == 'midpoint' else self.rng.uniform()
            self.setPhi(PHI_MIN + (i + u) * h)
            for j in range(N_ANG):
                self.setAxis_rel(j * (math.pi / 2) / (N_ANG - 1))
                self.trial()
        return self.lines


def bad_offsets(rng, scale=2.0):
    """AD633 offsets (volts) at `scale` times the datasheet maximum (50 mV out, 30 mV in)."""
    u = lambda m: rng.uniform(-m, m) * scale
    keys_in = ('xi1', 'ci1', 'xi2', 'ci2', 'ti1', 'tc1', 'ti2', 'tc2')
    off = {k: u(0.030) for k in keys_in}
    off.update({k: u(0.050) for k in ('oo1', 'oo2', 'to1', 'to2')})
    return off


SCENARIOS = {
    'control':   dict(),
    'withNoise': dict(noise=True, drift=(-0.05, 0.09)),
    'wrongR':    dict(noise=True, drift=(-0.05, 0.09), R2=radius_sq(56e3)),
    'badMult':   dict(noise=True, drift=(-0.05, 0.09), offsets='bad'),
    'wrongODE':  dict(noise=True, drift=(-0.05, 0.09), wrongODE=True),
}


def write_log(name, path, seed=1, **override):
    kw = dict(SCENARIOS[name])
    kw.update(override)
    if kw.get('offsets') == 'bad':
        kw['offsets'] = bad_offsets(np.random.default_rng(seed + 1000))
    app = Apparatus(seed, **kw)
    lines = app.fullSuite()
    with open(path, 'w', newline='\n') as f:
        f.write(HEADER.format(seed=seed))
        f.write('\n'.join(lines) + '\n')
    return app


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    outdir = os.path.join(here, 'logs')
    os.makedirs(outdir, exist_ok=True)
    for k, name in enumerate(SCENARIOS):
        app = write_log(name, os.path.join(outdir, name + '.log'), seed=k + 1)
        print(f'{name}.log: {len(app.lines)} lines, {app.tms / 1000:.0f} s simulated')
        if app.off:
            print('   offsets (mV):', {k: round(1000 * v) for k, v in app.off.items()})
