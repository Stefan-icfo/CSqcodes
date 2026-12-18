#!/usr/bin/env python3
"""Thermal Duffing spectrum with adjustable K1 and K2 = 0.

Requirements: Python >= 3.9, numpy; matplotlib only for plotting.
    python -m pip install numpy matplotlib

Run with the latest settings from the interactive toy:
    python thermal_duffing.py
    python thermal_duffing.py --sliders
    python thermal_duffing.py --k1 0.85 --drive 1.15 --theta 0.158489 \
        --gamma 0.08 --detuning -0.2 --save spectrum.png --no-show

Call from Python (no plot or file is created on import):
    from thermal_duffing import simulate_spectrum, plot_spectrum
    result = simulate_spectrum(k1=0.85, drive=1.15, theta=0.158489,
                               gamma=0.08, detuning=-0.2)
    omega, psd = result.omega_offset, result.psd
    fig, ax = plot_spectrum(result)

Open the parameter controls from Python:
    from thermal_duffing import launch_sliders
    controls = launch_sliders()
Move the five sliders, then click "Simulate spectrum". The noise slider has a
logarithmic scale but displays theta itself. The simulation runs in a worker
thread; Matplotlib updates remain on the main GUI thread. K2 stays zero.

MODEL AND UNITS
--------------
All inputs below are dimensionless, with FIXED reference angular frequency
Omega_star and reference occupation n_star, independent of K1:

    tau = Omega_star * t,  b = a / sqrt(n_star),  |a|^2 = n
    k1 = K1 * n_star / Omega_star
    gamma = Gamma / Omega_star                 (amplitude decay rate)
    detuning = (omega_F - omega_0) / Omega_star
    theta = n_thermal / n_star
    drive = F_phys / [Omega_star * sqrt(8*m*hbar*omega_F*n_star)]

The classical rotating-frame stochastic equation is

    db = [-gamma*b - 1j*(k1*|b|^2 - detuning)*b + 1j*drive] d tau
         + sqrt(gamma*theta) (dW_x + 1j*dW_y),

with independent Wiener increments of variance d tau. K2 is fixed at zero.
For thermal-like force noise, n_thermal = k_B*T_eff/(hbar*omega_F).
theta is NOT the rotating-frame pseudotemperature. Small dimensionless theta
does not imply a quantum regime: n_star is an independently chosen scale.

SPECTRUM CONVENTION
-------------------
The coherent mean <b> is subtracted. Welch averaging uses the FFT of conj(b),
a periodic Hann window, 50% overlap, and NO additional segment detrending.
omega_offset = (omega - omega_F)/Omega_star; positive means above the drive.
Both sides of the positive-frequency carrier are retained.

The returned density P(omega_offset) is scaled so that
    integral P(u) du = <|b - <b>|^2>/2
up to finite-record/window sampling fluctuations. It is not a PSD per Hz.
If q(t) = q_star * Re[b(t)*exp(-1j*omega_F*t)], then
    q_star = sqrt(2*hbar*n_star/(m*omega_F))
    f = f_F + Omega_star*u/(2*pi)
    S_qq_one_sided_per_Hz(f) = q_star^2 * (2*pi/Omega_star) * P(u).

METHOD AND SCOPE
----------------
Symmetric splitting: half drive, half Kerr rotation, exact damping/noise
(Ornstein-Uhlenbeck), half Kerr rotation, half drive. This is the same model
and integrator as the browser toy; NumPy's RNG gives a different noise record.
The fixed seed makes repeated Python runs reproducible. Default burn-in is
20/gamma; records contain 131072 samples with spacing 0.05 in tau.

This is a classical near-resonance toy, not a calibrated fit. For quantitative
fits, check timestep, recording duration, bandwidth and spectral resolution.
In bistability, initialization selects a branch but noise can cause switching;
finite burn-in does not guarantee global stationary sampling.

Sources of the model: PRL 122, 254301 (2019), Eqs. (3)-(4), Fig. 1;
PRX 12, 041019 (2022), Eqs. (A8), (A10), (A23)-(A25), with alpha_2=0.
Thermal noise and positive linear damping extend the conservative orbit model.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import queue
import threading
from typing import Any

import numpy as np


@dataclass
class Spectrum:
    """Full FFT frequency grid and PSD, plus simulation diagnostics."""

    omega_offset: np.ndarray
    psd: np.ndarray
    mean_b: complex
    fluctuation_variance: float
    integrated_power: float
    stationary_occupation: float  # |b_stationary|^2 = n_stationary/n_star
    stationary_roots: tuple[float, ...]
    small_excursion_frequency: float | None  # None if nonoscillatory locally
    segments: int
    parameters: dict[str, Any]
    trajectory: np.ndarray | None = None  # sampled b, only if requested


def _stationary_roots(k1: float, drive: float, gamma: float,
                      detuning: float) -> tuple[float, ...]:
    """Solve s[gamma^2 + (k1*s-detuning)^2] = drive^2 for s >= 0."""
    power = drive**2
    if k1 == 0:
        return (power / (gamma**2 + detuning**2),)
    if power == 0:
        return (0.0,)
    upper = power / gamma**2
    cuts = [0.0, upper]
    disc = detuning**2 - 3*gamma**2
    if disc > 0:
        for sign in (-1, 1):
            turning = (2*detuning + sign*math.sqrt(disc)) / (3*k1)
            if 0 < turning < upper:
                cuts.append(turning)
    cuts.sort()

    def residual(s: float) -> float:
        return s*(gamma**2 + (k1*s-detuning)**2) - power

    roots = [s for s in cuts if residual(s) == 0]
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        flo, fhi = residual(lo), residual(hi)
        if flo*fhi >= 0:
            continue
        for _ in range(90):
            mid = (lo+hi)/2
            fm = residual(mid)
            if flo*fm <= 0:
                hi = mid
            else:
                lo, flo = mid, fm
        roots.append((lo+hi)/2)
    if not roots:
        raise RuntimeError("Could not locate a stationary response.")
    return tuple(sorted(roots))


def _welch(b: np.ndarray, sample_dt: float,
           nperseg: int) -> tuple[np.ndarray, np.ndarray, int]:
    """PSD near the positive carrier, per scaled angular-frequency offset."""
    window = 0.5*(1-np.cos(2*np.pi*np.arange(nperseg)/nperseg))
    scale = sample_dt / (4*np.pi*np.sum(window**2))
    centered_conjugate = np.conj(b - np.mean(b))
    psd = np.zeros(nperseg)
    count = 0
    for start in range(0, len(b)-nperseg+1, nperseg//2):
        ft = np.fft.fft(centered_conjugate[start:start+nperseg]*window)
        psd += (ft.real**2 + ft.imag**2)*scale
        count += 1
    omega = 2*np.pi*np.fft.fftfreq(nperseg, d=sample_dt)
    return np.fft.fftshift(omega), np.fft.fftshift(psd/count), count


def simulate_spectrum(*, k1: float = 0.85, drive: float = 1.15,
                      theta: float = 0.15848931924611134,
                      gamma: float = 0.08, detuning: float = -0.2,
                      dt: float = 0.01, sample_dt: float = 0.05,
                      n_samples: int = 131072, nperseg: int = 8192,
                      burn_in: float | None = None, seed: int = 237701,
                      branch: str = "high",
                      return_trajectory: bool = False) -> Spectrum:
    """Simulate a noisy Duffing oscillator and return its incoherent spectrum.

    Parameters use the fixed reference units defined in the module docstring.
    k1 can be positive, zero or negative; theta >= 0 and gamma > 0.
    dt is the integration step in tau; sample_dt must be an integer multiple.
    n_samples is the number of retained samples after burn-in.
    nperseg sets the Welch resolution (bin width 2*pi/(nperseg*sample_dt)).
    branch selects the high- or low-amplitude deterministic initial state.
    return_trajectory also retains the sampled complex b array in the result.

    Returned omega_offset and psd cover the full sampled bandwidth. The plot
    helper merely zooms to [-8, 8] by default; it does not truncate these arrays.
    """
    for name, value in dict(k1=k1, drive=drive, theta=theta, gamma=gamma,
                            detuning=detuning, dt=dt, sample_dt=sample_dt).items():
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite")
    if gamma <= 0 or dt <= 0 or sample_dt <= 0 or theta < 0:
        raise ValueError("gamma, dt and sample_dt must be positive; theta >= 0")
    if branch not in ("high", "low"):
        raise ValueError("branch must be 'high' or 'low'")
    if any(isinstance(v, bool) or not isinstance(v, (int, np.integer))
           for v in (n_samples, nperseg)):
        raise ValueError("n_samples and nperseg must be integers")
    if nperseg < 8 or nperseg % 2 or n_samples < nperseg:
        raise ValueError("Require even nperseg >= 8 and n_samples >= nperseg")
    stride = round(sample_dt/dt)
    if stride < 1 or not math.isclose(stride*dt, sample_dt, rel_tol=1e-10):
        raise ValueError("sample_dt must be an integer multiple of dt")
    burn_in = 20/gamma if burn_in is None else float(burn_in)
    if not math.isfinite(burn_in) or burn_in < 0:
        raise ValueError("burn_in must be finite and nonnegative")

    roots = _stationary_roots(k1, drive, gamma, detuning)
    ns = roots[-1] if branch == "high" else roots[0]
    shift = k1*ns - detuning
    denominator = gamma**2 + shift**2
    x, y = drive*shift/denominator, drive*gamma/denominator
    rho = math.exp(-gamma*dt)
    sigma = math.sqrt(theta*(-math.expm1(-2*gamma*dt))/2)
    burn_steps = math.ceil(burn_in/dt)
    total = burn_steps + n_samples*stride
    b = np.empty(n_samples, dtype=complex)
    rng = np.random.default_rng(seed)
    index = 0
    half_drive = drive*dt/2
    # Bounded batches avoid allocating random numbers for the entire run.
    for start in range(0, total, 8192):
        noise = rng.standard_normal((min(8192, total-start), 2)).tolist()
        for offset, (nx, ny) in enumerate(noise):
            y += half_drive
            angle = -(k1*(x*x+y*y)-detuning)*dt/2
            c, s = math.cos(angle), math.sin(angle)
            x, y = x*c-y*s, x*s+y*c
            x, y = rho*x+sigma*nx, rho*y+sigma*ny
            angle = -(k1*(x*x+y*y)-detuning)*dt/2
            c, s = math.cos(angle), math.sin(angle)
            x, y = x*c-y*s, x*s+y*c+half_drive
            i = start+offset
            if i >= burn_steps and (i-burn_steps) % stride == 0:
                b[index] = complex(x, y)
                index += 1
    if not np.all(np.isfinite(b)):
        raise FloatingPointError("Nonfinite trajectory; check parameters and timestep")
    mean = complex(np.mean(b))
    variance = float(np.mean(np.abs(b-mean)**2))
    omega, psd, segments = _welch(b, sample_dt, nperseg)
    dw = 2*np.pi/(nperseg*sample_dt)
    curvature_product = (k1*ns-detuning)*(3*k1*ns-detuning)
    nu = math.sqrt(curvature_product) if curvature_product > 0 else None
    parameters = dict(k1=k1, K2=0.0, drive=drive, theta=theta, gamma=gamma,
                      detuning=detuning, dt=dt, sample_dt=sample_dt,
                      n_samples=int(n_samples), nperseg=int(nperseg),
                      burn_in=burn_in, seed=int(seed), branch=branch)
    return Spectrum(omega, psd, mean, variance, float(np.sum(psd)*dw), ns,
                    roots, nu, segments, parameters,
                    b if return_trajectory else None)


def plot_spectrum(result: Spectrum, *, ax=None,
                  xlim: tuple[float, float] = (-8, 8)):
    """Return (figure, axes). Does not call show() or save a file."""
    import matplotlib.pyplot as plt

    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 4.5), constrained_layout=True)
    else:
        fig = ax.figure
    ax.plot(result.omega_offset, np.ma.masked_less_equal(result.psd, 0), lw=1)
    if np.any(result.psd > 0):
        ax.set_yscale("log")
    ax.set_xlim(*xlim)
    ax.set_xlabel(r"Drive offset $(\omega-\omega_F)/\Omega_*$")
    ax.set_ylabel("PSD per scaled angular-frequency offset")
    p = result.parameters
    ax.set_title(f"Thermal Duffing: K2=0, k1={p['k1']:g}, drive={p['drive']:g}\n"
                 f"theta={p['theta']:.4g}, gamma={p['gamma']:g}, "
                 f"detuning={p['detuning']:g}")
    ax.grid(True, which="major", alpha=0.2)
    return fig, ax


class SpectrumSliders:
    """Matplotlib controls; current completed spectrum is in ``result``.

    Use launch_sliders() to construct and show this window. Sliders use the
    same fixed reference units as simulate_spectrum(). Positive theta is
    required for the logarithmic noise control. A fixed seed is reused on
    every run so parameter comparisons do not also change the random record.
    """

    def __init__(self, initial_result: Spectrum):
        import matplotlib.pyplot as plt
        from matplotlib.widgets import Button, Slider

        if initial_result.parameters["theta"] <= 0:
            raise ValueError("The logarithmic noise slider requires theta > 0")
        self.result = initial_result
        self._options = {k: v for k, v in initial_result.parameters.items() if k != "K2"}
        self._queue = queue.Queue()
        self.busy = False
        self._closed = False
        self.figure, self.axes = plt.subplots(figsize=(10, 8))
        self.figure.subplots_adjust(left=0.12, right=0.96, bottom=0.43, top=0.90)
        plot_spectrum(initial_result, ax=self.axes)
        self.sliders = {}
        specs = (
            ("k1", r"Kerr $K_1 n_*/\Omega_*$", -2.0, 2.0, 0.32),
            ("drive", r"Drive $\epsilon$", 0.0, 2.0, 0.27),
            ("theta", r"Thermal noise $\Theta$ (log)", -3.0, 0.0, 0.22),
            ("gamma", r"Damping $\Gamma/\Omega_*$", 0.02, 0.20, 0.17),
            ("detuning", r"Detuning $(\omega_F-\omega_0)/\Omega_*$", -1.0, 1.0, 0.12),
        )
        for key, label, lo, hi, y in specs:
            value = self._options[key]
            if key == "theta":
                value = math.log10(value)
            # Keep custom command-line initial values inside the slider range.
            lo, hi = min(lo, value), max(hi, value)
            axis = self.figure.add_axes([0.38, y, 0.47, 0.025])
            slider = Slider(axis, label, lo, hi, valinit=value,
                            valfmt="%1.4g", valstep=0.05 if key == "k1" else None)
            # No snapping on initialization: arbitrary API values are retained.
            slider.set_val(value)
            slider.on_changed(self._changed)
            self.sliders[key] = slider
        self.sliders["theta"].valtext.set_text(f"{self._options['theta']:.4g}")
        self.button = Button(self.figure.add_axes([0.12, 0.025, 0.23, 0.055]),
                             "Simulate spectrum")
        self.button.on_clicked(self.run)
        self.status = self.figure.text(0.39, 0.052, "", va="center", fontsize=10)
        self._set_completed_status()
        self._timer = self.figure.canvas.new_timer(interval=100)
        self._timer.add_callback(self._poll)
        self.figure.canvas.mpl_connect("close_event", self._on_close)
        # Matplotlib widgets keep weak callback references; retain this owner.
        self.figure._thermal_duffing_controls = self

    def parameters(self) -> dict[str, Any]:
        """Current control settings, including fixed numerical options."""
        options = dict(self._options)
        for key, slider in self.sliders.items():
            options[key] = 10.0**slider.val if key == "theta" else float(slider.val)
        return options

    def _changed(self, _value):
        self.sliders["theta"].valtext.set_text(f"{10.0**self.sliders['theta'].val:.4g}")
        self.status.set_text("Parameters changed. Click Simulate spectrum.")
        self.figure.canvas.draw_idle()

    def _set_completed_status(self):
        text = f"{self.result.segments} averaged windows; coherent drive removed."
        if len(self.result.stationary_roots) == 3:
            text += "\nBistable: started on the " + self.result.parameters["branch"] + "-amplitude branch."
        self.status.set_text(text)

    def run(self, _event=None):
        """Start a calculation with current slider values; return immediately."""
        if self.busy or self._closed:
            return
        options = self.parameters()
        self.busy = True
        for slider in self.sliders.values():
            slider.set_active(False)
        self.button.set_active(False)
        self.button.label.set_text("Simulating...")
        self.status.set_text("Calculating the noisy trajectory and spectrum...")
        self.figure.canvas.draw_idle()

        def worker():
            try:
                self._queue.put((simulate_spectrum(**options), None))
            except Exception as error:
                self._queue.put((None, error))

        self._timer.start()
        threading.Thread(target=worker, daemon=True).start()

    def _poll(self):
        """Consume completed work on the GUI thread (never draw in worker)."""
        if self._closed:
            self._timer.stop()
            return
        try:
            result, error = self._queue.get_nowait()
        except queue.Empty:
            return
        self._timer.stop()
        self.busy = False
        for slider in self.sliders.values():
            slider.set_active(True)
        self.button.set_active(True)
        self.button.label.set_text("Simulate spectrum")
        if error is not None:
            self.status.set_text("Simulation failed; see the terminal for details.")
            print(f"Simulation failed: {error}")
        else:
            self.result = result
            self.axes.clear()
            plot_spectrum(result, ax=self.axes)
            self._set_completed_status()
        self.figure.canvas.draw_idle()

    def _on_close(self, _event=None):
        self._closed = True
        self._timer.stop()


def launch_sliders(*, initial_result: Spectrum | None = None,
                   show: bool = True, **simulation_options) -> SpectrumSliders:
    """Open the five parameter sliders and a Simulate spectrum button.

    Example: launch_sliders(k1=0.85, gamma=0.08, detuning=-0.2).
    Supply either simulation options or an already computed initial_result.
    show=False returns the controller without entering the GUI event loop.
    Run with a desktop Matplotlib backend, e.g. a normal terminal; notebooks
    need an interactive backend rather than a static inline plot.
    """
    import matplotlib.pyplot as plt

    if initial_result is not None and simulation_options:
        raise ValueError("Supply either initial_result or simulation options")
    if initial_result is None:
        initial_result = simulate_spectrum(**simulation_options)
    controls = SpectrumSliders(initial_result)
    if show:
        plt.show()
    return controls


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0],
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    for name, default, help_text in (
        ("k1", 0.85, "K1*n_star/Omega_star; signed Kerr coefficient"),
        ("drive", 1.15, "Scaled drive amplitude"),
        ("theta", 0.15848931924611134, "Thermal occupation n_thermal/n_star"),
        ("gamma", 0.08, "Amplitude decay rate Gamma/Omega_star"),
        ("detuning", -0.2, "(omega_F-omega_0)/Omega_star"),
        ("dt", 0.01, "Integration step in scaled time"),
        ("sample-dt", 0.05, "Recorded sample spacing in scaled time"),
    ):
        parser.add_argument("--"+name, type=float, default=default, help=help_text)
    parser.add_argument("--samples", type=int, default=131072, help="Retained samples")
    parser.add_argument("--nperseg", type=int, default=8192, help="Samples per Welch window")
    parser.add_argument("--burn-in", type=float, default=None, help="Burn-in time; None means 20/gamma")
    parser.add_argument("--seed", type=int, default=237701, help="Random seed")
    parser.add_argument("--branch", choices=("high", "low"), default="high", help="Initial branch")
    parser.add_argument("--save", type=Path, help="Save figure, e.g. spectrum.png or spectrum.pdf")
    parser.add_argument("--csv", type=Path, help="Save the full frequency grid and PSD with parameter header")
    parser.add_argument("--no-show", action="store_true", help="Do not open a plot window")
    parser.add_argument("--sliders", action="store_true", help="Open interactive parameter sliders")
    args = parser.parse_args(argv)
    if args.sliders and args.no_show:
        parser.error("--sliders opens a GUI and cannot be combined with --no-show")
    if args.sliders and args.theta <= 0:
        parser.error("--sliders requires theta > 0 for its logarithmic noise control")
    try:
        result = simulate_spectrum(k1=args.k1, drive=args.drive, theta=args.theta,
                                   gamma=args.gamma, detuning=args.detuning,
                                   dt=args.dt, sample_dt=args.sample_dt,
                                   n_samples=args.samples, nperseg=args.nperseg,
                                   burn_in=args.burn_in, seed=args.seed, branch=args.branch)
    except (ValueError, RuntimeError) as error:
        parser.error(str(error))
    print(f"Welch windows: {result.segments}; integrated PSD: {result.integrated_power:.6g}; "
          f"trajectory variance/2: {result.fluctuation_variance/2:.6g}")
    if len(result.stationary_roots) == 3:
        print(f"Bistable response: initialized on the {args.branch}-amplitude branch.")
    if args.csv:
        args.csv.parent.mkdir(parents=True, exist_ok=True)
        header = "Parameters: " + json.dumps(result.parameters) + "\nomega_offset_scaled,psd_per_scaled_angular_frequency"
        np.savetxt(args.csv, np.column_stack((result.omega_offset, result.psd)),
                   delimiter=",", header=header)
        print(f"Saved spectrum: {args.csv}")
    if args.save or not args.no_show:
        import matplotlib
        if args.no_show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        if args.sliders:
            controls = launch_sliders(initial_result=result, show=False)
            fig = controls.figure
        else:
            fig, _ = plot_spectrum(result)
        if args.save:
            args.save.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(args.save, dpi=180)
            print(f"Saved figure: {args.save}")
        if not args.no_show:
            plt.show()
        plt.close(fig)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
