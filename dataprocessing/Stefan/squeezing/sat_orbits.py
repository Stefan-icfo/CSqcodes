"""Orbits of the rotating-frame Duffing Hamiltonian about the driven (high-amplitude) state, [H] Eq. 4 in scaled form
g = (u/4) r^4 - (dw/2) r^2 - (u - dw) x1,  r^2 = x1^2 + x2^2,  amplitudes in units of the driven amplitude A_j,
dx1/dt = dg/dx2, dx2/dt = -dg/dx1.  Linearised: omega_j = sqrt((u-dw)(3u-dw)), weights coth^2/1 ([H] Eq. 12).
For each orbit (one per starting offset): its frequency nu, and the power in its co- (+nu) and counter-rotating (-nu)
Fourier components of z = x1 - i x2 (x = Re[z e^{i w_F t}], so +nu sits at w_F + nu).  Exact, no thermal model."""
import numpy as np
from scipy.integrate import solve_ivp


def orbit(u, dw, d, npts=4096):
    f = lambda t, y: [(u * (y[0] ** 2 + y[1] ** 2) - dw) * y[1], -((u * (y[0] ** 2 + y[1] ** 2) - dw) * y[0] - (u - dw))]
    wj = np.sqrt((u - dw) * (3 * u - dw))
    Tmax = 40 * 2 * np.pi / wj
    ev = lambda t, y: y[1]
    ev.direction = -1.0 if d > 0 else 1.0
    s = solve_ivp(f, (0, Tmax), [1 + d, 0.0], events=ev, rtol=1e-10, atol=1e-12, dense_output=True)
    tt = [t for t in s.t_events[0] if t > 1e-6]
    if not tt:
        return None
    T = tt[0]
    t = np.linspace(0, T, npts, endpoint=False)
    x1, x2 = s.sol(t)
    z = (x1 - 1) - 1j * x2
    nu = 2 * np.pi / T
    cp = np.mean(z * np.exp(-1j * nu * t)); cm = np.mean(z * np.exp(1j * nu * t))
    return dict(d=d, nu=nu, wj=wj, size=float(np.mean((x1 - 1) ** 2 + x2 ** 2)), co=abs(cp) ** 2, counter=abs(cm) ** 2,
                x1=x1, x2=x2)


def scan(u, dw, ds):
    return [o for o in (orbit(u, dw, d) for d in ds) if o is not None]


if __name__ == "__main__":
    u, dw = 3.3, -0.47                          # #4: u = K n_d at a median row (kHz), dw = f_F - f_0
    phi = 0.25 * np.log((3 * u - dw) / (u - dw))
    print("phi %.3f, linear counter/co = tanh^2 phi = %.4f, omega_j = %.3f" % (phi, np.tanh(phi) ** 2, np.sqrt((u - dw) * (3 * u - dw))))
    for o in scan(u, dw, [0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5]):
        print("start offset %+.2f  <|dz|^2> %.3f  nu/omega_j %.3f  counter/co %.4f" % (o["d"], o["size"], o["nu"] / o["wj"], o["counter"] / o["co"]))
