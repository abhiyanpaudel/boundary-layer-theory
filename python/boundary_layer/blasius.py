from typing import NamedTuple

import numpy as np


class Solution(NamedTuple):
    eta: np.ndarray
    f: np.ndarray
    g: np.ndarray
    h: np.ndarray
    shots: np.ndarray


class Plate(NamedTuple):
    Re: np.ndarray
    delta99: np.ndarray
    delta_star: np.ndarray
    theta: np.ndarray
    cf: np.ndarray
    tau: np.ndarray
    cd: np.ndarray
    delta3: np.ndarray
    drag: np.ndarray
    loss: np.ndarray


def _rhs(q):
    f, g, h = q
    return np.array([g, h, -0.5*f*h])


def _march(eta, s, method):
    dt = eta[1] - eta[0]
    y = np.zeros((len(eta), 3))
    y[0, 2] = s
    for i in range(1, len(eta)):
        q = y[i-1]
        k1 = _rhs(q)
        if method == "euler":
            y[i] = q + dt*k1
        else:
            k2 = _rhs(q + 0.5*dt*k1)
            k3 = _rhs(q + 0.5*dt*k2)
            k4 = _rhs(q + dt*k3)
            y[i] = q + dt*(k1 + 2*k2 + 2*k3 + k4)/6
    return y.T


def blasius(method="rk4", n=1000, eta_max=10.):
    """Shoot for g(eta_max) = 1. Kundu et al., 6th ed., Eqs. (10.27–29)."""
    if method not in ("euler", "rk4"):
        raise ValueError("Use euler or rk4.")
    if not np.isfinite(eta_max) or not 6 <= eta_max <= 20:
        raise ValueError("Use 6 <= eta_max <= 20.")
    if not isinstance(n, (int, np.integer)) or n < 10*eta_max:
        raise ValueError("Use an integer n with step size <= 0.1.")

    eta = np.linspace(0., eta_max, n+1)
    s = 0.2
    shots = []
    for k in range(20):
        f, g, h = _march(eta, s, method)
        error = g[-1] - 1
        shots.append((s, error))
        if abs(error) < 1.e-11:
            return Solution(eta, f, g, h, np.array(shots))
        if k == 0:
            s = 0.5
        else:
            s0, error0 = shots[-2]
            s = s - error*(s-s0)/(error-error0)
    raise RuntimeError("Shooting did not converge.")


def flat_plate(x, U=5., nu=1.47e-5, rho=1.225, sol=None):
    """One face, 0 to x. Drag (N/m) and energy loss rate (W/m) are per span."""
    x = np.asarray(x, dtype=float)
    if x.size == 0 or not np.all(np.isfinite(x) & (x > 0)):
        raise ValueError("The leading edge is singular. Use x > 0.")
    if not all(np.isscalar(a) and np.isfinite(a) and a > 0 for a in (U, nu, rho)):
        raise ValueError("U, nu and rho must be positive and finite.")

    eta, f, g, h, shots = blasius() if sol is None else sol
    Re = U*x/nu
    scale = x/np.sqrt(Re)
    delta99 = scale*np.interp(0.99, g, eta)
    delta_star = scale*np.trapezoid(1-g, eta)
    theta = scale*np.trapezoid(g*(1-g), eta)
    delta3 = scale*np.trapezoid(g*(1-g**2), eta)

    # Schlichting and Gersten, 9th ed., Section 6.5
    cf = 2*h[0]/np.sqrt(Re)
    tau = 0.5*rho*U**2*cf
    cd = 2*cf
    drag = rho*U**2*theta
    loss = 0.5*rho*U**3*delta3
    return Plate(Re, delta99, delta_star, theta, cf, tau, cd, delta3, drag, loss)
