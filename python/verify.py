import sys

import numpy as np
from scipy.integrate import quad, solve_bvp
from scipy.optimize import brentq

from boundary_layer import blasius, flat_plate


def ode(eta, y):
    f, g, h = y
    return np.array([g, h, -0.5*f*h])


def bc(a, b):
    return np.array([a[0], a[1], b[1]-1])


def compare(name, a, b, tol):
    err = np.max(np.abs(a-b))
    print(f"{name:30s} {err:.3e}")
    if not err <= tol:
        raise AssertionError(name)


if __name__ == "__main__":
    eta = np.linspace(0., 14., 141)
    q = np.exp(-eta)
    guess = np.array([eta-1+q, 1-q, q])
    ref = solve_bvp(ode, bc, eta, guess, tol=1.e-10, max_nodes=30000)
    if not ref.success:
        raise RuntimeError(ref.message)

    sol = blasius()
    p = flat_plate(0.1, sol=sol)
    scale = 0.1/np.sqrt(p.Re)
    g = lambda t: ref.sol(t)[1]
    edge = brentq(lambda t: g(t)-0.99, 0., 14.)
    disp = quad(lambda t: 1-g(t), 0., 14.)[0]
    mom = quad(lambda t: g(t)*(1-g(t)), 0., 14.)[0]
    energy = quad(lambda t: g(t)*(1-g(t)**2), 0., 14.)[0]
    diss = 4*quad(lambda t: ref.sol(t)[2]**2, 0., 14.)[0]

    print("RK4 vs collocation             max absolute error")
    compare("wall curvature", sol.h[0], ref.y[2, 0], 2.e-9)
    compare("u/U at grid nodes", sol.g, g(sol.eta), 5.e-9)
    compare("eta99", p.delta99/scale, edge, 3.e-6)
    compare("displacement / scale", p.delta_star/scale, disp, 3.e-6)
    compare("momentum / scale", p.theta/scale, mom, 3.e-6)
    compare("energy / scale", p.delta3/scale, energy, 3.e-6)
    compare("energy vs dissipation", energy, diss, 1.e-8)
    compare("CD sqrt(Re) vs 2 momentum", p.cd*np.sqrt(p.Re), 2*mom, 1.e-8)

    if len(sys.argv) > 1:
        # NASA Glenn, NPARC laminar flat plate, fplam.blasius
        t, _, u = np.loadtxt(sys.argv[1], skiprows=4, unpack=True)
        if len(t) != 41 or t[0] != 0 or t[-1] != 6:
            raise ValueError("Expected the 41 NASA stations from 0 to 6.")
        vel = np.interp(np.sqrt(2)*t, sol.eta, sol.g)
        compare("u/U vs NASA Glenn", vel, u, 1.e-5)
        euler = blasius("euler")
        vel = np.interp(np.sqrt(2)*t, euler.eta, euler.g)
        compare("Euler u/U vs NASA Glenn", vel, u, 2.3e-3)

    if len(sys.argv) > 2:
        x, cf = np.loadtxt(sys.argv[2], unpack=True)
        stations = np.arange(1, 30)/29
        np.testing.assert_allclose(x, stations, atol=5.e-6, rtol=0.)
        ft = 0.3048
        plate = flat_plate(stations*ft, 129.6974*ft, 6.5044372e-4*ft**2, sol=sol)
        compare("local Cf vs NASA Glenn", plate.cf, cf, 7.e-6)
