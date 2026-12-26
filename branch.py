"""Cartesian half-line experiment with free activity or free center value."""

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import minimize_scalar

R = 1 / np.sqrt(8)
c = 0.15


def ode(t, Y, a):
    x, y, u, v = Y
    sx = -y * (1 + 4 * c * x)
    m = x + c - 4 * c * y * y
    d = 1 + 2 * (sx * sx + m * m)
    g = 8 * (x * x + y * y) - 1
    return np.array([u, v, g * x - a * y * sx / d, g * y - a * y * m / d])


def init(t):
    th = 2 * np.arcsin(np.tanh(0.25 * t))
    rho = R - 0.092 / np.cosh(0.45 * t) ** 2
    x, y = rho * np.cos(th), rho * np.sin(th)
    return np.array([x, y, np.gradient(x, t), np.gradient(y, t)])


def center(r, T, sol=None, tol=2e-9):
    def bc(Y, Z, p):
        return np.array([Y[0] - r, Y[1], Y[2], Z[0] + R, Z[1]])

    t = np.linspace(0, T, 601)
    Y, a = (init(t), [0.27]) if sol is None else (sol.sol(t), sol.p)
    sol = solve_bvp(
        lambda t, y, p: ode(t, y, p[0]), bc, t, Y, p=a, tol=tol, max_nodes=16000
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol


def peak(T):
    base = center(0.245, T)

    def f(r):
        return -center(r, T, base).p[0]

    m = minimize_scalar(
        f, bounds=(0.233, 0.249), method="bounded", options={"xatol": 1e-9}
    )
    if not m.success:
        raise ArithmeticError(m.message)
    print("D", T, "%.9f %.11f" % (m.x, -m.fun))


def scan():
    for T in [20, 30, 44, 60]:
        peak(T)
    for side in [1, -1]:
        sol = None
        for r in 0.24 + side * np.arange(0, 12) * 0.015:
            if r >= R:
                break
            sol = center(r, 72, sol)
            t = np.linspace(0.002, 50, 3000)
            x, y, u, v = sol.sol(t)
            assert y.min() > 0 and max(x * x + y * y) < 0.25
            print("B %.5f %.10f %.9f" % (r, sol.p[0], sol.y[3, 0]))


if __name__ == "__main__":
    scan()
