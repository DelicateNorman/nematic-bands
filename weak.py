"""Estimate the two weak-activity limits at fixed activity, without fixing the center."""

from branch import R, c, ode
import numpy as np
from scipy.integrate import solve_bvp, quad, solve_ivp


def mom(theta):
    def F(w):
        x, y = R * np.cos(w), R * np.sin(w)
        den = 1 + 2 * ((R + c * np.cos(w)) ** 2 + (c * (1 - 4 * R**2) * np.sin(w)) ** 2)
        return y * (R * R + c * x) / den

    return (2 * R**2 * quad(F, theta, np.pi, epsabs=1.0e-14)[0]) ** 0.5


def test(eps, low):
    t = np.r_[np.linspace(0, 24, 241), np.linspace(24, 24 / eps, 801)[1:]]

    def outer(z, p):
        w, j = p
        x, y = R * np.cos(w), R * np.sin(w)
        den = 1 + 2 * ((R + c * np.cos(w)) ** 2 + (c * (1 - 4 * R**2) * np.sin(w)) ** 2)
        return [j / R**2, -y * (R * R + c * x) / den]

    w0 = low * np.pi / 2
    P = solve_ivp(
        outer,
        [0, 24],
        [w0, mom(w0)],
        rtol=2e-12,
        atol=1e-14,
        dense_output=True,
        method="DOP853",
    )
    w, j = P.sol(eps * t)
    if low:
        w -= np.sqrt(2) * eps * j / R**2
    den = 1 + 2 * ((R + c * np.cos(w)) ** 2 + (c * (1 - 4 * R**2) * np.sin(w)) ** 2)
    rho = R - 0.5 * eps**2 * (
        j**2 / R**3 - c * (1 - 4 * R**2) * R * np.sin(w) ** 2 / den
    )
    x = rho * np.cos(w)
    y = rho * np.sin(w)
    if low:
        layer = np.tanh(t / np.sqrt(2))
        y *= layer
        x += eps * mom(np.pi / 2) / R * t * (1 - layer)
    Y = np.array([x, y, np.gradient(x, t), np.gradient(y, t)])
    sol = solve_bvp(
        lambda t, Y: ode(t, Y, eps**2),
        lambda p, q: np.r_[p[1:3], q[0] + R, q[1]],
        t,
        Y,
        tol=2e-9,
        max_nodes=36000,
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    x, y, u, v = sol.y
    assert np.min(y[1:-1]) > 0 and max(x * x + y * y) < 0.25 and (x[0] < R / 2) == low
    print(
        "low" if low else "high",
        eps,
        "%.9f %.9f"
        % (x[0] / eps if low else (R - x[0]) / eps**2, v[0] if low else v[0] / eps),
    )


if __name__ == "__main__":
    print("high target", mom(0) ** 2 / (2 * R**3), mom(0) / R)
    print("low target", 4 * mom(np.pi / 2), 0.25)
    for e in [0.1, 0.05, 0.025, 0.0125, 0.00625]:
        for low in [False, True]:
            test(e, low)
