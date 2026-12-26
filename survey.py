"""Search for additional profiles using displaced dips and reversals as initial guesses."""

from itertools import product
from collections import Counter
import numpy as np
from scipy.integrate import solve_bvp
from branch import ode, R


def survey(a):
    T = 36 / np.sqrt(a / 0.25)
    t = np.linspace(0, T, 241)
    freq = np.sqrt(a) * 0.46

    def bc(p, q):
        return np.r_[p[1:3], q[0] + R, q[1]]

    result = Counter()
    for b, w, (dip, rev) in product(
        [0.045, 0.145, 0.24, 0.32],
        [0.75, 1.0, 1.4],
        [(0.0, 0.0), (0.29, 0.55), (0.26, -1.3), (0.05, 1.25)],
    ):
        z = t * freq
        theta = (
            4 * np.arctan(np.exp(w * z)) - np.pi + rev * z * np.exp(-((z - 1.6) ** 2))
        )
        r = (
            R
            - (R - b) / np.cosh(t * 0.55) ** 2
            - dip * z / 2 * np.exp(-4 * (z - 2) ** 2)
        )
        x = r * np.cos(theta)
        y = r * np.sin(theta)
        Y = np.array([x, y, np.gradient(x, t), np.gradient(y, t)])
        s = solve_bvp(lambda t, Y: ode(t, Y, a), bc, t, Y, tol=1.0e-6, max_nodes=2500)
        if not s.success:
            result["unresolved"] += 1
            continue
        x, y, u, v = s.sol(np.linspace(0, T, 6001))
        if (
            x[0] <= 0
            or v[0] <= 1.0e-5
            or max(x * x + y * y) > 0.25
            or min(y[1:-1]) <= 0
        ):
            result["filtered"] += 1
            continue
        result["%.4f,%.4f" % (x[0], v[0])] += 1
    print(a, result, flush=True)


if __name__ == "__main__":
    for a in [0.125, 0.235, 0.276, 0.278, 0.32, 0.6]:
        survey(a)
