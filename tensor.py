"""Independent matrix-stress implementation and Chebyshev all-at-once solver."""

import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve

R = 8 ** (-0.5)
xi = 0.3


def force(x, y, a):
    Q = np.array([[x, y], [y, -x]]).transpose(2, 0, 1)
    P = Q + np.eye(2) * 0.5
    L = np.array([[0.0, 0.0], [1.0, 0.0]])
    D = (L + L.T) / 2
    W = L - D
    S = (xi * D + W) @ P + P @ (xi * D - W) - 2 * xi * P * y[:, None, None]
    H = -S
    stress = (
        -xi * (H @ P + P @ H)
        + 2 * xi * P * np.trace(Q @ H, axis1=1, axis2=2)[:, None, None]
        + Q @ H
        - H @ Q
    )
    shear = a * y / (1 + stress[:, 1, 0])
    F = (1 - 4 * np.trace(Q @ Q, axis1=1, axis2=2))[:, None, None] * Q + shear[
        :, None, None
    ] * S
    return np.array([F[:, 0, 0], F[:, 0, 1]])


def solve_peak(n, T):
    z = np.arange(n + 1)
    u = -np.cos(np.pi * z / n)
    t = (u + 1) * T / 2
    b = (-1.0) ** z
    b[[0, -1]] *= 0.5
    D = (b[None, :] / b[:, None]) / (t[:, None] - t[None, :] + np.eye(n + 1))
    D -= np.diag(D.sum(axis=1))
    A = D @ D
    N = n + 1

    def tangent(r):
        # A fresh guess, with no branch.py data.
        x = -R + (r + R) / np.cosh(0.44 * t)
        y = 0.64 * np.tanh(0.39 * t) / np.cosh(0.31 * t)
        a = 0.28
        for j in range(16):
            rate = np.sqrt(a * (R - 0.15) / (1 + 2 * (R - 0.15) ** 2))
            g = force(x, y, a) + np.array([A @ x, A @ y])
            g[0, 0] = D[0] @ x
            g[1, 0] = y[0]
            g[0, -1] = D[-1] @ x + np.sqrt(2) * (x[-1] + R)
            g[1, -1] = D[-1] @ y + rate * y[-1]
            err = np.r_[g.ravel(), x[0] - r]
            eps = 1.0e-24
            dx = force(x + eps * 1j, y, a).imag / eps
            dy = force(x, y + eps * 1j, a).imag / eps
            da = force(x, y, a + eps * 1j).imag / eps
            J = np.zeros((2 * N + 1, 2 * N + 1))
            J[:-1, :-1] = np.block(
                [
                    [A + np.diag(dx[0]), np.diag(dy[0])],
                    [np.diag(dx[1]), A + np.diag(dy[1])],
                ]
            )
            J[:-1, -1] = da.ravel()
            J[[0, N - 1, N, 2 * N - 1]] = 0
            J[0, :N] = D[0]
            J[N, N] = 1
            J[N - 1, :N] = D[-1]
            J[N - 1, N - 1] += np.sqrt(2)
            J[-2, N:-1] = D[-1]
            J[-2, -2] += rate
            J[-2, -1] = rate * y[-1] / (2 * a)
            J[-1, 0] = 1
            rhs = np.zeros((2 * N + 1, 2))
            rhs[:, 0] = err
            rhs[-1, 1] = 1
            step, dr = solve(J, rhs).T
            if np.max(abs(step)) < 3e-12:
                assert np.max(abs(err)) < 2e-7
                return dr[-1], a, np.max(abs(err))
            x -= step[:N]
            y -= step[N:-1]
            a -= step[-1]
        raise ArithmeticError((r, n, T))

    k = brentq(lambda r: tangent(r)[0], 0.23, 0.25, xtol=3e-11)
    d, a, e = tangent(k)
    h = 0.0001
    curv = (tangent(k + h)[0] - tangent(k - h)[0]) / (2 * h)
    print("Robin", n, T, "%.9f %.11f %.5f %.2g" % (k, a, curv, e))


if __name__ == "__main__":
    for n, T in [(56, 24), (84, 24), (100, 32), (140, 40), (180, 48)]:
        solve_peak(n, T)
