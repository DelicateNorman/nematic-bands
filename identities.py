"""Check algebra, stress conventions, asymptotic coefficients and deliberate mutations."""

from sympy import symbols, Matrix, eye, trace, Rational, simplify, sqrt, diff, tanh
from fractions import Fraction as F

x, y, c, h, k, t, r, b, j = symbols("x y c h k t r b j", real=True)
Q = Matrix([[x, y], [y, -x]])
H = Matrix([[h, k], [k, -h]])
P = Q + eye(2) / 2
L = Matrix([[0, 0], [1, 0]])
D = (L + L.T) / 2
W = L - D
M = (2 * c * D + W) * P + P * (2 * c * D - W) - 4 * c * P * trace(Q * L)
sigma = -2 * c * (H * P + P * H) + 4 * c * P * trace(Q * H) + Q * H - H * Q
U = Matrix([x, y])
S = Matrix([-y * (1 + 4 * c * x), x + c - 4 * c * y**2])
rr = x * x + y * y
R = 1 / sqrt(8)


def check(s, p, coefficient):
    eqs = list(M - Matrix([[s[0], s[1]], [s[1], -s[0]]]))
    eqs += [
        p + 2 * Matrix([h, k]).dot(s),
        U.dot(s) - c * y * (1 - 4 * rr),
        x * s[1] - y * s[0] - rr - c * x,
    ]
    eqs += [p.subs({h: -s[0], k: -s[1]}) - 2 * s.dot(s)]
    # Radial equation, angle zero, a=e^2. r=R-coefficient*a, L=e*j.
    bal = (8 * r * r - 1) * r + b * j**2 / r**3
    eqs += [diff(bal.subs(r, R - coefficient * b), b).subs(b, 0)]
    if any(simplify(e) != 0 for e in eqs):
        raise ValueError("identity")


coef = j**2 / (2 * R**3)
check(S, sigma[1, 0], coef)
print("exact: tensor, passive traction, radial and angular identities, high core")
for label, data in [
    ("vorticity sign", (S - 2 * Matrix([-y, x]), sigma[1, 0], coef)),
    ("stress transpose", (S, sigma[0, 1], coef)),
    ("missing factor two", (S, sigma[1, 0], 2 * coef)),
]:
    try:
        check(*data)
    except ValueError:
        print("rejected:", label)
    else:
        raise ArithmeticError(label)
Y = R * tanh(t / sqrt(2))
assert simplify(diff(Y, t, 2) + (1 - 8 * Y**2) * Y) == 0
assert diff(Y, t).subs(t, 0) == Rational(1, 4)
X = 4 * j * (1 - t / sqrt(2) * tanh(t / sqrt(2)))
assert simplify(diff(X, t, 2) + (1 - 8 * Y**2) * X) == 0
assert simplify(X * diff(Y, t) - Y * diff(X, t) - j) == 0
print("exact: low core and first variation, angular momentum j")
C = F(3, 20)
upper = (1 + 2 * (F(1, 2) + C) ** 2) / C * (5 + 4 * C * (8 / F(314, 100) + F(1, 2)))
assert upper < 84
print("upper bound using pi > 3.14:", upper)
