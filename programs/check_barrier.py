# Numerical tests (floating point, numpy) of Lemma 9 of the paper, with the constants of its proof.
# Barrier: ab/q - w,  q = w1 + psi + P + Y,  s = -log(ab/4)/2,  beta = log(a/b),  sigma = sigma0 + s,  U = log a,  V = log b.
#   (1) the identity  div(1/L_a, 1/L_b) = N(q)/(ab)  for L = ab/q and a test function q, by differences with two step sizes
#   (2) N(q) < 0 and mu <= 1/2 on a grid of points with 0 <= s <= s_max, for three regions D and three values of delta
#   (3) q >= ab on D where ab >= w1, and the constant 1.10 behind it
#   (4) q <= delta/8 at the point p, so that the barrier is larger than 3 kappa there
# Controls: three wrong statements that must be rejected. The derivatives in (2) are analytic; the terms -P_s + 2 P_bb = 0 are cancelled by hand.
import sys
import numpy as np
bad = 0
def check(ok, text):
    global bad
    bad += not ok
    print(("ok      " if ok else "FAILED  ") + text)

# (1)
q0 = lambda s, b: 1.3 + 0.2 * np.sin(0.7 * b + 0.3 * s) + 0.1 * s * s / (1 + s * s)
L = lambda a, b: a * b / q0(-0.5 * np.log(a * b / 4), np.log(a / b))
def sides(a, b, h, heat):
    """a b div(1/L_a, 1/L_b) by differences of L, and N(q) from its expanded form with the coefficient `heat` of q_bb (2 is right)"""
    La = lambda a, b: (L(a + h, b) - L(a - h, b)) / (2 * h)
    Lb = lambda a, b: (L(a, b + h) - L(a, b - h)) / (2 * h)
    d = (1 / La(a + h, b) - 1 / La(a - h, b)) / (2 * h) + (1 / Lb(a, b + h) - 1 / Lb(a, b - h)) / (2 * h)
    s, be = -0.5 * np.log(a * b / 4), np.log(a / b)
    f = 0.7 * be + 0.3 * s; S, C = 0.2 * np.sin(f), 0.2 * np.cos(f)
    qs, qb = 0.3 * C + 0.2 * s / (1 + s * s)**2, 0.7 * C
    qss = -0.09 * S + 0.2 * (1 - 3 * s * s) / (1 + s * s)**3
    return d * a * b, operator(q0(s, be), qs, qb, qss, -0.21 * S, -0.49 * S, heat)
def operator(q, qs, qb, qss, qsb, qbb, heat=2.0, linear=None):
    qU, qV, qUU, qVV = -qs / 2 + qb, -qs / 2 - qb, qss / 4 - qsb + qbb, qss / 4 + qsb + qbb
    e = lambda f, ff: 2 * f * ff / (q - f) - f * f * (f - ff) / (q - f)**2      # derivative of f^2/(q-f), where f is a first derivative of q
    return (-qs + heat * qbb + qss / 2 if linear is None else linear) + e(qU, qUU) + e(qV, qVV)
pts = [(1.37, 0.61), (0.3, 2.2), (0.9, 0.8), (2.5, 0.2)]
err = [max(abs(np.subtract(*sides(a, b, h, 2.0))) for a, b in pts) for h in (2e-3, 1e-3)]
check(err[1] < 1e-5 and 3 < err[0] / err[1] < 5, "identity div F = N(q)/(ab): error %.1e, %.1e for steps 0.002, 0.001 (second order)" % tuple(err))
wrong = max(abs(np.subtract(*sides(a, b, 1e-3, 1.0))) for a, b in pts)
check(wrong > 1e-2, "control 1: with the coefficient 1 instead of 2 of the second derivative in beta the identity is wrong by %.2f" % wrong)

# (2), (3), (4)
x = np.linspace(-30, 30, 1201); dx = x[1] - x[0]
def barrier(delta, D, psi=True):
    w1 = delta / 32; s0 = 100 * w1**-6
    QD = np.max([A * B * np.exp(-abs(x - np.log(A / B))) for A, B in D], 0)     # D = union of the rectangles [0,A] x [0,B]
    sp = max(56**2 * s0 / (8 * np.pi * w1**2), 1.0); smax = sp + 0.5 * np.log(128)
    al = 1e-2 * min(w1 * (s0 / (s0 + smax))**0.5, (w1 * s0**0.5 / (s0 + smax))**0.5, smax**-0.5); w2 = w1 / np.e
    def parts(s, b):
        sg = s0 + s; v = 4 * sg[..., None]; y = (b[..., None] - x) / np.sqrt(v)
        g = 7 * np.sqrt(s0) * np.exp(-y * y / 2) / np.sqrt(2 * np.pi * v) * QD * dx
        H = [1, -y, y * y - 1, -(y**3 - 3 * y), y**4 - 6 * y * y + 3]
        P = [(g * H[k] * v**(-k / 2)).sum(-1) for k in range(5)]
        E = w2 * np.exp(4 * al * al * s); Y, Yb = E * np.cosh(al * b), al * E * np.sinh(al * b)
        t = 1.0 if psi else 0.0
        q = w1 + t * w1 * s / sg + P[0] + Y
        qs, qb = t * w1 * s0 / sg**2 + 2 * P[2] + 4 * al**2 * Y, P[1] + Yb
        qbb, qss = P[2] + al**2 * Y, -2 * t * w1 * s0 / sg**3 + 4 * P[4] + 16 * al**4 * Y
        qsb = 2 * P[3] + 4 * al**2 * Yb
        linear = -t * w1 * s0 / sg**2 - t * w1 * s0 / sg**3 + 2 * P[4] + (-2 * al**2 + 8 * al**4) * Y
        n = operator(q, qs, qb, qss, qsb, qbb, linear=linear)
        return q, P[0], n * sg**2 / (w1 * s0), np.maximum(abs(qs / 2 - qb), abs(qs / 2 + qb)) / q
    return w1, s0, sp, smax, al, parts
shapes = {"square": [(2, 2)], "two thin arms": [(100, .02), (.02, 100)], "staircase": [(4, .3), (1, 1), (.2, 5)]}
k = np.r_[0, np.geomspace(1e-3, 12, 15)]
for name, D in shapes.items():
    for delta in (0.9, 0.5, 0.1):
        w1, s0, sp, smax, al, parts = barrier(delta, D)
        s = np.r_[0, np.geomspace(1e-6 * s0, smax, 24)]
        b = np.concatenate([np.sqrt(s0 + s)[:, None] * k, np.broadcast_to(np.array([.5, 1, 3, 10, 30]) / al, (25, 5))], 1)
        S, Bt = np.broadcast_to(s[:, None], b.shape), b
        res = [parts(S, sign * Bt) for sign in (1, -1)]
        top, mu = max(r[2].max() for r in res), max(r[3].max() for r in res)
        check(top < 0 and mu <= .5, "%s, delta = %.1f: largest N(q) sigma^2/(w1 sigma0) = %.3f (negative is needed), largest mu = %.1e" % (name, delta, top, mu))
        be = np.linspace(-8, 8, 161); QDb = np.max([A * B * np.exp(-abs(be - np.log(A / B))) for A, B in D], 0)
        be, QDb = be[QDb >= w1], QDb[QDb >= w1]
        ratio = (parts(0.5 * np.log(4 / QDb), be)[1] / QDb).min()
        qp = parts(np.array([sp]), np.array([0.]))[0][0]
        check(ratio >= 1 and qp <= delta / 8, "      smallest P/(ab) on the upper boundary of D where ab >= w1: %.2f;  q(p)/(delta/8) = %.3f" % (ratio, qp * 8 / delta))
const = lambda c: c * 2 * (1 - np.exp(-1)) * np.exp(-1 / 8) / np.sqrt(16 * np.pi)
check(const(7) >= 1, "the constant in q >= ab: %.4f >= 1" % const(7))
check(const(6) < 1, "control 2: with 6 instead of 7 in P the constant is %.4f and the estimate fails" % const(6))
w1, s0, sp, smax, al, parts = barrier(0.9, shapes["square"], psi=False)
s = np.r_[0, np.geomspace(1e-3 * s0, 1e3 * s0, 12)]
b = np.sqrt(s0 + s)[:, None] * np.linspace(-4, 4, 17)
top = parts(np.broadcast_to(s[:, None], b.shape), b)[2].max()
check(top > 0, "control 3: without the term psi the largest value of N(q) sigma^2/(w1 sigma0) is %.1e > 0" % top)
print("RESULT ALL CHECKS PASSED" if bad == 0 else "RESULT %d CHECKS FAILED" % bad)
sys.exit(bad != 0)
