"""Exact algebraic inequalities for the three-box phase portrait."""

from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable Python assertions")

v, w, u = map(F, (".3683", ".5418", "1.486"))
k, j = map(F, ("1.762", "1.872"))
S, B, gamma, C = map(F, ("-.573", "-.462", ".36", "-.2932919"))
assert (
    C
    == F("447.35")
    - 35 * (v + w + u + F(".6097") + F("9.925"))
    - F(".6097") * S
    - F("9.925") * B
)
c = F("16.2") / (1 + F("16.2") * F(".12") * F(".22"))
a = c * F(".79")
assert 8 < a < 9
z0 = gamma * S + (1 - gamma) * C / u
zx = -(1 - gamma) * v / u
zy = -1 - (1 - gamma) * w / u


def parameters(s):
    h = F(".34") - F(".24") * s
    xc = S - F(".12") * (F("4.049") - F("1.926") * s) / F(".79")
    f = 35 * (F(".486") + F(".1311") * h)
    t = 35 * (-F(".997") + F(".6961") * h)
    return xc, f, t


def cubics(s):
    xc, f, t = parameters(s)
    g0 = j * (S - xc) - t
    g1 = z0 + (zx + zy) * xc - j / a
    g2 = (zx + zy) / a
    c0 = k * g0 - (k + j) * f
    pos = (c0, g0 + k * g1 + zy * f, g1 + k * g2, g2)
    neg = (c0, k * j / a - f + (k + j) * (B - xc), B - xc + (k + j) / a, 1 / a)
    return pos, neg


def val(p, x):
    return sum(t * x**i for i, t in enumerate(p))


def signs():
    for s in [0, 1]:
        pos, neg = cubics(s)
        # Every coefficient and each value at fixed q are affine in s.
        assert pos[0] < 0 < pos[1] and pos[2] > 0 > pos[3]
        assert neg[0] < 0 and neg[1] < 0 < neg[2] and neg[3] > 0
        assert val(pos, F(4)) > 0 and val(pos, F(8)) > 0 > val(pos, F(11))
        print("warm" if s == 0 else "cold", "positive", [float(x) for x in pos])
        print("warm" if s == 0 else "cold", "negative", [float(x) for x in neg])


def final():
    xc, f, t = parameters(1)
    assert F("-.896") < xc < F("-.895") < B

    def q(x):
        return a * (x - xc)

    def n(x):
        return x + f / (k + q(x)) if x >= xc else x + (f + q(x) * (B - x)) / k

    def np(x):
        return 1 - a * f / (k + q(x)) ** 2

    def p(x):
        if x < xc:
            return ((k - q(x)) * x + j * S - t) / (k + j - q(x))
        return (k * x + j * S - t + q(x) * (z0 + zx * x)) / (k + j - zy * q(x))

    def ratio(x):
        return v / w * (k + j - zy * q(x)) / (k + q(x))

    def damping(x):
        return ratio(x) + np(x)

    assert n(xc) > 9 and 8 < p(xc) < F("8.5")
    # P_q' numerator has a negative constant term and negative higher terms.
    assert (k / a + z0 + zx * xc) * (k + j) + zy * (k * xc + j * S - t) < 0 and zx < 0
    assert -zy * k < k + j  # b/a (in the paper's notation) decreases.
    assert np(F(".263")) < 0
    assert np(F("-.850319")) + ratio(xc) < -30
    assert np(0) - zy * v / w > 0
    assert n(F("-.8435")) < 7
    pos, neg = cubics(1)
    for branch, lo, hi in [
        ("off", "-1.880993", "-1.880992"),
        ("saddle", "-.850320", "-.850319"),
        ("on", ".262614", ".262615"),
    ]:
        lo, hi = F(lo), F(hi)

        def poly(x):
            return val(neg, -q(x)) if x < xc else val(pos, q(x))

        assert poly(lo) * poly(hi) < 0
        print(
            branch,
            "q",
            float(q(lo)),
            float(q(hi)),
            "y endpoints",
            float(n(lo)),
            float(n(hi)),
        )
    lo, hi = F(".262614"), F(".4")
    assert max(n(lo), n(hi)) < F("1.75")
    assert p(hi) > F("1.5") and ratio(lo) < 1 and np(hi) < 1
    # In 0.262614 <= x <= 0.4 the energy comparison uses D <= 2, G <= 1.
    assert F(18) - (hi - lo) * 13 > F(25, 2)
    print("switch", float(xc), "N", float(n(xc)), "P", float(p(xc)))
    print("D at zero", float(damping(0)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    signs()
    final()
