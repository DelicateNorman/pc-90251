"""High precision finite saddle comparisons using counts, before Stirling.
Imports the proposed center only as test data. This is not an error estimate
for the finite-n GOE integral, nor an extrapolation of measured centers.
"""

import mpmath as m
import center
import maps
import loop


def check_table():
    coeff = maps.table()
    observed = {}
    for j in (2, 4, 6, 8):
        p = loop.kappa(j).expand().as_poly(loop.h, loop.q, loop.e)
        for (b, r, f), v in p.terms():
            assert b + r == j
            if j <= 4 or not f:
                observed[j, r, f] = v
    assert coeff == observed
    print("Loop vs independent polygon coefficients:", len(coeff))
    return coeff


def bulk(n, D, h, q, coeff):
    # Restore the powers in the unscaled exponent, without expanding D=d-1.
    return sum(
        m.mpf(r.numerator)
        / r.denominator
        * h ** (j - k)
        * q**k
        * D ** (2 - f)
        * (D / n) ** (j // 2)
        for (j, k, f), r in coeff.items()
    )


def gap(n, c, coeff, wrong=False):
    d = c * n ** (m.mpf(2) / 3)
    D = d if wrong else d - 1

    # Solve stationarity directly at nonzero w.
    def a(h, y):
        return (
            bulk(n, D, h, 1 / y, coeff) / n
            + h * y**3
            - m.log(h)
            - 1
            - y * y / 4
            + (d - 1) / n * m.log(y)
        )

    def b(g):
        return bulk(n, d, g, 0, coeff) / n - m.log(g) - 1

    h, y = m.findroot(
        lambda h, y: (m.diff(lambda z: a(z, y), h), m.diff(lambda z: a(h, z), y)),
        (0.08, 2.2),
    )
    g = m.findroot(lambda g: m.diff(b, g), 0.17)

    # Use the full reduced second derivative, both normal corrections, and
    # the gamma function from the GOE density instead of simplified limits.
    ghh = m.diff(lambda z: a(z, y), h, 2)
    gyy = m.diff(lambda z: a(h, z), y, 2)
    ghy = m.diff(a, (h, y), (1, 1))
    negcurv = ghy**2 / ghh - gyy
    norm = (
        m.log(2 * d)
        + (d / 2) * m.log(n / 2)
        - m.log(2 * m.pi) / 2
        - m.loggamma(1 + d / 2)
        + m.loggamma(m.mpf("1.5"))
    )
    left = (
        n * a(h, y) + norm + m.log(2 * m.pi / n / negcurv) / 2 - m.log(ghh * h * h) / 2
    )
    right = n * b(g) + m.log(2) - m.log(m.diff(b, g, 2) * g * g) / 2
    return left - right


def main():
    coeff = check_table()
    m.mp.dps = 135
    x = -m.lambertw(-2 * m.exp(-2)) / 2
    c0 = m.root(9 * x * (1 - x), 3)
    p = list(center.rows())
    assert abs(c0 / 9 / (1 - x) - p[0][1]) < m.mpf("1e-110")
    for digits in (45, 72):
        n = m.mpf(10) ** digits
        u = sum(
            m.polyval(list(row)[::-1], m.log(n)) / m.root(n, 3) ** j
            for j, row in enumerate(p, 1)
        )
        c = c0 * m.exp(u)
        error = gap(n, c, coeff)
        print("n = 10^%d, log saddle ratio" % digits, m.nstr(error, 9))
        threshold = m.mpf("1e-4") if digits == 45 else m.mpf("1e-13")
        assert abs(error) < threshold
        assert abs(gap(n, c, coeff, True)) > 100
        assert abs(error - m.log(2)) > 0.6
        for sign in (-1, 1):
            assert sign * gap(n, c * m.exp(sign / n), coeff) < -1
    print("Wrong bulk dimension, missing factor two and both width shifts detected")


if __name__ == "__main__":
    main()
