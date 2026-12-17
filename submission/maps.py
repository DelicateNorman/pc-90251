"""Independent checks: counting labelled polygons and marking components.
The shortest boundary recursion is as in Ji et al., section 6.3, and #2489.
"""

from math import comb, factorial
from fractions import Fraction as F
from functools import cache
from itertools import product
from collections import Counter


@cache
def moment(polys, d):
    if len(polys) == 0:
        return 1
    a, *tail = polys
    if not a:
        return d * moment(tuple(tail), d)

    def join(*items):
        return moment(tuple(sorted(tail + list(items))), d)

    ans = 0
    if a > 1:
        ans += (a - 1) * join(a - 2)
        ans += sum(join(i, a - 2 - i) for i in range(a - 1))
    for i, r in enumerate(tail):
        ans += 2 * r * moment(tuple(sorted(tail[:i] + tail[i + 1 :] + [a + r - 2])), d)
    return ans


@cache
def connected(n, r, d):
    # root polygon r plus n triangles. Subtract its proper components.
    return moment(tuple(sorted([3] * n + [r])), d) - sum(
        comb(n, k) * connected(k, r, d) * moment((3,) * (n - k), d) for k in range(n)
    )


def top(n, r, degree):
    vals = [connected(n, r, d) for d in range(15)]
    for _ in range(degree):
        vals = [b - a for a, b in zip(vals, vals[1:])]
    assert len(set(vals)) == 1
    return F(vals[0], factorial(degree))


def table():
    out = {}
    for j in (2, 4, 6, 8):
        order = 2 + j // 2
        a = top(j - 1, 3, order)
        out[j, 0, 0] = a / factorial(j)
        if j <= 4:
            vals = [connected(j - 1, 3, d) - a * d**order for d in range(15)]
            for _ in range(order - 1):
                vals = [b - a0 for a0, b in zip(vals, vals[1:])]
            assert len(set(vals)) == 1
            out[j, 0, 1] = F(vals[0], factorial(order - 1) * factorial(j))
            for r in range(1, j + 1):
                m = j - r
                # Each cubic term D tr(X^3) is D^(-1/2) tr(G^3).
                out[j, r, 1] = -top(m, r, 1 + j // 2) / (r * factorial(m))
    return out


def tags():
    checked = wrong = 0
    for n, d in product(range(2, 13, 2), range(1, 6)):
        alpha = F(2, 9)
        V = moment((3, 3), d)

        def unpaired(m):
            return moment((3,) * m, d) - sum(
                comb(m, 2 * j)
                * factorial(2 * j)
                * V**j
                // (2**j * factorial(j))
                * unpaired(m - 2 * j)
                for j in range(1, m // 2 + 1)
            )

        direct = Counter()
        gf = Counter()
        for j in range(n // 2 + 1):
            a = factorial(n) // (factorial(n - 2 * j) * 2**j * factorial(j)) * V**j
            b = unpaired(n - 2 * j)
            assert b >= 0
            for k in range(j + 1):
                direct[k] += a * b * comb(j, k) * alpha**k * (1 - alpha) ** (j - k)
                gf[k] += (
                    a
                    * moment((3,) * (n - 2 * j), d)
                    * alpha**j
                    * comb(j, k)
                    * (-1) ** (j - k)
                )
        assert direct == gf
        checked += 1
        wrong += gf[0] != moment((3,) * n, d)
    print("Exact tag polynomials", checked, "no-subtraction mutations rejected", wrong)
    assert checked == wrong


if __name__ == "__main__":
    print("Keys (degree, marked perimeter, subleading flag):")
    for k, v in table().items():
        print(k, v)
    tags()
