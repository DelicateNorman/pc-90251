"""Generate the finite free energy table, after dividing out D squared."""

from functools import cache
import sympy as S

h, q, e = S.symbols("h q e")


def trim(p):
    return S.expand(p).series(e, 0, 2).removeO().expand()


@cache
def m(k, j):
    if j < 0:
        return 0
    if not k:
        return S.Integer(j == 0)
    a = sum(m(i, t) * m(k - 2 - i, j - t) for i in range(k - 1) for t in range(j + 1))
    if k >= 2:
        a += e * (k - 1) * m(k - 2, j)
    a += 6 * h * m(k + 1, j - 1)
    a -= 2 * e * sum(q**r * m(k + r - 2, j - r) for r in range(1, j + 1))
    return trim(a)


def kappa(j):
    return (
        trim(h * m(3, j - 1) - e * sum(q**r * m(r, j - r) for r in range(1, j + 1))) / j
    )


if __name__ == "__main__":
    for j in range(1, 9):
        p = S.expand(kappa(j))
        if j % 2:
            assert p == 0
        else:
            print(j, p.coeff(e, 0), p.coeff(e, 1) if j <= 4 else "omitted")
