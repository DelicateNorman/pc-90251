"""Power-series coefficient recipe via directional derivatives. T is log n."""

import mpmath as m


def table(a, w, h, q):
    rows = [
        (2, 12 * a**3),
        (4, 1728 * a**4 * w),
        (6, 435456 * a**5 * w**2),
        (8, 143327232 * a**6 * w**3),
        (2, 27 * a**2 * w**2),
        (1, -6 * q * a**2 * w**2),
        (0, -(q**2) * a**2 * w**2 / 2),
        (4, 6372 * a**3 * w**3),
        (3, -864 * q * a**3 * w**3),
        (2, -72 * q**2 * a**3 * w**3),
        (1, -8 * q**3 * a**3 * w**3),
        (0, -(q**4) * a**3 * w**3 / 2),
    ]
    return sum(v * h**k for k, v in rows), sum(v * k * h ** (k - 1) for k, v in rows)


def base():
    x = m.findroot(lambda x: m.log(x) - 2 * (x - 1), m.mpf(".2"))
    c = (9 * x * (1 - x)) ** (m.mpf(1) / 3)
    y = m.sqrt(6 * (1 - x))
    return x, c, m.matrix([0, 1 / m.sqrt(24 * c**3), 1 / (6 * y), y])


def equations(t, v, w):
    x, cs, _ = base()
    u, g, h, y = v
    c = cs * m.exp(u)
    a = c - w**2
    q = 1 / y
    b0, d0 = table(c, w, g, 0)
    b1, d1 = table(a, w, h, q)
    # -q^2 times partial derivative with respect to q
    dy = a**2 * w**2 * q**2 * (6 * h + q) + a**3 * w**3 * q**2 * (
        864 * h**3 + 144 * h**2 * q + 24 * h * q**2 + 2 * q**3
    )
    E = b1 - b0 + h * y**3 + m.log(g / h) - y**2 / 4 + a * w * m.log(y)
    E += c * w / 2 * (1 + t / 3 - m.log(c)) + w**3 * (
        m.log(cs / (2 * (1 - 2 * x))) / 2 - t / 6
    )
    return m.matrix(
        [E, d0 - 1 / g, d1 - 1 / h + y**3, dy + 3 * h * y**2 - y / 2 + a * w / y]
    )


def solve(t):
    x, c, v0 = base()
    J = m.zeros(4)
    for j in range(4):
        direction = m.eye(4)[:, j]
        for i in range(4):
            J[i, j] = m.diff(lambda r: equations(t, v0 + r * direction, 0)[i], 0)
    v = [v0]
    for j in range(1, 4):

        def f(w):
            return equations(
                t, sum((w**k * u for k, u in enumerate(v)), m.zeros(4, 1)), w
            )

        b = m.matrix(
            [m.diff(lambda w: f(w)[i], 0, j) / m.factorial(j) for i in range(4)]
        )
        v.append(m.lu_solve(J, -b))
    return v


def rows():
    data = [solve(m.mpf(t)) for t in range(4)]
    for j in range(1, 4):
        mat = m.matrix([[m.mpf(t) ** k for k in range(j + 1)] for t in range(j + 1)])
        yield m.lu_solve(mat, m.matrix([row[j][0] for row in data[: j + 1]]))


if __name__ == "__main__":
    m.mp.dps = 55
    for j, row in enumerate(rows(), 1):
        print("P", j, "ascending", *[m.nstr(x, 22) for x in row])
