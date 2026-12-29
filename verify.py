#!/usr/bin/env python3
"""Exact arithmetic for the fourth-order constant Q-curvature equation.

The input formulas are derived in Sections 3 and 6 of the accompanying
paper.  The tests cover finite identities and signs.  The analytic proof
and the degree bounds used in Section 6 are separate arguments.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, prod


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def qcoef(n):
    """Coefficient b_n of the mixed pairing in (4)."""
    return F((n * n - 4) * (n - 2) ** 2, 8 * (n - 1))


def eliminate(A):
    """Unpivoted symmetric elimination and last-column Schur minimizer."""
    m = len(A)
    require(all(isinstance(x, (int, F)) for row in A for x in row), "inexact entry")
    require(A == [list(row) for row in zip(*A)], "asymmetry")
    U = [list(map(F, row)) for row in A]
    for i in range(m - 1):
        require(U[i][i] > 0, ("nonpositive leading pivot", i))
        for j in range(i + 1, m):
            r = U[j][i] / U[i][i]
            for k in range(i, m):
                U[j][k] -= r * U[i][k]
    v = [F(0)] * (m - 1) + [F(1)]
    for i in reversed(range(m - 1)):
        v[i] = -sum(U[i][j] * v[j] for j in range(i + 1, m)) / U[i][i]
    last = U[-1][-1]
    require(
        [sum(x * y for x, y in zip(row, v)) for row in A] == [0] * (m - 1) + [last],
        "Schur equation",
    )
    return last, v


@lru_cache(None)
def moment(n, power, k):
    """Radial moment (10), with power equal to twice the radial index."""
    require(
        power >= 0 and power % 2 == 0 and k >= 0 and power + 2 * k < n,
        ("singular radial moment", n, power, k),
    )
    a = power // 2
    return F(
        prod(n - i for i in range(1, k + 1)) * prod(n + 2 * i for i in range(a)),
        prod(n - 2 * i for i in range(1, a + k + 1)),
    )


def scalar_correction(n, ell, d):
    """Solve (3) by descending powers in the scalar sector of Section 3.2."""
    m = n - 1
    lam = ell * (ell + m - 1)
    b = F((m - 1) * (lam - m), m)
    C = b * lam / m
    rhs = {d + 2: C / 4, d: C / 2, d - 2: C / 4}
    result = {}
    for k in range(d + 2, ell - 1, -2):
        h = k * (k + n - 2) - lam
        result[k] = 2 * rhs.get(k, F(0)) / (h + 2 * n * (1 - k))
        rhs[k - 2] = rhs.get(k - 2, F(0)) - result[k] * h / 2
    require(rhs[ell - 2] == 0, "unmatched scalar power")
    return result


def bianchi(n, lam, kind, b, X, Y, Z):
    """Check angular and radial divergence of twice the corrected Ricci variation."""
    if kind == "T":
        return

    # r**i / Omega**k = r**i (1+r**2)**k / 2**k.
    # Multiply by 1+r**2 to clear cos(theta) in the divergence identities.
    def zero(terms):
        poly = {}
        for data, weight, differentiated in terms:
            for i, k, x in data:
                for j in range(k + 1):
                    u = i + 2 * j
                    coeff = F(x * weight * comb(k, j), 2**k)
                    for exp, factor in [(u, u + n), (u + 2, u - n)]:
                        poly[exp] = poly.get(exp, 0) + coeff * (
                            factor if differentiated else 1
                        )
        require(not any(poly.values()), ("Bianchi identity", n, lam, kind, poly))

    zero([(Y, 1, True), (X, -b, False), (Z, -F(1, n), False)])
    if kind == "S":
        zero([(Z, F(n - 1, n), True), (Y, -lam, False)])


def column(n, ell, kind, d):
    """Entries of (7)-(8) as triples (power, k, coefficient) for r**power / Omega**k."""
    m = n - 1
    lam = ell * (ell + m - 1)
    trace = 0
    if kind == "T":
        b, effective, norm_t, norm_v = 0, lam, 1, 0
    elif kind == "V":
        b = lam - m
        effective, norm_t, norm_v = 0, 2 * b, 1
    else:
        b = F((m - 1) * (lam - m), m)
        effective, norm_t, norm_v = lam - 2 * m + 2 - 2 * b, b * lam, lam
        trace = 2 * b * lam / m
    X = [(d - 2, 2, effective - d * (d + n - 2)), (d, 1, (n - 2) * d)]
    Y = [(d - 2, 2, -b * d)]
    Z = [(d - 2, 2, -trace)]
    if kind == "S":
        for k, c in scalar_correction(n, ell, d).items():
            X.append((k - 2, 1, -(n - 2) * c))
            Y.append((k - 2, 1, -(n - 2) * c * (k - 1)))
            Z.append((k - 2, 1, -(n - 2) * c * (k * (k - 2) + F(lam, m))))
    bianchi(n, lam, kind, b, X, Y, Z)
    return X, Y, Z, [(d, 0, 1)], norm_t, norm_v


def block(n, ell, kind, limit):
    """Dilation block from (9). The argument ell denotes angular degree k."""
    deg = range(ell + "TVS".index(kind), limit + 1, 2)
    cols = [column(n, ell, kind, d) for d in deg]

    def ip(U, V):
        return sum(x * y * moment(n, i + j, k + h) for i, k, x in U for j, h, y in V if x * y)

    def B(i, j):
        X, Y, Z, U, nt, nv = cols[i]
        x, y, z, u, _, _ = cols[j]
        require(ip(X, u) == ip(x, U), "asymmetric Ricci pairing")
        return (
            nt * (ip(X, x) + qcoef(n) * ip(X, u)) + 2 * nv * ip(Y, y) + F(n - 1, n) * ip(Z, z)
        )

    return [[(d + e) * B(i, j) for j, e in enumerate(deg)] for i, d in enumerate(deg)]


def degree(n):
    """Top metric degree D in Table 1."""
    require(n >= 25, "dimension outside Table 1")
    return 10 if n == 25 else 8 if n < 30 else 6 if n < 52 else 4


def determinant(A):
    """Direct cofactor expansion for the small compactness blocks."""
    if len(A) == 1:
        return A[0][0]
    return sum(
        x * (-1) ** j * determinant([r[:j] + r[j + 1 :] for r in A[1:]])
        for j, x in enumerate(A[0])
    )


def compactness():
    """Section 3: three angular types, all admissible degrees through L."""
    count = pivots = 0
    totals = {10: [0, 0], 8: [0, 0], 6: [0, 0]}
    for n in range(25, 52):
        limit = degree(n) - 1
        for offset, kind in enumerate("TVS"):
            for ell in range(2, limit + 1 - offset):
                A = block(n, ell, kind, limit)
                require(eliminate(A)[0] > 0, (n, ell, kind))
                for k in range(1, len(A) + 1):
                    require(
                        determinant([r[:k] for r in A[:k]]) > 0,
                        ("leading minor", n, ell, kind, k),
                    )
                count += 1
                pivots += len(A)
                totals[degree(n)][0] += 1
                totals[degree(n)][1] += len(A)
    require(totals == {10: [21, 48], 8: [60, 108], 6: [198, 264]}, "range totals")
    require((count, pivots) == (279, 420), "block coverage")
    print(
        f"Compactness: {count} positive blocks, {pivots} positive pivots and matching leading minors."
    )


def rising(x, j):
    if j >= 0:
        return F(prod(x + i for i in range(j)))
    return F(1) / prod(x - i for i in range(1, 1 - j))


@lru_cache(None)
def split_moment(n, k, i, j):
    """Moment (22) with weight |H|^2 and full axial exponent j."""
    require(min(k, i, j) >= 0 and 2 * k + 2 * i + j + 4 < n, "singular split moment")
    if j % 2:
        return F(0)
    return (
        rising(F(n - 1, 2) + 2, i)
        * rising(F(1, 2), j // 2)
        * rising(F(n, 2) - 2, -k - i - j // 2)
        * prod(n - u for u in range(1, k + 1))
        / 2**k
    )


def ricci(n, i, j):
    """Terms (Omega denominator power, transverse index, axial power, coefficient) in (21)."""
    return [
        (2, i - 1, j, -2 * i * (n + 1 + 2 * i)),
        (2, i, j - 2, -j * (j - 1)),
        (1, i, j, (n - 2) * (2 + 2 * i + j)),
    ]


@lru_cache(None)
def gram(n, index, other):
    """Entry of the normalized pairing G for two split monomials."""
    i, j = index
    p, q = other
    x, y = ricci(n, i, j), ricci(n, p, q)
    t = sum(s * split_moment(n, k, a + p, b + q) for k, a, b, s in x if s)
    require(
        t == sum(s * split_moment(n, k, a + i, b + j) for k, a, b, s in y if s),
        "mixed transverse pairing",
    )
    return qcoef(n) * t + sum(
        s * u * split_moment(n, k + h, a + c, b + d)
        for k, a, b, s in x
        for h, c, d, u in y
        if s * u
    )


def pair(n, v, w):
    return sum(a * b * gram(n, i, j) for i, a in v.items() for j, b in w.items())


def dt(v):
    return {(i, j - 1): j * x for (i, j), x in v.items() if j}


def weights(indices):
    return [2 + 2 * i + j for i, j in indices]


def scale(n, indices):
    """Matrix of Section 6.2 on the supplied ordered list."""
    terms = list(zip(weights(indices), indices))
    return [[(d + e) * gram(n, left, right) for e, right in terms] for d, left in terms]


def dilation(v):
    return {(i, j): (2 + 2 * i + j) * x for (i, j), x in v.items()}


def scale1(n, U):
    return 2 * pair(n, U, dilation(U))


def scale2(n, U):
    DU = dilation(U)
    return 2 * (pair(n, DU, DU) + pair(n, U, dilation(DU)))


def shift_half(n, U):
    return pair(n, dt(U), dt(U)) + pair(n, U, dt(dt(U)))


def profiles():
    """Section 6: use beta squared to keep the Hessian tests rational."""
    for n in range(25, 53):
        D = degree(n)
        top = (D - 2) // 2
        indices = [
            (i, 2 * (k - i)) for k in range(top) for i in range(k + 1) if n == 25 or k == i
        ] + [(top, 0)]
        S = scale(n, indices)
        last, v = eliminate(S)
        require(last < 0, ("no negative direction", n))
        witness = {
            25: -29438935021,
            26: -12167816,
            29: -207077337,
            30: -59706,
            51: -129199340,
            52: -17115,
        }
        if n in witness:
            require(witness[n] < last < witness[n] + 1, ("pivot bracket", n))
        require(all(v), ("missing even power", n))
        # V and T give the even and odd families in (23), respectively.
        V = dict(zip(indices, v))
        T = {(0, r): 1 for r in range(1, D - 2, 2)}

        require(scale1(n, V) == last and scale2(n, V) == 2 * D * last, "even derivatives")
        beta2 = -last / scale1(n, T)
        require(beta2 > 0 and scale1(n, V) + beta2 * scale1(n, T) == 0, "criticality")
        require(scale2(n, V) + beta2 * scale2(n, T) < 0, "scale Hessian")
        require(pair(n, V, V) + beta2 * pair(n, T, T) > 0, "zero energy defect")
        shift = shift_half(n, V) + beta2 * shift_half(n, T)
        if n == 25:
            require(-3240000000000 < shift < -3230000000000, "axial Hessian at 25")
        else:
            require(shift > 0, "axial Hessian")
        # Recombine |y|^2 and t^2 to compare the two integrations independently.
        radial = [
            {(i, 2 * (k - i)): comb(k, i) for i in range(k + 1)} for k in range(top + 1)
        ]
        A = block(n, 2, "T", D)
        for i, u in enumerate(radial):
            for j, z in enumerate(radial):
                require(
                    (4 + 2 * i + 2 * j) * pair(n, u, z) * moment(n, 4, 0) == A[i][j],
                    ("radial identity", n, i, j),
                )
    print(
        "Blow-up: n=25..52, scale stationarity, pure second derivatives and radial cross-checks."
    )


def tail():
    # Section 6 bounds the cleared degrees by 33.
    coeff = [-31744, 40704, 19712, -27264, 17440, -7744, 1244, -73, 1]
    shifted = [
        sum(coeff[j] * comb(j, i) * 52 ** (j - i) for j in range(i, 9)) for i in range(9)
    ]
    require(min(shifted) > 0, "tail sign")
    require(
        shifted
        == [
            184569077760,
            686118944512,
            96549073664,
            5902776448,
            201020320,
            4109200,
            50384,
            343,
            1,
        ],
        "shifted coefficients",
    )
    for n in range(52, 93):
        A = scale(n, [(0, 0), (1, 0)])
        P = sum(x * n**i for i, x in enumerate(coeff))
        det = A[0][0] * A[1][1] - A[1][0] ** 2
        require(
            A[0][0] == F((n - 4) * (n - 2) ** 3 * (n * n - 4 * n - 4), (n - 8) * (n - 6)), n
        )
        require(
            det
            == -F(
                (n - 4) ** 2 * (n - 2) ** 4 * (n + 3) * P,
                4 * (n - 12) * (n - 10) ** 2 * (n - 8) ** 2 * (n - 6) ** 2,
            ),
            n,
        )
    print("Tail: exact polynomial identities at 41 nodes and positive shift at 52.")


if __name__ == "__main__":
    compactness()
    profiles()
    tail()
    print("PASS (finite algebra only)")
