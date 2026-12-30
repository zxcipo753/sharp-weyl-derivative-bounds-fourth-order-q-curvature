#!/usr/bin/env python3
"""Exact arithmetic for the fourth-order constant Q-curvature equation.

Proof certificate for the finite sign claims in Sections 3 and 6.
The original direct moment enumeration and interpolation checks are
retained as regressions. Geometry and analysis are proved in the paper.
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


# Integer polynomials, low coefficient first. No interpolation or sign sampling.
class Poly(tuple):
    def __new__(cls, data):
        c = [data] if isinstance(data, int) else list(data)
        require(c and all(isinstance(x, int) for x in c), "nonintegral polynomial")
        while len(c) > 1 and not c[-1]:
            c.pop()
        return tuple.__new__(cls, c)

    def __neg__(self):
        return Poly(-x for x in self)

    def __add__(self, other):
        b = Poly(other)
        c = list(self) + [0] * max(len(b) - len(self), 0)
        for j, y in enumerate(b):
            c[j] += y
        return Poly(c)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = Poly(other)
        c = [0] * (len(self) + len(b) - 1)
        for i, x in enumerate(self):
            for j, y in enumerate(b):
                c[i + j] += x * y
        return Poly(c)

    __rmul__ = __mul__

    def at(self, x):
        return sum(a * x**i for i, a in enumerate(self))


def positive_coefficients(p, lo, hi):
    """Coefficients after n=(lo+hi*x)/(1+x), or n=lo+x for an infinite end."""
    m = len(p) - 1
    # Clear the running denominator at each step of Horner's rule.
    slope = 1 if hi is None else hi
    den = Poly(1) if hi is None else Poly([1, 1])
    result, power = Poly(p[-1]), Poly(1)
    for a in reversed(p[:-1]):
        power = power * den
        result = result * Poly([lo, slope]) + a * power
    require(len(result) == m + 1 and min(result) > 0, ("polynomial sign", lo, hi, p))
    return len(result)


def cleared(kind, k, size):
    """Common positive multiple of the T, V or transverse Y dilation block."""
    n = Poly([0, 1])
    delta = int(kind == "Y")
    first = k + int(kind == "V")
    degrees = range(first, first + 2 * size, 2)
    top = degrees[-1]
    c = n - 2
    eta = 0 if kind == "V" else k * (n + k - 2 - delta)
    extra = k * (n + k - 2) - (n - 1) if kind == "V" else 0

    def entry(d, e):
        h = d + e
        z = n + h - 4 - delta
        u = eta - d * (c + d - delta)
        v = eta - e * (c + e - delta)
        r = prod(n + i - 4 - delta for i in range(4, h, 2))
        r *= prod(n - i - 6 for i in range(h, 2 * top, 2))
        square = (n - 4) * (n - 3) * (u * v + extra * d * e)
        square += c * (n - 3) * z * (d * v + e * u) + c * c * d * e * z * (z + 2)
        mixed = (n * n - 4) * c * c * z * (n - h - 4) * (eta + d * e)
        return h * r * (8 * (n - 1) * square + mixed)

    return [[entry(d, e) for e in degrees] for d in degrees]


def compare_block(P, A, n):
    """Compare with direct moments up to one positive factor for the whole block."""
    ratio = P[0][0].at(n) / F(A[0][0])
    require(ratio > 0 and len(A) == len(P), "positive common factor")
    require([[p.at(n) for p in row] for row in P] == [[ratio * x for x in row] for row in A],
            ("cleared matrix mismatch", n))


def sign_certificate():
    """Proof computations in Sections 3 and 6, complemented by terminal_certificate."""
    pos, rem = [], {}
    for kind, offset in (("T", 0), ("V", 1)):
        for k in range(2, 6 - offset):
            for size in range(2, 2 + (7 - k - offset) // 2):
                last = k + offset + 2 * (size - 1)
                hi = 51 if last <= 5 else 29
                P = cleared(kind, k, size)
                pos.append(positive_coefficients(determinant(P), 25, hi))
                for n in range(25, hi + 1):
                    compare_block(P, block(n, k, kind, last), n)
    require(pos == [19, 32, 21, 35, 23, 25, 19, 32, 21, 23], "interval coverage")

    for n in range(25, 30):
        for offset, kind in enumerate("TVS"):
            for k in range(2, degree(n) - offset):
                for last in range(k + offset + 2, degree(n), 2):
                    if kind != "S" and last <= 7:
                        continue
                    A = block(n, k, kind, last)
                    previous = determinant([r[:-1] for r in A[:-1]])
                    require(previous > 0 and A[-1][-1] > 0, "normalizing factor")
                    value = 1000 * determinant(A) / (A[-1][-1] * previous)
                    rem.setdefault((n, kind), []).append(value.numerator // value.denominator)
    require(rem == {(25, "T"): [13, 129, 127, 213, 287, 384],
                    (25, "V"): [103, 111, 197, 274, 372],
                    (25, "S"): [151, 91, 198, 177, 257, 357],
                    (26, "S"): [138, 180], (27, "S"): [126, 164],
                    (28, "S"): [117, 151], (29, "S"): [108, 140]}, "remaining minors")
    print(f"Section 3: {len(pos)} positive interval determinants ({sum(pos)} coefficients), "
          "25 residual pivot ratios.")

    for lo, hi, w in [(26, 29, [-125, 93, -19, 1]), (30, 51, [46, -32, 5]),
                      (52, None, [-15, 8])]:
        size = len(w)
        P = cleared("Y", 2, size)
        test = -sum(a * b * P[i][j] for i, a in enumerate(w) for j, b in enumerate(w))
        count = positive_coefficients(test, lo, hi)
        # Unsigned minors of the first size-1 rows, deleting each column in turn.
        minors = [determinant([r[:j] + r[j + 1:] for r in P[:-1]]) for j in range(size)]
        sizes = [positive_coefficients(p, lo, hi) for p in minors]
        require((count, sizes) == {4: (14, [38]*4), 3: (12, [23]*3), 2: (10, [10]*2)}[size],
                "transverse coefficient counts")
        if lo == 52:
            x = Poly([0, 1])
            n = x + 52
            q = Poly([1551315200, 5707803680, 501965968, 17403808, 292704, 2350, 7])
            shifted = Poly(0)
            for a in reversed(test):
                shifted = shifted * n + a
            require(shifted == 8 * (n - 4) * (n - 1) * (n + 1) * q, "degree-six factor")
        for n in range(lo, (hi or 52) + 1):
            compare_block(P, scale(n, [(j, 0) for j in range(size)]), n)
        print(f"Section 6: n >= {lo}, upper end {hi or 'infinity'}, "
              f"negative witness and unsigned minors: {count}, {sizes} positive coefficients.")

    indices = [(i, 2 * (k - i)) for k in range(4) for i in range(k + 1)] + [(4, 0)]
    last, v = eliminate(scale(25, indices))
    V = dict(zip(indices, v))
    T = {(0, j): 1 for j in (1, 3, 5, 7)}
    require(-29438935021 < last < -29438935020, "exceptional pivot")
    require(all(x * (-1)**(i + j // 2) > 0 for (i, j), x in V.items()), "even signs")
    require(112 < shift_half(25, V) / last < 113, "exceptional even curvature")
    require(2 < shift_half(25, T) / scale1(25, T) < 3, "exceptional odd curvature")
    print("Section 6: dimension 25, Schur equations, signs and axial bounds.")


def terminal_certificate():
    """Last pivots in degree D and single deletions in the angular-two tensor block."""
    stats = {}
    for n in range(25, 52):
        D = degree(n)
        other, omitted, negative = stats.setdefault(D, ([], [], []))

        def ratio(A):
            # All but the last row and column are covered by positivity through D-1.
            prev = [row[:-1] for row in A[:-1]]
            value = determinant(A) / (A[-1][-1] * determinant(prev))
            require(value == eliminate(A)[0] / A[-1][-1], "last pivot ratio")
            return value

        for offset, kind in enumerate("TVS"):
            for k in range(2, D - 1 - offset):
                if (k + offset) % 2 or (kind == "T" and k == 2):
                    continue
                other.append(ratio(block(n, k, kind, D)))

        A = block(n, 2, "T", D)
        negative.append(-ratio(A))
        _, v = eliminate(A)
        require(all(x * (-1)**j > 0 for j, x in enumerate(reversed(v))), "alternation")
        for i in range(len(A) - 1):
            omitted.append(ratio([r[:i] + r[i + 1:] for r in A[:i] + A[i + 1:]]))

    summary = {D: [(len(values), (1000 * min(values)) // 1) for values in groups]
               for D, groups in stats.items()}
    require(summary == {10: [(9, 337), (4, 391), (1, 80)],
                         8: [(24, 38), (12, 66), (4, 19)],
                         6: [(66, 28), (44, 69), (22, 3)]}, "terminal signs")
    print("Section 3: 99 other blocks, 60 deletions and 27 alternating negative directions.")

    # Cross-check the analytic radial factorization, distinct from the Y block.
    n = Poly([0, 1])
    P = cleared("T", 2, 2)
    eighth = Poly([-49152, 47104, 34048, -31744, 15616, -7200, 1200, -72, 1])
    factor = -16 * n * n * (n - 12) * (n - 4) * (n - 4) * (n + 4)
    factor *= (n * n - 4) * (n * n - 4)
    require(determinant(P) == factor * eighth, "radial determinant")
    positive_coefficients(eighth, 52, None)
    positive_coefficients(P[0][1], 52, None)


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
    """Moment (26) with weight |H|^2 and full axial exponent j."""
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
    """Terms (Omega denominator power, transverse index, axial power, coefficient) in (25)."""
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
        # V and T give the even and odd families in (27), respectively.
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
    # Redundant interpolation check for the original two-column formula.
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
    sign_certificate()
    terminal_certificate()
    compactness()
    profiles()
    tail()
    print("PASS (exact sign certificate and algebraic cross-checks)")
