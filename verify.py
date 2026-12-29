#!/usr/bin/env python3
"""Finite checks for the hard-hexagon model. Run with Python 3.8 or later.

All calculations use standard-library integers and rational numbers. The two
product identities use exact initial coefficients. The critical estimates use
directed bounds for the moment, zero exclusion and the Perron integral.
The remaining tests check finite identities or illustrate finite examples.
See the paper for the analytic arguments, including the infinite-volume limits.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, isqrt


def require(condition, context):
    if not condition:
        raise ArithmeticError(context)


def pop(a):
    # Binary counting also works on Python 3.8 and 3.9.
    return bin(a).count("1")


def rot(a, n, step=1):
    step %= n
    return ((a << step) & ((1 << n) - 1)) | (a >> (n - step))


def reflect(a, n):
    return sum(1 << ((-j) % n) for j in range(n) if (a >> j) & 1)


def words(n):
    return [a for a in range(1 << n) if not (a & rot(a, n))]


def mm(left, right):
    columns = list(zip(*right))
    return [
        [sum(x * y for x, y in zip(row, col) if x and y) for col in columns] for row in left
    ]


def transfer(n, z, points, gauges, normalize):
    """Rational conjugate by diag(sqrt(z)^|A|). Points are (r,a,b)."""
    for r, a, b in points:
        require(z * r**2 * a * b == 1 - r and z * r**2 * (a + b) == 1 + (z - 1) * r, "curve")
    factors = []
    for i, (r, a, b) in enumerate(points):
        old = points[i - 1][0]
        x = gauges[i] * old / gauges[i - 1]
        y = z * r * gauges[i - 1] / gauges[i]
        factors.append((x, y, a, b, r - 1 if normalize else F(1)))

    def element(A, B):
        if A & B:
            return F(0)
        ans = F(1)
        for i, (x, y, a, b, divisor) in enumerate(factors):
            j = (i + 1) % n
            if A & (1 << i):
                ans *= x
                if B & (1 << j):
                    ans *= b
            if B & (1 << i):
                ans *= y
                if A & (1 << j):
                    ans *= a
            ans /= divisor
        return ans

    W = words(n)
    return [[element(A, B) for B in W] for A in W]


def shift(point, sign):
    r, a, b = point
    if sign == 1:
        return a, (1 / a - r) / (1 - r), r
    return b, r, (1 / b - r) / (1 - r)


def check_fusion(n, z, points, gauges):
    Y = transfer(n, z, points, gauges, True)
    plus, minus = ([shift(P, s) for P in points] for s in (1, -1))
    gp = [g / p[0] for g, p in zip(gauges, points)]
    gm = [g * p[2] for g, p in zip(gauges, points)]
    P = transfer(n, z, plus, gp, True)
    M = transfer(n, z, minus, gm, True)
    for i, row in enumerate(Y):
        row[i] += 1
    require(mm(P, M) == Y, ("fusion", n, z))


def check_rotation(n, z, X):
    """Rotate an alternating row product on an n by 6 torus."""
    r, a, b = X
    Y = r, b, a
    left = transfer(n, z, [X] * n, [F(1)] * n, True)
    right = transfer(n, z, [Y] * n, [F(1)] * n, True)
    column = transfer(6, z, [X, Y] * 3, [F(j + 1, 5) for j in range(6)], True)

    def trace_power(M, k):
        product = M
        for _ in range(k - 1):
            product = mm(product, M)
        return sum(row[i] for i, row in enumerate(product))

    require(
        trace_power(mm(left, right), 3) == trace_power(column, n), ("rotated trace", n, z)
    )


def check_generator(W, n, z):
    """Value and linear coefficient of T(r) R on the sheet with v(0)=1."""

    def generator(A, B):
        if A == B:
            return (1 - 1 / z) * pop(A) - pop(A & rot(A, n, 2))
        if pop(A ^ B) == 1:
            return F(1) if B > A else 1 / z
        return F(0)

    def expansion(A, B):
        # The aligned element is z^(|B|-k) r^l v^k ((1-r)/v)^d.
        C = rot(B, n)
        if A & C:
            return F(0), F(0)
        k = pop(C & rot(A, n))
        d = pop(A & rot(C, n))
        l = pop(A) + pop(B) - 2 * k
        constant, linear = F(1), F(0)
        for _ in range(k):
            linear += constant * (z - 1)
        for _ in range(d):
            linear -= constant * z
        for _ in range(l):
            constant, linear = F(0), constant
        factor = z ** (pop(B) - k)
        return factor * constant, factor * linear

    L = [[generator(A, B) for B in W] for A in W]
    for i, A in enumerate(W):
        for j, B in enumerate(W):
            require(
                expansion(A, B) == (int(i == j), z * L[i][j]), ("row derivative", n, i, j)
            )
    return L


def check_sweep(first):
    """Open segments at an algebraic point on each unitary boundary.

    Quadratic field elements are pairs (x,y) representing x+y*sqrt(-delta).
    A gauge makes one singleton weight s real. The omitted common factor
    has squared modulus 1/(1+s^2).
    """
    p = F(3331, 1000)
    z = p * p
    s = F(1, 2) if first else F(3)
    h = -1 / s**2  # b at the right edge or a at the left edge

    def cubic(v):
        return (1 + (z - 1) * v) ** 2 - 4 * z * v**2 * (1 - v)

    require(
        0 < disc(z)
        and Z_LOW < z < Z_HIGH
        and cubic(-4) < 0 < cubic(F(-3, 5))
        and cubic(F(-1, 9)) < 0,
        "two real ovals",
    )
    real = (1 + (z - 1) * h) / (2 * z * h**2)
    delta = (1 - h) / (z * h**2) - real**2
    require(delta > 0 and (1 - real) ** 2 + delta == 1 + s**2, "edge point")
    # With h=-1/s^2 the opposing singleton is p*r/s. The paired
    # entries are -1 and r-1. A reflection exchanges the two sweeps.
    one = F(1), F(0)
    e, f = (s, F(0)), (p * real / s, p / s)
    u, v = (real - 1, F(1)), (F(-1), F(0))
    if not first:
        e, f, u, v = f, e, v, u
    table = {0: one, 1: e, 8: e, 2: f, 4: f, 6: u, 9: v}

    for m in (3, 6):
        paths = [a for a in range(1 << (m + 1)) if not (a & (a << 1))]
        for x in (0, 1):
            for y in (0, 1):
                top = [a for a in paths if a >> m == y and not (a & x)]
                bot = [a for a in paths if a & 1 == x and not ((a >> m) & y)]
                if not first:
                    top, bot = bot, top
                require(len(top) == len(bot), "sweep dimension")
                real_part, imag_part = [], []
                for A in top:
                    row_r, row_i = [], []
                    for B in bot:
                        ar, ai = one
                        for j in range(m):
                            code = ((A >> j) & 3) | (((B >> j) & 3) << 2)
                            br, bi = table.get(code, (0, 0))
                            ar, ai = ar * br - delta * ai * bi, ar * bi + ai * br
                        row_r.append(ar)
                        row_i.append(ai)
                    real_part.append(row_r)
                    imag_part.append(row_i)
                aa = mm(zip(*real_part), real_part)
                bb = mm(zip(*imag_part), imag_part)
                ab = mm(zip(*real_part), imag_part)
                for i in range(len(bot)):
                    for j in range(len(bot)):
                        require(
                            aa[i][j] + delta * bb[i][j] == int(i == j) * (1 + s**2) ** m
                            and ab[i][j] == ab[j][i],
                            ("open sweep", m, first, x, y, i, j),
                        )


def check_algebra():
    # Two independent rational orbits at one activity in each interval.
    examples = [
        (F(51, 5), (F(1, 15), F(10, 17), F(35)), (F(1, 5), F(5, 17), F(20, 3))),
        (F(189, 17), (F(2, 21), F(17, 36), F(19)), (F(1, 4), F(2, 9), F(34, 7))),
    ]
    for z, X, Y in examples:
        for n in (5, 6):
            W = words(n)
            one = [F(1)] * n
            T = transfer(n, z, [X] * n, one, False)
            S = transfer(n, z, [Y] * n, one, False)
            H = [[0 if A & (B | rot(B, n)) else z ** pop(B) for B in W] for A in W]

            L = check_generator(W, n, z)
            check_rotation(n, z, X)
            for U in (S, H, L):
                require(mm(U, T) == mm(T, U), ("commutation", n, z))
            for point in (X, Y):
                q = point
                for unused in range(5):
                    require(shift(shift(q, 1), -1) == q, "inverse")
                    q = shift(q, 1)
                require(q == point, "five steps")
            check_fusion(n, z, [X] * n, one)
            seq = [X, Y, shift(X, 1), shift(Y, -1), Y, X][:n]
            check_fusion(n, z, seq, [F(i + 2, 7) for i in range(n)])
    print("PASS  Row commutation, local derivative, five steps, fusion, rotated traces")
    for first in (True, False):
        check_sweep(first)
    print("PASS  Exact open sweeps on both unitary boundaries, 3 and 6 faces")


def add_sparse(v, w, factor):
    for i, a in w.items():
        v[i] = v.get(i, 0) + factor * a
        if not v[i]:
            del v[i]


def primitive(v):
    d = 0
    for a in v.values():
        d = gcd(d, a)
    if d > 1:
        for i in v:
            v[i] //= d


def dihedral_blocks(n, W):
    """Orthogonal integer bases of eigenspaces for G+G^-1 and reflection.

    G is rotation through n/h sites, of order h=3 or 6. The row of
    coefficients is 2cos(2*pi*k/h). No trigonometric rounding is used.
    """
    h = 6 if n % 6 == 0 else 3
    cosine = [2, 1, -1, -2, -1, 1] if h == 6 else [2, -1, -1]
    ix = {w: i for i, w in enumerate(W)}
    G = [ix[rot(w, n, n // h)] for w in W]
    R = [ix[reflect(w, n)] for w in W]
    blocks = []
    for k in range(1 + h // 2):
        for sign in (1, -1):
            vecs = []
            for i in range(len(W)):
                v = {}
                j = i
                for l in range(h):
                    c = cosine[(k * l) % h]
                    add_sparse(v, {j: 1}, c)
                    add_sparse(v, {R[j]: 1}, sign * c)
                    j = G[j]
                for w, norm in vecs:
                    dot = sum(a * w.get(j, 0) for j, a in v.items())
                    if dot:
                        v = {j: a * norm for j, a in v.items()}
                        add_sparse(v, w, -dot)
                        primitive(v)
                if v:
                    primitive(v)
                    vecs.append((v, sum(a * a for a in v.values())))
            if vecs:
                blocks.append([v for v, norm in vecs])
    all_vecs = [v for block in blocks for v in block]
    require(len(all_vecs) == len(W), "complete block basis")
    for i, v in enumerate(all_vecs):
        for w in all_vecs[:i]:
            require(sum(a * w.get(j, 0) for j, a in v.items()) == 0, "orthogonal basis")
    return blocks


def pencil_blocks(n):
    """Congruence for H^*H - t I at z=111/10, using integers only."""
    W = words(n)
    m, a, b = n // 2, 111, 10
    # C[A,B] = 1 if the two rows are compatible. For the Gram
    # matrix C^T Z C the common upper rows avoid the two masks.
    mask = [w | rot(w, n) for w in W]
    A = [a ** (m + pop(w)) * b ** (m - pop(w)) for w in W]
    D = [a ** (m - pop(w)) * b ** (m + pop(w)) for w in W]
    memo = {}
    for mask0 in {x | y for x in mask for y in mask}:
        memo[mask0] = sum(z for z, w in zip(A, W) if not (mask0 & w))
    gram = [[memo[x | y] for y in mask] for x in mask]
    blocks = dihedral_blocks(n, W)
    result = []
    # Check that the change of basis really block diagonalizes both
    # forms. This also checks reflection symmetry of the Gram matrix.
    for i, block in enumerate(blocks):
        M, L = [], []
        for u in block:

            def elem(v, u=u):
                return sum(x * y * gram[r][s] for r, x in u.items() for s, y in v.items())

            def diag(v, u=u):
                return sum(x * v.get(r, 0) * D[r] for r, x in u.items())

            for other in blocks[:i]:
                for v in other:
                    require(elem(v) == 0 and diag(v) == 0, "off-block")
            M.append([elem(v) for v in block])
            L.append([diag(v) for v in block])
        result.append((M, L))
    return result


def positive_index(M, D, t):
    """Symmetric fraction-free elimination on the upper triangle."""
    a = [[v - t * w for v, w in zip(row, diag)] for row, diag in zip(M, D)]
    n = len(a)
    last, count = 1, 0
    for k in range(n):
        row = a[k]
        pivot = row[k]
        require(pivot != 0, ("vanishing leading minor", n, k, t))
        count += int(pivot * last > 0)
        for i in range(k + 1, n):
            x = row[i]
            ai = a[i]
            for j in range(i, n):
                ai[j], rem = divmod(ai[j] * pivot - x * row[j], last)
                require(rem == 0, "nonintegral Bareiss step")
        last = pivot
    return count


SPECTRAL_WINDOWS = {
    # lower top, upper top, lower 2--3, upper 2--3, upper 4
    3: (188, 189, 123, 124, 3),
    6: (26536, 26538, 21070, 21071, 5534),
    9: (3942350, 3942370, 3368650, 3368660, 1437120),
    12: (595475000, 595480000, 528700000, 528701000, 283385000),
}
Z_LOW, Z_HIGH = F(1109, 100), F(111, 10)


def disc(z):
    return z**2 - 11 * z - 1


def gram_action(n):
    """G = C^T (10^m Z) C (10^m Z), self-adjoint with weight 10^m Z."""
    a, b, m = 111, 10, n // 2
    W = words(n)
    weights = [a ** pop(w) * b ** (m - pop(w)) for w in W]
    neighbors = [
        [j for j, top in enumerate(W) if not (top & (bot | rot(bot, n)))] for bot in W
    ]

    def advance(vec):
        # C^T (b^m Z) C (b^m Z), with Z[A,A] = z^|A|.
        temp = [0] * len(W)
        for i, js in enumerate(neighbors):
            x = weights[i] * vec[i]
            for j in js:
                temp[j] += x
        return [sum(temp[j] * weights[j] for j in js) for js in neighbors]

    return W, weights, advance


def check_sector(n, cutoff):
    """One real vector in ker(I+R+R^2) with quotient > cutoff."""
    b, m = 10, n // 2
    W, weights, advance = gram_action(n)
    start = [sum((2, -1, -1)[j % 3] for j in range(n) if w >> j & 1) for w in W]
    v = advance(start)
    u = advance(v)
    idx = {w: i for i, w in enumerate(W)}
    require(
        all(sum(v[idx[rot(w, n, l)]] for l in range(3)) == 0 for w in W),
        "third-root sectors",
    )
    require(
        sum(a0 * x * (y - b ** (2 * m) * cutoff * x) for a0, x, y in zip(weights, v, u)) > 0,
        "sector quotient",
    )


def check_trace_gap(n):
    """Bound s2/s1 for circumferences not divisible by three."""
    W, weights, advance = gram_action(n)
    m = n // 2
    v = [1] * len(W)
    for _ in range(16):
        v = advance(v)
    rayleigh = F(
        sum(w * a * b for w, a, b in zip(weights, v, advance(v))),
        sum(w * a * a for w, a in zip(weights, v)),
    )
    power, trace = 10, 0
    for i, row in enumerate(W):
        orbit = {rot(row, n, j) for j in range(n)}
        if row != min(orbit):
            continue
        column = [0] * len(W)
        column[i] = 1
        for _ in range(power):
            column = advance(column)
        trace += len(orbit) * column[i]
    # tr(G^k)/R^k - 1 >= (s2/s1)^(2k). Extend from z0 to the interval.
    remainder = trace / rayleigh**power - 1
    shrink = (Z_LOW / Z_HIGH) ** (2 * m)
    require(0 < remainder < (F(9, 10) ** 2 * shrink) ** power, ("trace gap", n))
    print(f"PASS  n={n:2d}, {len(W):3d} rows, s2/s1 < 0.90")


def check_spectra():
    require(disc(Z_LOW) < 0 < disc(Z_HIGH), "bracket of critical point")
    for n in range(3, 13):
        if n % 3:
            check_trace_gap(n)
            continue
        lo1, hi1, lo23, hi23, hi4 = SPECTRAL_WINDOWS[n]
        blocks = pencil_blocks(n)
        for t, expected in [(lo1, 1), (hi1, 0), (lo23, 3), (hi23, 1), (hi4, 3)]:
            count = sum(positive_index(A, D, t) for A, D in blocks)
            require(count == expected, ("positive index", n, t, count))
        shrink = (Z_LOW / Z_HIGH) ** (2 * (n // 2))
        q2 = F(hi23, lo1) / shrink
        q4 = F(hi4, lo23) / shrink
        require(q2 < F(95, 100) ** 2 and q4 < F(74, 100) ** 2, ("singular gap", n))
        check_sector(n, hi4)
        print(
            f"PASS  n={n:2d}, {len(words(n)):3d} rows, 3 sectors, s2/s1 < 0.95, s4/s3 < 0.74"
        )


DIRECTIONS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def around(p):
    return [(p[0] + dx, p[1] + dy) for dx, dy in DIRECTIONS]


def triangles(p):
    ring = around(p)
    return [frozenset((p, a, b)) for a, b in zip(ring, ring[1:] + ring[:1])]


def bits(mask):
    while mask:
        b = mask & -mask
        yield b.bit_length() - 1
        mask ^= b


def contour_data(radius, color):
    sites = {
        (i, j)
        for i in range(-radius, radius + 1)
        for j in range(-radius, radius + 1)
        if abs(i + j) <= radius
    }

    def ground(p):
        return (p[0] - p[1]) % 3 == color

    ref = sorted(p for p in sites if ground(p))
    allowed = sorted(p for p in sites if all(q in sites or not ground(q) for q in around(p)))
    W = {p: 1 << i for i, p in enumerate(allowed)}
    adj = [sum(W.get(q, 0) for q in around(p)) for p in allowed]
    cells = [t for p in ref for t in triangles(p)]
    T = {t: 1 << k for k, t in enumerate(cells)}
    require(len(T) == 6 * len(ref), "unit triangle indexing")
    covered = [sum(T[t] for t in triangles(p)) for p in allowed]
    nbr = [sum(T[t] for t in cells if t & s) for s in cells]
    all_cells = (1 << len(cells)) - 1
    all_sites = (1 << len(allowed)) - 1

    def components(vacancies):
        while vacancies:
            frontier = vacancies & -vacancies
            comp = 0
            while frontier:
                comp |= frontier
                vacancies ^= frontier
                near = 0
                for i in bits(frontier):
                    near |= nbr[i]
                frontier = near & vacancies
            yield comp

    hist = Counter()
    single = Counter()
    center = Counter()
    island = Counter()
    vacant_hist = Counter()
    signatures = Counter()

    def visit(m, occ, vacant):
        if m:
            b = m & -m
            i = b.bit_length() - 1
            visit(m ^ b, occ, vacant)
            require(vacant & covered[i] == covered[i], "overlapping particles")
            visit((m ^ b) & ~adj[i], occ | b, vacant ^ covered[i])
            return
        k = len(ref) - pop(occ)
        require(pop(vacant) == 6 * k, "deficit")
        sizes = tuple(sorted(pop(c) for c in components(vacant)))
        require(sum(sizes) == 6 * k, "contour partition")
        vacant_hist.update(sizes)
        hist[k] += 1
        if len(sizes) == 1:
            single[k] += 1
            signatures[vacant] += 1
        if occ & W[(0, 0)]:
            center[k] += 1
            if len(sizes) == 1:
                island[k] += 1

    visit(all_sites, 0, all_cells)

    def coeff(C):
        return tuple(C[i] for i in range(len(ref) + 1))

    require(all(s % 6 == 0 for s in vacant_hist), "component sizes")
    require(set(signatures.values()) == {1}, "one-component multiplicity")
    return tuple(map(coeff, (hist, single, center, island)))


def row_polynomial(radius, color, occupied):
    """Independent row computation. Polynomial degree is particle deficit."""

    def inside(i, j):
        return max(abs(i), abs(j), abs(i + j)) <= radius

    def allowed(i, j):
        return inside(i, j) and all(
            inside(x, y) or (x - y) % 3 != color for x, y in around((i, j))
        )

    count = 0
    dp = {0: [1]}
    coords = range(-radius, radius + 1)
    for j in coords:
        mask = sum(1 << (i + radius) for i in coords if allowed(i, j))
        count += sum(inside(i, j) and (i - j) % 3 == color for i in coords)
        new = {}
        v = mask
        while True:
            if not (v & (v << 1)) and (not occupied or j or (v >> radius) & 1):
                coeff = [0] * pop(v)
                for w, old in dp.items():
                    if not (w & (v | (v << 1))):
                        for i, z in enumerate(old, pop(v)):
                            if i == len(coeff):
                                coeff.append(z)
                            else:
                                coeff[i] += z
                if coeff:
                    new[v] = coeff
            if not v:
                break
            v = (v - 1) & mask
        dp = new
    sol = [0] * (count + 1)
    for coeff in dp.values():
        for k, value in enumerate(coeff):
            if value:
                require(k <= count, "maximal packing")
                sol[count - k] += value
    return tuple(sol)


def weight(coeff, z):
    ans = F(0)
    for k in reversed(coeff):
        ans = k + ans / z
    return ans


SINGLE = [
    (0, 13, 36, 162, 696, 2331, 5224, 7415, 6606, 3676, 1250, 246, 25, 1),
    (0, 12, 37, 161, 702, 2185, 4281, 5004, 3339, 1229, 246, 25, 1),
]


def check_contours():
    for c in (0, 1, 2):
        idx = int(c != 0)
        total, single, center, island = contour_data(3, c)
        require(single == SINGLE[idx], "one-component coefficients")
        require(sum(total) == (39450, 21430)[idx], "number of fillings")
        require(total == row_polynomial(3, c, False), "full polynomial")
        require(center == row_polynomial(3, c, True), "center polynomial")
        lo, hi = ((16446, 16469), (15608, 15630))[idx]
        require(
            F(lo, 10000) < weight(single, Z_HIGH) <= weight(single, Z_LOW) < F(hi, 10000),
            "contour weight",
        )
        if c:
            require(center == island and island[2] == 1, "central wrong-color island")
            require(
                F(3815, 100000)
                < weight(island, Z_HIGH)
                <= weight(island, Z_LOW)
                < F(3827, 100000),
                "island weight",
            )
        print(
            f"PASS  radius 3, exterior {c}: {sum(total)} fillings, "
            f"{sum(single)} single contours"
        )
        big = row_polynomial(6, c, False)
        mid = row_polynomial(6, c, True)
        require(sum(big) == (42272515860526312, 22947804804540769)[idx], "radius 6 total")
        lower = weight(mid, Z_HIGH) / weight(big, Z_LOW)
        upper = weight(mid, Z_LOW) / weight(big, Z_HIGH)
        lo, hi = ((827, 835), (20, 22))[idx]
        require(F(lo, 1000) < lower < upper < F(hi, 1000), "finite pinned center")
    print("PASS  radius 6, 127 sites, pinned center probability intervals")


def check_series():
    # Work modulo x^(N+1) with integer coefficients.
    N = 432
    one = [1] + [0] * N

    def factor(d=1, residues=range(5)):
        P, L = one[:], [0] * (N + 1)
        for j in range(d, N + 1, d):
            if (j // d) % 5 in residues:
                for k in range(N, j - 1, -1):
                    P[k] -= P[k - j]
                for k in range(j, N + 1, j):
                    L[k] -= j
        return P, L

    def mul(A, B):
        C = [0] * (N + 1)
        for i, a in enumerate(A):
            if a:
                for j in range(N + 1 - i):
                    C[i + j] += a * B[j]
        return C

    def combine(*pairs):
        return [sum(c * a[i] for c, a in pairs) for i in range(N + 1)]

    u_set, v_set = (0, 2, 3), (0, 1, 4)
    U, Lu = factor(1, u_set)
    V, Lv = factor(1, v_set)
    U9, V9 = factor(9, u_set)[0], factor(9, v_set)[0]
    Q3, L3 = factor(3)
    L5 = factor(5)[1]
    Z = combine((-1, one), (5, Lu), (-5, Lv))
    T = combine((-1, one), (9, Lu), (-6, Lv), (6, L5), (-9, L3))
    W = [0, 0] + mul(V, V9)[:-2]
    B = mul(Q3, Q3)
    D1 = combine((1, B), (-1, mul(U, U9)), (-1, W))
    D2 = combine((1, mul(Z, combine((1, mul(U, V)), (3, W)))), (-1, mul(T, B)))
    require(sum(map(abs, D1)) == sum(map(abs, D2)) == 0, "product identities")
    require(360 * 12 // 5 * 2 == 1728 and 3 * 1728 == 12 * N, "order bound")
    print("PASS  Both product identities, coefficients 0 through 432")


def torus_coefficients(n):
    """Trace at an integer base exceeding every polynomial coefficient."""
    W = words(n)
    bits_per_digit = n * n + 1
    allowed = [[i for i, a in enumerate(W) if not (a & (b | rot(b, n)))] for b in W]
    shifts = [pop(b) * bits_per_digit for b in W]
    trace = 0
    for j in range(len(W)):
        column = [0] * len(W)
        column[j] = 1
        for _ in range(n):
            column = [
                sum(column[k] for k in compatible) << shift
                for compatible, shift in zip(allowed, shifts)
            ]
        trace += column[j]
    base = 1 << bits_per_digit
    coeff = []
    while trace:
        trace, digit = divmod(trace, base)
        coeff.append(digit)
    require(
        len(coeff) == n * n // 3 + 1 and coeff[0] == 1 and coeff[-1] == 3, "torus endpoints"
    )
    return coeff


def check_torus():
    """Compare both pressure products with exact small-torus polynomials.

    Check the first *nonzero* discrepancy as well. Finite tori are not
    asserted to have their limiting pressure exactly.
    """
    N = 9
    one = [1] + [0] * N

    def mul(A, B):
        C = [0] * (N + 1)
        for i, a in enumerate(A):
            for j in range(N - i + 1):
                C[i + j] += a * B[j]
        return C

    def power(A, exponent):
        if exponent < 0:
            require(A[0] == 1, "unit power series")
            inv = one[:]
            for i in range(1, N + 1):
                inv[i] = -sum(A[j] * inv[i - j] for j in range(1, i + 1))
            return power(inv, -exponent)
        if not exponent:
            return one
        temp = power(A, exponent // 2)
        sq = mul(temp, temp)
        return mul(sq, A) if exponent % 2 else sq

    def mult(*pairs):
        result = one
        for A, exponent in pairs:
            result = mul(result, power(A, exponent))
        return result

    def Q(d=1, residues=range(5)):
        A = one[:]
        for i in range(d, N + 1, d):
            if (i // d) % 5 in residues:
                for k in range(N, i - 1, -1):
                    A[k] -= A[k - i]
        return A

    U, V = Q(1, (0, 2, 3)), Q(1, (0, 1, 4))
    r = [0] + mult((V, 5), (U, -5))[:-1]

    def evaluate(coefficients, sign):
        ans = [0] * (N + 1)
        term = one
        for j, coeff in enumerate(coefficients[: N + 1]):
            ans = [a + sign**j * coeff * b for a, b in zip(ans, term)]
            term = mul(r, term)
        return ans

    low = mult((V, 2), (Q(5), 3), (Q(2), 2), (Q(3), 3), (U, -3), (Q(6), -6), (Q(), -1))
    high = mult((U, 4), (Q(5), 6), (V, -1), (Q(3), -9))
    for n, first_high in [(3, (2, -18)), (6, (3, 40)), (9, (5, 243))]:
        coeff = torus_coefficients(n)
        err_lo = [a - b for a, b in zip(evaluate(coeff, -1), power(low, n * n))]
        err_hi = [
            a - 3 * b for a, b in zip(evaluate(coeff[::-1], 1), power(high, n * n // 3))
        ]
        require(
            next((j, a) for j, a in enumerate(err_lo) if a) == (n, 3 * n),
            "low density torus",
        )
        require(
            next((j, a) for j, a in enumerate(err_hi) if a) == first_high,
            "high density torus",
        )
    print("PASS  Two pressure products vs exact torus series at n=3,6,9")


def check_near_critical_products():
    # Fixed-point directed rounding for x=9/10. For every subproduct of
    # factors past N the deficit is at most x^(N+1)/(1-x).
    scale = 10**80
    N = 1600

    def bounds(choose, signed=False):
        p = q = 1
        lower = upper = scale
        for j in range(1, N + 1):
            p *= 9
            q *= 10
            if choose(j):
                numerator = q + p if signed and j % 2 else q - p
                floor, rem = divmod(scale * numerator, q)
                lower = (lower * floor) // scale
                upper = (upper * (floor + int(rem > 0)) + scale - 1) // scale
        tail = 1 - F(9 * p, q)
        return F(lower, scale) * tail, F(upper, scale) / tail

    x = F(9, 10)
    ul, uh = bounds(lambda j: j % 5 in (0, 2, 3))
    vl, vh = bounds(lambda j: j % 5 in (0, 1, 4))
    ql, qh = bounds(lambda j: j % 3 == 0)
    zl, zh = (ul / vh) ** 5 / x, (uh / vl) ** 5 / x
    ml, mh = ul * vl / qh**2, uh * vh / ql**2
    require(
        11 < zl <= zh and disc(zl) > 0 > disc(zh - F(1, 10**28)), "near-critical activity"
    )
    require(F(32465, 10**8) < ml <= mh < F(32466, 10**8), "near-critical product value")
    print("PASS  x=9/10: 0 < z-z_c < 10^-28, 0.00032465 < M < 0.00032466")

    # Test the cubic of the high-density pressure and the signed branch.
    f5, g5 = bounds(lambda j: j % 5 == 0)
    high_l = (ul**3 * f5**2 / (vh**2 * qh**3)) ** 3 / x
    high_h = (uh**3 * g5**2 / (vl**2 * ql**3)) ** 3 / x
    require(
        F(23144003, 10**7) ** 3 < high_l <= high_h < F(23144004, 10**7) ** 3,
        "ordered pressure",
    )
    ul, uh = bounds(lambda j: j % 5 in (0, 2, 3), True)
    vl, vh = bounds(lambda j: j % 5 in (0, 1, 4), True)
    zl, zh = x * (vl / uh) ** 5, x * (vh / ul) ** 5
    require(
        11 < zl <= zh and disc(zh) < 0 < disc(zl + F(1, 10**6)),
        "lower near-critical activity",
    )

    def q(d):
        return bounds(lambda j: j % d == 0, True)

    q1, Q1 = q(1)
    q2, Q2 = q(2)
    q3, Q3 = q(3)
    q5, Q5 = q(5)
    q6, Q6 = q(6)
    low_l = vl**2 * q5**3 * q2**2 * q3**3 / (uh**3 * Q6**6 * Q1)
    low_h = vh**2 * Q5**3 * Q2**2 * Q3**3 / (ul**3 * q6**6 * q1)
    require(F(23144002, 10**7) < low_l <= low_h < F(23144003, 10**7), "disordered pressure")
    print("PASS  Signed nome -9/10: 0 < z_c-z < 10^-6, both pressure intervals")


# Translation of a boundary test and the finite-volume estimate.


def tr(a):
    return [list(c) for c in zip(*a)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mul(*matrices):
    m = matrices[0]
    for a in matrices[1:]:
        m = mm(m, a)
    return m


def power(a, k):
    return mul(eye(len(a)), *([a] * k))


def scale(a, x):
    return [[x*y for y in row] for row in a]


def add(a, b, factor=1):
    return [[x+factor*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def physical(n, p):
    w = words(n)
    h = [[0 if x & (y | rot(y, n)) else p**(pop(x)+pop(y))
          for y in w] for x in w]
    r = [[int(x == rot(y, n)) for y in w] for x in w]
    return h, r


def homogeneous_transfer(n, p, point):
    """Physical half-site weights, without the rational diagonal gauge."""
    r, a, b = point
    z = p*p
    require(z*r*r*a*b == 1-r and z*r*r*(a+b) == 1+(z-1)*r, "curve")
    w = words(n)
    return [[0 if x & y else
             (p*r)**(pop(x)+pop(y))*a**pop(x & rot(y, n))
             * b**pop(y & rot(x, n)) for y in w] for x in w]


STATES = tuple(product(range(2), repeat=2))


@lru_cache(None)
def column(p, r, v, a, a0, a1, bm, b0, b1):
    def entry(prev, state):
        cp, dp = prev
        c, d = state
        if cp*c or dp*d or c*d or dp*c or a0*c or a1*c or d*b0:
            return 0
        return (p**(2*c+d) * (p*r)**abs(d-b1) * v**(d*b1) * a**(d*bm))
    return [[entry(prev, state) for state in STATES] for prev in STATES]


def column_sum(n, p, point, x, y):
    r, a, b = point
    v = p*p*r*r*b if r else 1

    def bit(word, j):
        return (word >> (j % n)) & 1

    mats = [column(p, r, v, a, bit(x, i), bit(x, i+1),
                   bit(y, i-1), bit(y, i), bit(y, i+1)) for i in range(n)]
    m = mul(*mats)
    return p**pop(x)*sum(m[i][i] for i in range(4))


def check_columns_and_fusion():
    # Center (r,a,b) and the two adjacent points under the five-step map.
    p = F(741, 85)
    require(p*p > 12, "upper interval")
    center = (F(28900), -F(1, 1520), F(1, 1445))
    r, a, b = center
    x = (a, (1/a-r)/(1-r), r)
    y = (b, r, (1/b-r)/(1-r))
    reflect_y = (y[0], y[2], y[1])
    for n in (3, 4, 5):
        w = words(n)
        h, shift = physical(n, p)
        plus, minus, middle = [homogeneous_transfer(n, p, t) for t in (x, y, center)]
        lhs = mul(plus, shift, tr(mm(homogeneous_transfer(n, p, reflect_y), shift)))
        rhs = add(scale(eye(len(w)), (1-1/r)**n), middle, r**(-n))
        require(lhs == rhs == mm(plus, minus), ("paired deformation", n))
        for point, mat in ((x, plus), (reflect_y, tr(minus)),
                           ((0, 1, 0), tr(shift))):
            require(mm(h, mat) == mm(mat, h), ("commutation", n))
            row = mul(h, h, mat)
            independent = [[column_sum(n, p, point, u, v) for v in w] for u in w]
            require(row == independent, ("column trace", n, point))
            require(min(map(min, row)) > 0, ("two row positivity", n, point))
    print("PASS  Five-step pair, signed and positive transfers, exact column traces")


def path_bits(n):
    return [bits for bits in product(range(2), repeat=n)
            if not any(x*y for x, y in zip(bits, bits[1:]))]


def basis(a, b, i):
    o = STATES.index((0, b[i+1]))
    good = {o}
    if not (a[i] or a[i+1] or b[i] or b[i+1]):
        good.add(STATES.index((1, 0)))
    bad = set(range(4)) - good
    delta = F(1, 100000)
    g = eye(4)
    for j in bad:
        g[o][j] = -delta
        g[j][o] = 1
    inv = eye(4)
    inv[o] = [(int(i == o) + delta*int(i in bad))/(1+delta*len(bad))
              for i in range(4)]
    for j in bad:
        inv[j] = [int(i == j)-inv[o][i] for i in range(4)]
    require(mm(g, inv) == eye(4), "basis inverse")
    return g, inv, good


def check_basis():
    total = 0
    for p in (4, 9):
        for length in (2, 3):
            paths = path_bits(length+2)
            for a, b in product(paths, repeat=2):
                left, _, first = basis(a, b, 0)
                _, right, last = basis(a, b, length)
                rows = [column(p, 0, 1, 1, a[i], a[i+1], b[i-1], b[i], b[i+1])
                        for i in range(1, length+1)]
                block = mul(*rows)
                for i, j in product(range(4), repeat=2):
                    if j not in last:
                        require(block[i][j] == 0, "bad output")
                    elif i in first:
                        require(block[i][j] > 0, "good to good")
                require(min(map(min, mul(left, block, right))) > 0,
                        ("basis positivity", p, a, b))
                total += 1
    print("PASS  All %d local boundary pairs and basis changes at p = 4, 9" % total)


def check_shifts():
    # Check the prescription on each possible middle word separately.
    m = 4
    for n in (3, 5, 6):
        w = words(n)
        h, r = physical(n, 4)
        require(tr(h) == mm(tr(r), h) and mm(h, r) == mm(r, h), "orientation")
        for p, s in ((h, r), (tr(h), tr(r))):
            pm = power(p, m)
            u = mm(p, s)
            d = mm(u, tr(u))
            require(mm(pm, u) == mm(power(p, m+1), s), "adding a row")
            shorter = mm(power(p, m-1), tr(s))
            require(mm(pm, tr(u)) == mm(shorter, d), "removal numerator")
            # Integer version of p_3 with denominator L^3 cleared.
            L = 1 + max(map(sum, d))
            one = eye(len(w))
            poly = add(add(scale(one, 3*L*L), d, -3*L), mm(d, d))
            error = power(add(scale(one, L), d, -1), 3)
            require(mul(pm, tr(u), poly) ==
                    mm(shorter, add(scale(one, L**3), error, -1)), "polynomial")
            sign = 1 if p == h else -1
            low, high = power(p, m+sign), power(p, m-sign)
            lhs, rhs = mm(low, r), mm(tr(r), high)
            require(mm(lhs, rhs) == power(p, 2*m), "unmarked strip")
            for j, b in enumerate(w):
                k = w.index(rot(b, n))
                for i, a in enumerate(w):
                    for l, c in enumerate(w):
                        require(lhs[i][j]*rhs[j][l] == low[i][k]*high[k][l],
                                ("marked shifted strip", n, sign, a, b, c))
    print("PASS  Both orientations, polynomial removal and every middle word")


EDGES = (DIRECTIONS[0], DIRECTIONS[1], DIRECTIONS[-1])


def ring(r):
    return {(x, y) for x, y in product(range(-r, r+1), repeat=2)
            if max(abs(x), abs(y)) == r}


def sides(i, j):
    return ((i, j), (j, i), (i, -j), (-j, i))


def check_geometry():
    for r, m in product((8, 9, 10, 17, 43), (4, 6, 10)):
        s, t = r+2*m, r+m
        sets = [ring(k) for k in range(r, s+1)]
        annulus = set().union(*sets)
        normal = 4*(s*s-r*r)
        require(len(annulus)-(len(sets[0])+len(sets[-1]))//2 == normal,
                "normalization")
        require((2*r-1)**2+len(sets[0])//2 == 4*r*r+1, "inner exponent")
        ix = range(-r+4, r-3)
        n = len(ix)+4+(-(len(ix)+4)) % 3
        require(n % 3 == 0 and abs(8*m*n-normal) <= 16*m*m+24*m, "padding")
        points = {}
        for i, j in product(ix, range(2*m+1)):
            for k, v in enumerate(sides(i, r+j)):
                require(v not in points and v in annulus, "disjoint strips")
                points[v] = k, i, j
        require(len(annulus)-len(points) == (2*m+1)*(8*m+28), "omitted sites")
        actual, expected = set(), set()
        for v, (k, i, j) in points.items():
            for dx, dy in EDGES:
                a = v[0]+dx, v[1]+dy
                if a in points:
                    actual.add(frozenset((points[v], points[a])))
            for di, dj in ((1, 0), (0, 1), (-1 if k < 2 else 1, 1)):
                if i+di in ix and j+dj <= 2*m:
                    expected.add(frozenset(((k, i, j), (k, i+di, j+dj))))
        require(actual == expected, ("strip edges", r, m))
        moved = {(x+1, y+1) for x, y in sets[m]}
        require(moved <= annulus and not moved & (sets[0] | sets[-1]), "center")
        for i in range(-r+6, r-5):
            for k, (x, y) in enumerate(sides(i, t)):
                require(points[x+1, y+1] == (k, i+1, m+(1 if k < 2 else -1)),
                        "shifted middle coordinate")
    require(1*2-1*(-1) == 3, "period index")
    print("PASS  Square annuli, induced edges, normalization and translated corners")


def check_endpoint_bins():
    # A finite example of the direct sum over pairs of bins. Powers of
    # two keep the reciprocal rescalings rational and cancel exactly.
    a = [2, 5, 7, 1, 3]
    b = [6, 1, 4, 8, 2, 5]
    ix, iy = [-4, 0, 0, 2, 4], [-3, -2, 0, 1, 2, 4]
    n = [[(x+2)*(y+1) % 11 for y in range(len(b))] for x in range(len(a))]
    for width in range(10):
        direct = sum(a[x]*n[x][y]*b[y] for x in range(len(a)) for y in range(len(b))
                     if abs(ix[x]-iy[y]) <= width)
        summed = 0
        for i, j in product(sorted(set(ix)), sorted(set(iy))):
            if abs(i-j) <= width:
                u = [x*F(2)**(-i) if k == i else 0 for x, k in zip(a, ix)]
                v = [y*F(2)**i if k == j else 0 for y, k in zip(b, iy)]
                summed += mul([u], n, tr([v]))[0][0]
        require(direct == summed, "bin decomposition")
    print("PASS  Endpoint mask and reciprocal bin rescalings")


def check_ring_law():
    """Enumerate the free 5 by 5 square, including occupations on both rings."""
    p = 4
    z = p*p
    vertices = sorted({(0, 0)} | ring(1) | ring(2))
    index = {v: i for i, v in enumerate(vertices)}
    edges = []
    nbrs = [0]*len(vertices)
    for v, i in index.items():
        for dx, dy in EDGES:
            j = index.get((v[0]+dx, v[1]+dy))
            if j is not None:
                edges.append((i, j))
                nbrs[i] |= 1 << j
                nbrs[j] |= 1 << i
    xmask, ymask = [sum(1 << index[v] for v in ring(i)) for i in (1, 2)]
    center, moved = index[0, 0], index[1, 1]
    records = Counter()

    def enumerate_sets(available, chosen, weight):
        if not available:
            records[chosen & xmask, chosen & ymask, (chosen >> center) & 1] += weight
            return
        bit = available & -available
        rest = available ^ bit
        enumerate_sets(rest, chosen, weight)
        enumerate_sets(rest & ~nbrs[bit.bit_length()-1], chosen | bit, weight*z)

    enumerate_sets((1 << len(vertices))-1, 0, 1)
    xy, ylaw, fx, fy = (Counter() for _ in range(4))
    for (x, y, f), w in records.items():
        xy[x, y] += w
        ylaw[y] += w
        fx[y] += w*f
        fy[y] += w*((x >> moved) & 1)

    def alpha(x):
        return p**pop(x)*(1 if x & nbrs[center] else 1+z)

    xwords = sorted({x for x, y in xy})
    for y, w in ylaw.items():
        total = 0
        for x in xwords:
            union = x | y
            compatible = all(not (union >> i & union >> j & 1) for i, j in edges)
            kernel = p**(pop(x)+pop(y)) if compatible else 0
            expected = alpha(x)*kernel*p**pop(y)
            require(xy[x, y] == expected, "square ring disintegration")
            total += expected
        require(total == w, "ring composition")

    # X_1 and Y_1 predict the center and its translate from the inner ring.
    # X_2 and Y_2 are rounded on the outer ring. Work at squared scale 25.
    bins, first, second = (Counter() for _ in range(3))
    losses = [F(0), F(0)]
    moments = [F(0), F(0)]
    err = F(0)
    for (x, y), w in xy.items():
        inner = (F(0) if x & nbrs[center] else F(z, 1+z), F((x >> moved) & 1))
        outer = F(fx[y], ylaw[y]), F(fy[y], ylaw[y])
        u = tuple(int(5*t) for t in outer)
        bins[u] += w
        for i in range(2):
            first[u, i] += w*inner[i]
            second[u, i] += w*inner[i]**2
            losses[i] += w*(inner[i]-outer[i])**2
            moments[i] += w*(inner[i]**2-outer[i]**2)
            err += w*(int(5*inner[i])-u[i])**2
    mass = sum(bins.values())
    require(len(bins) > 1 and losses == moments, "martingale increments")
    require(err <= 50*sum(losses)+4*mass, "rounded prediction error")
    variances = sum(second[u, i]-first[u, i]**2/bins[u]
                    for u in bins for i in range(2))
    require(0 <= variances <= 2*sum(losses)+F(4*mass, 25), "conditional variances")
    print("PASS  5 by 5 ring disintegration, prediction losses and rounded bins")


# Critical row algebra and alternating transfer.
def paths(size):
    """Independent words on a path, with both endpoints retained."""
    return [a for a in product(range(2), repeat=size)
            if all(i*j == 0 for i, j in zip(a, a[1:]))]


def check_theta():
    # Return the j in a signed [x+j], or None if unsupported.
    def shift(i, s, t):
        if s[:i] != t[:i] or s[i+1:] != t[i+1:]:
            return None
        neighbors = s[i-1] + s[i+1]
        if neighbors:
            return 1 if neighbors == 1 else -1
        return (4*s[i]-2) if s[i] == t[i] else 0

    states = paths(4)
    table = {}
    for s, t in product(states, repeat=2):
        left, right = [], []
        for m, l in product(states, repeat=2):
            a, b, c = shift(1, s, m), shift(2, m, l), shift(1, l, t)
            if None not in (a, b, c):
                left.append((a, b, c))
            c, b, a = shift(2, s, m), shift(1, m, l), shift(2, l, t)
            if None not in (a, b, c):
                right.append((a, b, c))
        if s[::3] != t[::3]:
            require(not (left or right), "endpoint sectors")
            continue
        residues = {(a+b) % 5 for a, b, c in left+right}
        require(left and right and len(residues) == 1, (s, t, residues))
        table[s, t] = residues.pop()
        if table[s, t] == 0:
            require(left == right == [(0, 0, 1)], (s, t, left, right))
    require(len(table) == 18, "face coefficients")
    require([st for st in table if not table[st]] ==
            [((0, 1, 0, 0), (0, 0, 1, 0))], "exceptional coefficient")
    # Entries follow the order within each endpoint sector in the paper.
    for labels, expected in [
        (("0000", "0010", "0100"), ((1, 3, 1), (1, 3, 1), (3, 0, 3))),
        (("0001", "0101"), ((4, 4), (1, 1))),
        (("1000", "1010"), ((4, 1), (4, 1))),
        (("1001",), ((2,),)),
    ]:
        sector = [tuple(map(int, label)) for label in labels]
        found = tuple(tuple(table[s, t] for t in sector) for s in sector)
        require(found == expected, ("theta table", labels, found))
    print("PASS  18 theta multipliers and the exceptional coefficient")


def check_local():
    # Polynomials in t=sqrt(phi), reduced by t^4=t^2+1.
    def reduce_poly(p):
        p = list(p)
        while len(p) > 4:
            a = p.pop()
            p[-2] += a
            p[-4] += a
        return tuple(p+[0]*(4-len(p)))

    def add(*polys):
        return tuple(map(sum, zip(*polys)))

    def mul(*polys):
        out = (1, 0, 0, 0)
        for y in polys:
            out = reduce_poly(sum(a*y[k-j] for j, a in enumerate(out)
                                  if 0 <= k-j < 4) for k in range(7))
        return out

    def power(x, m):
        return mul(*([x]*m))

    zero, one = reduce_poly([]), mul()
    t = reduce_poly([0, 1])
    phi = mul(t, t)
    inv = reduce_poly([-1, 0, 1])
    neg = reduce_poly([1, 0, -1])
    off = mul(t, neg)
    require(mul(inv, phi) == one and mul(off, off) == inv, "inverses")
    pr = reduce_poly([0, 0, 0, -1])

    def e(a, b):
        if a[::2] != b[::2] or a[0] != a[2]:
            return zero
        if a[0]:
            return phi
        return power(off, a[1]+b[1])

    def block(a, b):
        if any(i*j for i, j in zip(a, b)):
            return zero
        return mul(power(pr, a[1]+b[1]),
                   power(neg, a[1]*(b[0]+b[2])+b[1]*(a[0]+a[2])))

    words = paths(3)
    for a, b in product(words, repeat=2):
        require(add(*(mul(e(a, l), block(l, b)) for l in words)) ==
                add(*(mul(block(a, l), e(l, b)) for l in words)), (a, b))
        require(add(*(mul(e(a, l), e(l, b)) for l in words)) ==
                mul(phi, e(a, b)), "rank-one relation")
    d = [phi, one]
    for a, b in product(range(2), repeat=2):
        values = [d[q] for q in (1, 0)
                  if (a == b if q else not (a*b))]
        require(add(*values) == mul(d[a], d[b]), "basis constant")
    print("PASS  two-face limit, local generator and dimension factors")


# Represent real endpoints by integers in units of 1/SCALE.
SCALE = 10**10
C_LO = isqrt(3*SCALE*SCALE)//2
PHI_HI = (SCALE+isqrt(5*SCALE*SCALE)+2)//2
PI_LO = 314*SCALE//100


def up(num, den):
    require(den > 0, "positive divisor")
    return (num+den-1)//den


def sqrt_up(square):
    return isqrt(square)+1


def expneg_hi(x):
    """An upper bound for exp(-x/SCALE), scaled by SCALE."""
    require(x >= 0, "nonnegative argument")
    total = term = SCALE
    for j in range(1, 51):
        term = (term*x)//(SCALE*j)
        total += term
    return up(SCALE*SCALE, total)


def expneg_lo(x):
    """Lower bound using the geometric tail after the 40th term."""
    require(0 <= x <= 10*SCALE, "exponential range")
    total = term = SCALE
    for j in range(1, 41):
        term = up(term*x, SCALE*j)
        total += term
    return SCALE*SCALE//(total+2*term)


def check_constants():
    # pi/4 = 4 atan(1/5) - atan(1/239).
    require(4*(4*(F(1, 5)-F(1, 375))-F(1, 239)) > F(PI_LO, SCALE), "pi")
    require(2*C_LO > 1732*SCALE//1000 and 2*(C_LO+1) < 1733*SCALE//1000, "sqrt 3")
    require(PHI_HI < 16181*SCALE//10000, "phi")
    require(expneg_hi(18*SCALE) < SCALE//10**7, "integral tails")
    require(F(197, 100) > F(23, 100)+F(2*(C_LO+1), SCALE), "Bessel comparison")
    require(F(1, 1)/(F(1732, 1000)*F(82, 100)) < F(84, 100)**2,
            "large I cutoff")
    require(2*F(PHI_HI, PI_LO)*F(82, 100) < F(85, 100), "large I slope")
    print("PASS  scalar cutoffs and strict projection comparison")


def check_integrals():
    # Left rectangles on 0 <= v <= 32. All contributions rounded up.
    steps = 1024
    grid = []
    total = 0
    for j in range(32*steps):
        v = j*SCALE//steps
        r = isqrt(SCALE*SCALE+v*v)
        k = up(SCALE**3, 2*C_LO*(r+C_LO))
        p = up(SCALE**3, 4*r*r-SCALE*SCALE)
        grid.append((k, up(k+p, 2), expneg_hi(3*r//2)))
        total += expneg_hi(2*C_LO*r//SCALE)
    perron = up(4*(C_LO+1)*total, PI_LO*steps) + SCALE//10000
    require(perron < 23*SCALE//100, ("Perron", perron))
    require(F(perron, SCALE) == F(2212120849, 10000000000), "Perron rounding")
    print("PASS  Perron integral upper bound", F(perron, SCALE))

    def term(j, k, w):
        lower = SCALE-sqrt_up(j*k)
        if lower <= 0:
            return PHI_HI
        u = up(SCALE*w, lower)
        return min(PHI_HI, 2*u+up(u*u, SCALE))

    j = 30*SCALE
    upper_bounds = []
    for step in range(12):
        total = sum(term(j, k, w)+term(j, pair, w) for k, pair, w in grid)
        whole = up(SCALE*total, PI_LO*steps) + SCALE//10000
        j = 197*SCALE//100+whole
        upper_bounds.append(up(1000*j, SCALE))
        require(j <= 30*SCALE, "integral tail regime")
        if j < 38*SCALE//10:
            break
    require(j < 38*SCALE//10, ("moment", j))
    require(upper_bounds == [14678, 7885, 5104, 4170, 3892, 3811, 3788],
            ("moment enclosure sequence", upper_bounds))
    print("PASS  moment upper bounds rounded up in thousandths", upper_bounds)


def check_zeros():
    # u in [1/2,1] and r in [1,3.3], mesh 1/1000 by 1/200.
    # b(u)=u/2+c*sqrt(1-u*u) is decreasing here.
    def b_lo(u):
        return u//2 + C_LO*isqrt(SCALE*SCALE-u*u)//SCALE

    def b_hi(u):
        return min(SCALE, up(u, 2) + up((C_LO+1)*sqrt_up(SCALE*SCALE-u*u), SCALE))

    # Precompute decreasing exp(-x) bounds at multiples of .001.
    lo = [expneg_lo(i*SCALE//1000) for i in range(6001)]
    hi = [expneg_hi(i*SCALE//1000) for i in range(6001)]
    threshold = 38*SCALE*SCALE//10
    discarded = tested = 0
    for i in range(500, 1000):
        u = i*SCALE//1000
        b = b_lo(u+SCALE//1000)
        B = b_hi(u)
        for j in range(200, 660):
            r, R = j*SCALE//200, (j+1)*SCALE//200
            if 2*u*(r+u) > threshold:
                discarded += 1
                continue
            l = 2000*C_LO*r*b//SCALE**3
            h = up(2000*(C_LO+1)*R*B, SCALE**3)
            v, V = lo[h], hi[l]
            cos_lower = max(-SCALE, SCALE-up(3*(R*R-SCALE*SCALE)*(SCALE*SCALE-b*b), 2*SCALE**3))
            mod_sq = SCALE*SCALE+v*v+2*cos_lower*(v if cos_lower >= 0 else V)
            require(2*b*(r+b)*mod_sq > threshold*SCALE*SCALE, ("zero", i, j))
            tested += 1
    require(discarded + tested == 230000, "complete rectangle cover")
    require(tested == 89194, "zero interval count")
    print("PASS  zero exclusion over 230000 rectangles,", tested,
          "requiring the second bound")


def main():
    check_algebra()
    check_spectra()
    check_contours()
    check_series()
    check_torus()
    check_near_critical_products()
    check_columns_and_fusion()
    check_basis()
    check_shifts()
    check_geometry()
    check_endpoint_bins()
    check_ring_law()
    check_local()
    check_theta()
    check_constants()
    check_integrals()
    check_zeros()
    print("PASS  All critical finite certificates")
    print("PASS  All finite checks")


if __name__ == "__main__":
    main()
