#!/usr/bin/env python3
"""Exact finite checks for hard hexagons. Python 3.8+, standard library only.

The two product identities in Section 13.3 use exact integer coefficients
through degree 432 for the ordered densities and their quantitative
consequences. The other tests are finite examples. The phase count,
critical uniqueness and the spectral estimates are proved analytically
in the accompanying paper.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd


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
    print("PASS  Homogeneous commutation, local derivative, five steps, fusion, rotated traces")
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
    print("PASS  Lower product parameter sigma = -9/10: 0 < z_c-z < 10^-6, both pressure intervals")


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


def vec_add(a, b):
    return a[0]+b[0], a[1]+b[1]


def vec_scale(k, v):
    return k*v[0], k*v[1]


def radius(v):
    return max(abs(v[0]), abs(v[1]), abs(v[0]+v[1]))


def edge(a, b):
    return frozenset((a, b))


def edges(vs):
    return {edge(x, y) for x in vs for y in around(x) if y in vs}


def components(mask, adj):
    while mask:
        frontier = mask & -mask
        group = 0
        while frontier:
            mask ^= frontier
            group |= frontier
            neighbors = 0
            for j in bits(frontier):
                neighbors |= adj[j]
            frontier = neighbors & mask
        yield group


def swap_test():
    # Compare each unordered pair of site bits with its full orientation
    # fiber, also when unequal exterior pins force some components.
    sites = sorted((i, j) for i in range(-2, 3) for j in range(-2, 3)
                   if radius((i, j)) <= 1)
    index = {x: 1 << j for j, x in enumerate(sites)}
    adj = [sum(index.get(y, 0) for y in around(x)) for x in sites]
    def nbr(x):
        a = 0
        for j in bits(x):
            a |= adj[j]
        return a
    legal = [x for x in range(1 << len(sites)) if not nbr(x) & x]
    outer = sorted(set().union(*(set(around(x)) for x in sites))-set(sites))
    blocked = {0}
    for mask in range(1 << len(outer)):
        occ = {outer[j] for j in bits(mask)}
        if not edges(occ):
            blocked.add(sum(index[v] for v in sites if occ.intersection(around(v))))
    count = free_count = forced_count = 0
    for a, b in product(sorted(blocked), repeat=2):
        pairs = [(x, y) for x, y in product(legal, repeat=2) if not (x & a or y & b)]
        possible = set(pairs)
        fibers = Counter((x ^ y, x & y) for x, y in pairs)
        for x, y in pairs:
            count += 1
            d = x ^ y
            exponent = pop(x)+pop(y)
            free = 0
            for group in components(d, adj):
                require(not nbr(group) & (x & y), "shared vacancy screen")
                require(not nbr(group) & (d ^ group), "component maximality")
                for i in bits(group):
                    other = y if x >> i & 1 else x
                    require(adj[i] & d == adj[i] & other, "bipartition")
                if group & (a | b):
                    forced_count += 1
                    require((x ^ group, y ^ group) not in possible, "forced orientation")
                else:
                    free_count += 1
                    free += 1
                    u, v = x ^ group, y ^ group
                    require((u, v) in possible and (u ^ group, v ^ group) == (x, y),
                            "involution")
                    require(pop(u)+pop(v) == exponent, "weight at every z")
            require(fibers[d, x & y] == 2**free, "conditional uniform product")
    require(free_count and forced_count, "both cases covered")
    print("PASS  %d paired fillings, %d free flips, %d forced components"
          % (count, free_count, forced_count))


def rotate(x, turns):
    for _ in range(turns % 6):
        x = -x[1], x[0]+x[1]
    return x


def hex_ring(r):
    return [rotate((x, r), k) for k in range(6) for x in range(0, -r, -1)]


def parity(run, offset):
    step = vec_add(run[offset+1], vec_scale(-1, run[offset]))
    a = vec_add(run[offset], rotate(step, 1))
    b = vec_add(a, step)
    require(vec_add(b, rotate(step, -1)) == run[offset+2], "detour endpoints")
    return run[:offset+1]+[a, b]+run[offset+2:]


def check_induced(paths, r):
    vertices = set().union(*(set(p) for p in paths))
    prescribed = {edge(a, b) for p in paths for a, b in zip(p, p[1:])}
    require(len(vertices) == 1+sum(len(p)-1 for p in paths), "tree size")
    require(len(prescribed) == len(vertices)-1 and edges(vertices) == prescribed,
            "no extra bonds")
    require({v for v in vertices if radius(v) >= r} ==
            {v for p in paths for v in (p[0], p[-1]) if radius(v) == r}, "interior")


def check_paths():
    r = 312
    inner = hex_ring(r-20)
    lookup = {v: i for i, v in enumerate(inner)}
    require(len(lookup) == 6*(r-20) and len(edges(set(inner))) == len(inner), "ring")
    # Walk the inner arc counterclockwise from the first run to the second.
    def run(k, i, step):
        return [rotate(vec_add((-i, r), vec_scale(j, step)), k) for j in range(21)]
    tests = 0
    for face, start, end in ([(0, 101+gap, 101) for gap in (2, 3, 4, 50, 109)]
                             + list(product(range(1, 6), (101, 156, 211), (101, 156, 211)))):
        left, right = run(0, start, (0, -1)), run(face, end, (1, -1))
        x, y = lookup[left[-1]], lookup[right[-1]]
        arc = (inner+inner)[x+1:y+(len(inner) if y < x else 0)]
        signs = set()
        for first, last in product((0, 1), repeat=2):
            a = parity(left, 9) if first else left
            b = parity(right, 9) if last else right
            path = a+arc+b[::-1]
            check_induced([path], r)
            signs.add((len(path)-1) % 2)
            tests += 1
        require(signs == {0, 1}, "both parities")
    for a, b in product((40, 45, 54), (40, 43, 52)):
        paths = [[(0, y) for y in range(21)],
                 [(-x, 0) for x in range(a)]+[(-a, y) for y in range(1, 21)],
                 [(0, 0)]+[(x, -1) for x in range(1, b+1)]+[(b, y) for y in range(21)]]
        signatures = set()
        for flips in product((0, 1), repeat=3):
            branches = [[vec_add(p, (-156, r-20)) for p in (parity(v, len(v)-11) if f else v)]
                        for v, f in zip(paths, flips)]
            require(all(radius(p[-1]) == r for p in branches), "three tails")
            check_induced(branches, r)
            signatures.add(tuple((len(p)-1) % 2 for p in branches))
            tests += 1
        require(len(signatures) == 8, "arbitrary three signs")
    print("PASS  %d induced paths and trees, including separation two" % tests)


class Q5(tuple):
    """a + b sqrt(5)."""
    def __new__(cls, a, b=0):
        if isinstance(a, Q5):
            return a
        return tuple.__new__(cls, (F(a), F(b)))

    def __add__(self, other):
        a, b = self
        c, d = Q5(other)
        return Q5(a+c, b+d)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self[0], -self[1])

    def __sub__(self, other):
        return self + (-Q5(other))

    def __rsub__(self, other):
        return Q5(other) + (-self)

    def __mul__(self, other):
        a, b = self
        c, d = Q5(other)
        return Q5(a*c+5*b*d, a*d+b*c)

    __rmul__ = __mul__

    def __truediv__(self, other):
        a, b = Q5(other)
        den = a*a-5*b*b
        return self*Q5(a/den, -b/den)

    def __pow__(self, n):
        if n < 0:
            return Q5(1)/(self**(-n))
        v = Q5(1)
        for _ in range(n):
            v = v*self
        return v

    def __bool__(self):
        return bool(self[0] or self[1])

    def positive(self):
        a, b = self
        if b == 0:
            return a > 0
        if b > 0:
            return a >= 0 or 5*b*b > a*a
        return a > 0 and a*a > 5*b*b


def check_density():
    s = Q5(0, 1)
    phi, rho = (1+s)/2, (5-s)/10
    z = phi**5
    require(z == (11+5*s)/2 and z**2 == 11*z+1, "critical point")
    require((1-3*rho).positive() and (6*rho**2).positive(), "perfect packing example")
    d, v = 2*rho*(1-rho), (1-rho)**2
    require(d == Q5(F(2, 5)) and v == (3+s)/10, "one-site identities")
    require((1-2*d).positive() and (2*v-1).positive(), "threshold inequalities")
    require(2*rho**2 != d**2 and (1-2*rho)**2 != v**2, "edge dependence")
    require(-2-4*(-phi/2)+6*((phi-1)/2) == 5*s*rho, "critical tangent")
    print("PASS  Critical tangent, single-site and nearest-neighbor probabilities in Q(sqrt(5))")


def cycle_tuples(n):
    return [x for x in product((0, 1), repeat=n)
            if all(not (x[i-1] and x[i]) for i in range(n))]


def dot(a, b):
    return [[sum(x*y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def transfer_test():
    # Two integer specializations allow marking each vertex asymmetrically.
    # No assertion of integrability for these generic face parameters.
    def tr(matrices):
        m = matrices[0]
        for t in matrices[1:]:
            m = dot(m, t)
        return sum(row[j] for j, row in enumerate(m))

    def weight(x, y, i, vertical):
        if any(a*b for a, b in zip(x, y)):
            return 0
        w = 1
        for j, (a, b) in enumerate(zip(x, y)):
            k = (j+1) % len(x)
            flip = (j if vertical else i) % 2
            r, s = (beta, alpha) if flip else (alpha, beta)
            v, h = (X, Y) if not flip else (Y, X)
            if not vertical:
                v = h = pr
            w *= v**a * h**b * r**(x[k]*b) * s**(a*y[k])
            row, col = (j, i) if vertical else (i, j)
            w *= (3 + row + 7*col + row*col)**a
        return w

    for X, Y, pr, alpha, beta in ((2, 8, 4, 3, 7), (25, 1, 5, 13, 2)):
        require(X*Y == pr**2, "telescoping vertex factors")
        for n, m in ((4, 3), (4, 5), (6, 4), (6, 7)):
            def side(vertical):
                cycle = cycle_tuples(n if vertical else m)
                return tr([[[weight(a, b, i, vertical) for b in cycle] for a in cycle]
                           for i in range(m if vertical else n)])
            require(side(True) == side(False), "marked rotated partition sum")
    print("PASS  8 marked rectangular tori, alternating orientations and vertex gauges")


def gate_test():
    # Conjugate the local generator by diag(phi^(particle count/2)) to stay in Q(sqrt(5)).
    phi = (Q5(1, 1))/2
    r = phi-1
    zero, one = Q5(0), Q5(1)

    def generator(a, b, c, d):
        if b != c:
            return zero
        if b:
            return phi
        return ((one, -one), (-r, r))[a][d]

    def gate(x, y, i, function):
        if x[:i]+x[i+1:] != y[:i]+y[i+1:]:
            return zero
        return function(x[i], x[(i+1) % len(x)], x[i-1], y[i])

    legal = cycle_tuples(6)
    identity = [[one if x == y else zero for y in legal] for x in legal]
    e, f = [[[gate(x, y, i, generator) for y in legal] for x in legal] for i in (0, 1)]
    for m, other in ((e, f), (f, e)):
        require(dot(m, m) == [[phi*t for t in row] for row in m], "loop weight")
        require(dot(dot(m, other), m) == m, "neighbor relation")
        involution = [[2*t-phi*diag for t, diag in zip(row, unit)]
                      for row, unit in zip(m, identity)]
        require(dot(involution, involution) ==
                [[phi**2*t for t in row] for row in identity], "odd gate square")

    # Generic orthogonal odd gate divided by 5. The derivative gate is
    # arbitrary on the seven allowed faces and can break every symmetry.
    def factor(i, a, b, c, d, mark):
        if (a or d) and (b or c):
            return 0
        if mark == i:
            return 1+8*a+4*b+2*c+d
        if i % 2 == 0:
            return int(a == d)
        if b or c:
            return -5 if b and c else 5
        return ((3, 4), (4, -3))[a][d]

    def row(a, d, mark):
        w = 1
        for i in range(len(a)):
            w *= factor(i, a[i], a[(i+1) % len(a)], d[i-1], d[i], mark)
        return w

    def op(i, mark):
        return [[factor(i, x[i], x[(i+1) % n], x[i-1], y[i], mark)
                 if x[:i]+x[i+1:] == y[:i]+y[i+1:] else 0 for y in legal]
                for x in legal]

    for n in (4, 6, 8):
        legal = cycle_tuples(n)
        base = [[row(x, y, None) for y in legal] for x in legal]
        adj = list(zip(*base))
        require(dot(base, adj) ==
                [[5**n*int(x == y) for y in legal] for x in legal], "row isometry")
        for i in range(n):
            derivative = [[row(x, y, i) for y in legal] for x in legal]
            local = op(i, i)
            j = i if i % 2 else (i-1) % n
            u = op(j, None)
            if i != j:
                local = dot(u, local)
            local = dot(local, list(zip(*u)))
            require(dot(derivative, adj) ==
                    [[5**(n-2)*t for t in line] for line in local],
                    "log derivative support and order")
    print("PASS  Temperley-Lieb algebra at n=6, marked local gate order at n=4,6,8")


def alternating_test():
    # Exact specializations of the sine formulas. w^40=1 with order 40.
    # Four times the parameter is an integer. The rows are conjugated
    # by diag(p^popcount), removing all square roots of phi.
    for prime in (241, 401):
        w = next(h for h in range(2, prime) if pow(h, 40, prime) == 1
                 and pow(h, 20, prime) != 1 and pow(h, 8, prime) != 1)
        def inv(t):
            require(t % prime != 0, "specialization denominator")
            return pow(t % prime, prime-2, prime)
        def sin(k):
            return (pow(w, k % 40, prime) - pow(w, -k % 40, prime)) % prime
        phi = sin(8)*inv(sin(4)) % prime
        require((phi**2-phi-1) % prime == 0, "sine ratio")
        z = phi**5 % prime
        def r(t):
            return -sin(t-8)*sin(t+8)*inv(phi*sin(t)**2) % prime
        def face(t, j):
            t += 10*(j % 2)
            prev = t+10
            d = inv(phi*sin(t)*sin(prev))
            a = -sin(t-8)*sin(prev+8)*d % prime
            b = -sin(t+8)*sin(prev-8)*d*z % prime
            return a, b, r(t+8), r(t-8), inv(r(t)-1)
        def mat(t):
            gates = [face(t, j) for j in range(n)]
            def entry(x, y):
                if any(a*b for a, b in zip(x, y)):
                    return 0
                m = 1
                for j, (vx, vy, da, db, b) in enumerate(gates):
                    h = (j+1) % n
                    m = m*b*vx**x[j]*vy**y[j]*da**(x[h]*y[j])*db**(y[h]*x[j]) % prime
                return m
            return [[entry(x, y) for y in legal] for x in legal]
        def mult(a, b):
            return [[t % prime for t in row] for row in dot(a, b)]
        for n in (4, 6, 8):
            legal = cycle_tuples(n)
            y = {t: mat(t) for t in range(1, 20, 2)}
            for t in y:
                right = [[(v+int(i == j)) % prime for j, v in enumerate(row)]
                         for i, row in enumerate(y[(t+10) % 20])]
                require(mult(y[(t-2) % 20], y[(t+2) % 20]) == right,
                        "staggered fusion and hat")
                require(mult(y[t], y[5]) == mult(y[5], y[t]), "staggered commutation")
                for i, x in enumerate(legal):
                    for j, a in enumerate(legal):
                        require((y[t][i][j]*z**sum(x)-y[20-t][j][i]*z**sum(a)) % prime == 0,
                                "transpose after undoing diagonal similarity")
    print("PASS  Alternating fusion, midpoint commutator and weighted transpose, 60 cases")


class Sixth(tuple):
    # a + b*p, p=exp(i*pi/3), p^2=p-1.
    def __new__(cls, a, b=0):
        if isinstance(a, cls):
            return a
        return tuple.__new__(cls, (F(a), F(b)))

    def __add__(self, other):
        c, d = Sixth(other)
        return Sixth(self[0]+c, self[1]+d)

    __radd__ = __add__

    def __neg__(self):
        return Sixth(-self[0], -self[1])

    def __sub__(self, other):
        return self+(-Sixth(other))

    def __rsub__(self, other):
        return Sixth(other)+(-self)

    def __mul__(self, other):
        a, b = self
        c, d = Sixth(other)
        return Sixth(a*c-b*d, a*d+b*c+b*d)

    __rmul__ = __mul__


def contour_test():
    # Coefficient pairs below refer to pi^2 and (log phi)^2.
    def lin(*terms):
        return tuple(sum(F(m)*v[k] for m, v in terms) for k in (0, 1))
    pos = (F(1, 10), -1)
    neg = (F(-1, 15), F(1, 2))
    large = (F(-1, 10), -1)
    square = (F(1, 6)-pos[0], -2-pos[1])
    require(lin((1, pos), (1, neg)) == lin((F(1, 2), square)), "duplication")
    require(lin((1, neg), (1, square)) == (0, F(-1, 2)), "fractional argument")
    require(lin((1, large), (1, neg)) == (F(-1, 6), F(-1, 2)), "inversion")
    require(lin((-1, neg), (F(1, 2), (0, 1))) == (F(1, 15), 0), "profile integral")
    left = [lin((-2, d), (-2, (0, 1))) for d in (large, pos)]
    require(left == [(F(1, 5), 0), (F(-1, 5), 0)], "two small endpoints modulo 2 pi^2")

    p = Sixth(0, 1)
    q = 1-p
    require(p*q == Sixth(1) and (p-q)*(p-q) == Sixth(-3), "sixth roots")
    # In the upward integral use s+i*t and X=exp(s). Divide the logs
    # by i*pi, with X in units i*pi and C in units (i*pi)^2.
    for angle in (F(0), F(2, 3), F(-2, 3)):
        for c in (0, 1):
            # A(t) = X*e^it + angle + c/X*e^-it, and opposite angle.
            # Integrals of nonconstant Fourier modes are elementary.
            # The zero frequency carries a separate factor i*pi/3.
            polynomial = Counter()
            for sign in (1, -1):
                for j, v in ((1, 1), (0, sign*angle), (-1, c)):
                    for k, z in ((1, 1), (0, -sign*angle), (-1, c)):
                        shift = {1:p, 0:Sixth(1), -1:q}[k]
                        h = j+k
                        coeff = v*z
                        if h:
                            low = {1:q, 2:q*q, -1:p, -2:p*p}[h]
                            polynomial[h] += shift*F(coeff*k, h)*(1-low)
                        else:
                            polynomial["length"] += shift*(coeff*k)
                        # Products with the negative shift and minus
                        # half the unshifted square from Li_2 inversion.
                        polynomial[h] += {1:q, 0:Sixth(1), -1:p}[k]*coeff
                        polynomial[h] -= Sixth(F(v*z*(-1 if k == 0 else 1), 2))
            require(all(polynomial[h] == Sixth(0) for h in (-2, -1, 1, 2)),
                    "nonconstant modes cancel")
            require(polynomial[0] == Sixth(-3*angle**2), "endpoint angle term")
            require(polynomial["length"] == (p-q)*(2*c), "first correction factor")
    allowed = {}
    for a in (F(0), F(2, 3), F(-2, 3)):
        for j, (x, _) in enumerate(left):
            # 2*pi/sqrt(3) times C0 in units of pi^2 is 2/15.
            val = (F(1, 3)+3*a*a-x)*F(15, 2)
            require(val.denominator == 1, "quantization grid")
            allowed[a, j] = int(val) % 15
    for a in (F(0), F(2, 3), F(-2, 3)):
        require([allowed[a, j] for j in range(2)] == ([1, 4] if a == 0 else [11, 14]),
                "endpoint residues")
        # Largest possible sum below the two equal ground corrections.
        choices = [((allowed[a, j]-2) % 15)-13 for j in range(2)]
        require(max(x+y for x in choices for y in choices if x+y < 2) <= -2,
                "second line separation")
    print("PASS  Dilogarithm coefficients, contour cancellations and residue grid")


def contact_test():
    def color(p):
        return (p[0]-p[1]) % 3

    def length_squared(p):
        x, y = p
        return x*x+x*y+y*y

    for h in (1, -1):
        t = {(0, 0), (h, 0), (0, h)}
        require(len(set(map(color, t))) == 3, "three contact labels")
        ports = Counter()
        for b in DIRECTIONS:
            shared = t.intersection(vec_add(a, b) for a in t)
            require(len(shared) == 1, "unique contact")
            ports[next(iter(shared))] += 1
        for a in t:
            options = [vec_add(a, vec_scale(-1, b)) for b in t if a != b]
            require(ports[a] == 2 and len(edges(set(options))) == 1, "adjacent choices")

    origin = (0, 0)
    nbr = list(DIRECTIONS)
    triangles = [frozenset([origin, u, v]) for i, u in enumerate(nbr)
                 for v in nbr[:i] if edge(u, v) in edges({u, v})]
    require(len(triangles) == 6, "triangle star")
    for tri in triangles:
        require(sum(len(tri & other) == 2 for other in triangles) == 2, "dual cycle")
    for x, y in product(range(-2, 3), repeat=2):
        p = (x, y)
        if radius(p) != 2:
            continue
        val = length_squared(p)
        require((val == 3 and not color(p)) or (val == 4 and color(p)),
                "same-layer displacements")
        star = [frozenset(vec_add(a, p) for a in tri) for tri in triangles]
        touches = sum(len(a & b) == 2 for a in triangles for b in star)
        require(touches == (1 if val == 3 else 0), "dual contact distance")
    for m in range(1, 11):
        counts = Counter(t.count(0) for t in product(range(3), repeat=m)
                         if all(x != y for x, y in zip(t[1:], t)))
        coeff = 1
        for j in range(m+1):
            require(counts[j] <= coeff*2**(j+1), "alternating run count")
            coeff = coeff*(m-j)//(j+1)
    print("PASS  Color domains, trimer contacts and sparse-label word counts")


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
    check_density()
    swap_test()
    check_paths()
    transfer_test()
    gate_test()
    alternating_test()
    contour_test()
    contact_test()
    print("PASS  All finite checks completed")

if __name__ == "__main__":
    main()
