"""Exact finite checks for universal quadratic forms and signed atoms.

Run with Python 3.10 or newer. No third-party modules or external data.
"""

import sys

if not __debug__:
    print("GUARD: assertions disabled", file=sys.stderr)
    sys.exit(1)

from fractions import Fraction
from functools import cmp_to_key
from itertools import combinations, product
from math import comb, isqrt, prod


# Polynomial coefficients in ascending order, discriminant, trace-square
# cutoff, index of the test ideal. Only J10 uses J other than the full ring.
FIELDS = {
    "Q3": ((-3, 0, 1), 12, 100, 1),
    "Q5": ((-1, -1, 1), 5, 100, 1),
    "Q10": ((-10, 0, 1), 40, 200, 1),
    "J10": ((-10, 0, 1), 40, 200, 2),
    "C229": ((-1, -4, 0, 1), 229, 80, 1),
    "R7": ((-1, -2, 1, 1), 49, 80, 1),
    "S1": ((-1, -4, -1, 1), 169, 80, 1),
    "S4": ((-1, -7, -4, 1), 1369, 140, 1),
    "R16": ((2, 0, -4, 0, 1), 2048, 48, 1),
    "R24": ((1, 0, -4, 0, 1), 2304, 48, 1),
}

# Nonzero points, orthants, atoms, positive atoms, selected mixed witnesses,
# largest selected Tr(gamma^2), largest norm of (gamma) times the different.
FIELD_COUNTS = {
    "Q3": (90, 4, 16, 3, 14, "2/3", 3),
    "Q5": (140, 4, 18, 5, 14, "7/5", 1),
    "Q10": (102, 4, 24, 5, 24, "89/20", 10),
    "J10": (48, 4, 16, 3, 14, "7/10", 10),
    "C229": (200, 8, 84, 10, 84, "451/229", 28),
    "R7": (424, 8, 110, 13, 100, "2", 7),
    "S1": (238, 8, 92, 13, 84, "34/13", 25),
    "S4": (186, 8, 92, 7, 82, "110/37", 47),
    "R16": (274, 16, 208, 7, 208, "3/2", 124),
    "R24": (256, 16, 202, 9, 202, "1", 71),
}
EXPECTED = {
    "FIELDS": (10, 1958, 862, 75, 826),
    "ORBITS": ((532, (2, 4, 4, 2)), (7170, (6, 6, 6, 6)),
               (3592, (4, 4, 4, 4)), (12, 40)),
    "BOX": (3400, 58, 56, 10),
    "DIVISORS": (4318, 459, 15029),
    "MIDPOINT": (1380, 89200, 26, 2),
    "RUNS": (512, 131328, 20108),
    "DIGITS": (32, 2918, 638),
    "TRIANGLE": (47904, 6528, 6304, 512),
}


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(k, a):
    return tuple(k * x for x in a)


def sub(a, b):
    return add(a, scale(-1, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def transpose(rows):
    return tuple(zip(*rows, strict=True))


def apply(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def minor(matrix, i, j):
    return tuple(row[:j] + row[j+1:] for k, row in enumerate(matrix) if i != k)


def det(matrix):
    if not matrix:
        return 1
    if len(matrix) == 2:
        (a, b), (c, d) = matrix
        return a*d - b*c
    return sum((-1)**j * a * det(minor(matrix, 0, j))
               for j, a in enumerate(matrix[0]) if a)


def adjugate(matrix):
    n = len(matrix)
    return tuple(tuple((-1)**(i+j) * det(minor(matrix, j, i)) for j in range(n))
                 for i in range(n))


def divide(a, q):
    assert q > 0 and all(x % q == 0 for x in a), (a, q)
    return tuple(x // q for x in a)


def evaluate(coefficients, x):
    value = 0
    for c in reversed(coefficients):
        value = value*x + c
    return value


def isolate(poly):
    """One disjoint sign-changing interval for each real root."""
    mesh = [Fraction(i, 4) for i in range(-40, 41)]
    roots = []
    for lo, hi in zip(mesh, mesh[1:]):
        left = evaluate(poly, lo)
        if left * evaluate(poly, hi) >= 0:
            continue
        for _ in range(50):
            mid = (lo + hi) * Fraction(1, 2)
            if left * evaluate(poly, mid) < 0:
                hi = mid
            else:
                lo = mid
        assert evaluate(poly, lo) * evaluate(poly, hi) < 0
        roots.append((lo, hi))
    assert len(roots) == len(poly) - 1
    return roots


def signature(a, intervals):
    signs = []
    for lo, hi in intervals:
        low = high = 0
        for c in reversed(a):
            ends = (lo*low, hi*low, lo*high, hi*high)
            low, high = min(ends) + c, max(ends) + c
        assert low > 0 or high < 0
        signs.append(1 if low > 0 else -1)
    return tuple(signs)


class PowerBasis:
    """Arithmetic in Z[X]/(f), using columns for multiplication maps."""

    def __init__(self, poly):
        assert poly[-1] == 1
        self.poly = poly
        n = self.n = len(poly) - 1
        self.basis = tuple(tuple(int(i == j) for i in range(n)) for j in range(n))
        self.derivative = tuple((i+1)*c for i, c in enumerate(poly[1:]))
        self.tr = tuple(sum(row[i] for i, row in enumerate(self.matrix(a)))
                        for a in self.basis)

    def mul(self, x, y):
        n = self.n
        z = [0] * (2*n - 1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                z[i+j] += a*b
        for i in reversed(range(n - 1)):
            for j in range(n):
                z[i+j] -= z[i+n] * self.poly[j]
        return tuple(z[:n])

    def matrix(self, a):
        return transpose([self.mul(a, e) for e in self.basis])

    def pair(self, a, b):
        return dot(self.tr, self.mul(a, b))


def check_field(poly, disc, cutoff, h, divisors):
    ring = PowerBasis(poly)
    n, basis = ring.n, ring.basis
    roots = isolate(poly)
    mul = ring.mul
    assert h == 1 or (poly, h) == ((-10, 0, 1), 2)
    # J10 has J^2 = (2). In both cases J^{-1} = J/h.
    ideal = (scale(h, basis[0]),) + basis[1:]
    gram = tuple(tuple(ring.pair(x, y) for y in ideal) for x in ideal)
    den = det(gram)
    dual = adjugate(gram)
    assert den == disc*h*h and abs(det(ring.matrix(ring.derivative))) == disc

    # Cauchy-Schwarz for the coordinate functionals bounds all coefficients.
    bounds = [isqrt(cutoff * dual[i][i] // den) for i in range(n)]
    points, orthants = {}, {}
    for v in product(*(range(-b, b+1) for b in bounds)):
        if any(v) and dot(v, apply(gram, v)) <= cutoff:
            x = apply(transpose(ideal), v)
            signs = signature(x, roots)
            points[x] = signs
            orthants.setdefault(signs, []).append(x)
    assert len(orthants) == 2**n
    # Each same-orthant summand has strictly smaller trace-square.
    atoms = [x for x, s in points.items()
             if all(points.get(sub(x, y)) != s for y in orthants[s])]

    # Store den*delta, so both the dual equations and comparisons are integral.
    pool = []
    for v in product(range(-2, 3), repeat=n):
        if any(v) and next(z for z in v if z) > 0:
            d = apply(transpose(ideal), apply(dual, v))
            assert tuple(ring.pair(x, d) for x in ideal) == scale(den, v)
            pool.append(d)

    mixed = positive = largest = worst = 0
    for alpha in atoms:
        chosen = None
        for d in pool:
            g = mul(alpha, d)
            length = ring.pair(g, g)
            if chosen is None or length < chosen[0]:
                chosen = (length, d, g)
            if length <= den**2:
                break
        length, d, g = chosen
        assert 0 < length <= (den*n*2**n)**2
        worst = max(worst, length)
        mixed += len(set(signature(d, roots))) == 2
        positive += min(points[alpha]) == 1

        # L = (alpha)/J, C = (delta) J (f'), I = (gamma f').
        left = [divide(mul(alpha, y), h) for y in ideal]
        right = [divide(mul(mul(ring.derivative, d), y), den) for y in ideal]
        generator = divide(mul(g, ring.derivative), den)
        principal = ring.matrix(generator)
        norm = abs(det(principal))
        index = abs(det(left))
        assert index*h == abs(det(ring.matrix(alpha)))
        assert norm == index * abs(det(right))
        assert norm * den**n == disc * abs(det(ring.matrix(g)))
        assert 0 < norm <= disc * (n*2**n)**n
        largest = max(largest, norm)
        adj = adjugate(transpose(left))

        def belongs(y):
            return all(x % index == 0 for x in apply(adj, y))

        assert all(belongs(mul(generator, e)) for e in basis)
        # The basis products lie in I. The index identity above proves
        # equality of the two ideals once this containment is checked.
        adj_principal = adjugate(principal)
        for x, y in product(left, right):
            divide(apply(adj_principal, mul(x, y)), norm)
        # Equal indices and containment give the same L. Share buckets
        # between Q10 and J10, then test the unit quotient for each collision.
        bucket = divisors.setdefault((poly, index), [])
        for old_h, old, old_left in bucket:
            if all(belongs(y) for y in old_left):
                assert old_h == h
                old_matrix = ring.matrix(old)
                old_det = det(old_matrix)
                unit = divide(apply(adjugate(old_matrix), alpha), abs(old_det))
                if old_det < 0:
                    unit = scale(-1, unit)
                assert mul(old, unit) == alpha and abs(det(ring.matrix(unit))) == 1
        bucket.append((h, alpha, left))
    return (len(points), len(orthants), len(atoms), positive, mixed,
            str(Fraction(worst, den**2)), largest)


def fields():
    buckets = {}
    rows = {name: check_field(*data, buckets) for name, data in FIELDS.items()}
    assert rows == FIELD_COUNTS, rows
    return (len(rows), *(sum(row[j] for row in rows.values()) for j in (0, 2, 3, 4)))


def reduced_orbits(d, h, r):
    """O = Z[sqrt(d)], J = (h,sqrt(d)), epsilon = r + sqrt(d)."""
    assert (d, h, r) in ((3, 1, 2), (10, 1, 3), (10, 2, 3))
    # For a unit 1 < u < epsilon, its conjugate has magnitude < 1.
    # Then 0 < y < (epsilon+1)/(2 sqrt(d)) < 2 in u=x+y sqrt(d).
    assert (r+1)**2 < 9*d
    assert [x for x in range(1, r+2) if abs(x*x - d) == 1] == [r]
    R, Q = r*r + d, 2*r
    assert R*R - d*Q*Q == 1 and h*h <= d

    def sign(x, y):
        # Only (0,0) gives equal squares.
        z = x if x*x > d*y*y else y
        return (z > 0) - (z < 0)

    def compare(u, v):
        return sign(*sub(u, v))

    def times_square(x):
        return (R*x[0] + d*Q*x[1], R*x[1] + Q*x[0])

    # The elements +/-h and +/-sqrt(d) meet all orthants. After reducing
    # the ratio, both magnitudes are <= epsilon^2 sqrt(d) < 2R sqrt(d)
    # and one is <= sqrt(d). Thus the cutoff contains every reduced atom.
    cutoff = d * (1 + 4*R*R)
    amax, bmax = isqrt(cutoff // 2), isqrt(cutoff // (2*d))
    tracks = {}
    for a in range(-amax, amax+1):
        if a % h:
            continue
        for b in range(-bmax, bmax+1):
            if not 0 < 2*(a*a + d*b*b) <= cutoff:
                continue
            s, t = sign(a, b), sign(a, -b)
            pair = ((s*a, s*b), (t*a, -t*b))
            tracks.setdefault((s, t), []).append(pair)
    assert len(tracks) == 4
    counts = []
    for orthant in sorted(tracks):
        points = tracks[orthant]
        points.sort(key=cmp_to_key(lambda u, v: compare(u[0], v[0])))
        # Keep the strict lower records in the second absolute embedding.
        # Do this before restricting the ratio, so all decomposers are seen.
        best, count = None, 0
        for x, y in points:
            if best is not None and compare(y, best) >= 0:
                continue
            best = y
            if compare(times_square(x), y) >= 0 and compare(x, times_square(y)) < 0:
                count += 1
        assert count > 0
        counts.append(count)
    return sum(map(len, tracks.values())), tuple(counts)


def orbits():
    # Minkowski class bound sqrt(D)/2. At d=10 the unique prime over
    # 2 is nonprincipal (norm obstruction mod 5), J^2=(2), and the two
    # primes over 3 pair with J in (2 +/- sqrt(10)), of norm 6.
    assert (isqrt(12)//2, isqrt(40)//2) == (1, 3)
    assert not {x*x % 5 for x in range(5)} & {2, -2 % 5}
    assert [x for x in range(2) if (x*x-10) % 2 == 0] == [0]
    assert [x for x in range(3) if (x*x-10) % 3 == 0] == [1, 2]
    assert 2**2 - 10 == -6 and 10 - 2*4 == 2
    q3, q10, j10 = (reduced_orbits(*case) for case in
                    ((3, 1, 2), (10, 1, 3), (10, 2, 3)))
    # t=2,4 respectively. The two signature cosets at d=3 are
    # represented by ++ and +-. At d=10 each class has full signatures.
    totals = (sum(q3[1]), sum(q10[1]) + sum(j10[1]))
    assert totals == (2*(q3[1][2] + q3[1][3]), 4*(q10[1][3] + j10[1][3]))
    return q3, q10, j10, totals


def totally_positive(d, a, b):
    return a > 0 and a*a > d*b*b


def positive_points(d, cap):
    return [(a, b) for a in range(1, cap+1) for b in range(-a, a+1)
            if totally_positive(d, a, b)]


def box():
    # Positive quadratic atoms in a different truncation, 1 <= a <= 32.
    inspected = atoms = mixed = largest = 0
    for d in (2, 3, 6, 7, 10, 11, 14, 15):
        points = positive_points(d, 32)
        inspected += len(points)
        for a, b in points:
            if any(totally_positive(d, a-x, b-y) for x, y in points if x < a):
                continue
            atoms += 1
            assert 0 < a*a - d*b*b <= 4*d
            witnesses = []
            for c, h in product(range(40), range(-144, 145)):
                if c == h == 0:
                    continue
                # delta=(c+h/sqrt(d))/2 and gamma=(r+t/sqrt(d))/2.
                r, t = a*c + b*h, a*h + d*b*c
                if abs(r) > 16 or t*t > d*(16-abs(r))**2:
                    continue
                assert abs(d*r*r-t*t) == (a*a-d*b*b)*abs(d*c*c-h*h)
                witnesses.append((abs(d*r*r-t*t), c, h))
            assert witnesses
            size, c, h = min(witnesses)
            mixed += d*c*c < h*h
            largest = max(largest, size)
    return inspected, atoms, mixed, largest


def divisors():
    # Ramification indices with maximal possible sum, then prime powers.
    extensions = powers = encoded = 0
    for r in range(2, 9):
        for k in range(1, r+1):
            for cuts in combinations(range(1, r), k-1):
                ends = (0,) + cuts + (r,)
                exps = [j-i for i, j in zip(ends, ends[1:])]
                for n in range(17):
                    assert prod(1+a*n for a in exps) <= (n+1)**r
                    extensions += 1
    for j in range(1, 10):
        for length in range(51):
            assert (length+1)**j <= comb(length + (1 << j) - 1, length)
            powers += 1
            if j <= 5 and length <= 5:
                packets = set()
                for vector in product(range(length+1), repeat=j):
                    masks = sorted(sum(1 << i for i, x in enumerate(vector) if x >= h)
                                   for h in range(1, length+1))
                    recovered = tuple(sum((b >> i) & 1 for b in masks) for i in range(j))
                    assert recovered == vector
                    packets.add(tuple(masks))
                assert len(packets) == (length+1)**j
                encoded += len(packets)
    return extensions, powers, encoded


def midpoint():
    # Lexicographically minimize (-length, cost, sequence). The first
    # coordinate strictly decreases in every nontrivial subtraction.
    choices = cases = longest = support = 0
    squares = {sum(x*x for x in v): v for v in product(range(6), repeat=4)}
    for d in (2, 3, 7, 11):
        opt = {(0, 0): (0, 0, ())}
        points = positive_points(d, 26)
        for z in points:
            options = []
            for v in points:
                rest = sub(z, v)
                if rest in opt:
                    a, b = v
                    k, w, seq = opt[rest]
                    options.append((k-1, w+2*(a*a+d*b*b), seq+(v,)))
            choices += len(options)
            k, w, seq = opt[z] = min(options)
            assert tuple(map(sum, zip(*seq))) == z
            assert len({(x % 2, y % 2) for x, y in seq}) == len(set(seq)) <= 4
            assert all(opt[v][0] == -1 for v in seq)
            represented = (0, 0)
            for v in set(seq):
                for x in squares[seq.count(v)]:
                    represented = add(represented, scale(x*x, v))
            assert represented == z
            longest = max(longest, -k)
            support = max(support, len(set(seq)))
            cases += 1
    return cases, choices, longest, support


def runs():
    covered = entries = 0
    for length in range(1, 513):
        last = (length-1) // 2
        h = isqrt(last) + 1
        base = set(range(min(last+1, h))) | set(range(0, last+1, h))
        indices = base | {last-j for j in base}
        # There are two separate copies, including for the pair (0,0).
        sums = {a+b for a in indices for b in indices}
        assert sums == set(range(2*last + 1))
        if length % 2 == 0:
            sums.add(length-1)
        assert sums == set(range(length))
        covered += len(sums)
        entries += len(indices)
    return 512, covered, entries


def digit_lists(m):
    h = isqrt(m) + 1
    q, r = set(), set()
    for i in range(-m, m+1):
        x, y = divmod(abs(i), h)
        sign = -1 if i < 0 else 1
        p, t = sign*x*h, sign*y
        assert p+t == i and max(abs(p), abs(t)) <= m
        q.add(p)
        r.add(t)
    assert max(len(q), len(r)) <= 2*h
    return q, r


def digits():
    # Integral centers A and radius 1/16 in Z[sqrt(d)]. Here the two
    # basis directions are orthogonal. Test the full coefficient box.
    cases = values = positions = 0
    for d, a in product((2, 3, 7, 10), (1, 15, 16, 31, 32, 63, 128, 257)):
        m, n = a // 16, isqrt(a*a // (16**2*d))
        q1, r1 = digit_lists(m)
        q2, r2 = digit_lists(n)
        left, right = list(product(q1, q2)), list(product(r1, r2))
        for x, y in left + right:
            assert 4*abs(x) <= a and 16*d*y*y <= (a-4*abs(x))**2
            assert totally_positive(d, a+2*x, 2*y)
        sums = {add(p, q) for p in left for q in right}
        assert all((x, y) in sums for x in range(-m, m+1) for y in range(-n, n+1))
        cases += 1
        values += (2*m+1)*(2*n+1)
        positions += len(left) + len(right)
    return cases, values, positions


def positive3(matrix):
    (a, b, _), (_, d, _), _ = matrix
    return a > 0 and a*d > b*b and det(matrix) > 0


def triangle(mutate):
    count = positions = maximum = 0
    root_counts = {}
    # The arithmetic takes place in the polynomial order. No assumption
    # of maximality for the whole range is used in this finite test.
    for a in range(1, 65):
        ring = PowerBasis((-1, -a-3, -a, 1))
        one, rho, rho2 = ring.basis
        assert ring.tr == (3, a, a*a + 2*a + 6)

        def moment(functional, coefficient=one):
            # Congruent over R to the diagonal matrix of embedding weights.
            return tuple(tuple(dot(functional, ring.mul(coefficient, ring.mul(x, y)))
                               for x in ring.basis) for y in ring.basis)

        trace_one = (1, 0, 1)
        assert det(moment(ring.tr)) == (a*a + 3*a + 9)**2
        assert positive3(moment(ring.tr, (1, 1, 1)))
        weighted = moment(trace_one)
        assert weighted == ((1, 0, 1), (0, 1, a+1), (1, a+1, a*a+2*a+3))
        assert positive3(weighted) and det(weighted) == 1
        extra = (-1, -a-1, 1)
        entries = {one, rho2, ring.mul(extra, extra)}
        assert len(entries) == 3
        assert all(dot(trace_one, x) == 1 and abs(det(ring.matrix(x))) == 1
                   for x in entries)

        const = sub(rho2, rho)
        direction = (-1, -a-2, 1)
        vertices = (add(const, scale(a, direction)), sub(const, scale(a, rho)), const)
        doubled = {}
        for i, vi in enumerate(vertices):
            for j, vj in enumerate(vertices):
                if i == j:
                    continue
                step = divide(sub(vj, vi), a)
                for t in range(a//2+1):
                    w = add(vi, scale(2*t, step))
                    assert positive3(moment(ring.tr, w))
                    assert all(x % 2 == 0 for x in sub(w, vi))
                    doubled[i, j, t] = w
                    positions += 1
        if mutate and a == 7:
            key = (2, 0, 1)
            doubled[key] = add(doubled[key], scale(2, one))

        # Start from the original (v,w) inequalities, independently of
        # the vertex parametrization. Compare twice the root value.
        for v in range(a+1):
            for w in range(v*(a+2)+1, (v+1)*(a+1)+1):
                y = w - v*(a+2) - 1
                coords = (v, y, a-v-y)
                i = max(range(3), key=coords.__getitem__)
                j, k = [l for l in range(3) if l != i]
                assert 0 <= min(coords) and max(coords[j], coords[k]) <= a//2
                out = add(doubled[i, j, coords[j]], doubled[i, k, coords[k]])
                target = (-v, -w, v+1)
                assert out == scale(2, target), (
                    "root value differs from Shanks target", a, coords, out, scale(2, target))
                assert dot(trace_one, target) == 1 and target not in entries
                entries.add(target)
                count += 1
        root_counts[a] = 2*len(entries)
        assert root_counts[a] == a*a + 3*a + 8
        if a >= 21:
            assert root_counts[a] > 15*30
        rank = 32*(3*(2*(a//2+1)-1) + 2)
        assert rank <= 32*(3*(a+1) + 2)
        maximum = max(maximum, rank)
    return count, positions, maximum, root_counts[21]


def main():
    if sys.argv[1:] not in ([], ["--mutate"]):
        print("usage: python verify_certificates.py [--mutate]", file=sys.stderr)
        return 2
    results = {
        "FIELDS": fields(),
        "ORBITS": orbits(),
        "BOX": box(),
        "DIVISORS": divisors(),
        "MIDPOINT": midpoint(),
        "RUNS": runs(),
        "DIGITS": digits(),
        "TRIANGLE": triangle(sys.argv[1:] == ["--mutate"]),
    }
    assert results == EXPECTED, (results, EXPECTED)
    for name, values in results.items():
        print(name, values)
        if name == "FIELDS":
            for label, counts in FIELD_COUNTS.items():
                print(" ", label, counts)
    return 0


if __name__ == "__main__":
    sys.exit(main())
