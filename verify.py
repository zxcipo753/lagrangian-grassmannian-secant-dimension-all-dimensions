#!/usr/bin/env python3
"""Secant Dimensions of Complex Lagrangian Grassmannians.

Reproduce the rank certificates and the arithmetic in Sections 6-8 with
python3 -I -B -W error verify.py.

All matrices are constructed here. There are no network calls, file inputs,
floating-point calculations, optional dependencies or cached certificates.

Related constructions (records of 30 December 2026)
  Secants of Chow varieties of split forms and the quadratic exception
  https://doi.org/10.5281/zenodo.25801263 (https://zenodo.org/records/25801264)
  Secant Dimensions of Complex Spinor Varieties
  https://doi.org/10.5281/zenodo.25804035 (https://zenodo.org/records/25804036)
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb
from random import Random
from typing import NamedTuple


def dim(n, d):
    if not 0 <= d <= n:
        return 0
    return comb(2*n, d) - (comb(2*n, d-2) if d >= 2 else 0)


def N(n):
    return dim(n, n)


def s(n):
    return 1 + n*(n+1)//2


def t(n, d):
    return s(d) + 2*d*(n-d)


def critical(n):
    return sorted({N(n)//s(n), (N(n)+s(n)-1)//s(n)})


# Signed sparse exterior calculus. Vector labels 2i,2i+1 are e_i,f_i
# in zero-based indexing. A column is a dict {exterior mask: coefficient}.
def size(a):
    return bin(a).count('1')


def add(a, b, factor=1):
    c = a.copy()
    for mask, x in b.items():
        c[mask] = c.get(mask, 0) + factor*x
        if not c[mask]:
            del c[mask]
    return c


def wedge(a, b):
    c = {}
    for x, u in a.items():
        for y, v in b.items():
            if x & y:
                continue
            parity = 0
            bits = x
            while bits:
                low = bits & -bits
                parity ^= size(y & (low-1)) % 2
                bits -= low
            c[x | y] = c.get(x | y, 0) + (-1 if parity else 1)*u*v
    return {i: z for i, z in c.items() if z}


def vec(i, sign=1):
    return {1 << i: sign}


def blade(frame):
    out = {0: 1}
    for col in frame:
        out = wedge(out, col)
    return out


def contract(a):
    # Both members of a pair are consecutive in the exterior ordering.
    out = {}
    for m, x in a.items():
        for i in range(0, m.bit_length(), 2):
            if (m >> i) & 3 == 3:
                k = m ^ (3 << i)
                out[k] = out.get(k, 0) + x
    return {i: z for i, z in out.items() if z}


def project(a, n, code):
    shift = 2*(n-1)
    mask = (1 << shift)-1
    return {i & mask: z for i, z in a.items() if i >> shift == code}


def rank101(cols):
    piv = {}
    for col in cols:
        w = {i: v % 101 for i, v in col.items() if v % 101}
        while w:
            i = max(w)
            if i not in piv:
                a = pow(w[i], -1, 101)
                piv[i] = {j: v*a % 101 for j, v in w.items()}
                break
            a = w[i]
            for j, v in piv[i].items():
                x = (w.get(j, 0)-v*a) % 101
                if x:
                    w[j] = x
                else:
                    w.pop(j, None)
    return len(piv)


def tangents(frame, dual, extra=()):
    # Coordinate chart at an ordered isotropic frame with dual partners.
    d = len(frame)
    def replaced(i, w):
        f = list(frame)
        f[i] = w
        return blade(f)
    cols = [blade(frame)]
    for i in range(d):
        cols.append(replaced(i, dual[i]))
        for j in range(i):
            cols.append(add(replaced(i, dual[j]), replaced(j, dual[i])))
        for w in extra:
            cols.append(replaced(i, w))
    assert all(c and not contract(c) for c in cols)
    return cols


def coordinate(n, center=()):
    return ([vec(2*i + int(i in center)) for i in range(n)],
            [vec(2*i, -1) if i in center else vec(2*i+1) for i in range(n)])


def graph(matrix):
    n = len(matrix)
    assert all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(n))
    frame, dual = coordinate(n)
    for i in range(n):
        for j in range(n):
            frame[i] = add(frame[i], dual[j], matrix[i][j])
    return tangents(frame, dual)


def determinant(rows):
    """Fraction-free elimination, with exact divisibility tested at each step."""
    a = [list(r) for r in rows]
    n = len(a)
    assert n and all(len(r) == n for r in a)
    previous = sign = 1
    for i in range(n-1):
        pivot = next(j for j in range(i, n) if a[j][i])
        if pivot != i:
            a[pivot], a[i] = a[i], a[pivot]
            sign = -sign
        for j in range(i+1, n):
            for l in range(i+1, n):
                num = a[i][i]*a[j][l] - a[j][i]*a[i][l]
                a[j][l], remainder = divmod(num, previous)
                assert remainder == 0
        previous = a[i][i]
    return sign*a[-1][-1]


def fourth_minor(cols):
    # E,F: all columns. I: all ten derivatives. Diagonal graph:
    # derivatives in diagonal entries 1 and 2 and all six mixed entries.
    columns = cols[:22]+cols[23:33]+[cols[33+i] for i in (1, 2, 3, 5, 6, 8, 9, 10)]
    rows = [min(c) for c in cols[:22]]
    for I in combinations(range(4), 2):
        rows.append(sum(1 << (2*i+int(i in I)) for i in range(4)))
    for i, j in combinations(range(4), 2):
        for k in range(4):
            if k not in (i, j):
                l = 6-i-j-k
                rows.append((3 << (2*i)) | (1 << (2*k+1)) | (1 << (2*l)))
    assert len(columns) == len(rows) == len(set(rows)) == 40
    a = [[c.get(i, 0) for c in columns] for i in rows]
    assert rows == [
        85, 86, 89, 83, 101, 71, 77, 149, 23, 29, 53,
        170, 169, 166, 163, 154, 139, 142, 106, 43, 46, 58,
        90, 102, 150, 105, 153, 165,
        99, 147, 75, 135, 27, 39, 78, 141, 30, 45, 54, 57]
    assert determinant(a) == -96

    # Check the signed block decomposition in Section 2 independently
    # of the elimination on the full minor.
    perm = [1, 2, 4, 7, 11, 12, 3, 13, 5, 14, 8, 16, 6, 15, 9, 17, 10, 18]
    assert sorted(perm) == list(range(1, 19))
    assert sum(i > j for i, j in combinations(perm, 2)) == 33
    assert determinant([row[:22] for row in a[:22]]) == 1
    assert all(not any(row[:22]) for row in a[22:])
    tail = [[row[j+21] for j in perm] for row in a[22:]]
    start = 0
    for width, value in zip([6]+[2]*6, [8, 1, 2, 1, 3, 2, 1]):
        end = start + width
        part = tail[start:end]
        assert all(not any(row[:start]+row[end:]) for row in part)
        assert determinant([row[start:end] for row in part]) == value
        start = end
    assert start == len(tail)
    print('Fourth order at n = 4: integral 40 by 40 minor = -96.')


def exceptions():
    assert rank101(tangents(*coordinate(3)) +
                   tangents(*coordinate(3, range(3)))) == 14
    cols = []
    for a in (tangents(*coordinate(4)), tangents(*coordinate(4, range(4))),
              graph([[int(i == j) for j in range(4)] for i in range(4)]),
              graph([[i+1 if i == j else 0 for j in range(4)] for i in range(4)]),
              graph([[1]*4 for i in range(4)])):
        assert len(a) == 11
        cols.extend(a)
    fourth_minor(cols)
    ranks = [rank101(cols[:11*i]) for i in range(1, 6)]
    assert ranks == [11, 22, 32, 40, 42]
    assert 33-ranks[2] == 1
    assert 44-ranks[3] == 4 and N(4)-ranks[3] == 2
    print('n = 3, order 2: 14.  n = 4, orders 1..5:', ranks, '(mod 101).')


def standard(a):
    assert a and abs(a[min(a)]) == 1
    return {k: v*a[min(a)] for k, v in a.items()}


def subst(a, i, j):
    # Derivation replacing generator i by j, including its exterior sign.
    b = {}
    lo, hi = sorted((i, j))
    inside = (1 << hi)-(1 << (lo+1))
    for m, x in a.items():
        if m & (1 << i) and not m & (1 << j):
            b[m ^ (1 << i) ^ (1 << j)] = (-1 if size(m & inside) % 2 else 1)*x
    return b


def shear(a, n, tag, power):
    # Integral elementary symplectic shear on the last pair and tag.
    if tag is None:
        return {0: a}
    i, j = 2*(n-1), 2*tag
    assert i != j
    x, y = subst(a, i, j+1), subst(a, j, i+1)
    cross = subst(x, j, i+1)
    assert cross == subst(y, i, j+1)
    return {0: a, power: add(x, y), 2*power: cross}


def neighbor(frame):
    return [blade(frame[:i]+frame[i+1:]) for i in range(len(frame))]


def lifts(n, kind, number):
    # Take an actual difference of sheared polynomial columns at each
    # repeated trace vector, then divide by its lowest power of t.
    T = kind == 'T'
    centers = ((), (0, 1), (0, 2)) if T else ((), (0,))
    tags = (None, 3, 4) if T else (None, 1)
    loss = (3 if number == 2 else 8) if T else 1
    m = n-1
    first, seen, freq = {}, [], Counter()
    children = [[], [], [], []]
    for j in range(number):
        frame, dual = coordinate(n, centers[j])
        cols = tangents(frame, dual) if T else neighbor(frame)
        assert len(cols) == (s(n) if T else n)
        current = set()
        for col in cols:
            a = standard(col)
            power = 3-j if T else 1
            pol = shear(a, n, tags[j], power)
            assert all(not contract(c) for c in pol.values())
            if project(a, n, 1):
                assert all(i >> (2*m) == 1 for i in a)
                key = tuple(sorted(a.items()))
                current.add(key)
                freq[key] += 1
                if key in first:
                    for order, b in first[key].items():
                        pol[order] = add(pol.get(order, {}), b, -1)
                else:
                    first[key] = pol.copy()
            degree = min(u for u in pol if pol[u])
            w = pol[degree]
            if degree:
                assert degree == power and project(w, n, 3)
                assert project(w, n, 3) == project(subst(a, 2*tags[j], 2*m+1), n, 3)
            key = next(k for k in (3, 1, 2, 0) if project(w, n, k))
            if key != 3:
                assert all(i >> (2*m) == key for i in w)
            children[key].append(project(w, n, key))
        seen.append(current)
    assert all(len(x & y) == (3 if T else 1) for x, y in combinations(seen, 2))
    assert sum(v-1 for v in freq.values()) == loss
    if number == 3:
        assert len(set.intersection(*seen)) == 1
    if T:
        counts = [0, number*s(m)-loss, number, number*m+loss]
    else:
        counts = [2, 2*m-1, 0, 1]
    for child, cnt in zip(children, counts):
        assert len(child) == rank101(child) == cnt
        assert all(not contract(c) for c in child)
    if T:
        # Second cut of the linked block W, with an unused last pair.
        W = children[3]
        for code, want in enumerate([number, number*(m-1)+loss, 0, 0]):
            part = [project(w, m, code) for w in W if project(w, m, code)]
            assert len(part) == rank101(part) == want
        assert all(len({i >> (2*(m-1)) for i in w}) == 1 for w in W)


def orbit_derivatives(a, n):
    # The Lie algebra directions v -> omega(u,v)w + omega(w,v)u.
    yield a
    for i, j in combinations_with_replacement(range(2*n), 2):
        def action(i, j):
            if i ^ 1 == j:
                b = {m: x for m, x in a.items() if m & (1 << j)}
            else:
                b = subst(a, i ^ 1, j)
            return {m: -x for m, x in b.items()} if i & 1 else b
        yield add(action(i, j), action(j, i))


def graded(n, cols, order):
    assert all(not contract(c) for c in cols)
    ranks = []
    active = set()
    previous = 0
    for code in order:
        active.add(code)
        r = rank101([{i: x for i, x in c.items() if i >> (2*(n-1)) in active}
                     for c in cols])
        ranks.append(r-previous)
        previous = r
    return ranks


def graph_cut(n, d):
    K = [vec(2*i) for i in range(d-2)]
    return K+[add(vec(2*n-2), vec(2*d-4)), add(vec(2*n-1), vec(2*d-3), -1)]


def check_local():
    # Samples of the symbolic branching identities in Sections 4 and 5.
    for k in range(8, 19):
        n, m = k+2, k+1
        lifts(n, 'T', 2)
        lifts(n, 'T', 3)
        lifts(m, 'R', 2)
        for ambient, degree in ((n, n), (m, k)):
            F = graph_cut(ambient, degree)
            tangent = list(orbit_derivatives(blade(F), ambient))
            g = 2*(ambient-degree+1)
            for order in ((3, 1, 2, 0), (3, 2, 1, 0)):
                assert graded(ambient, tangent, order) == [
                    t(ambient-1, degree-2), g, g-1, 0]
        f = t(k, k-1)
        K = [vec(2*i) for i in range(k)]
        for frame, want in [(K, [0, k, k, s(k)]),
                            (K[:-1]+[vec(2*k)], [k-1, f, 1, 2])]:
            assert graded(m, list(orbit_derivatives(blade(frame), m)),
                          (3, 1, 2, 0)) == want
        assert graded(m, neighbor(graph_cut(m, m)), (3, 1, 2, 0)) == [k-1, 1, 1, 0]
    print('Signed tangent and neighbor lifts, linked descendants and branch samples passed.')


# A single binary rank calculation handles both critical orders. Bits of
# higher significance correspond to the lower order. The first point goes
# in the low bits. The window algorithm only uses ordinary row additions.
def binary_ranks(rows, width, low):
    rank = high = 0
    while width:
        cut = max(0, width-9)
        pivots = [0]*(width-cut)
        cached = [0]*(1 << (width-cut))
        rest = []
        for row in rows:
            key = row >> cut
            if key:
                delta = cached[key]
                if delta:
                    row ^= delta
                else:
                    original = row
                    while key:
                        j = key.bit_length()-1
                        if not pivots[j]:
                            pivots[j] = row
                            rank += 1
                            high += int(cut+j >= low)
                            break
                        row ^= pivots[j]
                        key = row >> cut
                    if key:       # newly retained pivot
                        continue
                    cached[original >> cut] = original ^ row
            if row:
                rest.append(row)
        width = cut
        rows = rest
    assert not rows
    return high, rank


def selected(n, a):
    # Arbitrary row restriction is valid for a lower bound. The prefix
    # condition retains just N(n) rows, so no row dependencies are needed.
    balance = 0
    for i in range(n):
        balance += 1 - ((a >> (2*i)) & 1) - ((a >> (2*i+1)) & 1)
        if balance < 0:
            return False
    return True


def binary_case(n, seed):
    r0, r = critical(n)
    d = s(n)
    width = r*d
    rng = Random(seed)
    I = [sum(1 << i for i in A) for A in combinations(range(2*n), n)]
    rows = [0]*(1 << (2*n))
    repeat = ((1 << width)-1)//((1 << d)-1)
    init = tangents(*coordinate(n))
    assert len(init) == d
    for j, col in enumerate(init):
        for a, c in col.items():
            assert abs(c) == 1
            rows[a] |= repeat << j
    first = [[0]*n for _ in range(n)]
    for i, j in combinations_with_replacement(range(n), 2):
        bits = [rng.getrandbits(1) for _ in range(r)]
        first[i][j] = first[j][i] = bits[0]
        mask = sum(b << (d*l) for l, b in enumerate(bits))*((1 << d)-1)
        for x, y in (((i, j), (j, i)) if i != j else ((i, i),)):
            src, dst = 1 << (2*x), 1 << (2*y+1)
            pair = src | dst
            # In the exterior algebra e_x -> e_x + f_y. The next
            # substitution sees this one's output, including mixed terms.
            for a in I:
                if a & pair == src:
                    rows[a ^ pair] ^= rows[a] & mask
    check = Counter()
    for j, col in enumerate(graph(first)):
        for a, c in col.items():
            check[a] |= (c % 2) << j
    assert all(rows[a] & ((1 << d)-1) == check[a] for a in I)
    small = [rows[a] for a in I if selected(n, a)]
    del rows
    assert len(small) == N(n)
    results = binary_ranks(small, width, width-r0*d)
    assert results == (r0*d, N(n)), (n, results)
    print('n = %d, orders %d,%d: %d,%d (mod 2, seed %d).' %
          (n, r0, r, *results, seed), flush=True)
    return results[0]//d


# Integer choices. m=n-1, k=n-2. E is the overall signed excess,
# e the part assigned to the first cut's double projection.
class Plan(NamedTuple):
    n: int
    r: int
    E: int
    b: int
    p: int
    q: int
    e: int
    i: int
    j: int
    x: int
    l: int
    z: int
    v: int
    P: int
    y: int
    w: int


def real_center(n, a, b):
    k = n-2
    S, c = s(k), t(k, k-2)
    X = N(k)-2*b-Fraction(2*a, 3)
    Z = dim(k, k-2)-(k-1)*(b+Fraction(a, 3))-Fraction(a, 6)
    det = (S-2)*(c-k+1)-2*(k-1)
    assert det > 0
    x = ((c-k+1)*X+2*Z)/det
    z = ((k-1)*X+(S-2)*Z)/det
    assert (S-2)*x-2*z == X and (c-k+1)*z-(k-1)*x == Z
    return x, z


def plan(n, r):
    m, k = n-1, n-2
    M, S, f, c = s(m), s(k), t(k, k-1), t(k, k-2)
    B, D = dim(m, m-1), dim(k, k-2)
    E = r*s(n)-N(n)
    d = M-2
    if n < 12 or (n == 12 and E < 0):
        b = {10: 358, 11: 1100, 12: 3437}[n]
        p = q = 0
    else:
        b = (B-r*m-14)//d
        delta = B-r*m-b*d
        q = (-delta) % 3
        p = (delta-8*q)//3
        assert 3*p+8*q == delta
    delta, u = 3*p+8*q, 2*p+3*q
    e = m*r+d*b+delta-B
    a = r-b
    offset = b//2 if n != 12 else b-M+2
    i = (N(m)-r+delta-offset)//(M-1)
    j = N(m)-r+delta-i*(M-1)
    if n == 10:
        x, z = 106, 94
    elif n == 11:
        x, z = 312, 226
    else:
        x, z = map(round, real_center(n, a, b))
    l = b-x-z
    v = x*S+2*l+a-N(k)
    P = D-z*c-(l+v)*(k-1)
    y = a-u-v-2*P
    L, Y, Q = l//2, y//2, P//2
    w = dim(k, k-1)-(k*(x+Y+u)+L*f+(l-L)+3*z+Q*(2*k-1)+v+delta)
    return Plan(n, r, E, b, p, q, e, i, j, x, l, z, v, P, y, w)


def batches(capacity, blocks, lines, excess, known=0):
    """A batch is a pair (individual dimension, multiplicity).
    Never merge types of the same size for the triangular estimate.
    'known' is only used for the first batch of pure LG(9) tangents.
    """
    remaining = capacity
    largest = 0
    gaps = []
    for width, copies in sorted(blocks, reverse=True):
        assert width >= 2 and copies >= 0
        if not copies:
            continue
        before_last = remaining-(copies-1)*width
        if largest == 0 and known:
            assert capacity == N(9) and width == s(9) and copies <= known
        else:
            threshold = ((width-1)*largest if largest else width*(width-1)//2)
            gap = before_last-threshold
            assert gap > 0, (capacity, blocks, width, copies, gap)
            gaps.append(gap)
        remaining -= copies*width
        largest = max(largest, width)
        assert remaining >= 0
    assert remaining+excess == lines >= 0
    return min(gaps)


def replay(data, certified9, uniform=False):
    n, r, E, b, p, q, e, i, j, x, l, z, v, P, y, w = data
    m, k = n-1, n-2
    M, S, f, c = s(m), s(k), t(k, k-1), t(k, k-2)
    a, u, delta = r-b, 2*p+3*q, 3*p+8*q
    B, H, D = dim(m, m-1), dim(k, k-1), dim(k, k-2)
    assert r in critical(n) and n >= 10 and E == r*s(n)-N(n)
    assert 2*N(m)+B == N(n) and N(k)+2*H+D == B
    assert s(n) == M+m+1 == t(m, m-1)+3
    assert S+2*k == t(m, m-1) == c+7 == f+1+2+k-1
    assert min(0, E) <= e <= max(0, E)
    assert min(p, q, i-u, a-i, j, b-j, x, l, z, v, P, y, w, z-w) >= 0
    assert x+l+z == b and v+2*P+y == a-u
    assert (a-u)*m+p*(2*m+3)+q*(3*m+8)+b*t(m, m-1) == B+e
    L, Y, Q = l//2, y//2, P//2
    # Each entry below is one child list: name, capacity, whole blocks,
    # independently translated lines, and required load minus capacity.
    leaves = [
        ('A+', N(m), [(2*M-3, p), (3*M-8, q), (M, i-u), (2, j)],
         a-i+b-j, 0),
        ('A-', N(m), [(M, a-i), (2, p), (3, q), (2, b-j)],
         i-u+j, E-e),
        ('A0', N(k), [(S, x), (3, q), (2, p), (2, P), (2, l)], y, 0),
        ('B+', H, [(f, L), (2*k+3, p), (3*k+8, q), (2*k-1, Q),
                   (k, x+Y), (4, w), (3, z-w)], l-L+v, 0),
        ('B-', H, [(f, l-L), (2*k-1, P-Q), (k, x+y-Y),
                   (4, z-w), (3, w)], L+v, e),
        ('C', D, [(c, z), (k-1, l+v)], P, 0)]
    targets = 0
    gaps = []
    for name, cap, blocks, lines, excess in leaves:
        load = sum(d*j for d, j in blocks)+lines
        assert load == cap+excess
        if uniform:
            assert all(q0 <= 3*s(n) for q0, _ in blocks)
            assert lines-excess >= pow(3*s(n), 2)
        known = certified9 if n == 10 and name in ('A+', 'A-') else 0
        gaps.append(batches(cap, blocks, lines, excess, known))
        targets += min(cap, load)
    assert targets == min(N(n), r*s(n))
    return min(gaps)


def finite(certified9):
    assert certified9 == 365
    rows = []
    print('n r E b p q e i j x l z v P y w | smallest insertion gap')
    for n in range(10, 20):
        for r in critical(n):
            data = plan(n, r)
            gap = replay(data, certified9)
            rows.append((data, gap))
            print(*data, '|', gap)
    assert len(rows) == 18 and min(g for _, g in rows) == 7
    assert [d.n for d, _ in rows if d.E == 0] == [13, 17]


def obstructions():
    n = 38
    assert critical(n) == [917015325781638545]
    d = s(37)-2
    r, = critical(n)
    assert N(n) == r*s(n)
    assert d == 702 and (dim(37, 36)-37*r) % d == 119
    assert d % 3 == 0 and 119 % 3 == 2
    data = plan(n, r)
    assert (data.b, data.p, data.q) == (417418916099774603, 37, 1)
    assert 29070*s(13) == N(13)
    assert dim(12, 11) == 1188640 and s(12)-2 == 77
    u = plan(13, 29070)
    assert (u.b, u.p, u.q) == (10906, 10, 1)
    assert dim(12, 11)-12*u.r-77*u.b == 3*u.p+8*u.q == 38
    assert 12*u.r+77*(u.b+1)-dim(12, 11) == 39
    assert (u.x, u.z, u.v, u.l, u.P) == (2756, 2525, 6054, 5625, 3036)
    assert u.P % (t(11, 9)-3*10) == 20
    print('Rounding examples at 13 and 38 passed.')


def inequalities(n):
    """Cleared lower bounds of Section 7. All degrees are at most seven."""
    m, k = n-1, n-2
    S, c, h, d = s(k), s(n)-10, s(n), s(m)-2
    R = 100*pow(n, 4)
    den = (4*n-2)*(4*n+2)
    A = (n+1)*(n+2)
    D = 3*(n-2)*(n-3)
    # For the ratios multiply the numerator by 999 or 1001 and the
    # denominator by 1000 to allow the critical-order rounding.
    return (
        (4*n+6)*pow(n, 4)*h-(n+3)*pow(n+1, 4)*s(n+1),
        R-1000,
        999*m-460*(2*n+1), 510*(2*n+1)-1001*m,
        999*A-61*den, 75*den-1001*A,
        999*D-140*den, 190*den-1001*D,
        h-200, h-10*m, h-d-13, 100*d-89*h,
        5*(S-2)-4*h, 100*(c-k+1)-86*h,
        (S-2)*(c-k+1)-2*(k-1)-1,
        11*h-2000,                     # X/(rh) >= .05
        10*h-1000,                     # Z/(rh) >= .03
        100*(S-2)-480-75*h,            # upper comparison for x*
        240*(c-k+1)-100*(k-1)-190*h,   # upper comparison for z*
        R-30*h,                        # i-u and a-i at least r/10
        35*R-100*(2*h+1),              # 0 <= j <= b
        R-100,                         # l >= 0
        R-30*h, R-120*n*h, R-30*(2*h+4*n*h),  # v, P, y
        4*n*h-((s(k+1)-3)-1+(2*k-1)+k+k*h+h),
        3*R-100-400*n*h,               # z/2 >= 2nh
        3*h-(3*k+8), 3*h-(2*k-1),
        R-20*h-180*h*h,                # r/20-h >= (3h)^2
    )


def uniform():
    assert N(20) >= 100*pow(20, 4)*s(20)
    samples = [inequalities(n) for n in range(20, 29)]
    for i, values in enumerate(zip(*samples)):
        row = list(values)
        for _ in range(8):
            assert row[0] >= 0, (i, row)
            row = [b-a for a, b in zip(row, row[1:])]
        assert row == [0]
    for delta in range(14, 17):
        q = -delta % 3
        p, rem = divmod(delta-8*q, 3)
        assert not rem and p >= 0 and 2*p+3*q <= delta
    for n in list(range(3, 81))+[110, 272, 323, 731, 836, 1000]:
        m, k = n-1, n-2
        assert N(n)*(n+2) == comb(2*n+2, n+1)
        assert N(n+1)*(n+3) == (4*n+6)*N(n)
        assert dim(m, m-1)*(2*n+1) == m*N(n)
        denom = (4*n-2)*(4*n+2)
        assert N(k)*denom == (n+1)*(n+2)*N(n)
        assert dim(k, k-2)*denom == 3*(n-2)*(n-3)*N(n)
        if n < 20:
            continue
        for r in critical(n):
            data = plan(n, r)
            replay(data, 0, True)
            a = r-data.b
            x, z = real_center(n, a, data.b)
            assert 35*r <= 100*data.b <= 60*r
            assert 50*r <= 1000*x <= 100*r and 30*r <= 1000*z <= 240*r
            assert data.P*20 >= r and min(data.v, data.y)*10 >= r
    print('All shifted polynomial bounds from n = 20 and supplementary replays passed.')


def main():
    if not __debug__:
        raise RuntimeError('Run without optimization to enable all checks')
    exceptions()
    check_local()
    obstructions()
    uniform()
    for n in range(5, 10):
        certified = binary_case(n, 6 if n == 5 else 1)
    finite(certified)
    print('PASS: exact finite checks and uniform bounds verified (affine rank 40 at n=4, r=4).')


if __name__ == '__main__':
    main()
