#!/usr/bin/env python3
"""Exact checks of the global-null Benjamini--Hochberg curvature identities.

Run with Python 3 and no external packages.  Arrays for the m+1 probability
bands are indexed by k=0,...,m, band k being (t_k,t_{k+1}] with t_0=0,
t_{m+1}=1.  The final band is the tail. The first band includes a forced
zero for these computations.  H is unnormalised. The direct Hessian comes
from the multinomial rejection polynomial, not the proposed formula.
"""
from collections import Counter
from fractions import Fraction as F
from math import comb, factorial
import json

LEVELS = (F(1, 100), F(1, 20), F(1, 10), F(1, 3), F(1, 2), F(2, 3),
          F(7, 10), F(3, 4), F(4, 5), F(9, 10), F(99, 100))


def require(cond, *data):
    if not cond:
        raise ArithmeticError(data)


def compositions(n, slots, prefix=(), coeff=1):
    """Occupancies and multinomial coefficient of every allocation."""
    if slots == 1:
        yield prefix + (n,), coeff
        return
    for x in range(n + 1):
        yield from compositions(n - x, slots - 1, prefix + (x,), coeff * comb(n, x))


def direct(m, r):
    """Sum exact event counts by tail occupancy, postponing substitution of q.

    r initial observations are fixed at 0.  In the r=0 case differentiate
    the iid rejection polynomial twice in the unconstrained band masses.
    In the r=2 case delete both fixed observations before recording last
    exits of the remaining path from levels 1 and 2.
    """
    n = m - r
    dist = Counter()
    second = Counter()
    exits = Counter()
    total = 0
    nrows = 0
    for c, mult in compositions(n, m + 1):
        nrows += 1
        total += mult
        reject = 0
        safe = True
        u, s = 0, 0
        count = 0
        for j in range(1, m + 1):
            count += c[j-1]
            if count + r >= j:
                reject = j
            if r == 2:
                height = j - count
                if height <= 0:
                    safe = False
                elif height == 1:
                    u = j
                elif height == 2:
                    s = j
        dist[reject, c[m]] += mult
        if r == 2 and safe:
            require(0 < u < s <= m, m, r, c, u, s)
            exits[u, s, c[m]] += mult
        if r == 0 and reject:
            active = [(i, v) for i, v in enumerate(c) if v]
            for i, a in active:
                for j, b in active:
                    factor = a * (b - (i == j))
                    if factor:
                        second[i, j, c[m] - (i == m) - (j == m)] += mult * factor
    require(total == (m + 1) ** n and nrows == comb(n + m, m), m, r, total)
    for (u, s, tail), mult in exits.items():
        # This is stronger than checking after the weights have been applied.
        require(mult == exits[s-u, s, tail], 'last-exit symmetry', m, u, s, tail)
    return dist, second, exits, nrows


def forced(m, r, j, q):
    if j < r:
        return F(0)
    t = q * j / m
    return comb(m-r, j-r) * t**(j-r) * (1-t)**(m-j-1) * (1-q)


def check(m, q, rows, totals, examples):
    # All masses have denominator e. A grid band has numerator a, tail b.
    a, e = q.numerator, m * q.denominator
    b = e - m * a
    w = [[a**(n-z)*b**z for z in range(n+1)] for n in range(m+1)]
    probs = []
    for r, (dist, _, _, _) in enumerate(rows):
        P = [0]*(m+1)
        for (j, z), mult in dist.items():
            P[j] += mult * w[m-r][z]
        require(sum(P) == e**(m-r), 'total mass', m, q, r)
        probs.append([F(v, e**(m-r)) for v in P])
        if r:
            for j, value in enumerate(probs[-1]):
                require(value == forced(m, r, j, q), 'forced', m, q, r, j, value)
                totals['forced_pmf_entries'] += 1
        else:
            require(probs[0][0] == 1-q, 'Simes identity', m, q)
    # Moving x_j increases the j-th band and decreases its successor.
    M = [[0]*(m+1) for _ in range(m+1)]
    for (i, j, z), mult in rows[0][1].items():
        M[i][j] += mult * w[m-2][z]
    H = [[M[i][j] - M[i+1][j] - M[i][j+1] + M[i+1][j+1]
          for j in range(m)] for i in range(m)]  # denominator e**(m-2)
    for i in range(m):
        for j in range(m):
            require(H[i][j] == H[j][i] and (i == j or H[i][j] <= 0),
                    'H symmetry/sign', m, q, i, j)
            totals['hessian_entries'] += 1
    v = [[e * (k < j) - a * j for j in range(1, m+1)] for k in range(m+1)]
    Hprod = [[sum(x*y for x, y in zip(vk, col)) for col in H] for vk in v]
    Q = [[sum(x*y for x, y in zip(vk, row)) for row in Hprod] for vk in v]
    # Q_{kl}=d_k^T H d_l with denominator e**m.
    D = [Q[k][k] for k in range(m+1)]
    scale = m*(m-1)
    require(D[0] == -scale * (1-q) * e**m and D[-1] == sum(D) == 0,
            'curvature boundary', m, q)
    for k, d in enumerate(D):
        rhs = sum((probs[2][j] - probs[1][j])/j for j in range(k+1, m+1))
        require(F(d, 2*scale*e**m) == rhs, 'forced sum', m, q, k)
        totals['curvatures'] += 1
    require(F(D[1], scale*e**m) == (1-q) * (2*(1-q/m)**(m-2)-1), 'band 2', m, q)
    require(D[m-1] > 0 and all(d >= 0 for d in D[next(k for k,d in enumerate(D) if d > 0):]),
            'curvature sign', m, q)
    totals['negative_curvatures_after_first_band'] += sum(x < 0 for x in D[1:])
    if (m, q) in ((2, F(1,10)), (3, F(1,10)), (4, F(1,10)), (8, F(99,100))):
        examples.append({'m':m, 'q':str(q), 'D_over_m_mminus1':[str(F(x,scale*e**m)) for x in D],
                         'H':[[str(F(x,e**(m-2))) for x in row] for row in H] if m<=4 else None})
    pairs = Counter()
    for (u, s, z), mult in rows[2][2].items():
        pairs[u, s] += mult * w[m-2][z]
    # For fixed u and s, the tuple counts for the two positive excursions
    # can also be calculated using their labelled-tree sizes.
    for s in range(2, m+1):
        for u in range(1, s):
            h = s-u
            pred = ((1-q) * F(factorial(m-2), factorial(m-s))
                    * (q/m)**(s-2) * (1-s*q/m)**(m-s-1)
                    * F(u**(u-1)*h**(h-1), factorial(u)*factorial(h)))
            require(F(pairs[u, s], e**(m-2)) == pred, 'joint exits', m, q, u, s)
            totals['exit_pairs'] += 1
    # C_{kl}=D_k+D_l-2Q_kl from the direct Hessian and, independently,
    # from the two last visits of the m-2 path.  Here k<l (zero-based).
    C = {}
    for k in range(m+1):
        for l in range(k+1, m+1):
            c = D[k] + D[l] - 2*Q[k][l]
            by_exits = sum((1 if u <= k else -1)*cnt
                           for (u, s), cnt in pairs.items() if k < s <= l)
            require(c == scale*e*e*by_exits, 'pair contrast', m, q, k, l)
            C[k, l] = c
            totals['pair_contrasts'] += 1
    # Tie endpoints in quarters of one grid band. Cover all m bands and
    # two subdivisions of the tail plus its right endpoint. Scale by 4e
    # in units that make all endpoint locations integers.
    width = 4*a
    edge = m*width
    end = 4*e
    coords = sorted(set([i*a for i in range(4*m+1)] +
                        [edge + (end-edge)//3, edge + 2*(end-edge)//3, end]))
    edges = [i*width for i in range(m+1)] + [end]
    for u0, left in enumerate(coords):
        for right in coords[u0+1:]:
            p = [max(0, min(right, y)-max(left, x)) for x,y in zip(edges, edges[1:])]
            span = right-left
            require(sum(p) == span, 'tie length')
            mix = [sum(p[k]*v[k][j] for k in range(m+1)) for j in range(m)]
            direct_quad = sum(x*y*H[i][j] for i,x in enumerate(mix) for j,y in enumerate(mix))
            deficit = span*sum(x*y for x,y in zip(p, D)) - direct_quad
            require(deficit == sum(p[k]*p[l]*c for (k,l), c in C.items()) and deficit >= 0,
                    'tie contraction', m, q, left, right, deficit)
            if left == 0:
                require(deficit == 0, 'prefix equality', m, q, right)
                totals['prefix_equalities'] += 1
            totals['ties'] += 1
            totals['ties_crossing_first_boundary'] += int(left < width < right)
            totals['ties_crossing_tail_boundary'] += int(left < edge < right)
    totals['m_q_pairs'] += 1


def main():
    totals, examples = Counter(), []
    for m in range(2,11):
        rows = [direct(m, r) for r in range(3)]
        totals['occupancy_vectors'] += sum(row[3] for row in rows)
        for q in LEVELS:
            check(m, q, rows, totals, examples)
    print(json.dumps({'status':'PASS', 'm':list(range(2,11)), 'q':list(map(str,LEVELS)),
                      'totals':dict(totals), 'examples':examples}, indent=2))


if __name__ == '__main__':
    main()
