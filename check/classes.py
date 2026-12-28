"""Exact tests on small centrally symmetric polytopes.

    python3 -I -B classes.py

Integer and rational arithmetic only, standard library only.

For each polytope P the program computes the face lattice, the toric g- and
h-polynomials, all bases (nonsimplex proper faces that are not pyramids) and
their pyramid extensions. It checks
  - h_j >= binom(d, j) with even difference, and the identities (1) and (3),
  - Bayer's bound for g on every base,
  - Lemma 7: successive projections of every base are carried out, with random
    choices, and k + h <= t and the realization of y by a dependency are checked,
  - Lemma 8 for the number of pyramid extensions,
  - the count behind (5): in every degree j the number of classes constructed in
    Section 6 is at most (h_j - binom(d, j))/2. This is done for one group on each
    support, for the best sign string z out of a sample, and for random orders.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb
import random

rnd = random.Random(1228)


def need(ok, what):
    if not ok:
        raise AssertionError(what)


def echelon(rows):
    rows, piv = [list(map(Fraction, r)) for r in rows], []
    for j in range(len(rows[0]) if rows else 0):
        p = len(piv)
        i = next((i for i in range(p, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[p], rows[i] = rows[i], rows[p]
        c = rows[p][j]
        rows[p] = [x / c for x in rows[p]]
        for i in range(len(rows)):
            if i != p and rows[i][j]:
                c = rows[i][j]
                rows[i] = [x - c * y for x, y in zip(rows[i], rows[p])]
        piv.append(j)
    return rows, piv


def rank(rows):
    return len(echelon(rows)[1])


def kernel(rows, n):
    red, piv = echelon(rows)
    out = []
    for f in range(n):
        if f not in piv:
            x = [Fraction(0)] * n
            x[f] = Fraction(1)
            for i, j in enumerate(piv):
                x[j] = -red[i][f]
            out.append(x)
    return out


# A signed vertex is a pair (i, s) with s = +1 or -1.
class Polytope:
    def __init__(self, u, facets=None):
        self.u, self.m, self.d = u, len(u), rank(u)
        need(self.d == len(u[0]), "full dimension")
        V = [(i, s) for i in range(self.m) for s in (1, -1)]
        if facets is None:
            facets = set()
            for I in combinations(range(self.m), self.d):
                if rank([u[i] for i in I]) < self.d:
                    continue
                for sg in product((1, -1), repeat=self.d):
                    F = list(zip(I, sg))
                    if any(set(F) <= G for G in facets):
                        continue
                    red, _ = echelon([[s * x for x in u[i]] + [1] for i, s in F])
                    a = [r[-1] for r in red]
                    val = {(i, s): s * sum(x * y for x, y in zip(a, u[i]))
                           for i, s in V}
                    if max(val.values()) <= 1:
                        facets.add(frozenset(v for v in V if val[v] == 1))
        faces, todo = set(facets), list(facets)
        while todo:
            F = todo.pop()
            for G in facets:
                H = F & G
                if H not in faces:
                    faces.add(H)
                    todo.append(H)
        faces.add(frozenset())
        self.rk = {F: rank([self.vec(v) for v in F]) if F else 0 for F in faces}
        self.toric()

    def vec(self, v):
        return [v[1] * x for x in self.u[v[0]]]

    def h_from(self, below, D):
        """Toric h of a D-polytope from its proper faces."""
        h = [0] * (D + 1)
        for F in below:
            e = D - self.rk[F]
            for i, g in enumerate(self.g[F]):
                for j in range(e + 1):
                    h[i + j] += g * comb(e, j) * (-1) ** (e - j)
        need(h == h[::-1], "Dehn-Sommerville")
        return h

    def toric(self):
        self.g = {}
        byrank = sorted(self.rk, key=self.rk.get)
        for X in byrank:
            if len(X) == self.rk[X]:
                self.g[X] = [1]
                continue
            D = self.rk[X] - 1
            h = self.h_from([F for F in byrank if F < X], D)
            self.g[X] = [h[0]] + [h[i] - h[i - 1] for i in range(1, D // 2 + 1)]
            need(min(self.g[X]) >= 0, "g >= 0")
            while not self.g[X][-1]:
                self.g[X].pop()
        self.h = self.h_from(byrank, self.d)
        self.N = len(self.rk)                          # empty face instead of P

    # ------------------------------------------------------------ bases
    def bases(self):
        out = []
        for X, r in self.rk.items():
            if len(X) > r and not any(
                    rank([self.vec(w) for w in X if w != v]) < r for v in X):
                out.append(X)
        return out

    def extensions(self, B):
        return [X for X in self.rk
                if B <= X and self.rk[X] - self.rk[B] == len(X) - len(B)]

    def blocks(self, B):
        """Lemma 7 with random choices: circuits (with their negative parts) and y."""
        y, circuits, h, cur = {}, [], 0, frozenset()
        relations, removed = [], 0
        inside = [F for F in self.rk if F <= B]
        t = len(B) - self.rk[B]
        while cur != B:
            # start of a stage: every remaining vertex is a separate extreme ray
            above = [F for F in inside if cur < F]
            bad = [F for F in above if len(F - cur) > self.rk[F] - self.rk[cur]]
            low = [F for F in bad if not any(G < F for G in bad)]
            kappa = rnd.choice(sorted(low, key=sorted))
            gens = sorted(kappa - cur)
            old = [self.vec(v) for v in self.spanning(cur)]
            best = None
            for r in range(2, len(gens) + 1):
                for C in combinations(gens, r):
                    ker = kernel([list(x) for x in
                                  zip(*[self.vec(v) for v in C], *old)], r + len(old))
                    if len(ker) != 1 or not all(ker[0][:r]):
                        continue
                    for sg in (1, -1):
                        neg = frozenset(v for v, x in zip(C, ker[0]) if sg * x < 0)
                        if best is None or len(neg) < best[0]:
                            best = (len(neg), [])
                        if len(neg) == best[0]:
                            best[1].append((frozenset(C), neg))
            b, choices = best
            C, neg = rnd.choice(sorted(choices, key=lambda c: (sorted(c[0]),
                                                              sorted(c[1]))))
            need(2 <= b <= len(C) // 2, "size of the negative part")
            circuits.append((C, neg, b))
            for v in gens:
                y[v[0]] = -v[1] if v in neg else v[1]
            relations.append((gens, neg))
            cur = kappa
            while True:
                least = {v: min((F for F in inside if cur < F and v in F),
                                key=self.rk.get) for v in B - cur}
                red = sorted(v for v, F in least.items() if len(F - cur) > 1)
                if not red:
                    break
                a = rnd.choice(red)
                F = least[a]
                for v in F - cur:
                    y[v[0]] = -v[1] if v == a else v[1]
                h += 1
                cur = F
        need(len(circuits) + h <= t, "k + h <= t")
        need(self.realized(B, y), "y comes from a dependency")
        return circuits, y

    def spanning(self, F):
        out = []
        for v in sorted(F):
            if rank([self.vec(w) for w in out + [v]]) > len(out):
                out.append(v)
        return out

    def realized(self, B, y):
        """Is there a dependency of the u_i, i in J, with sign pattern y?

        By duality there is none iff some functional is >= 0 on all y_i u_i and not
        identically zero on them, so it is enough that the cone spanned by the
        vectors y_i u_i is a linear space.
        """
        w = [[y[i] * x for x in self.u[i]] for i, _ in B]
        r, W = rank(w), w
        for S in combinations(range(len(w)), r - 1):
            sub = [w[i] for i in S]
            if rank(sub) < r - 1:
                continue
            for ell in kernel(sub, self.d) if sub else [w[0]]:
                val = [sum(p * q for p, q in zip(ell, x)) for x in W]
                if any(val) and (min(val) >= 0 or max(val) <= 0):
                    return False
        return True

    def reduced_ring(self, B, ext):
        """Dimensions w_q of the face ring of the extension fan modulo linear forms."""
        n = self.d - self.rk[B]
        cones = {X - B for X in ext}
        rays = sorted(set().union(*cones))
        if not rays:
            return [1]
        forms = kernel([self.vec(v) for v in B], self.d)
        forms = [{v: sum(p * q for p, q in zip(ell, self.vec(v))) for v in rays}
                 for ell in forms]
        w, prev = [1], [()]
        for q in range(1, n + 1):
            mons = [m for m in combi_rep(rays, q) if frozenset(m) in cones]
            pos = {m: i for i, m in enumerate(mons)}
            rel = []
            for m in prev:
                for ell in forms:
                    row = [Fraction(0)] * len(mons)
                    for v, c in ell.items():
                        e = tuple(sorted(m + (v,)))
                        if c and e in pos:
                            row[pos[e]] += c
                    rel.append(row)
            w.append(len(mons) - (rank(rel) if rel and mons else 0))
            prev = mons
        return w


def combi_rep(items, q):
    if q == 0:
        yield ()
        return
    for i, v in enumerate(items):
        for rest in combi_rep(items[i:], q - 1):
            yield (v,) + rest


total = defaultdict(int)


def test(P, rounds, rings=True):
    d = P.d
    minus = [h - comb(d, j) for j, h in enumerate(P.h)]
    need(min(minus) >= 0 and not any(x % 2 for x in minus), "h versus binomials")
    at2 = lambda p: sum(c * 2 ** i for i, c in enumerate(p))
    E = at2(P.h) - 3 ** d
    need(at2(P.h) - P.N == sum(at2(g) - 1 for g in P.g.values()), "identity (1)")
    need(E == sum(2 ** (d - j) * x for j, x in enumerate(minus)), "identity (3)")
    need(P.N >= 3 ** d, "Kalai")
    bases = P.bases()
    ext = {B: P.extensions(B) for B in bases}
    need(sum(len(x) for x in ext.values())
         == sum(len(X) > r for X, r in P.rk.items()), "unique base")
    w, near = {}, {}
    for B in bases:
        t = len(B) - P.rk[B]
        for i, g in enumerate(P.g[B]):
            need(g <= comb(i + t - 1, i), "Bayer")
        for X in ext[B]:
            need(P.g[X] == P.g[B], "pyramids")
        w[B] = P.reduced_ring(B, ext[B]) if rings else [1]
        n = d - P.rk[B]
        if rings:
            need(len(ext[B]) <= sum(2 ** (n - q) * x for q, x in enumerate(w[B])),
                 "Lemma 8")
        near[B] = {i for X in ext[B] for i, _ in X}
    byrank = defaultdict(lambda: defaultdict(list))
    for B in bases:
        byrank[P.rk[B]][frozenset(i for i, _ in B)].append(B)
    for _ in range(rounds):
        for c, supports in byrank.items():
            order = sorted(supports, key=sorted)
            rnd.shuffle(order)
            count = [0] * (d + 1)
            used = 0
            for pos, J in enumerate(order):
                later = order[pos + 1:]
                groups = defaultdict(list)
                for B in supports[J]:
                    if any(near[B] & K for K in later):
                        continue
                    circuits, y = P.blocks(B)
                    a = min(v[0] for v in circuits[0][0])
                    s = dict(B)
                    groups[tuple(sorted(y.items())), a, s[a]].append((s, circuits, B))
                if not groups:
                    continue
                rows = groups[max(groups, key=lambda g: (len(groups[g]), g))]
                idx, best = sorted(J), (-1, None)
                pool = list(product((1, -1), repeat=len(idx)))
                if len(pool) > 64:
                    pool = [tuple(r[0][i] for i in idx) for r in rows] + \
                           rnd.sample(pool, 64)
                for z in pool:
                    z, new = dict(zip(idx, z)), [0] * (d + 1)
                    kept = 0
                    for s, circuits, B in rows:
                        T = {i for i in idx if s[i] != z[i]}
                        inC = [T & {v[0] for v in C} for C, _, _ in circuits]
                        if T != set().union(*inC) or any(
                                len(x) > b - 2 for x, (_, _, b) in zip(inC, circuits)):
                            continue
                        kept += 1
                        for q, x in enumerate(w[B]):
                            if x:
                                need(1 + len(T) + q <= d, "degree")
                                new[1 + len(T) + q] += x
                    value = sum(2 ** (d - j) * x for j, x in enumerate(new))
                    if value > best[0]:
                        best = (value, new, kept)
                count = [x + y for x, y in zip(count, best[1])]
                used += best[2]
            need(all(2 * x <= m for x, m in zip(count, minus)), ("classes", count))
            total["rows"] += used
            total["tight degrees"] += sum(2 * x == m > 0
                                          for x, m in zip(count, minus))
    total["polytopes"] += 1
    total["bases"] += len(bases)
    return E, P.N


def hypersimplex_type(l):
    """conv(+-e_i) projected along (1,...,1), l even: one relation, b = l/2."""
    u = [[int(i == j) for j in range(l - 1)] for i in range(l - 1)]
    u.append([-1] * (l - 1))
    fac = {frozenset(enumerate(s)) for s in product((1, -1), repeat=l) if sum(s) == 0}
    return Polytope(u, fac)


def join_sum(P, u2):
    """Free sum with conv(+-u2)."""
    a, b = P.d, len(u2[0])
    return Polytope([list(x) + [0] * b for x in P.u] + [[0] * a + list(x) for x in u2])


def random_polytope(d, n, box):
    while True:
        u = []
        while len(u) < n:
            x = [rnd.randint(-box, box) for _ in range(d)]
            if any(x) and x not in u and [-c for c in x] not in u:
                u.append(x)
        if rank(u) < d:
            continue
        P = Polytope(u)
        if all(frozenset([(i, e)]) in P.rk for i in range(n) for e in (1, -1)):
            return P


if __name__ == "__main__":
    square = [[1, 1], [1, -1]]
    cube3 = [[1, a, b] for a in (1, -1) for b in (1, -1)]
    cube4 = [[1] + list(a) for a in product((1, -1), repeat=3)]
    for l, rounds in ((4, 5), (6, 5), (8, 1)):
        P = hypersimplex_type(l)
        E, N = test(P, rounds)
        print(f"one relation, l={l}: d={P.d} h={P.h} N={N} 3^d={3 ** P.d}")
    six = hypersimplex_type(6)
    for name, P in (("3-cube", Polytope(cube3)), ("4-cube", Polytope(cube4)),
                    ("cube + hexagon", join_sum(Polytope(cube3), [[1, 0], [0, 1], [1, 1]])),
                    ("l=6 + segment", join_sum(six, [[1]])),
                    ("cube + square", join_sum(Polytope(cube3), square))):
        E, N = test(P, 5)
        print(f"{name}: d={P.d} h={P.h} N={N} 3^d={3 ** P.d}")
    made = 0
    for d, n, box, times in ((3, 4, 1, 10), (3, 5, 1, 20), (3, 6, 1, 10), (4, 5, 1, 30),
                             (4, 6, 1, 40), (4, 7, 1, 40), (4, 8, 1, 20), (5, 6, 1, 20),
                             (5, 7, 1, 20), (5, 8, 1, 6)):
        done = 0
        while done < times:
            P = random_polytope(d, n, box)
            if any(len(X) > r for X, r in P.rk.items()):
                test(P, 3)
                done += 1
    for k, v in total.items():
        print(f"{k}: {v}")
    print("PASS")
