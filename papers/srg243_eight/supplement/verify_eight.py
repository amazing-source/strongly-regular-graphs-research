#!/usr/bin/env python3
"""Standalone verifier for "Eight strongly regular graphs with parameters (243,22,1,2)".

Python standard library only.  Run from anywhere:

    python3 verify_eight.py              (a few seconds)
    python3 verify_eight.py --hexagons   (also counts induced hexagons in pure Python; about half a minute)

What is checked (every check raises an error on failure):

  1. each of the eight edge lists in graphs/ is a strongly regular graph (243,22,1,2), on all 29403 pairs;
  2. the invariants of Table 1 of the paper that do not need an automorphism group program:
     lines parallel to a line, flat lines, prisms, pairs of lines joined by two edges, induced 3x3 grids
     (per vertex and in total), rank over F_3 of A - I, dimension of the space K of line-null F_3-functions;
     these separate the eight graphs pairwise;
  3. the explicit constructions of Section 4 reproduce the edge lists EXACTLY (same labelling):
     BvLS, the twin, Gamma_4 and Gamma_3 as cyclic covers of the Brouwer-Haemers graph with the stated voltages,
     Gamma_5 from its tri-Cayley connection sets, Gamma_6, Gamma_7, Gamma_8 from the coset-dependent sets;
  4. the conditions (T) and (L) of the cover proposition for the four voltage assignments;
  5. the automorphism sigma of Gamma_5 that permutes the three blocks, and that <translations, sigma> has order 243;
  6. the files f3coords/*.F3coords are bijections onto F_3^5 mapping every line to an affine line;
     number of distinct direction sets;
  7. the 45-coclique of BvLS in bvls243_hoffman_coclique.txt meets the Hoffman bound;
  8. the finite check of the proposition on induced folded Hamming graphs (162 six-cliques, 12 on each vertex);
  9. with --hexagons: the numbers of induced hexagons (the C program hexagons.c does the same in seconds);
 10. the tests of published conjectures of Section 5 of the paper:
     - no induced "Paley 9 minus an edge" (K3 x K3 minus an edge), counted in two different ways;
     - every line lies in an induced 3x3 grid (distribution of the number of grids on a line);
     - the VC-dimension is 3: around every vertex a set of three vertices shattered by the neighbourhoods;
     - the 6-vertex condition fails in the seven graphs other than BvLS (the number of prisms on an edge is not
       constant);
     - the arithmetic relating the numbers of induced 7-cycles to Reimbayev's formula.  The numbers of induced
       7-cycles themselves are NOT recomputed here: they are the output of induced_cycles.c (about 5 seconds per
       graph), which also recounts the induced 5- and 6-cycles.

NOT checked here: orders of automorphism groups and vertex orbits (computed with nauty and bliss, see the paper),
and the reported computations of Section 9 of the paper.
"""
import itertools
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
N, K, LAM, MU = 243, 22, 1, 2


def require(cond, msg):
    if not cond:
        raise RuntimeError("CHECK FAILED: " + msg)


# ----------------------------------------------------------------------------------------------------------------
# basic graph tools
# ----------------------------------------------------------------------------------------------------------------
def load_edges(name):
    adj = [set() for _ in range(N)]
    seen = set()
    with open(os.path.join(HERE, "graphs", name + ".edges")) as f:
        for line in f:
            if line.strip():
                a, b = map(int, line.split())
                require(0 <= a < N and 0 <= b < N and a != b, "bad edge in " + name)
                e = (min(a, b), max(a, b))
                require(e not in seen, "duplicate edge in " + name)
                seen.add(e)
                adj[a].add(b)
                adj[b].add(a)
    return adj


def is_srg(adj):
    if any(len(a) != K for a in adj):
        return False
    for x in range(N):
        for y in range(x + 1, N):
            if len(adj[x] & adj[y]) != (LAM if y in adj[x] else MU):
                return False
    return True


def lines_of(adj):
    L = set()
    for a in range(N):
        for b in adj[a]:
            if b > a:
                (c,) = adj[a] & adj[b]
                L.add(tuple(sorted((a, b, c))))
    return sorted(L)


def line_invariants(adj, lines):
    """For every line L: f(L) = number of lines parallel to L (disjoint, joined by 3 edges) and
    f2(L) = number of lines disjoint from L joined to it by exactly 2 edges."""
    par, two = [], []
    for (p, u, w) in lines:
        Lset = {p, u, w}
        near = (adj[p] | adj[u] | adj[w]) - Lset
        f = 0
        f2 = 0
        for x in adj[p] - Lset:
            (y,) = (adj[x] & adj[u]) - {p}
            (z,) = (adj[x] & adj[w]) - {p}
            if z in adj[y]:
                f += 1
        # transverse edges between the three neighbourhoods; third point near => parallel line, else 2-edge line
        for (a, b) in ((p, u), (p, w), (u, w)):
            for x in adj[a] - Lset:
                (y,) = (adj[x] & adj[b]) - {a}
                (t,) = adj[x] & adj[y]
                if t not in near:
                    f2 += 1
        par.append(f)
        two.append(f2)
    return par, two


def grids_per_vertex(adj):
    g = [0] * N
    for x in range(N):
        ls = []
        seen = set()
        for a in sorted(adj[x]):
            if a not in seen:
                (b,) = adj[x] & adj[a]
                seen |= {a, b}
                ls.append((a, b))
        require(len(ls) == 11, "11 lines on a vertex")
        for (a, a2), (b, b2) in itertools.combinations(ls, 2):
            c = {}
            for s in (a, a2):
                for t in (b, b2):
                    (c[s, t],) = (adj[s] & adj[t]) - {x}
            if (c[a, b2] in adj[c[a, b]] and c[a2, b2] in adj[c[a2, b]]
                    and c[a2, b] in adj[c[a, b]] and c[a2, b2] in adj[c[a, b2]]):
                g[x] += 1
    return g


# F_3 vectors as pairs of bit masks (entries equal to 1, entries equal to 2)
def f3_add(a, b):
    ap, am = a
    bp, bm = b
    az = ~(ap | am)
    bz = ~(bp | bm)
    return ((ap & bz) | (az & bp) | (am & bm), (am & bz) | (az & bm) | (ap & bp))


def f3_rank(rows, ncols):
    rows = list(rows)
    r = 0
    for c in range(ncols):
        bit = 1 << c
        piv = None
        for i in range(r, len(rows)):
            if (rows[i][0] | rows[i][1]) & bit:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        pr = rows[r]
        if pr[1] & bit:
            pr = (pr[1], pr[0])
            rows[r] = pr
        neg = (pr[1], pr[0])
        for i in range(r + 1, len(rows)):
            if rows[i][0] & bit:
                rows[i] = f3_add(rows[i], neg)
            elif rows[i][1] & bit:
                rows[i] = f3_add(rows[i], pr)
        r += 1
    return r


def rank3_A_minus_I(adj):
    rows = []
    for x in range(N):
        p = 0
        for y in adj[x]:
            p |= 1 << y
        rows.append((p, 1 << x))  # -1 = 2 on the diagonal
    return f3_rank(rows, N)


def dim_K(lines):
    rows = []
    for l in lines:
        p = 0
        for x in l:
            p |= 1 << x
        rows.append((p, 0))
    return N - f3_rank(rows, N)


def hexagons(adj):
    """Induced 6-cycles, counted through their three pairs of opposite vertices."""
    total = 0
    for a in range(N):
        for b in range(a + 1, N):
            if b in adj[a]:
                continue
            paths = []
            for x in adj[a] - adj[b]:
                for y in (adj[x] & adj[b]) - adj[a]:
                    paths.append((x, y))
            for i in range(len(paths)):
                x, y = paths[i]
                ax, ay = adj[x], adj[y]
                for j in range(i + 1, len(paths)):
                    x2, y2 = paths[j]
                    if x2 != x and y2 != y and x2 not in ax and y2 not in ay and y2 not in ax and x2 not in ay:
                        total += 1
    require(total % 3 == 0, "hexagon count divisible by 3")
    return total // 3


# ----------------------------------------------------------------------------------------------------------------
# F_3^4, the Brouwer-Haemers graph, voltages
# ----------------------------------------------------------------------------------------------------------------
PTS4 = list(itertools.product(range(3), repeat=4))
O4 = (0, 0, 0, 0)


def vec(s):
    return tuple(int(ch) for ch in s)


def add(x, y):
    return tuple((a + b) % 3 for a, b in zip(x, y))


def neg(x):
    return tuple((-a) % 3 for a in x)


def sub(x, y):
    return tuple((a - b) % 3 for a, b in zip(x, y))


def index(d):  # big-endian base 3
    r = 0
    for c in d:
        r = 3 * r + c
    return r


def Q(x):
    x1, x2, x3, x4 = x
    return (x1 * x2 - x1 * x3 - x1 * x4 + x2 * x3 - x2 * x4 + x3 * x4) % 3


def B(x, y):
    return (Q(add(x, y)) - Q(x) - Q(y)) % 3


DSET = [d for d in PTS4 if d != O4 and Q(d) == 0]            # the 20 isotropic vectors
DPLUS = [vec(s) for s in "0001 0010 0100 0121 1000 1022 1102 1111 1210 1221".split()]
C_PLUS = dict(zip(DPLUS, (0, 0, 0, 2, 0, 2, 1, 0, 2, 1)))     # the BvLS voltages c(d), d in D+
C = {}
for _d, _v in C_PLUS.items():
    C[_d] = _v
    C[neg(_d)] = (-_v) % 3


def quadruple(x, d):
    """The zero-sum quadruple of isotropic vectors orthogonal to the non-isotropic x that contains d."""
    cand = [e for e in DSET if B(x, e) == 0]
    require(len(cand) == 8 and d in cand, "conic of 4 points in x-perp")
    rest = [e for e in cand if e not in (d, neg(d))]
    found = []
    for t in itertools.combinations(rest, 3):
        if len({min(e, neg(e)) for e in t}) == 3:
            s = d
            for e in t:
                s = add(s, e)
            if s == O4:
                found.append((d,) + t)
    require(len(found) == 1, "unique zero-sum quadruple")
    return found[0]


def eps(x, d):
    return (-sum(C[e] for e in quadruple(x, d))) % 3


def volt_bvls(x, d):
    return C[d]


def volt_twin(x, d):
    if Q(x) != 0 and B(x, d) == 0:
        return (C[d] + eps(x, d)) % 3
    return C[d]


Z4 = (0, 0, 1, 1)


def volt_gamma4(x, d):
    if B(x, Z4) != 1 and B(Z4, d) == 0:
        return (C[d] - eps(Z4, d)) % 3
    return C[d]


G3_TABLE = {  # rows kappa = (x1+x2-x3, x4); columns d in D+ in the order of DPLUS
    (0, 0): "0000012010", (0, 1): "0200112020", (0, 2): "0200100220",
    (1, 0): "2212122001", (1, 1): "0200112020", (1, 2): "1200112020",
    (2, 0): "0120212020", (2, 1): "0200111122", (2, 2): "0201112020",
}


def kappa(x):
    return ((x[0] + x[1] - x[2]) % 3, x[3])


def volt_gamma3(x, d):
    if d in C_PLUS:
        return int(G3_TABLE[kappa(x)][DPLUS.index(d)])
    e = neg(d)                      # b(x,-e) = -b(x-e, e)
    return (-int(G3_TABLE[kappa(sub(x, e))][DPLUS.index(e)])) % 3


def cover(volt, label=None):
    """The graph Gamma_b on F_3^4 x F_3; vertex (x,s) has number 81x1+27x2+9x3+3x4+s unless a labelling is given."""
    if label is None:
        num = {(x, s): 3 * index(x) + s for x in PTS4 for s in range(3)}
    else:
        num = label
    adj = [set() for _ in range(N)]
    for x in PTS4:
        for s in range(3):
            v = num[(x, s)]
            for t in range(3):
                if t != s:
                    adj[v].add(num[(x, t)])
            for d in DSET:
                adj[v].add(num[(add(x, d), (s + volt(x, d)) % 3)])
    return adj


def check_T_L(volt, name):
    b = {(x, d): volt(x, d) for x in PTS4 for d in DSET}
    for (x, d), v in b.items():
        require(b[(add(x, d), neg(d))] == (-v) % 3, name + ": voltages antisymmetric")
        # (T) on the line {x, x+d, x-d}
        require((v + b[(add(x, d), d)] + b[(sub(x, d), d)]) % 3 == 0, name + ": condition (T)")
    dset = set(DSET)
    for x in PTS4:
        for y in PTS4:
            if y != x and sub(y, x) not in dset:
                vals = Counter((b[(x, d)] + b[(add(x, d), sub(sub(y, x), d))]) % 3
                               for d in DSET if sub(sub(y, x), d) in dset)
                require(vals == Counter({0: 2, 1: 2, 2: 2}), name + ": condition (L)")


# ----------------------------------------------------------------------------------------------------------------
# tri-Cayley data
# ----------------------------------------------------------------------------------------------------------------
def vs(s):
    return [vec(w) for w in s.split()]


def pm(L):
    return sorted(set(L) | {neg(x) for x in L})


G5 = {
    (0, 0): pm(vs("0001 0010 0100 1000 1111")),
    (1, 1): pm(vs("0001 0012 0102 1002 1112")),
    (2, 2): pm(vs("0010 0012 0120 1020 1121")),
    (0, 1): vs("0000 0112 1022 1201 2121 2210"),
    (0, 2): vs("0000 0112 1021 1202 2120 2211"),
    (1, 2): vs("0112 0221 1010 1101 2022 2200"),
}


def ell(g):
    return (g[0] + 2 * g[1] + g[2]) % 3


TRADE = {  # sets depending on c = ell(g); common to Gamma_6, Gamma_7, Gamma_8
    (1, 1): [vs("1020 1200 2000 2001 2010 2021 2111"), vs("0001 0002 1012 2021"),
             vs("1000 1002 1012 1020 1222 2010 2100")],
    (2, 2): [vs("0001 0002 0021 0102 2001 2021 2221"), vs("1012 1020 2010 2021"),
             vs("0001 0002 0012 0201 1002 1012 1112")],
    (1, 2): [vs("0112 0221 1000 1001 1010 1101 1220 2101 2200"),
             vs("0010 0022 0100 0112 0202 0221 1000 1101 1110 2002 2200 2222"),
             vs("0112 0221 1101 1201 2001 2002 2022 2112 2200")],
}
D00 = {
    "new243_trade_aut108": pm(vs("0001 0010 0100 1000 1111")),
    "new243_trade_aut162": pm(vs("1111 1112 1121 1211 1222")),
    "new243_trade_aut108_b": pm(vs("1000 1002 1020 1200 1222")),
}


def tricayley(sets):
    """sets(i, j, g) -> list of differences h - g with (i,g) ~ (j,h), given for i <= j; vertex (i,g) = 81 i + index(g)."""
    adj = [set() for _ in range(N)]
    for i in range(3):
        for j in range(i, 3):
            for g in PTS4:
                for d in sets(i, j, g):
                    a, b = 81 * i + index(g), 81 * j + index(add(g, d))
                    adj[a].add(b)
                    adj[b].add(a)
    return adj


def sets_g5(i, j, g):
    return G5[(i, j)]


def sets_trade(name):
    def f(i, j, g):
        if i == 0:
            return D00[name] if j == 0 else G5[(0, j)]
        return TRADE[(i, j)][ell(g)]
    return f


# ----------------------------------------------------------------------------------------------------------------
# expected values (Table 1 of the paper)
# ----------------------------------------------------------------------------------------------------------------
EXPECTED = {
    #  name: (parallel-line distribution, prisms, pairs joined by 2 edges, grids per vertex, grids, rank3(A-I), dim K,
    #         distinct direction sets, induced hexagons)
    "bvls243": ({20: 891}, 8910, 0, {55: 243}, 1485, 67, 12, 1, 4980690),
    "twin243": ({2: 240, 4: 540, 20: 111}, 2430, 19440, {13: 180, 19: 60, 55: 3}, 405, 86, 8, 31, 5000130),
    "gamma3_aut864": ({4: 162, 8: 216, 10: 432, 20: 81}, 4158, 14256, {23: 243}, 621, 90, 7, 81, 4994946),
    "gamma4_aut3888": ({8: 108, 12: 486, 14: 216, 20: 81}, 5670, 9720, {31: 243}, 837, 81, 8, 2, 4990410),
    "new243_tricayley_Z3x4_grids25": ({8: 243, 10: 486, 14: 162}, 4536, 13122, {25: 243}, 675, 84, 6, 3, 4993812),
    "new243_trade_aut108": ({2: 162, 6: 108, 8: 459, 10: 108, 14: 54}, 3240, 17010, {17: 243}, 459, 94, 6, 6,
                            4997700),
    "new243_trade_aut162": ({2: 162, 6: 81, 8: 459, 10: 189}, 3186, 17172, {17: 243}, 459, 95, 6, 6, 4997862),
    "new243_trade_aut108_b": ({4: 162, 6: 54, 8: 162, 9: 108, 10: 270, 12: 81, 14: 54}, 3834, 15228, {19: 243},
                              513, 90, 6, 4, 4995918),
}
H0 = N * K * (K - 2) * (2 * K * K - 21 * K + 53) // 12
P7 = N * K * (K - 2) * (K - 4) * (2 * K * K - 30 * K + 133) // 14      # Reimbayev's conjectured number of 7-cycles

# output of induced_cycles.c: induced 7-cycles (not recomputed by this script)
HEPTAGONS = {
    "bvls243": 60623640, "twin243": 60351480, "gamma3_aut864": 60424056, "gamma4_aut3888": 60487560,
    "new243_tricayley_Z3x4_grids25": 60439932, "new243_trade_aut108": 60386364,
    "new243_trade_aut162": 60383232, "new243_trade_aut108_b": 60411312,
}
# expected results of the conjecture tests: (grids on a line: {value: number of lines},
#                                            prisms whose three apexes are pairwise non-adjacent, h18)
EXPECTED_TESTS = {
    "bvls243": ({10: 891}, 0, 0),
    "twin243": ({1: 240, 2: 540, 10: 111}, 0, 0),
    "gamma3_aut864": ({2: 162, 4: 648, 10: 81}, 432, 0),
    "gamma4_aut3888": ({4: 324, 6: 486, 10: 81}, 648, 0),
    "new243_tricayley_Z3x4_grids25": ({4: 405, 5: 486}, 486, 0),
    "new243_trade_aut108": ({1: 162, 3: 324, 4: 405}, 486, 216),
    "new243_trade_aut162": ({1: 162, 3: 324, 4: 405}, 432, 0),
    "new243_trade_aut108_b": ({2: 162, 3: 324, 4: 324, 6: 81}, 756, 216),
}


def conjecture_tests(name, adj, lines, grids, prisms, n2):
    lid = {l: i for i, l in enumerate(lines)}

    def third(a, b):
        (c,) = adj[a] & adj[b]
        return c

    # lines parallel to each line, with the matching: (x, y, z) is matched to (p, u, w)
    par = []
    for (p, u, w) in lines:
        Lset = {p, u, w}
        here = []
        for x in adj[p] - Lset:
            (y,) = (adj[x] & adj[u]) - {p}
            (z,) = (adj[x] & adj[w]) - {p}
            if z in adj[y]:
                here.append((x, y, z))
        par.append(here)
    require(sum(len(h) for h in par) == 2 * prisms, "prisms")

    # (a) Paley 9 minus an edge, first count: a line M and two disjoint lines parallel to M that are joined by
    #     exactly two edges (the two edges are then 'aligned', and the nine vertices induce K3 x K3 minus an edge)
    minus_a = 0
    for here in par:
        for m1, m2 in itertools.combinations(here, 2):
            if set(m1) & set(m2):
                continue
            e = sum(1 for a in m1 for b in m2 if b in adj[a])
            require(e == sum(1 for a, b in zip(m1, m2) if b in adj[a]), "edges between two parallels are aligned")
            if e == 2:
                minus_a += 1
    # (b) second count: a prism (two parallel lines) and the three 'apexes', the third points of its three rungs;
    #     three edges among the apexes: a grid; exactly two: K3 x K3 minus an edge
    apex = Counter()
    for i, (p, u, w) in enumerate(lines):
        for (x, y, z) in par[i]:
            if lid[tuple(sorted((x, y, z)))] > i:
                ap = (third(p, x), third(u, y), third(w, z))
                apex[sum(1 for a, b in itertools.combinations(ap, 2) if b in adj[a])] += 1
    require(sum(apex.values()) == prisms and apex[3] == 6 * grids, "every grid contains six prisms")
    require(minus_a == 0 and apex[2] == 0 and apex[1] == 0, name + ": no induced Paley 9 minus an edge")

    # (c) grids on a line
    on_line = Counter()
    for x in range(N):
        ls = []
        seen = set()
        for a in sorted(adj[x]):
            if a not in seen:
                b = third(x, a)
                seen |= {a, b}
                ls.append((a, b))
        for (a, a2), (b, b2) in itertools.combinations(ls, 2):
            c = {}
            for s in (a, a2):
                for u in (b, b2):
                    (c[s, u],) = (adj[s] & adj[u]) - {x}
            if (c[a, b2] in adj[c[a, b]] and c[a2, b2] in adj[c[a2, b]]
                    and c[a2, b] in adj[c[a, b]] and c[a2, b2] in adj[c[a, b2]]):
                on_line[lid[tuple(sorted((x, a, a2)))]] += 1
                on_line[lid[tuple(sorted((x, b, b2)))]] += 1
    require(all(v % 3 == 0 for v in on_line.values()), "each grid is seen from the three points of a line")
    dist = dict(Counter(on_line.get(i, 0) // 3 for i in range(len(lines))))
    require(min(dist) >= 1, name + ": every line lies in a grid")

    # (d) VC-dimension 3: three pairwise non-adjacent neighbours of any vertex are shattered
    for t in range(N):
        nb = sorted(adj[t])
        a = nb[0]
        b = next(y for y in nb if y != a and y not in adj[a])
        c = next(y for y in nb if y not in (a, b) and y not in adj[a] and y not in adj[b])
        S = {a, b, c}
        require(len({frozenset(adj[v] & S) for v in range(N)}) == 8, name + ": shattered 3-set")

    # (e) 6-vertex condition: the number of induced prisms containing an edge in one of its triangles is the
    #     number of lines parallel to the line of that edge
    constant = len({len(h) for h in par}) == 1
    require(constant == (name == "bvls243"), name + ": prisms on an edge")

    # (f) heptagons: p7 = P7 - 10 n3 - h11 with 2 n3 <= h11 <= 4 n3 (Reimbayev), h18 = n3 - h11/4
    h11 = P7 - HEPTAGONS[name] - 10 * n2
    require(2 * n2 <= h11 <= 4 * n2 and h11 % 4 == 0, name + ": h11 within Reimbayev's bounds")
    h18 = n2 - h11 // 4
    got = (dist, apex[0], h18)
    require(got == EXPECTED_TESTS[name], name + ": conjecture tests differ from the table: %r" % (got,))
    print("   %-32s no Paley 9 minus an edge; grids on a line %s; P7 - p7 = %6d = 14*n3 - %d; 6-vertex cond. %s"
          % (name, sorted(dist.items()), P7 - HEPTAGONS[name], 14 * n2 - (P7 - HEPTAGONS[name]),
             "holds for the prism type" if constant else "FAILS (prism type)"))


def main():
    do_hex = "--hexagons" in sys.argv
    graphs = {}
    signature = {}
    counts = {}
    print("1-2. strongly regular (243,22,1,2) and invariants")
    for name, exp in EXPECTED.items():
        adj = load_edges(name)
        require(is_srg(adj), name + " is an srg(243,22,1,2)")
        lines = lines_of(adj)
        require(len(lines) == 891, "891 lines")
        par, two = line_invariants(adj, lines)
        require(all(t == 60 - 3 * f for f, t in zip(par, two)), "f2 = 60 - 3f on every line")
        pd = dict(Counter(par))
        prisms = sum(par) // 2
        n2 = sum(two) // 2
        g = grids_per_vertex(adj)
        gd = dict(Counter(g))
        require(sum(g) % 9 == 0, "grid count")
        grids = sum(g) // 9
        r3 = rank3_A_minus_I(adj)
        dk = dim_K(lines)
        got = (pd, prisms, n2, gd, grids, r3, dk)
        require(got == exp[:7], name + ": invariants differ from the table: %r" % (got,))
        flat = [l for l, f in zip(lines, par) if f == 20]
        cnt = Counter(x for l in flat for x in l)
        minflat = min(cnt.get(x, 0) for x in range(N))
        graphs[name] = (adj, lines)
        signature[name] = (grids, prisms)
        counts[name] = (grids, prisms, n2)
        print("   %-32s ok: grids %4d, prisms %4d, n2 %5d, flat lines %3d (min. on a vertex %2d), rank3 %2d, dim K %2d"
              % (name, grids, prisms, n2, len(flat), minflat, r3, dk))
        if name in ("twin243", "gamma3_aut864", "gamma4_aut3888"):
            require(minflat == 1, name + ": some vertex is on exactly one flat line (so at most one regular spread)")
        if do_hex:
            h = hexagons(adj)
            require(h == exp[8] and h == H0 + n2, name + ": hexagons")
            print("      induced hexagons %d = H0 + %d" % (h, h - H0))
    require(len(set(signature.values())) == 8, "the pairs (grids, prisms) are pairwise distinct")
    print("   the pairs (grids, prisms) are pairwise distinct: the eight graphs are pairwise non-isomorphic")

    print("3-4. constructions")
    require(len(DSET) == 20 and sorted(DSET) == sorted(pm(DPLUS)), "D = isotropic vectors of Q")
    require(all(eps(x, d) != 0 for x in PTS4 if Q(x) != 0 for d in DSET if B(x, d) == 0), "eps is never zero")
    changed = sum(1 for x in PTS4 for d in DSET if volt_twin(x, d) != volt_bvls(x, d))
    require(changed == 480, "twin: 240 edges of BH change their voltage")
    for name, volt in (("bvls243", volt_bvls), ("twin243", volt_twin), ("gamma4_aut3888", volt_gamma4)):
        check_T_L(volt, name)
        require(cover(volt) == graphs[name][0], name + ": the cover with the stated voltages is the edge list")
        print("   %-32s = cyclic cover of BH with the stated voltages; (T) and (L) hold" % name)
    lab = {}
    with open(os.path.join(HERE, "gamma3_cover_labels.txt")) as f:
        rows = [l.split() for l in f if l.strip() and not l.startswith("#")]
    require(len(rows) == N, "243 labels")
    for w, r in enumerate(rows):
        lab[(tuple(map(int, r[:4])), int(r[4]))] = w
    require(len(lab) == N, "labels are a bijection")
    check_T_L(volt_gamma3, "gamma3")
    require(cover(volt_gamma3, lab) == graphs["gamma3_aut864"][0], "gamma3: cover with the voltage table")
    print("   %-32s = cyclic cover of BH with the voltage table (labels in gamma3_cover_labels.txt)"
          % "gamma3_aut864")
    # BvLS as a Cayley graph on F_3^5
    S11 = [(0, 0, 0, 0, 1)] + [d + (C[d],) for d in DPLUS]
    conn = set(S11) | {neg(x) for x in S11}
    pts5 = list(itertools.product(range(3), repeat=5))
    cay = [set(index(add(x, d)) for d in conn) for x in pts5]
    require(cay == graphs["bvls243"][0], "BvLS = Cay(F_3^5, +-S)")
    print("   bvls243 = Cay(F_3^5, +-S) for the 11-cap S")

    require(tricayley(sets_g5) == graphs["new243_tricayley_Z3x4_grids25"][0], "Gamma_5 connection sets")
    print("   %-32s = tri-Cayley graph with the stated connection sets" % "new243_tricayley_Z3x4_grids25")
    for name in D00:
        require(tricayley(sets_trade(name)) == graphs[name][0], name + " coset-dependent sets")
        print("   %-32s = graph defined by the coset-dependent sets" % name)

    print("5. Gamma_5: the automorphism sigma")
    adj5 = graphs["new243_tricayley_Z3x4_grids25"][0]
    tvec = [O4, vec("2200"), vec("1120")]

    def M(g):
        return (g[0], g[1], g[3], (-(g[0] + g[1] + g[2] + g[3])) % 3)

    def sigma(v):
        i, g = divmod(v, 81)
        g = PTS4[g]
        return 81 * ((i + 1) % 3) + index(add(M(g), tvec[i]))

    perm = [sigma(v) for v in range(N)]
    require(sorted(perm) == list(range(N)), "sigma is a permutation")
    require(all({perm[w] for w in adj5[v]} == adj5[perm[v]] for v in range(N)), "sigma is an automorphism")
    for t in PTS4:
        tr = [81 * (v // 81) + index(add(PTS4[v % 81], t)) for v in range(N)]
        require(all({tr[w] for w in adj5[v]} == adj5[tr[v]] for v in range(N)), "translations are automorphisms")
    cube = [perm[perm[perm[v]]] for v in range(N)]
    shifts = {sub(PTS4[cube[v] % 81], PTS4[v % 81]) for v in range(N)}
    require(all(cube[v] // 81 == v // 81 for v in range(N)) and len(shifts) == 1, "sigma^3 is a translation")
    require(any(M(g) != g for g in PTS4), "sigma does not commute with all translations")
    print("   sigma is an automorphism, sigma^3 is the translation by %s; <Z_3^4, sigma> is regular, non-abelian"
          % "".join(map(str, shifts.pop())))

    print("6. F_3-affine coordinates")
    for name, exp in EXPECTED.items():
        adj, lines = graphs[name]
        with open(os.path.join(HERE, "f3coords", name + ".F3coords")) as f:
            co = [tuple(map(int, l.split())) for l in f if l.strip()]
        require(len(co) == N and len(set(co)) == N and all(len(c) == 5 for c in co), name + ": bijection onto F_3^5")
        require(all(add(add(co[a], co[b]), co[c]) == (0,) * 5 for a, b, c in lines), name + ": lines are affine")
        dirs = set()
        for x in range(N):
            ds = set()
            for y in adj[x]:
                d = sub(co[y], co[x])
                ds.add(min(d, neg(d)))
            require(len(ds) == 11, "11 directions")
            dirs.add(frozenset(ds))
        require(len(dirs) == exp[7], name + ": number of direction sets")
        print("   %-32s bijective, 891 affine lines, %2d distinct direction sets" % (name, len(dirs)))

    print("7. Hoffman coclique of BvLS")
    with open(os.path.join(HERE, "bvls243_hoffman_coclique.txt")) as f:
        coc = set(map(int, f.read().split()))
    adjb = graphs["bvls243"][0]
    require(len(coc) == 45 and all(not (adjb[x] & coc) for x in coc), "45 pairwise non-adjacent vertices")
    require(all(len(adjb[x] & coc) == 5 for x in range(N) if x not in coc), "5 neighbours in the coclique")
    print("   45-coclique, every other vertex has 5 neighbours in it")

    print("8. induced folded Hamming graph: six-cliques of the distance-3 graph")
    frame = pm(vs("0001 0010 0100 1000 1111"))
    xadj = {g: {add(g, d) for d in frame} for g in PTS4}
    far = {g: {h for h in PTS4 if h != g and h not in xadj[g] and not (xadj[g] & xadj[h])} for g in PTS4}
    require(sum(len(v) for v in far.values()) == 2 * 1215, "1215 pairs without common neighbour")
    require(all(len(xadj[g] & xadj[h]) == (1 if h in xadj[g] else 2)
                for g in PTS4 for h in PTS4 if h != g and h not in far[g]), "X: lambda = 1, mu in {0, 2}")

    def cliques(cands, size):
        if size == 0:
            return 1
        cl = sorted(cands)
        return sum(cliques(set(cl[i + 1:]) & far[v], size - 1) for i, v in enumerate(cl))

    c6 = cliques(far[O4], 5)
    require(c6 == 12 and c6 * 81 // 6 == 162, "12 six-cliques on each vertex, 162 in all")
    print("   12 six-cliques on each vertex, 162 in all")
    print("10. tests of conjectures (Section 5 of the paper)")
    require(P7 == 60623640, "P7")
    for name in EXPECTED:
        adj, lines = graphs[name]
        conjecture_tests(name, adj, lines, *counts[name])
    print("   in every graph a set of three vertices is shattered by the neighbourhoods (VC-dimension 3)")
    print("ALL CHECKS PASSED" + ("" if do_hex else "  (hexagons not counted; use --hexagons or hexagons.c)"))


if __name__ == "__main__":
    main()
