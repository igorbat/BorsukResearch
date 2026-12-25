"""Verifier of the parity proof for k = 7 in {0,1}^10: 11 open balls cover every V of Hamming diameter 7. Works together with check_sub.cpp.

E and O are the points of V of even and of odd weight: inside E and inside O all distances are <= 6. All balls are open of diameter sqrt(7).
A set of points is nearly covered by balls if they cover it up to at most one of its points. What is proved, for a finite list of special sets M
(each has points of one parity only):
  claim B  every set X of points of one parity with distances <= 6 is nearly covered by 5 balls, or is contained in an isometric copy of a special
           set M;
  claim J  let M be special and V a set of diameter <= 7 whose points of the parity of M all lie in M: then V is covered by 11 balls, or the points
           of V in M are nearly covered by 5 balls;
  claim A  let X be a set of odd points with distances <= 6 among themselves and <= 7 to 0, and some point of X at distance 7 from 0. Then X + 0 is
           covered by 6 balls, or an isometry maps X + 0 onto (not only into) one of finitely many exceptional sets N = M' + o', where M' has points
           of one parity and o' is a point of the other parity;
  claim W  if N = M' + o' is exceptional, V has diameter <= 7 and the points of V of the parity of M' are exactly the points of M', then V is covered
           by 11 balls.
Then every V of diameter 7 is covered by 11 balls. If E or O is not nearly covered by 5 balls, then by B an isometry maps it into a special M, and J
gives 11 balls. Otherwise there are e in E and o in O such that 5 balls cover E - e and 5 balls cover O - o. If d(e, o) <= 5, one more ball contains
both: 11. Otherwise d(e, o) = 7. The translation by o maps o to 0 and E to a set X of odd points as in A. If 6 balls cover E + o, 5 more cover O - o.
Otherwise an isometry maps E + o onto some N = M' + o'. It maps o to o', for these are the only points without a second point of the same parity. So
it maps E onto M', and W gives 11 balls.
Exceptions of claim A (24.12.2026: without them claim A is false). For n = 10 there is one M' up to isometry, 31 points with 720 symmetries. An open ball
of diameter sqrt(7) contains at most 5 of them, so 6 balls cover at most 30; that is no part of the proof. How A is proved: X lies in a maximal set
X1. The tree shows that X1 + 0 is covered by 6 balls or lies in one of the sets "SET ..." that check_sub.cpp prints; let N be the type of this set. If
X + 0 is not all of it, then X + 0 lies in N - p for some p in M', and DIR/except.fam has 6 balls that cover N - p, for every p in M' (exceptions()).

Roots of claim B. X with at least two points; m = the least eccentricity of its points, m = 2, 4 or 6. An isometry maps a point of eccentricity m to 0
and a point of X at distance m from it to t = 1^m 0^(n-m); then X has even points only. So S0 = {0, t}, A0 = the even points v with |v| <= m,
|v + t| <= 6, and every point of X has a partner in X at distance >= m. (One point: one ball.)
  m = 6: the pair (0, t) is any pair at distance 6; the configurations of depth d are {0, t, p_1, ..., p_d}, the group is that of all isometries.
  m < 6: 0 is fixed; the configurations are {t, p_1, ..., p_d}, the group is that of the coordinate permutations.
Roots of claim A, types T = 0, ..., 4. X has a point e of weight 7. T < 4: X has points e, y of weights 7 and 2T + 1 at distance 6, but no such pair with
a smaller weight of the second point; a permutation maps e to 1^7 0^3 and y to 1^(T+1) 0^(6-T) 1^T 0^(3-T). T = 4: no point of weight 7 has a partner at
distance 6. The point 0 is fixed, the configurations are {e, y, p_1, ...} (T = 4: {e, p_1, ...}), the group is that of the coordinate permutations.
Maximality. If a claim holds for a set, it holds for its subsets that satisfy the hypotheses. So the claims are proved for maximal sets only: no point
of W can be added to X (to V), W = the points of the parity of X (B), the odd points of weight <= 7 (A), M and the points of the other parity (J).
Then for every y in W the set contains y or a point at distance > 7 from y. check_sub.cpp uses these conditions (max=1) inside the subtrees.
The upper trees do not use them: no rules R3, R4, no records of kind 'm'. R2 is used for B only (partners at distance >= m), also as a record 'e v': the
children are the points that can be a partner of the chosen point v.

The upper tree is checked as in verify_iso.py (isomorph rejection, orbits, exhaustive branching). Isomorphic configurations are found by a table of
all their orders up to level TABLE and by class Deep above it: there only pairs with an explicit isometry count, and the isometry is checked. A record of kind 'S' is a node whose whole
subtree was closed by the engine; for each of them this program writes a line "name points A" to DIR/ROOT.leaves, and check_sub.cpp proves
it from the families in DIR/ROOT.fam. If the data of the record end with "p" or "t", the engine also used
the isomorph rejection for two or three free points at once, and the line has a fourth field "f:K;K;...", f = 2 or 3, with the configurations K of the earlier
children on the path: by the same argument as for single points a counterexample in this subtree contains no image of any K. check_sub.cpp uses the
images with at most f points outside the chosen ones and finds them itself. For the roots with the fixed point 0 each K begins with 0 (fix=1). A record 'c' has a family of balls; H are the points of A that they leave. A counterexample V has at least two points
in H for claim B, at least one for claim A, and those that are not chosen points lie in the orbits of the children up to a set without so many
compatible points.
Claim J: check_sub.cpp prints the special sets that the proofs of claim B use ("SET ..." in DIR/ROOT.check). This program (J) finds their types
up to isometry, gives each type a name that depends on the type only, and writes DIR/joint.leaves; check_sub.cpp proves each of them from DIR/cores.fam.
A set M with many symmetries can be divided into cases first: DIR/joint.split has lines "name path point", see cases().
Claim W: this program (X) finds the types of the sets that the proofs of claim A leave, checks the covers of N - p and writes DIR/whole.leaves, one
problem for each type of M': the chosen points are all of M'. check_sub.cpp proves it from DIR/cores.fam as a problem of claim J. There a family of 5
balls could close a case too, therefore this program makes sure that the blocks of claim W have families of 11 balls only.

usage: python3 verify_parity.py DIR B|A|J|X [n k C [CB]] [partial]     parity.sh check runs everything in the right order
  partial: for a run that is not finished; open nodes are counted, nothing is proved
"""
import glob
import itertools
import os
import sys
import time
from collections import Counter

import numpy as np

import verify_iso as V
from core_types import canon, image, name_of
from verify_iso import DIGITS, NONE, Bad, Cube, Iso, Table, pack

N, K = 10, 7
TABLE = 5  # up to this level the configurations are compared by a table of all their orders


MIX = np.random.default_rng(4711).integers(1, 2**63, size=(2, 32), dtype=np.uint64)


def mix(x):
    x = (x ^ (x >> np.uint64(31))) * np.uint64(0x9E3779B97F4A7C15)
    return x ^ (x >> np.uint64(29))


class Deep:
    """The configurations base + r_i of the children of one node, for sets of more than TABLE points. The group is that of all isometries. An invariant
    of the set (the distances of its points) picks the candidates; then the canonical forms must agree, and the isometries onto them are checked.
    With the fixed point 0 it is added to every set. All the other points are odd then, and there are at least two of them: 0 is the only point of the
    set at odd distances from all the others, so an isometry between two such sets keeps it, that is, it is a permutation of the coordinates."""

    known = {}  # set -> canonical form

    def __init__(self, cube, base, reps, fixed=()):
        self.cube, self.size, self.fixed = cube, len(base) + 1, tuple(fixed)
        if self.fixed and (self.fixed != (0,) or self.size < 2 or any(x.bit_count() % 2 == 0 for x in (*base, *reps))):
            raise Bad("a deep level needs odd points")
        self.inv = np.concatenate([self.invariants((*self.fixed, *base), np.array([r])) for r in reps])
        self.conf = [(*base, r) for r in reps]

    def invariants(self, T, X):
        """One number for each set T + x, x in X."""
        T, d = list(T), self.cube.dist
        h = MIX[0][d[np.ix_(T, X)]]
        rows = MIX[0][d[np.ix_(T, T)]].sum(axis=1, dtype=np.uint64)[:, None] + h
        return mix(rows).sum(axis=0, dtype=np.uint64) + mix(h.sum(axis=0, dtype=np.uint64) + MIX[0][0])

    def form(self, M):
        M = tuple(sorted(M))
        if M not in self.known:
            f, origin, order = canon(M, self.cube.n)
            if image(M, origin, order) != f or sorted(order) != list(range(self.cube.n)):
                raise Bad("canonical form")
            if len(self.known) > 400000:
                self.known.clear()
            self.known[M] = f
        return self.known[M]

    def least(self, T, X, end):
        """For each x in X the least i < end such that T + x is isometric to configuration i, NONE if there is none."""
        out, T = np.full(len(X), NONE), (*self.fixed, *T)
        if self.fixed and any(x.bit_count() % 2 == 0 for x in (*T[1:], *X.tolist())):
            raise Bad("a deep level needs odd points")
        for j in np.flatnonzero(np.isin(v := self.invariants(T, X), self.inv[:end])):
            for i in np.flatnonzero(self.inv[:end] == v[j]):
                if self.form((*T, int(X[j]))) == self.form((*self.fixed, *self.conf[i])):
                    out[j] = i
                    break
        return out


class Upper(V.Tree):
    def __init__(self, cube, path, S0, A0, k, C, slack, need, fixed, flips, apart, expect):
        self.cube, self.k, self.C, self.open, self.sw = cube, k, C, True, 0
        self.S0, self.A0 = list(S0), A0
        head, rec = None, {}
        with open(path) as f:
            for line in f:
                if line.startswith("#"):
                    head = head or dict(t.split("=") for t in line[1:].split())
                    continue
                f4 = line.split()
                if len(f4) != 4 or f4[0] in rec:
                    raise Bad("damaged or duplicate line")
                rec[f4[0]] = (f4[1], f4[2], [] if f4[3] == "-" else [int(r) for r in f4[3].split(",")])
        if head is None or any(head.get(a) != v for a, v in expect.items()):
            raise Bad(f"header {head} instead of {expect}")
        self.rec, self.D, self.E = rec, int(head["D"]), int(head.get("iso", 0))
        if self.D != 60 or not 0 <= self.E <= 9 or (flips and fixed):
            raise Bad("header")
        self.slack = slack
        self.free, self.fixed = [x for x in self.S0 if x not in fixed], list(fixed)
        self.far = (cube.dist > k) | apart
        self.far_w = pack(self.far)
        self.need, self.partner_w = need, pack(cube.dist >= need)
        self.iso = Iso(cube, fixed, flips=flips)
        self.leaves, self.partial, self.missing = [], False, 0

    def closure(self, S, A, F=None):
        """R1 and R2 from the chosen points S: (A, B) or None if the node is empty."""
        A = A.copy()
        B = np.zeros(self.cube.size, dtype=bool)
        B[S] = True
        A &= ~self.far[B].any(axis=0)
        while self.need:
            alone = A & ~(self.partner_w & pack(A)).any(axis=1)
            if not alone.any():
                break
            A &= ~alone
        return None if (B & ~A).any() else (A, B)

    def forbid(self, chosen, tables, A):
        A = super().forbid(chosen, [t for t in tables if isinstance(t[0], Table)], A)
        for tab, idx in tables:
            if not isinstance(tab, Deep) or idx == 0:
                continue
            for T in itertools.combinations(self.free + chosen[:-1], tab.size - 2):
                X = np.array([x for x in np.flatnonzero(A).tolist() if x not in chosen and x not in self.S0], dtype=np.int64)
                if len(X):
                    A[X[tab.least((*T, chosen[-1]), X, idx) < NONE]] = False
        return A

    def line(self, p, chosen, A, tables, f):
        """The line of a leaf for check_sub.cpp, with the configurations of the earlier children if f > 0."""
        conf = [c for tab, idx in tables for c in tab.conf[:idx]] if f else []
        return f"{p} {','.join(map(str, self.S0 + chosen))} {hexa(A)}" + (f" {f}:" + ";".join(",".join(map(str, (*self.fixed, *c))) for c in conf)) * bool(conf) + "\n"

    def few(self, p, H, want):
        """No `want` pairwise compatible points in H (want = 1 or 2); then no counterexample is left outside the children."""
        x = np.flatnonzero(H)
        if len(x) and (want == 1 or (~self.far[np.ix_(x, x)]).sum() > len(x)):
            raise Bad(f"{p}: branching is not exhaustive")

    def verify(self):
        cube, nodes, depth, used = self.cube, 0, 0, 0
        todo = [("", [], self.A0, [])]
        while todo:
            p, chosen, A, tables = todo.pop()
            nodes, depth = nodes + 1, max(depth, len(chosen))
            if self.E and chosen:
                A = self.forbid(chosen, tables, A)
            res = self.closure(self.S0 + chosen, A)
            if res is None:
                continue
            A, B = res
            if (p or "/") not in self.rec:
                if self.partial:
                    self.missing += 1
                    continue
                raise Bad(f"open node {p!r}: no record")
            kind, data, reps = self.rec[p or "/"]
            used += 1
            if kind == "S":
                self.leaves.append((p or "/", chosen, A, tables, {"p": 2, "t": 3}.get(data[-1], 0)))
                continue
            if kind == "c":
                H = A & ~self.covered(data)
                want = self.slack + 1 - int((H & B).sum())  # a counterexample V has at least so many points in H - B
                if want < 1:
                    raise Bad(f"{p}: chosen points are not covered")
            elif kind == "e" and self.need:  # R2 for the chosen point v: V contains a point at distance >= m from it
                if (v := int(data)) not in self.S0 + chosen:
                    raise Bad(f"{p}: not a chosen point")
                H, want = A & (cube.dist[v] >= self.need), 1
                if (H & B).any():
                    raise Bad(f"{p}: the point has a partner already")
            else:
                raise Bad(f"{p}: record of kind {kind}")
            H &= ~B
            if not reps:
                self.few(p, H, want)
                continue
            e, S = len(chosen) + 1, set(self.S0 + chosen)
            if len(set(reps)) != len(reps) or any(r in S or not 0 <= r < cube.size for r in reps):
                raise Bad(f"{p}: representatives")
            base, which = (*self.free, *chosen), np.full(cube.size, NONE)
            if TABLE < e <= self.E:
                tab, x = Deep(cube, base, reps, self.fixed), np.array([x for x in np.flatnonzero(A).tolist() if x not in S], dtype=np.int64)
                which[x] = tab.least(base, x, len(reps))
                below = tables + [(tab, None)]
            elif e <= self.E:
                tab = Table(self.iso, base, reps, e)
                tab.conf = [(*base, r) for r in reps]
                code = self.iso.codes(np.array([base], dtype=np.int64))[0]
                found = tab.lookup(code)
                for x in np.flatnonzero(A & (found < NONE)).tolist():
                    if x not in S and tab.confirm(code[x], (*base, x)):
                        which[x] = found[x]
                below = tables + [(tab, None)]
            else:
                which, below = self.pointwise(chosen, reps), tables
            self.few(p, H & (which == NONE), want)
            for i, r in enumerate(reps):
                t = [(a, i if b is None else b) for a, b in below]
                todo.append((p + DIGITS[i // 62] + DIGITS[i % 62], chosen + [r], A & ~(which < i), t))
        return nodes, depth, used


def roots_b(cube, n=N, k=K):
    even = cube.dist[0] % 2 == 0
    none = np.zeros((cube.size, cube.size), dtype=bool)
    for m in range(2, k, 2):
        t = 2**m - 1
        yield f"n{n}_k{k}_m{m}_h", [0, t], even & (cube.dist[0] <= m) & (cube.dist[t] <= k), m, [] if m == k - 1 else [0], m == k - 1, none


def roots_a(cube, n=N, k=K):
    w = cube.dist[0]
    odd = w % 2 == k % 2
    for T in range((k - 1) // 2 + 2):
        e = 2**k - 1
        if n - k < T <= (k - 1) // 2:
            continue  # no such y
        S0 = [0, e] + ([] if T == (k + 1) // 2 else [2 ** (T + 1) - 1 + (2**T - 1) * 2**k])
        early = np.outer(odd & (w == k), odd & (w < 2 * T + 1)) & (cube.dist == k - 1)
        apart = early | early.T
        A0 = odd & (w <= k) & ~((cube.dist > k) | apart)[S0[1:]].any(axis=0)
        A0[0] = True
        yield f"n{n}_k{k}_o{T}", S0, A0, 0, [0], False, apart


def symmetries(M, n):
    """Isometries of {0,1}^n that map M onto itself, as rows of images of all points. Each of them is checked; that all are found is not needed."""
    M = sorted(M)
    prof = {x: tuple(sorted((x ^ y).bit_count() for y in M)) for x in M}
    a, out, points = [x ^ M[0] for x in M], [], np.arange(1 << n)

    def go(order, target):  # coordinate i of a goes to coordinate order[i] of the target
        i = len(order)
        if i == n:
            out.append((q, order))
            return
        want = Counter(tuple(x >> j & 1 for j in range(i + 1)) for x in a)
        for c in range(n):
            if c not in order and Counter(tuple(x >> j & 1 for j in (*order, c)) for x in target) == want:
                go((*order, c), target)

    for q in M:
        if prof[q] == prof[M[0]]:
            go((), [x ^ q for x in M])
    rows = np.array([sum((((points ^ M[0]) >> i & 1) << c for i, c in enumerate(order)), np.zeros_like(points)) ^ q for q, order in out])
    for g in rows:
        if set(g[M].tolist()) != set(M) or any((np.sort(g ^ g[1 << i]) != np.sort(points ^ (1 << i))).any() for i in range(n)):
            raise Bad("symmetry")
    return rows


def cases(M, n, split):
    """The cases (path, T, R) of claim J for M: V contains the points T and none of the points R. split: path -> a point p. A node with a point p is
    divided: O = the orbit of p under the symmetries of M that map T onto T and R onto R. Case 0: some point of O is not in V; one of these symmetries
    moves it to p, so p is not in V. Case 1: O lies in V. The symmetries change neither the number of balls nor the condition on the points in M."""
    G, todo, used = symmetries(M, n) if split else None, [("", (), frozenset())], 0
    while todo:
        path, T, R = todo.pop()
        if path not in split:
            yield path, T, R
            continue
        p, used = split[path], used + 1
        H = [g for g in G if set(g[list(T)].tolist()) == set(T) and set(g[list(R)].tolist()) == R]
        O = {int(g[p]) for g in H}
        if p not in O or O & (set(T) | R):
            raise Bad("split")
        todo += [(path + "1", (*T, *sorted(O)), R), (path + "0", T, R | {p})]
    if used != len(split):
        raise Bad("cases that do not exist")


def read_split(d):
    split = {}
    if os.path.exists(name := os.path.join(d, "joint.split")):
        for line in open(name):
            a, path, p = line.split()
            split.setdefault(a, {})["" if path == "/" else path] = int(p)
    return split


def hexa(A):
    a = A.reshape(-1, 4).astype(int) @ np.array([1, 2, 4, 8])
    return "".join(DIGITS[v] for v in a)


def special(d, n, k):
    """The special sets that the checked proofs of claim B use, one line for each type."""
    types, used = {}, 0
    for name in sorted(glob.glob(os.path.join(d, f"n{n}_k{k}_m*_h.check"))):
        for line in open(name):
            if line.startswith("CORE"):
                raise Bad(f"{name}: a core")
            if line.startswith("SET "):
                used += 1
                M = [int(x) for x in line.split()[1].split(",")]
                form, origin, order = canon(M, n)
                if image(M, origin, order) != form or sorted(order) != list(range(n)):  # so M and form are isometric
                    raise Bad("canonical form")
                types[form] = name_of(form)
    if len(set(types.values())) != len(types):
        raise Bad("two types with one name")
    split, count = read_split(d), 0
    with open(os.path.join(d, "joint.leaves"), "w") as f:
        for M, name in sorted(types.items(), key=lambda t: t[1]):
            if len({x.bit_count() & 1 for x in M}) != 1:
                raise Bad("two parities")
            for path, T, R in cases(M, n, split.get(name, {})):
                A = np.zeros(1 << n, dtype=bool)
                A[list(M)] = True
                A[[x for x in range(1 << n) if (x ^ M[0]).bit_count() & 1]] = True
                A[list(R)] = False
                f.write(f"{name}{':' * bool(path)}{path} {','.join(map(str, M))};{','.join(map(str, T))} {hexa(A)}\n")
                count += 1
    print(f"{used} special sets in the proofs of claim B, {len(types)} types up to isometry, {count} cases of claim J, sizes {sorted(map(len, types))}")


def exceptions(d, n, k, ca, cb):
    """The sets N = M + o that the checked proofs of claim A leave: N - p is covered for every p in M; the problems of claim W are written down."""
    types, used, covers, whole, balls = {}, 0, {}, {}, 0
    for name in sorted(glob.glob(os.path.join(d, f"n{n}_k{k}_o*.check"))):
        for line in open(name):
            if line.startswith("CORE"):
                raise Bad(f"{name}: a core")
            if line.startswith("SET "):
                used += 1
                N = [int(x) for x in line.split()[1].split(",")]
                form, origin, order = canon(N, n)
                if image(N, origin, order) != form or sorted(order) != list(range(n)):  # so N and form are isometric
                    raise Bad("canonical form")
                types[form] = name_of(form)
    if types:
        for line in open(os.path.join(d, "except.fam")):
            name, p, data = line.split()
            covers[name, int(p)] = data
    if len(set(types.values())) != len(types):
        raise Bad("two types with one name")
    for N, name in types.items():
        odd = [x for x in N if x.bit_count() & 1]
        even = [x for x in N if not x.bit_count() & 1]
        M, o = (odd, even) if len(even) == 1 else (even, odd)
        if len(o) != 1 or len(M) < 2:
            raise Bad(f"{name}: not a set of one parity and one more point")
        for p in M:
            data = covers.get((name, p), "")
            if len(data) != ca * n or any(not 0 <= V.VAL.get(a, -1) <= 60 for a in data):
                raise Bad(f"{name}: no {ca} balls for the set without {p}")
            centres = [[V.VAL[a] for a in data[i * n:(i + 1) * n]] for i in range(ca)]
            for x in N:
                if x != p and not any(4 * sum((60 * (x >> i & 1) - a) ** 2 for i, a in enumerate(c)) < k * 60 * 60 for c in centres):
                    raise Bad(f"{name}: {x} is not covered without {p}")
            balls += 1
        form, origin, order = canon(M, n)
        if image(M, origin, order) != form or sorted(order) != list(range(n)):
            raise Bad("canonical form")
        whole[form] = "w:" + name_of(form)
    with open(os.path.join(d, "whole.leaves"), "w") as f:
        for M, name in whole.items():
            A = np.array([x in M or (x ^ M[0]).bit_count() & 1 == 1 for x in range(1 << n)])
            f.write(f"{name} {','.join(map(str, M))};{','.join(map(str, M))} {hexa(A)}\n")
    if whole:
        block = None
        for line in open(os.path.join(d, "cores.fam")):
            if line[0] == "=":
                block = line.split()[1]
            elif block in whole.values() and len(line.strip()) != (ca + cb) * n:
                raise Bad(f"{block}: a family that does not have {ca + cb} balls")
    print(f"{used} sets left by the proofs of claim A, {len(types)} types up to isometry, sizes {sorted(map(len, types))}; {balls} covers of these sets without one point; {len(whole)} problems of claim W")
    print("EXCEPTIONS OK")


def main():
    partial = sys.argv[-1] == "partial"
    if partial:
        sys.argv.pop()
    d, claim = sys.argv[1], sys.argv[2]
    n, k = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (N, K)
    if claim == "J":
        return special(d, n, k)
    if claim == "X":
        return exceptions(d, n, k, int(sys.argv[5]), int(sys.argv[6]))
    balls = {"B": 5, "A": 6}[claim] if len(sys.argv) < 6 else int(sys.argv[5])
    cube, good = Cube(n, 2), True
    for name, S0, A0, need, fixed, flips, apart in (roots_b if claim == "B" else roots_a)(cube, n, k):
        t0, path = time.time(), os.path.join(d, name + ".cert")
        try:
            if not os.path.exists(path):
                raise Bad("missing")
            t = Upper(cube, path, S0, A0, k, balls, int(claim == "B"), need, fixed, flips, apart, {"n": str(n), "k": str(k), "C": str(balls), "mode": "open", "S0": ",".join(map(str, S0))})
            t.partial = partial
            nodes, depth, used = t.verify()
            with open(os.path.join(d, name + ".leaves"), "w") as f:
                f.writelines(t.line(*l) for l in t.leaves)
            good &= not t.missing
            print(f"{name}: upper tree {f'NOT COMPLETE, {t.missing} open nodes' if t.missing else 'OK'}, {nodes} nodes, depth {depth}, {used} of {len(t.rec)} records, {len(t.leaves)} subtrees to check, {time.time() - t0:.0f} s")
        except Bad as e:
            good = False
            print(f"{name}: {str(e)[:200]}")
    print("UPPER TREES OK" if good else "NOT PROVED")


if __name__ == "__main__":
    main()
