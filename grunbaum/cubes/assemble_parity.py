"""End-to-end test of the whole parity proof: a random V in {0,1}^n of diameter k (k odd) gets its CB + CA open balls from the certificates.

The steps are those in the text of verify_parity.py: the halves E and O are carried through the trees of claim B; a special set leads to claim J; otherwise the
points e and o that are left get one ball, or claim A gives CA balls for E + o, or E + o lies in an exceptional set. As in the proof every set is first
extended to a maximal one. All balls are mapped back by the isometries that were used, and the
cover of V is checked directly, in integers. The rules, the exclusions and the solver are not used, so this tests the result and not the proof.
usage: python3 assemble_parity.py DIR n k CB CA sec= seed= [only=special|exception]
  only=special: V contains a random copy of a special set; only=exception: claim A alone, for random parts of the exceptional sets
"""
import collections
import glob
import os
import random
import sys
import time

import numpy as np

from core_types import canon, name_of
from follow import VAL, Cube, File
from follow_parity import Blocks, walk
from verify_parity import read_split, symmetries

D = 60


def apply(m, x):
    """m = (src, flip): bit j of the image is bit src[j] of x, reflected if flip[j]."""
    return sum((x >> i & 1 ^ f) << j for j, (i, f) in enumerate(zip(*m)))


def back(m, c):
    """The ball with centre c in the image, in the coordinates of the original."""
    out = [0] * len(c)
    for j, (i, f) in enumerate(zip(*m)):
        out[i] = D - c[j] if f else c[j]
    return out


def shift(t, n):
    return list(range(n)), [t >> i & 1 for i in range(n)]


def balls(data, n):
    return [[VAL[x] for x in data[i:i + n]] for i in range(0, len(data), n)]


def inside(c, x, k):
    return 4 * sum((D * (x >> i & 1) - a) ** 2 for i, a in enumerate(c)) < k * D * D


def left(V, cover, k):
    return [x for x in V if not any(inside(c, x, k) for c in cover)]


def grow(cube, X, ok, d, rnd):
    """X and random points with ok, as long as all distances are <= d."""
    X = list(X)
    ok = ok & (cube.dist[X] <= d).all(axis=0)
    ok[X] = False
    while ok.any():
        X.append(v := int(rnd.choice(np.flatnonzero(ok).tolist())))
        ok &= cube.dist[v] <= d
        ok[v] = False
    return X


class Skipped(Exception):
    pass


class Proof:
    def __init__(self, d, n, k, cb, ca, rnd):
        self.d, self.n, self.k, self.cb, self.ca, self.rnd, self.cube = d, n, k, cb, ca, rnd, Cube(n, 2)
        self.files, self.count, self.split, self.sym = {}, collections.Counter(), read_split(d), {}
        self.cores, self.odd = Blocks(os.path.join(d, "cores.fam")), self.cube.dist[0] % 2 == 1
        self.without = {}  # exceptional set, point: balls for the set without the point
        if os.path.exists(f := os.path.join(d, "except.fam")):
            for line in open(f):
                name, p, data = line.split()
                self.without[name, int(p)] = balls(data, n)

    def tree(self, name, X, emb, flips, claim):
        """Balls for X in its own coordinates, or (None, special set, isometry)."""
        if name not in self.files:
            self.files[name] = File(os.path.join(self.d, name + ".cert")), Blocks(os.path.join(self.d, name + ".fam"))
        f, blocks = self.files[name]
        out = {}
        verdict, _, kind = walk(self.cube, np.array(X), f, blocks, f.S0, emb, flips, claim, self.k, self.rnd, False, out)
        assert verdict is None, (name, verdict, X)
        self.count[name, kind] += 1
        if kind == "skipped":  # too many embeddings to look at all of them
            raise Skipped
        if "special" in out:
            return None, out["special"], out["map"]
        return [back(out["map"], c) for c in balls(out["balls"], self.n)], None, None

    def half(self, X):
        """Claim B for points of one parity. Returns balls that leave at most one point, or (None, special set, isometry of the whole cube)."""
        k, n = self.k, self.n
        if len(X) < 2:
            return [], None, None
        X = np.array(grow(self.cube, X, self.odd == self.odd[X[0]], k - 1, self.rnd))
        dist = self.cube.dist[np.ix_(X, X)]
        ecc = dist.max(axis=1)
        m = int(ecc.min())
        s = int(self.rnd.choice(np.flatnonzero(ecc == m).tolist()))
        t = int(X[s])
        if m == k - 1:
            emb = np.argwhere(dist == m)
        else:
            far = np.flatnonzero(dist[s] == m)
            emb = np.stack([np.full(len(far), s), far], axis=1)
        cover, M, g = self.tree(f"n{n}_k{k}_m{m}_h", X ^ t, emb, m == k - 1, "B")
        if cover is not None:
            return [back(shift(t, n), c) for c in cover], None, None
        return None, M, [shift(t, n), g]

    def joint(self, V, M, maps):
        """Claim J: all balls for V, or balls that leave at most one point of the half that lies in M. Returns (balls, is it a cover of V)."""
        n, k = self.n, self.k
        form, origin, order = canon(M, n)
        maps, name = maps + [shift(origin, n), (list(order), [0] * n)], name_of(form)
        W = list(V)
        for m in maps:
            W = [apply(m, x) for x in W]
        parity = form[0].bit_count() % 2
        assert all(x in form for x in W if x.bit_count() % 2 == parity)
        inner = np.zeros(1 << n, dtype=bool)
        inner[list(form)] = True
        W = grow(self.cube, W, inner | (self.odd != parity), k, self.rnd)
        path, T, R, split = "", (), frozenset(), self.split.get(name, {})
        if split and name not in self.sym:
            self.sym[name] = symmetries(form, n)
        while path in split:
            p = split[path]
            H = [g for g in self.sym[name] if set(g[list(T)].tolist()) == set(T) and set(g[list(R)].tolist()) == R]
            O = {int(g[p]) for g in H}
            if missing := sorted(O - set(W)):
                h = next(g for g in H if int(g[missing[0]]) == p)
                src, flip = [0] * n, [int(h[0]) >> j & 1 for j in range(n)]
                for i in range(n):
                    src[int(h[1 << i] ^ h[0]).bit_length() - 1] = i
                maps, W = maps + [(src, flip)], [int(h[x]) for x in W]
                assert W == [apply((src, flip), x) for x in (apply_back(W, h))]
                path, R = path + "0", R | {p}
            else:
                path, T = path + "1", (*T, *sorted(O))
        fam, _ = self.cores.get(name + (":" + path if path else ""))
        own = [x for x in W if x.bit_count() % 2 == parity]
        for data in fam:
            cover = balls(data, n)
            whole = len(cover) != self.cb
            if len(left(W, cover, k)) == 0 if whole else len(left(own, cover, k)) <= 1:
                for m in reversed(maps):
                    cover = [back(m, c) for c in cover]
                self.count["J", "all" if whole else "half"] += 1
                return cover, whole
        raise AssertionError((name, path, "no family fits", V))

    def cover(self, V):
        """At most CB + CA balls for V."""
        n, k, near = self.n, self.k, []
        for p in (0, 1):
            X = [x for x in V if x.bit_count() % 2 == p]
            cover, M, maps = self.half(X)
            if cover is None:
                cover, whole = self.joint(V, M, maps)
                if whole:
                    return cover
            rest = left(X, cover, k)
            assert len(cover) <= self.cb and len(rest) <= 1
            near.append((X, cover, rest))
        (E, a, e), (O, b, o) = near
        if not e or not o:
            self.count["end", "a half is covered"] += 1
            return a + b + [[D * (x >> i & 1) for i in range(n)] for x in e + o]
        if (e[0] ^ o[0]).bit_count() < k:
            self.count["end", "one more ball"] += 1
            return a + b + [[D // 2 * ((e[0] >> i & 1) + (o[0] >> i & 1)) for i in range(n)]]
        if self.rnd.random() < 0.5:
            E, b, o, e = O, a, e, o
        self.count["end", "claim A"] += 1
        c6 = self.six([x ^ o[0] for x in E])
        if c6 is None:  # E + o is a whole exceptional set
            raise AssertionError(("claim W", V))
        return b + [back(shift(o[0], n), c) for c in c6]

    def six(self, X):
        """Claim A for a set X of odd points: CA balls for X + 0. None: X + 0 is a whole exceptional set."""
        n, k = self.n, self.k
        small = X
        X = np.array([0] + grow(self.cube, X, self.odd & (self.cube.dist[0] <= k), k - 1, self.rnd))  # odd points and 0
        w, dist = self.cube.dist[0][X], self.cube.dist[np.ix_(X, X)]
        assert w.max() == k and all(x % 2 for x in w[1:])
        pairs = [(int(w[j]), int(i), int(j)) for i in np.flatnonzero(w == k) for j in np.flatnonzero((dist[i] == k - 1) & (np.arange(len(X)) > 0))]
        if pairs:
            low = min(pairs)[0]
            T, emb = (low - 1) // 2, np.array([(0, i, j) for a_, i, j in pairs if a_ == low])
        else:
            T, emb = (k + 1) // 2, np.array([(0, int(i)) for i in np.flatnonzero(w == k)])
        cover, N, g = self.tree(f"n{n}_k{k}_o{T}", X, emb, False, "A")
        if cover is not None:
            return cover
        form, origin, order = canon(N, n)
        maps, W = [g, shift(origin, n), (list(order), [0] * n)], [0, *small]
        for m in maps:
            W = [apply(m, x) for x in W]
        assert set(W) <= set(form)
        if not (gone := sorted(set(form) - set(W))):
            return None
        self.count["end", "part of an exceptional set"] += 1
        cover = self.without[name_of(form), gone[0]]
        for m in reversed(maps):
            cover = [back(m, c) for c in cover]
        return cover


def apply_back(W, h):
    inv = {int(y): x for x, y in enumerate(h)}
    return [inv[x] for x in W]


def main():
    d, n, k, cb, ca = sys.argv[1], *map(int, sys.argv[2:6])
    opt = dict(a.split("=") for a in sys.argv[6:])
    rnd, t0, total, most = random.Random(int(opt.get("seed", 1))), time.time(), 0, 0
    proof = Proof(d, n, k, cb, ca, rnd)
    cube, sizes = proof.cube, []
    special = [[int(x) for x in l.split()[1].split(",")] for l in open(s)] if os.path.exists(s := os.path.join(d, "special.txt")) else []
    if opt.get("only") == "exception":
        left_over = [[int(x) for x in l.split()[1].split(",")] for f in sorted(glob.glob(os.path.join(d, f"n{n}_k{k}_o*.check"))) for l in open(f) if l.startswith("SET ")]
        while left_over and time.time() - t0 < float(opt.get("sec", 60)):
            order = rnd.sample(range(n), n)
            X = [apply((order, [0] * n), x) for x in rnd.choice(left_over) if x]
            for _ in range(rnd.choice([1, 1, 2, 3, 5, 9])):
                X.pop(rnd.randrange(len(X)))
            if max(x.bit_count() for x in X) == k:
                try:
                    cover = proof.six(X)
                except Skipped:
                    continue
                assert len(cover) <= ca and not left([0, *X], cover, k), ("NOT COVERED", X, cover)
                total += 1
        return print(f"{total} parts of exceptional sets covered by {ca} balls;", ", ".join(f"{a} {b}: {c}" for (a, b), c in sorted(proof.count.items())))
    while time.time() - t0 < float(opt.get("sec", 60)):
        if special and (opt.get("only") == "special" or rnd.random() < 0.1):
            order, t = rnd.sample(range(n), n), rnd.randrange(1 << n)
            V = [apply((order, [t >> i & 1 for i in range(n)]), x) for x in rnd.choice(special)]
            ok = (cube.dist[V] <= k).all(axis=0)
            ok[V] = False
            while ok.any():
                V.append(v := int(rnd.choice(np.flatnonzero(ok).tolist())))
                ok &= cube.dist[v] <= k
                ok[v] = False
        else:
            V = cube.paired_set(k, rnd) if rnd.random() < 0.3 else cube.random_set(k, rnd)
            if V is None:
                continue
            V = [int(x) for x in V]
        if rnd.random() < 0.2:
            V = [x for x in V if rnd.random() < 0.85]
        if len(V) < 2 or cube.dist[np.ix_(V, V)].max() != k:
            continue
        try:
            cover = proof.cover(V)
        except Skipped:
            continue
        assert len(cover) <= cb + ca and not left(V, cover, k), ("NOT COVERED", V, cover)
        total, most = total + 1, max(most, len(cover))
        sizes.append(len(V))
    print(f"{total} sets of {min(sizes)}-{max(sizes)} points covered, at most {most} balls;", ", ".join(f"{a} {b}: {c}" for (a, b), c in sorted(proof.count.items())))


if __name__ == "__main__":
    main()
