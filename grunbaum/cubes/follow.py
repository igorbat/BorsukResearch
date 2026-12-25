"""End-to-end test of a directory of certificates: random sets V are carried through the proof. The rules are not used.

A random inclusion-maximal set V of squared diameter k in {0,1}^n or {-1,0,1}^n is sent to its root exactly as in the proof of the
reduction (least eccentricity m, for the ternary cube also the number z of zeros), and moved there by an isometry. At a node with
chosen points S the test keeps all isometric embeddings of S into V, looks for the least child i such that some of them extends to
S + r_i, and goes to that child; above the size limit E of the isomorph rejection one embedding is fixed. If no child fits, the
balls of the node must cover every image of V that contains S; this is checked directly, in integers, for a few embeddings.
A wrong root, a wrong exclusion or a wrong ball shows up as a node without a record, a set without a child, or a point outside.

Random sets seldom fall into a root with m = k, where every point of V has a partner at distance k. With paired=1 only such sets
are made. The last line counts the sets by root: a root that is not listed there has not been tested.

Supported: Boolean roots with full=1 or m < k, ternary roots; no files with units=1.
usage: python3 follow.py DIR n C open|closed [bool] [kmin= kmax= sec= seed= paired=1]
"""
import collections
import os
import random
import sys
import time

import numpy as np

DIGITS = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
VAL = {c: i for i, c in enumerate(DIGITS)}


class Cube:
    def __init__(self, n, q):
        self.n, self.q = n, q
        self.pt = (np.arange(q ** n)[:, None] // q ** np.arange(n) % q).astype(np.int64)
        sq = (self.pt ** 2).sum(axis=1)
        self.dist = sq[:, None] + sq[None, :] - 2 * self.pt @ self.pt.T
        self.at = {}

    def random_set(self, k, rnd):
        """Random inclusion-maximal set of squared diameter <= k."""
        N, d = len(self.pt), self.dist
        V = [rnd.randrange(N)]
        far = np.flatnonzero(d[V[0]] == k)
        if len(far):
            V.append(int(rnd.choice(far)))
        style, c = rnd.random(), rnd.randrange(N)
        ok = (d[V] <= k).all(axis=0)
        ok[V] = False
        while ok.any():
            cand = np.flatnonzero(ok)
            if style < 0.5:  # grows towards a random point: larger sets
                pick = cand[[rnd.randrange(len(cand)) for _ in range(rnd.choice([2, 4, 16]))]]
                v = int(pick[np.argmin(d[c, pick])])
            else:
                v = int(cand[rnd.randrange(len(cand))])
            V.append(v)
            ok &= d[v] <= k
            ok[v] = False
        return np.array(V)

    def paired_set(self, k, rnd):
        """Random inclusion-maximal set of squared diameter k in which every point has a partner at distance k; None: no luck."""
        N, d = len(self.pt), self.dist
        if k not in self.at:
            self.at[k] = (d == k).astype(np.float32)
        V, inside, ok, lonely = [], np.zeros(N, dtype=bool), np.ones(N, dtype=bool), []
        style, c = rnd.random(), rnd.randrange(N)
        while True:
            if lonely:
                v = lonely.pop(rnd.randrange(len(lonely)))
                if (d[v, V] == k).any():
                    continue
                cand = np.flatnonzero(ok & (d[v] == k))
            else:
                if not ok.any():
                    return np.array(V)
                paired = self.at[k] @ (ok | inside).astype(np.float32) > 0
                cand, bad = ok & paired, np.flatnonzero(ok & ~paired)
                if len(bad):  # a candidate that can no longer get a partner has to be excluded by some other point
                    cand &= d[bad[rnd.randrange(len(bad))]] > k
                cand = np.flatnonzero(cand)
            if not len(cand):
                return None
            if style < 0.5:  # grows towards a random point
                pick = cand[[rnd.randrange(len(cand)) for _ in range(rnd.choice([2, 4, 16]))]]
                v = int(pick[np.argmin(d[c, pick])])
            else:
                v = int(cand[rnd.randrange(len(cand))])
            V.append(v)
            lonely.append(v)
            inside[v] = True
            ok &= d[v] <= k
            ok[v] = False

    def normal(self, cols, rows, flips):
        """Sorted columns, up to reflection if `flips`."""
        if flips:
            cols = np.minimum(cols, self.q ** rows - 1 - cols)
        return np.sort(cols, axis=-1)


class File:
    def __init__(self, path):
        self.rec = {}
        with open(path) as f:
            self.head = dict(t.split("=") for t in f.readline()[1:].split())
            for line in f:
                p, kind, data, reps = line.split()
                self.rec["" if p == "/" else p] = (kind, data, [] if reps == "-" else [int(r) for r in reps.split(",")])
        self.S0 = [int(x) for x in self.head["S0"].split(",")]
        self.D, self.E, self.full = int(self.head["D"]), int(self.head.get("iso", 0)), self.head.get("full") == "1"
        assert "units" not in self.head


def follow(cube, V, d, C, mode, files, rnd):
    """Returns (verdict, name of the root, depth). verdict None: fine."""
    n, q, dist, pt = cube.n, cube.q, cube.dist[np.ix_(V, V)], cube.pt[V]
    k, ecc = int(dist.max()), dist.max(axis=1)
    m = int(ecc.min())
    if q == 2:
        name = f"n{n}_k{k}_m{m}"
        s = rnd.choice(np.flatnonzero(ecc == m).tolist())
    else:
        zeros = np.where(ecc == m, (pt == 1).sum(axis=1), -1)
        s = rnd.choice(np.flatnonzero(zeros == zeros.max()).tolist())
        name = f"t{n}_k{k}_m{m}_z{zeros.max()}"
    if name not in files:
        path = os.path.join(d, name + ".cert")
        if not os.path.exists(path):
            return "no file", name, 0
        files[name] = File(path)
    f = files[name]
    h = f.head
    assert (int(h["n"]), int(h["amax"]), int(h["k"]), int(h["m"]), int(h["C"]), h["mode"]) == (n, q - 1, k, m, C, mode), h
    # rows: the points of S0 and the chosen points. flips: a column may be replaced by its reflection
    if q == 2:
        flips = m == k
        if flips and not f.full:
            return "skipped", name, 0
        if flips:  # any pair at distance k may play the role of 0, t
            emb = np.argwhere(dist == k)
        else:      # s is moved to 0 by a translation; any point at distance m may play the role of t
            pt = pt ^ pt[s]
            far = np.flatnonzero(dist[s] == m)
            if not f.full:
                far = far[[rnd.randrange(len(far))]]
            emb = np.stack([np.full(len(far), s), far], axis=1)
    else:
        flips, emb = True, np.array([[s]])
    S, p, free_iso = list(f.S0), "", f.E if f.full or q == 3 else 0
    assert emb.shape[1] == len(S)
    cols = sum(pt[emb[:, j]] * q ** j for j in range(len(S)))
    want = cube.normal(sum(cube.pt[x] * q ** j for j, x in enumerate(S)), len(S), flips)
    keep = (cube.normal(cols, len(S), flips) == want).all(axis=1)
    emb, cols = emb[keep], cols[keep]
    if not len(emb):
        return "the root does not fit", name, 0

    def extend(r):
        ok = np.ones((len(emb), len(V)), dtype=bool)
        for j, x in enumerate(S):
            ok &= dist[emb[:, j]] == cube.dist[x, r]
        e, v = np.nonzero(ok)
        new = cols[e] + pt[v] * q ** len(S)
        want = cube.normal(sum(cube.pt[x] * q ** j for j, x in enumerate([*S, r])), len(S) + 1, flips)
        good = (cube.normal(new, len(S) + 1, flips) == want).all(axis=1)
        return np.hstack([emb[e[good]], v[good, None]]), new[good]

    def covered(e, data):
        """Do the balls cover the image of V under an isometry that maps the embedded points onto S?"""
        top, goal = q ** len(S) - 1, sum(cube.pt[x] * q ** j for j, x in enumerate(S))
        norm = (lambda c: np.minimum(c, top - c)) if flips else (lambda c: c)
        img = np.zeros_like(pt)
        for i, j in zip(np.argsort(norm(cols[e]), kind="stable"), np.argsort(norm(goal), kind="stable")):
            same = cols[e, i] == goal[j]
            assert same or (flips and cols[e, i] == top - goal[j])
            img[:, j] = pt[:, i] if same else q - 1 - pt[:, i]
        code = (img * q ** np.arange(n)).sum(axis=1)
        assert (cube.dist[np.ix_(code, code)] == dist).all() and code[emb[e]].tolist() == S
        a = [VAL[x] for x in data]
        c = np.array(a).reshape(-1, n)
        assert len(c) <= C and (q - 1) * f.D <= 61
        val = 4 * ((f.D * img[:, None, :] - c[None, :, :]) ** 2).sum(axis=2)
        return ((val < k * f.D ** 2) if mode == "open" else (val <= k * f.D ** 2)).any(axis=1).all()

    while True:
        depth = len(S) - len(f.S0)
        if p not in f.rec:
            return "no record", name, depth
        kind, data, reps = f.rec[p]
        if depth >= max(free_iso, 1) and len(emb) > 1:  # one embedding is fixed from here on
            e = rnd.randrange(len(emb))
            emb, cols = emb[e:e + 1], cols[e:e + 1]
        if len(emb) > 100000:
            return "skipped", name, depth
        for i, r in enumerate(reps):
            new = extend(r)
            if len(new[0]):
                emb, cols = new
                S.append(r)
                p += DIGITS[i // 62] + DIGITS[i % 62]
                break
        else:
            if kind != "c":
                return "no child", name, depth
            return (None if all(covered(e, data) for e in rnd.sample(range(len(emb)), min(3, len(emb)))) else "not covered"), name, depth


def main():
    args = [a for a in sys.argv[1:] if "=" not in a]
    opt = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    d, n, C, mode, q = args[0], int(args[1]), int(args[2]), args[3], 2 if "bool" in args else 3
    rnd, cube = random.Random(int(opt.get("seed", 1))), Cube(n, q)
    ks = [k for k in np.unique(cube.dist).tolist() if max(1, int(opt.get("kmin", 1))) <= k <= int(opt.get("kmax", 4 * n))]
    t0, files, stat, depths, roots, sizes = time.time(), {}, collections.Counter(), collections.Counter(), collections.Counter(), []
    while time.time() - t0 < float(opt.get("sec", 30)):
        V = (cube.paired_set if "paired" in opt else cube.random_set)(rnd.choice(ks), rnd)
        if V is None:
            continue
        why, name, depth = follow(cube, V, d, C, mode, files, rnd)
        stat[why or "ok"] += 1
        depths[depth] += why is None
        roots[name] += 1
        sizes.append(len(V))
        if why and why != "skipped":
            if sum(stat.values()) - stat["ok"] - stat["skipped"] <= 10:
                print("BAD:", why, name, "depth", depth, "V =", sorted(V.tolist())[:40])
    print(f"{d}: {dict(stat)}, {len(roots)} different roots, |V| {min(sizes)}..{max(sizes)}, depths {dict(sorted(depths.items()))}, "
          f"sets by root: {dict(roots.most_common(12))}")
    sys.exit(any(w not in ("ok", "skipped") for w in stat))


if __name__ == "__main__":
    main()
