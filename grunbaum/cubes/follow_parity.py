"""End-to-end test of the certificates of the parity proof (verify_parity.py): random sets are carried through the trees of the claims B and A.

Claim B: a random maximal set X of even points with distances <= k - 1 (and random subsets of it) is moved to its root by an isometry. At a node with
chosen points S the test keeps all isometric embeddings of S into X, looks for the least child i such that some of them extends to S + r_i, and
goes there. If no child fits, the balls of the node must leave at most one point of the image of X. At a node of kind 'S' one of the families of its block
must do so, or the image lies in one of the special sets of the block. The subtrees are proved for maximal X only, so a failure there does not count
for the other X.
Claim A: the same for a random set X of odd points with distances <= k to 0 and a point at distance k from 0; the balls must cover X + 0, or X + 0 lies
in one of the sets that the block leaves over (exceptions.py).
The rules and the solver are not used, so a wrong root, a wrong exclusion or a wrong ball shows up directly.
usage: python3 follow_parity.py DIR B|A n k balls sec= seed= [partial]       partial: nodes without a record are counted, not reported
"""
import collections
import os
import random
import sys
import time

import numpy as np

from follow import DIGITS, VAL, Cube, File


class Blocks:
    """The blocks of DIR/ROOT.fam, read when they are needed. The last block of a name counts."""

    def __init__(self, path):
        self.f, self.at, self.path = None, {}, path
        if os.path.exists(path):
            self.f = open(path, "rb")
            pos = 0
            for line in self.f:
                if line.startswith(b"= "):
                    self.at[line.split()[1].decode()] = pos
                pos += len(line)

    def get(self, name):
        self.f.seek(self.at[name])
        _, _, a, b = self.f.readline().split()
        fam = [self.f.readline().decode().strip() for _ in range(int(a))]
        return fam, [{int(x) for x in self.f.readline().decode().split()[1].split(",")} for _ in range(int(b))]


def random_set(world, dist, k, rnd, start):
    """Random maximal set of points of `world` with distances <= k - 1 that contains `start`."""
    V, style, c = list(start), rnd.random(), rnd.randrange(len(dist))
    ok = world & (dist[V] < k).all(axis=0)
    ok[V] = False
    while ok.any():
        cand = np.flatnonzero(ok)
        if style < 0.7:  # grows towards a random point: larger sets
            pick = cand[[rnd.randrange(len(cand)) for _ in range(rnd.choice([1, 2, 4, 16]))]]
            v = int(pick[np.argmin(dist[c, pick])])
        else:
            v = int(cand[rnd.randrange(len(cand))])
        V.append(v)
        ok &= dist[v] < k
        ok[v] = False
    return V


def walk(cube, X, f, blocks, S0, emb, flips, claim, k, rnd, partial, out=None):
    """Returns (verdict, depth, kind of the last node); verdict None: fine. out: gets the balls (or the special set) and the isometry to the last node."""
    n, q, dist, pt = cube.n, 2, cube.dist[np.ix_(X, X)], cube.pt[X]
    S, p = list(S0), ""
    cols = sum(pt[emb[:, j]] * q ** j for j in range(len(S)))
    want = cube.normal(sum(cube.pt[x] * q ** j for j, x in enumerate(S)), len(S), flips)
    keep = (cube.normal(cols, len(S), flips) == want).all(axis=1)
    emb, cols = emb[keep], cols[keep]
    if not len(emb):
        return "the root does not fit", 0, "-"

    def extend(r):
        ok = np.ones((len(emb), len(X)), dtype=bool)
        for j, x in enumerate(S):
            ok &= dist[emb[:, j]] == cube.dist[x, r]
        e, v = np.nonzero(ok)
        new = cols[e] + pt[v] * q ** len(S)
        want = cube.normal(sum(cube.pt[x] * q ** j for j, x in enumerate([*S, r])), len(S) + 1, flips)
        good = (cube.normal(new, len(S) + 1, flips) == want).all(axis=1)
        return np.hstack([emb[e[good]], v[good, None]]), new[good]

    def image(e):
        top, goal = q ** len(S) - 1, sum(cube.pt[x] * q ** j for j, x in enumerate(S))
        norm = (lambda c: np.minimum(c, top - c)) if flips else (lambda c: c)
        img, src, flip = np.zeros_like(pt), [0] * n, [0] * n
        for i, j in zip(np.argsort(norm(cols[e]), kind="stable"), np.argsort(norm(goal), kind="stable")):
            same = cols[e, i] == goal[j]
            assert same or (flips and cols[e, i] == top - goal[j])
            img[:, j] = pt[:, i] if same else 1 - pt[:, i]
            src[j], flip[j] = int(i), int(not same)
        code = (img * q ** np.arange(n)).sum(axis=1)
        assert (cube.dist[np.ix_(code, code)] == dist).all() and code[emb[e]].tolist() == S
        if out is not None:
            out["map"] = (src, flip)
        return img, code

    def enough(data, img, code):
        c = np.array([VAL[x] for x in data]).reshape(-1, n)
        left = code[~(4 * ((f.D * img[:, None, :] - c[None, :, :]) ** 2).sum(axis=2) < k * f.D ** 2).any(axis=1)]
        if claim == "B":
            return len(left) <= 1
        if len(c) == int(f.head["C"]):
            return not len(left)
        left = left[left != 0]  # one ball less: it covers 0 and one more point
        return not len(left) or (len(left) == 1 and cube.dist[0][left[0]] < k)

    while True:
        depth = len(S) - len(S0)
        if (p or "/") not in f.rec and p not in f.rec:
            return None if partial else "no record", depth, "open"
        kind, data, reps = f.rec[p]
        if (depth >= f.E or kind == "S") and len(emb) > 1:
            e = rnd.randrange(len(emb))
            emb, cols = emb[e:e + 1], cols[e:e + 1]
        if len(emb) > 60000:
            return None, depth, "skipped"
        if kind == "S":
            fam, special = blocks.get(p or "/")
            img, code = image(0)
            if d := next((d for d in fam if enough(d, img, code)), None):
                if out is not None:
                    out["balls"] = d
                return None, depth, "S"
            if M := next((M for M in special if set(code.tolist()) <= M), None):
                if out is not None:
                    out["special"] = M
                return None, depth, "special"
            return "no family of the block fits", depth, "S"
        for i, r in enumerate(reps):
            new = extend(r)
            if len(new[0]):
                emb, cols = new
                S.append(r)
                p += DIGITS[i // 62] + DIGITS[i % 62]
                break
        else:
            if kind != "c":
                return "no child fits", depth, kind
            for e in {0, len(emb) - 1}:
                if not enough(data, *image(e)):
                    return "the balls of the node leave too much", depth, kind
            if out is not None:
                out["balls"] = data
            return None, depth, kind


def main():
    d, claim, n, k = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    opt = dict(a.split("=") for a in sys.argv[6:] if "=" in a)
    partial, rnd, t0 = "partial" in sys.argv, random.Random(int(opt.get("seed", 1))), time.time()
    cube, files, blocks, count, bad = Cube(n, 2), {}, {}, collections.Counter(), 0
    dist, w = cube.dist, cube.dist[0]
    while time.time() - t0 < float(opt.get("sec", 60)):
        if claim == "B":
            X = random_set(w % 2 == 0, dist, k, rnd, [0])
            if rnd.random() < 0.3:
                X = [0] + [x for x in X[1:] if rnd.random() < 0.8]
            if len(X) < 2:
                continue
            X = np.array(X)
            D = dist[np.ix_(X, X)]
            ecc = D.max(axis=1)
            m = int(ecc.min())
            name = f"n{n}_k{k}_m{m}_h"
            if m == k - 1:
                emb = np.argwhere(D == m)
            else:
                s = int(rnd.choice(np.flatnonzero(ecc == m)))
                X = X ^ X[s]
                far = np.flatnonzero(D[s] == m)
                emb = np.stack([np.full(len(far), s), far], axis=1)
            flips = m == k - 1
        else:
            e = 2**k - 1
            X = random_set((w % 2 == k % 2) & (w <= k), dist, k, rnd, [e])
            if rnd.random() < 0.3:
                X = [e] + [x for x in X[1:] if rnd.random() < 0.8]
            X = np.array([0, *X])
            wx, D = w[X], dist[np.ix_(X, X)]
            pairs = [(int(wx[j]), i, j) for i in np.flatnonzero(wx == k) for j in np.flatnonzero((D[i] == k - 1) & (np.arange(len(X)) > 0))]
            if pairs:
                T = (min(pairs)[0] - 1) // 2
                emb = np.array([(0, i, j) for a, i, j in pairs if a == 2 * T + 1])
            else:
                T, emb = (k + 1) // 2, np.array([(0, i) for i in np.flatnonzero(wx == k)])
            name, flips = f"n{n}_k{k}_o{T}", False
        if name not in files:
            path = os.path.join(d, name + ".cert")
            if not os.path.exists(path):
                count[name, "no file"] += 1
                continue
            files[name], blocks[name] = File(path), Blocks(os.path.join(d, name + ".fam"))
        f = files[name]
        verdict, depth, kind = walk(cube, X, f, blocks[name], f.S0, emb, flips, claim, k, rnd, partial)
        if verdict and kind == "S":
            Y = X if claim == "B" else X[1:]
            more = (w % 2 == w[Y[0]] % 2) & (dist[Y] < k).all(axis=0) & ((w <= k) | (claim == "B"))
            if more.sum() > len(Y):
                verdict, kind = None, "S, not maximal"
        count[name, kind] += 1
        if verdict:
            bad += 1
            print(f"{name}: {verdict}, depth {depth}, {len(X)} points: {X.tolist()}")
            if bad > 10:
                break
    print(f"claim {claim}: {sum(count.values())} sets, {bad} failures;", ", ".join(f"{a} {b}: {c}" for (a, b), c in sorted(count.items())))


if __name__ == "__main__":
    main()
