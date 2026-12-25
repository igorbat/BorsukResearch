"""Test of check_sub.cpp against brute force: small random problems, all sets V are listed.

A problem is a set A of a few points of {0,1}^n, points S (claim J: a set M, chosen points T, points of M that are not in A), sometimes configurations of which V contains no image with at most f points outside S, and random families of balls, some of them made to fit the sets V.
Truth: is there a set V as in the head of check_sub.cpp that contradicts all families? check_sub must accept exactly the problems without such a V.
usage: python3 test_check_sub.py CHECK_SUB [rounds=] [seed=]
"""
import itertools
import os
import random
import subprocess
import sys
import tempfile

DIG = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
D = 60


def dist(x, y):
    return (x ^ y).bit_count()


def truth(n, k, C, slack, open_, typ, joint, maxi, S, T, A, fams, bigs, images):
    """Some V without a cover, or None. V contains S (claim J: T; S is the set M)."""
    def comp(x, y):
        d = dist(x, y)
        if d > k:
            return False
        if typ is not None and d == k - 1:
            for a, b in ((x, y), (y, x)):
                if a.bit_count() == k and b.bit_count() % 2 == k % 2 and b.bit_count() < 2 * typ + 1:
                    return False
        return True

    def inside(c, x):
        s = sum((D * (x >> q & 1) - c[q]) ** 2 for q in range(n))
        return 4 * s < k * D * D if open_ else 4 * s <= k * D * D

    A = sorted(A)
    must = T if joint else S
    free = [x for x in A if x not in must]
    cov = [(len(f), {x for x in A if any(inside(c, x) for c in f)}) for f in fams]
    p = S[0].bit_count() % 2
    if joint:
        W = [y for y in range(1 << n) if y in S or y.bit_count() % 2 != p]
    elif typ is not None:
        W = [y for y in range(1 << n) if y.bit_count() % 2 == k % 2 and y.bit_count() <= k]
    else:
        W = [y for y in range(1 << n) if y.bit_count() % 2 == p]
    found = None

    def good(V):  # does V contradict everything?
        V = set(V)
        if any(im <= V for im in images):
            return False
        for m, c in cov:
            if joint and m == joint:
                if len({x for x in V if x in S} - c) <= 1:
                    return False
            elif len(V - c) <= slack:
                return False
        if any(V <= set(b) for b in bigs):
            return False
        return not maxi or all(y in V or any(dist(y, v) > k for v in V) for y in W)

    def go(i, V):
        nonlocal found
        if found is not None:
            return
        if i == len(free):
            if good(V):
                found = V
            return
        if all(comp(free[i], v) for v in V):
            go(i + 1, V + [free[i]])
        go(i + 1, V)
    if all(comp(a, b) for a in must for b in must):
        go(0, list(must))
    return found


def all_images(K, n, fix, A, S, f):
    """The images of K inside A with at most f points outside S: all isometries of {0,1}^n (fix: those that keep 0) are tried."""
    out = set()
    for p in itertools.permutations(range(n)):
        M = [sum((x >> i & 1) << p[i] for i in range(n)) for x in K]
        for t in [0] if fix else {M[0] ^ a for a in A}:
            im = frozenset(x ^ t for x in M)
            if im <= A and len(im - S) <= f:
                out.add(im)
    return out


def ball(n, k, pts, rnd):
    """A centre close to the mean of some of the points."""
    q = rnd.sample(pts, min(len(pts), rnd.randint(1, 4)))
    return [max(0, min(D, round(D * sum(x >> i & 1 for x in q) / len(q)) + rnd.choice([0, 0, 0, -5, 5]))) for i in range(n)]


def main():
    exe = sys.argv[1]
    opt = dict(a.split("=") for a in sys.argv[2:])
    rnd = random.Random(int(opt.get("seed", 1)))
    total = wrong = yes = 0
    for _ in range(int(opt.get("rounds", 40))):
        n = rnd.choice([4, 5, 6])
        k = rnd.choice([x for x in (2, 3, 4, 5) if x < n])
        open_, C = rnd.random() < 0.7, rnd.choice([1, 2, 3])
        mode = rnd.choice(["b", "a", "j", "plain"])
        maxi = mode != "plain" and rnd.random() < 0.6
        slack, typ, joint = 0, None, 0
        if mode == "a":
            k = k if k % 2 else (k + 1 if k + 1 < n else k - 1)
            typ = rnd.randint(0, (k + 1) // 2)
        elif mode == "j":
            C, joint = rnd.choice([2, 3]), 1
        else:
            slack = rnd.choice([0, 1])
        conf = mode != "j" and rnd.random() < 0.7
        fix = conf and (mode == "a" or (mode == "b" and rnd.random() < 0.3))
        leaves, blocks, want = [], [], {}
        for i in range(60):
            name = f"p{i}"
            if mode == "a":
                S = [0]
                pool = [x for x in range(1 << n) if x.bit_count() % 2 == k % 2 and x.bit_count() <= k]
            elif mode == "j":
                p = rnd.randint(0, 1)
                S = rnd.sample([x for x in range(1 << n) if x.bit_count() % 2 == p], rnd.randint(1, 6))
                pool = [x for x in range(1 << n) if x.bit_count() % 2 != p]
            elif mode == "b":
                S = [0] if fix else [rnd.randrange(1 << n)]
                pool = [x for x in range(1 << n) if (x ^ S[0]).bit_count() % 2 == 0 and x != S[0]]
            else:
                S = rnd.sample(range(1 << n), rnd.randint(1, 2))
                while conf and len(S) < 5 and rnd.random() < 0.8 and (more := [x for x in range(1 << n) if x not in S and all(dist(x, y) <= k for y in S)]):
                    S.append(rnd.choice(more))
                pool = [x for x in range(1 << n) if x not in S]
            size = min(len(pool), max(1, rnd.randint(3, 12) - (len(S) if joint else 0)))
            A = set(S) | set(rnd.sample(pool, size) if rnd.random() < 0.7 or not maxi else pool[:12])
            T = []
            if joint and rnd.random() < 0.7:
                A -= set(rnd.sample(S, rnd.randint(0, len(S))))
                T = rnd.sample(sorted(A), min(len(A), rnd.randint(0, 2)))
            images, extra = set(), ""
            if conf:
                f, near = rnd.randint(1, 3), sorted(A)
                lists = []
                for _ in range(rnd.choice([1, 1, 2, 4])):
                    M = rnd.sample(near, min(len(near), rnd.randint(2, 5)))
                    if fix:
                        M = [0] + [x for x in M if x][:4]
                    elif rnd.random() < 0.5:  # an image that is not in A itself
                        t, p = rnd.randrange(1 << n), rnd.sample(range(n), n)
                        M = [sum((x >> i & 1) << p[i] for i in range(n)) ^ t for x in M]
                    lists.append(M)
                    images |= all_images(M, n, fix, frozenset(A), frozenset(S), f)
                extra = f" {f}:" + ";".join(",".join(map(str, M)) for M in lists)
            fams = [[ball(n, k, sorted(A), rnd) for _ in range(joint if joint and rnd.random() < 0.4 else C)] for _ in range(rnd.choice([0, 1, 3, 8, 20]))]
            bigs = [] if joint else [rnd.sample(sorted(A), rnd.randint(1, len(A))) for _ in range(rnd.choice([0, 0, 1, 2]))]
            # families that are made for a counterexample, so that some statements are true
            for _ in range(rnd.choice([0, 0, 5, 30, 60])):
                V = truth(n, k, C, slack, open_, typ, joint, maxi, S, T, A, fams, bigs, images)
                if V is None:
                    break
                fams.append([ball(n, k, V, rnd) for _ in range(C)])
            want[name] = truth(n, k, C, slack, open_, typ, joint, maxi, S, T, A, fams, bigs, images) is None
            bits = "".join(DIG[sum(1 << j for j in range(4) if 4 * q + j in A)] for q in range((1 << n) // 4))
            leaves.append(f"{name} {','.join(map(str, S))}{(';' + ','.join(map(str, T))) if joint and (T or rnd.random() < 0.5) else ''} {bits}{extra}\n")
            blocks.append(f"= {name} {len(fams)} {len(bigs)}\n" + "".join("".join(DIG[v] for c in f for v in c) + "\n" for f in fams) + "".join(f"% {','.join(map(str, b))}\n" for b in bigs))
        with tempfile.TemporaryDirectory() as t:
            open(os.path.join(t, "l"), "w").writelines(leaves)
            open(os.path.join(t, "f"), "w").writelines(blocks)
            args = [exe, str(n), str(k), str(C), "open" if open_ else "closed", str(slack), os.path.join(t, "l"), os.path.join(t, "f")]
            args += ([f"type={typ}"] if typ is not None else []) + ([f"joint={joint}"] if joint else []) + (["max=1"] if maxi else []) + (["fix=1"] if fix else [])
            out = subprocess.run(args, capture_output=True, text=True).stdout
        failed = {l.split()[1].rstrip(":") for l in out.splitlines() if l.startswith("FAILED")}
        assert "problems proved" in out, out
        for name, w in want.items():
            total, yes = total + 1, yes + w
            if w == (name in failed):
                wrong += 1
                print("DIFFERENCE", "false statement accepted" if not w else "true statement not proved", args[1:6], args[8:], name, [l for l in leaves if l.startswith(name + " ")], [l for l in out.splitlines() if name + ":" in l])
    print(f"{total} problems, {yes} of them true, {wrong} differences")


if __name__ == "__main__":
    main()
