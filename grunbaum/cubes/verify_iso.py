"""Independent verifier of the cover-tree certificates with isomorph rejection (header field iso=E), for {-1,0,1}^n and {0,1}^n.

It shares no code with the search engine. It also accepts certificates without iso (E = 0). Integer arithmetic only;
64-bit hashes are used to find candidates for an isomorphism, and every hit is confirmed by comparing canonical forms.

Roots. Ternary cube (points stored in {0,1,2}^n): (k, m, z), S0 = {s}, s = (0^z, (-1)^(n-z)), A0 = {v : d2(v, s) <= m},
see verify_tern.py for the proof that they suffice. Boolean cube: (k, m), S0 = {0, t}, t = 1^m 0^(n-m),
A0 = {v : |v| <= m, |v + t| <= k}, see verify_tree.py. F = the family of the root: the inclusion-maximal sets V of squared
diameter <= k with S0 <= V <= A0 such that every v in V has a partner in V at squared distance >= need(v).
G0 = the signed coordinate permutations (Boolean: coordinate permutations) that fix the points of S0; F is G0-invariant.

Node N: chosen points S0 + (p_1, ..., p_d) and an admissible set A. A configuration = a set of points; X ~ Y if an element of
G0 maps X onto Y. Early(N) = the configurations {p_1, ..., p_(l-1), r} for l <= d, where r runs over the representatives
written before p_l in the record of the ancestor of depth l - 1.
Phi(N) = the sets V in F that contain p_1, ..., p_d and no configuration ~ to a member of Early(N).

Claim: every V in Phi(N) is covered by C balls. Phi(root) = F. Proof by induction from the leaves:
  the rules keep V <= A for every V in Phi(N) and force the points B into V:
    R1  p in A with d2(p, b) > k for some b in B leaves A;     R2  v without a partner in A leaves A; v in B: Phi(N) is empty;
    R3  x outside A with d2 <= k to all of A: Phi(N) is empty (V is maximal);        R4  the same with x in A: x joins B;
    R6  x leaves A if T + x ~ a member of Early(N) for some T <= {p_1, ..., p_d} (used for |T| + 1 <= E);
  a leaf is a family of C balls that covers A;
  otherwise every V in Phi(N) meets H (or is covered by the balls of the record):
    'c' H = points of A outside C balls;   'e' H = partners in A of some v in B;   'm' H = points of A at d2 > k from x,
        x outside A and d2 <= k to all of B;
  every h in H satisfies {p_1..p_d, h} ~ {p_1..p_d, r_i} for some child i. So V contains a configuration ~ to some child; take
  the least such i and g in G0 that maps this configuration onto {p_1..p_d, r_i}: then g(V) is in Phi(child i).
For d + 1 > E the children must hit the orbits of the pointwise stabilizer of the chosen points; this is a special case.

Header field full=1 (Boolean cube only): the same argument with a larger group G and larger configurations.
  m = k: F' = the maximal sets V of diameter k in which every point has a partner at distance k. F' is invariant under the
    group G of all isometries of the cube, every V in F' contains a pair at distance k, and F = {V in F' : 0, t in V}. A
    configuration of depth d is the set {0, t, p_1, ..., p_d}; X ~ Y if an isometry of the cube maps X onto Y.
  m < k: F' = the maximal sets V of diameter k with 0 in V, |v| <= m for v in V, and a partner at distance >= m for every
    point. G = all coordinate permutations (they fix 0); every V in F' has a point of weight m, and F = {V in F' : t in V}.
    A configuration of depth d is {t, p_1, ..., p_d}; X ~ Y if a coordinate permutation maps X onto Y.
  Phi(N) = the sets V in F' that contain S0 and p_1, ..., p_d and no configuration ~ to a member of Early(N), where Early(N)
  consists of the configurations S0 + {p_1, ..., p_(l-1), r} as above. Every step of the proof uses only that F' is
  G-invariant: V meets H in h, S_N + h ~ S_N + r_i for some i; take the least i such that V contains a configuration
  ~ S_N + r_i and move it onto S_N + r_i by g in G; g(V) is in Phi(child i) and needs as many balls as V.
  Two sets of points of the cube, listed in the same order, are mapped onto each other by a coordinate permutation iff
  their multisets of columns are equal, and by an isometry iff this holds up to replacing columns by their complements.

Header field units=1: the data of a record may start with families K_1+K_2+... of C balls. Phi(N) is replaced by the set
Phi*(N) of those V in Phi(N) that need more than C balls; the claim is that Phi*(root) is empty. Needing more than C balls is
G-invariant, so V in Phi*(N) again gives g(V) in Phi*(child i), and Phi*(child i) is a part of Phi*(N). Hence
  - all V in Phi*(N) lie in A and contain B, and A and B are inherited by the children;
  - U: if K leaves exactly one point x of A uncovered, then every V in Phi*(N) contains x (K does not cover V): x joins B and the
    rules are applied again; if K covers A, or the rules fail, then Phi*(N) is empty.
The families are applied in the order of the record; kind 'r' = the node is empty after the last of them.

Records of kind 's' ({-1,0,1}^n only): the node has no children, and a separate program shows that every V with B <= V <= A, distances <= k and no
configuration ~ a member of Early(N) is covered by one of the families that the record names. Every V in Phi(N) has these properties. The program
is check_tern (check_tern.cpp, option check=); it gets the chosen points, A, B and Early(N) from here and shares no code with this verifier.

usage: python3 verify_iso.py DIR n C open|closed [bool] [jobs=N] [check=PROGRAM] [kmin kmax]
jobs=N: N processes check the roots. A large file is divided into N parts: every part checks all nodes above depth SPLIT and its
share of the subtrees that start at that depth. The directory is accepted only if all parts of all roots end without an objection.
"""
import functools
import glob
import itertools
import multiprocessing
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

DIGITS = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
VAL = {c: i for i, c in enumerate(DIGITS)}
NONE = 1 << 30
SPLIT, LARGE = 7, 3000  # jobs: depth of the division, least number of records of a file that is divided


class Bad(Exception):
    pass


def pack(rows):
    """Boolean matrix -> rows of 64-bit words."""
    b = np.packbits(rows, axis=-1, bitorder="little")
    pad = -b.shape[-1] % 8
    b = np.concatenate([b, np.zeros(b.shape[:-1] + (pad,), dtype=np.uint8)], axis=-1)
    return np.ascontiguousarray(b).view(np.uint64)


class Cube:
    def __init__(self, n, q):
        self.n, self.q, self.size = n, q, q ** n
        x = np.arange(self.size)
        self.pt = np.stack([x // q ** i % q for i in range(n)], axis=1).astype(np.int64)
        sq = (self.pt ** 2).sum(axis=1)
        self.dist = sq[:, None] + sq[None, :] - 2 * self.pt @ self.pt.T


class Iso:
    """Isomorphism of ordered configurations (x_1, ..., x_s): equality of the multisets of columns (fixed rows, x_1, ...,
    x_s), up to the sign of a column for the ternary cube and up to the complement if `flips` is set (Boolean cube)."""

    def __init__(self, cube, fixed, flips=False, seed=98765):
        self.cube, self.S0, self.rng, self.H = cube, list(fixed), np.random.default_rng(seed), {}
        self.top = 2 if cube.q == 3 else 1 if flips else None  # a column c is identified with top - c

    def flip(self, c, rows):
        if self.top is None:
            return c
        digit = [c // 3 ** j % 3 for j in range(rows)]
        ok = np.logical_and.reduce([d <= self.top for d in digit])
        return np.where(ok, sum((self.top - d) * 3 ** j for j, d in enumerate(digit)), c)

    def table(self, rows):
        if rows not in self.H:
            N = 3 ** rows
            h = self.rng.integers(0, 2 ** 64, size=N, dtype=np.uint64)
            c = np.arange(N)
            self.H[rows] = h[np.minimum(c, self.flip(c, rows))]
        return self.H[rows]

    def columns(self, seqs):
        """(m, n) column numbers of the ordered configurations in the rows of seqs."""
        cube = self.cube
        col = np.zeros((seqs.shape[0], cube.n), dtype=np.int64)
        for j, s in enumerate(self.S0):
            col += cube.pt[s] * 3 ** j
        for j in range(seqs.shape[1]):
            col += cube.pt[seqs[:, j]] * 3 ** (len(self.S0) + j)
        return col

    def codes(self, seqs):
        """seqs: (m, e - 1) points. Returns the (m, size) codes of the ordered configurations (seq, x) for all x."""
        cube, m, rows = self.cube, seqs.shape[0], len(self.S0) + seqs.shape[1] + 1
        h, col = self.table(rows), self.columns(seqs)
        cur = np.zeros((m, 1), dtype=np.uint64)
        for i in range(cube.n):
            inc = np.stack([h[col[:, i] + v * 3 ** (rows - 1)] for v in range(cube.q)], axis=1)
            cur = (inc[:, :, None] + cur[:, None, :]).reshape(m, -1)
        return cur

    def full(self, seqs):
        """Codes of complete ordered configurations, one per row."""
        return self.table(len(self.S0) + seqs.shape[1])[self.columns(seqs)].sum(axis=1, dtype=np.uint64)

    def exact(self, seq):
        """Complete invariant of the ordered configuration: the sorted normalized columns."""
        cols = []
        for i in range(self.cube.n):
            c = tuple(int(self.cube.pt[p][i]) for p in (*self.S0, *seq))
            cols.append(c if self.top is None else min(c, tuple(self.top - v for v in c)))
        return tuple(sorted(cols))


class Table:
    """The configurations base + r_i of the children of one node, in all orders. level: number of chosen points in them."""

    def __init__(self, iso, base, reps, level):
        self.iso, self.size, self.level, self.form, self.reps = iso, len(base) + 1, level, {}, list(reps)
        perm = np.array(list(itertools.permutations(range(self.size))), dtype=np.int64)
        conf = np.array([(*base, r) for r in reps], dtype=np.int64)
        self.all = conf[:, perm].reshape(-1, self.size)  # child by child
        idx = np.repeat(np.arange(len(reps)), len(perm))
        code = iso.full(self.all)
        order = np.lexsort((idx, code))
        keep = np.ones(len(order), dtype=bool)
        keep[1:] = code[order][1:] != code[order][:-1]  # equal codes: the least child index comes first
        self.row = order[keep]
        self.code, self.idx = code[self.row], idx[self.row]

    def lookup(self, c):
        """Least child index for each code; a large number if there is none (candidates only, up to collisions)."""
        pos = np.minimum(np.searchsorted(self.code, c), len(self.code) - 1)
        return np.where(self.code[pos] == c, self.idx[pos], NONE)

    def confirm(self, c, seq):
        """Exact test: is the configuration `seq` with code c isomorphic to the one found by lookup?"""
        pos = int(np.searchsorted(self.code, c))
        if pos not in self.form:
            self.form[pos] = self.iso.exact(self.all[self.row[pos]].tolist())
        return self.form[pos] == self.iso.exact(seq)


class Clauses:
    """The program that checks the records of kind 's' of one tree: it reads the nodes from its input and answers at the end."""

    def __init__(self, program, tree, path):
        cube, mode = tree.cube, "open" if tree.open else "closed"
        self.args = [program, *map(str, (cube.n, tree.k, tree.C)), mode, str(tree.D), str(tree.S0[0]), path, path.removesuffix(".cert") + ".cov"]
        self.count, self.proc, self.out = 0, None, None

    def ask(self, name, chosen, A, B, tables):
        if self.proc is None:
            self.out = tempfile.TemporaryFile("w+")
            self.proc = subprocess.Popen(self.args, stdin=subprocess.PIPE, stdout=self.out, text=True)
        early = [f"{tab.level}:{','.join(map(str, tab.reps[:i]))}" for tab, i in tables if i > 0]
        self.count += 1
        try:
            print(name or "/", ",".join(map(str, chosen)), hexadecimal(A), hexadecimal(B), ";".join(early) or "-", file=self.proc.stdin)
        except BrokenPipeError:
            raise Bad("the checker of the records of kind s has stopped")

    def answer(self):
        if self.proc is None:
            return
        self.proc.stdin.close()
        code = self.proc.wait()
        self.out.seek(0)
        lines = self.out.read().splitlines()
        if code != 0 or not lines or lines[-1] != f"ALL OK {self.count}":
            raise Bad(f"records of kind s: {lines[0] if lines else 'no answer'}")


def hexadecimal(A):
    """Four points for every digit, the first one with the value 1."""
    bits = np.concatenate([A, np.zeros(-len(A) % 4, dtype=bool)]).reshape(-1, 4)
    return np.frombuffer(b"0123456789abcdef", dtype=np.uint8)[bits @ np.array([1, 2, 4, 8])].tobytes().decode()


class Tree:
    def __init__(self, cube, path, S0, A0, need, k, C, mode, expect, sw=0, program=None):
        self.cube, self.k, self.C, self.open, self.sw = cube, k, C, mode == "open", sw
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
                rec[f4[0]] = (f4[1], "-" if f4[1] == "s" else f4[2], [] if f4[3] == "-" else [int(r) for r in f4[3].split(",")])
        if head is None or any(head.get(a) != v for a, v in expect.items()):
            raise Bad(f"header {head} instead of {expect}")
        self.rec, self.D, self.E, self.full = rec, int(head["D"]), int(head.get("iso", 0)), int(head.get("full", 0))
        self.units = int(head.get("units", 0))
        if self.D < 1 or not 0 <= self.E <= 8 or self.full not in (0, 1) or (self.full and (cube.q != 2 or self.E < 1)) \
                or self.units not in (0, 1):
            raise Bad("header")
        # the points of S0 that are ordinary points of a configuration
        self.free = [] if not self.full else self.S0 if sw else self.S0[1:]
        far, partner = cube.dist > k, cube.dist >= need[:, None]
        self.far, self.partner, self.far_w, self.partner_w = far, partner, pack(far), pack(partner)
        self.iso = Iso(cube, self.S0[:len(self.S0) - len(self.free)], flips=len(self.free) == 2)
        self.clauses = Clauses(program, self, path) if program and cube.q == 3 and not self.units else None

    def closure(self, S, A, F=None):
        """The rules R1-R4 from the points S and the forced points F: (A, B) or None if the node is empty."""
        A = A.copy()
        B = np.zeros(self.cube.size, dtype=bool) if F is None else F.copy()
        B[S] = True
        while True:
            if (B & ~A).any():
                return None
            hit = A & self.far[B].any(axis=0)
            if hit.any():
                A &= ~hit
                continue
            a = pack(A)
            alone = A & ~(self.partner_w & a).any(axis=1)
            if alone.any():
                A &= ~alone
                continue
            fits = ~(self.far_w & a).any(axis=1) & ~B
            if (fits & ~A).any():
                return None
            if fits.any():
                B |= fits
                continue
            return A, B

    def covered(self, data):
        n, w = self.cube.n, 2 if (self.cube.q - 1) * self.D > 61 else 1
        if len(data) % (n * w) or len(data) > self.C * n * w:
            raise Bad("centres")
        a = [VAL[c] for c in data]
        if w == 2:
            a = [a[i] * 62 + a[i + 1] for i in range(0, len(a), 2)]
        c = np.array(a, dtype=np.int64).reshape(-1, n)
        val = ((self.D * self.cube.pt[None, :, :] - c[:, None, :]) ** 2).sum(axis=2)
        ok = 4 * val < self.k * self.D ** 2 if self.open else 4 * val <= self.k * self.D ** 2
        return ok.any(axis=0)

    def forbid(self, chosen, tables, A):
        """R6 for the configurations that contain the last chosen point. tables: (table, index of the child) by level."""
        A = A.copy()
        for tab, idx in tables:
            if tab.size < 2 or idx == 0:
                continue
            T = [t + (chosen[-1],) for t in itertools.combinations(self.free + chosen[:-1], tab.size - 2)]
            cand = np.flatnonzero(A)
            code = self.iso.codes(np.array(T, dtype=np.int64))[:, cand]
            hit = tab.lookup(code) < idx
            for j in np.flatnonzero(hit.any(axis=0)):
                x = int(cand[j])
                if x in chosen or x in self.S0:
                    continue
                if any(tab.confirm(code[t, j], T[t] + (x,)) for t in np.flatnonzero(hit[:, j])):
                    A[x] = False
        return A

    def pointwise(self, chosen, reps):
        """Least i such that x lies in the orbit of reps[i] under the group that fixes S0 and every chosen point."""
        cube, ids = self.cube, {}
        num = np.zeros((cube.n, cube.q), dtype=np.int64)
        for i in range(cube.n):
            for v in range(cube.q):
                c = tuple(int(cube.pt[p][i]) for p in (*self.S0, *chosen)) + (v,)
                num[i, v] = ids.setdefault(min(c, tuple(2 - t for t in c)) if cube.q == 3 else c, len(ids))
        key = np.sort(num[np.arange(cube.n), cube.pt], axis=1) @ (len(ids) ** np.arange(cube.n))
        out = np.full(cube.size, NONE)
        for i in reversed(range(len(reps))):
            out[key == key[reps[i]]] = i
        return out

    def verify(self, part=0, parts=1):
        """Returns (nodes, depth, used records) of this part; the nodes above depth SPLIT are counted in part 0 only."""
        cube, nodes, used, depth, turn = self.cube, 0, 0, 0, 0
        todo = [("", [], self.A0, None, [])]
        while todo:
            p, chosen, A, F, tables = todo.pop()
            if len(chosen) == SPLIT and parts > 1:
                turn += 1  # the order of the traversal is the same in every process
                if turn % parts != part:
                    continue
            mine = part == 0 or len(chosen) >= SPLIT
            nodes, depth = nodes + mine, max(depth, len(chosen))
            if self.E and chosen:
                A = self.forbid(chosen, tables, A)
            res = self.closure(self.S0 + chosen, A, F)
            if res is None:
                continue
            A, B = res
            if (p or "/") not in self.rec:
                raise Bad(f"open node {p!r}: no record")
            kind, data, reps = self.rec[p or "/"]
            used += mine
            *forcing, data = data.split("+")
            if forcing and not self.units:
                raise Bad(f"{p}: a unit in a file without units")
            for K in forcing:
                x = np.flatnonzero(A & ~self.covered(K))
                if len(x) > 1:
                    raise Bad(f"{p}: a unit leaves {len(x)} points")
                if len(x):
                    B[x] = True
                    res = self.closure(self.S0 + chosen, A, B)
                if not len(x) or res is None:
                    break
                A, B = res
            else:
                x = None
            if x is not None:  # Phi* is empty
                continue
            F = B if self.units else None
            if kind == "c":
                H = A & ~self.covered(data)
                if not H.any():
                    continue
            elif kind == "e":
                if not B[int(data)]:
                    raise Bad(f"{p}: 'e' vertex not in B")
                H = A & self.partner[int(data)]
            elif kind == "s":
                if self.clauses is None or reps:
                    raise Bad(f"{p}: a record of kind s, which needs check=PROGRAM")
                self.clauses.ask(p, chosen, A, B, tables)
                continue
            elif kind == "m":
                x = int(data)
                if A[x] or self.far[x][B].any():
                    raise Bad(f"{p}: 'm' vertex")
                H = A & self.far[x]
            else:
                raise Bad(f"{p}: record of kind {kind}")
            if not reps:
                raise Bad(f"{p}: no children")
            e, S = len(chosen) + 1, set(self.S0 + chosen)
            if len(set(reps)) != len(reps) or any(r in S or not 0 <= r < cube.size for r in reps):
                raise Bad(f"{p}: representatives")
            if (1 if self.full else 2) <= e <= self.E:  # which[x] = least child whose configuration is isomorphic to that of x
                base = (*self.free, *chosen)
                tab, which = Table(self.iso, base, reps, e), np.full(cube.size, NONE)
                code = self.iso.codes(np.array([base], dtype=np.int64))[0]
                found = tab.lookup(code)
                for x in np.flatnonzero(A & (found < NONE)).tolist():
                    if x not in S and tab.confirm(code[x], (*base, x)):
                        which[x] = found[x]
                below = tables + [(tab, None)]
            else:
                which = self.pointwise(chosen, reps)
                if e == 1 and self.sw:  # x -> x xor t swaps the two points of S0
                    which = np.minimum(which, which[np.arange(cube.size) ^ self.sw])
                below = tables
            if (which[H] == NONE).any():
                raise Bad(f"{p}: branching is not exhaustive")
            for i, r in enumerate(reps):
                t = [(a, i if b is None else b) for a, b in below]
                todo.append((p + DIGITS[i // 62] + DIGITS[i % 62], chosen + [r], A & ~(which < i), F, t))
        if self.clauses:
            self.clauses.answer()
        return nodes, depth, used


def void(cube, S0, A0, need, k):
    """Do the rules alone close the root?"""
    t = Tree.__new__(Tree)
    t.cube, t.far = cube, cube.dist > k
    t.far_w, t.partner_w = pack(t.far), pack(cube.dist >= need[:, None])
    return t.closure(S0, A0) is None


@functools.lru_cache(maxsize=1)
def cube_of(n, q):
    return Cube(n, q)


def check(args):
    """One part of one root: (name, nodes, depth, used records, records, part), or (name, objection). Records None: no file, void."""
    name, cube, tree, part, parts = args
    cube = cube_of(*cube)
    try:
        if not os.path.exists(tree[0]):
            if not void(cube, *tree[1:5]):
                raise Bad("missing")
            return name, 0, 0, 0, None, 0
        t = Tree(cube, *tree)
        return name, *t.verify(part, parts), len(t.rec), part
    except Bad as e:
        return name, str(e)[:200]


def ternary_roots(cube, k, order):
    n, zeros = cube.n, (cube.pt == 1).sum(axis=1)
    for m in range((k + 3) // 4, k + 1):
        for z in range(n + 1):
            s = sum(3 ** i for i in range(z))
            first = zeros < z if order == "min" else zeros > z
            yield f"t{n}_k{k}_m{m}_z{z}", m, [s], cube.dist[s] <= m, m + first.astype(np.int64), 0


def boolean_roots(cube, k):
    n = cube.n
    for m in range((k + 1) // 2, k + 1):
        t = 2 ** m - 1
        A0 = (cube.dist[0] <= m) & (cube.dist[t] <= k)
        yield f"n{n}_k{k}_m{m}", m, [0, t], A0, np.full(cube.size, m), t if m == k else 0


def main():
    args = sys.argv[1:]
    boolean = "bool" in args
    jobs = max([1, *(int(a[5:]) for a in args if a.startswith("jobs="))])
    program = next((os.path.abspath(a[6:]) for a in args if a.startswith("check=")), None)
    args = [a for a in args if a != "bool" and not a.startswith(("jobs=", "check="))]
    d, n, C, mode = args[0], int(args[1]), int(args[2]), args[3]
    kmin, kmax = (int(args[4]), int(args[5])) if len(args) > 5 else (1, 4 * n)
    if mode not in ("open", "closed"):
        sys.exit("mode")
    t0, cube, order = time.time(), Cube(n, 2 if boolean else 3), ""
    if not boolean:
        orders = set()
        for f in glob.glob(os.path.join(d, f"t{n}_*.cert")):
            with open(f) as g:
                orders.add(dict(t.split("=") for t in g.readline()[1:].split()).get("order"))
        if len(orders) != 1 or not orders <= {"min", "max"}:
            sys.exit(f"NOT PROVED: orders {orders}")
        order = orders.pop()
    work, roots = [], 0
    for k in sorted(set(cube.dist[0].tolist()) | set(np.unique(cube.dist).tolist())):
        if not max(1, kmin) <= k <= kmax:
            continue
        for name, m, S0, A0, need, sw in boolean_roots(cube, k) if boolean else ternary_roots(cube, k, order):
            roots += 1
            f = os.path.join(d, name + ".cert")
            expect = dict(n=str(n), amax=str(cube.q - 1), k=str(k), m=str(m), C=str(C), mode=mode, sw=str(sw),
                          S0=",".join(map(str, S0)))
            if not boolean:
                expect["order"] = order
            parts = 1
            if jobs > 1 and os.path.exists(f):
                with open(f) as g:
                    parts = jobs if sum(1 for _ in g) > LARGE else 1
            work += [(name, (n, cube.q), (f, S0, A0, need, k, C, mode, expect, sw, program), i, parts) for i in range(parts)]
    if jobs > 1:
        with multiprocessing.Pool(jobs) as pool:
            res = pool.map(check, work, chunksize=1)
    else:
        res = [check(w) for w in work]
    assert [r[0] for r in res] == [w[0] for w in work]
    bad = sorted({r for r in res if len(r) == 2})
    good = [r for r in res if len(r) > 2]
    empty = sum(r[4] is None for r in good)
    total, deep = sum(r[1] for r in good), max([0, *(r[2] for r in good)])
    extra = sum(r[4] for r in good if r[4] is not None and r[5] == 0) - sum(r[3] for r in good)
    for b in bad[:20]:
        print("BAD", *b)
    part = "" if (kmin, kmax) == (1, 4 * n) else f" of squared diameter {kmin}..{kmax}"
    if bad:
        print(f"NOT PROVED: n={n} C={C} {mode}{part}: {len({b[0] for b in bad})} of {roots} roots are missing or invalid")
        sys.exit(1)
    print(f"PROVED: every subset of {'{0,1}' if boolean else '{-1,0,1}'}^{n}{part} is covered by {C} {mode} balls of its own "
          f"diameter ({roots} roots, {empty} of them void without a file, {total} nodes, depth {deep}, {extra} unused records, "
          f"{time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
