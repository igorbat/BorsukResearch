// Independent check of the subtrees that the engine closed as a whole (records of kind S, files *.fam).
//
// A problem: points S, a set A with S <= A of points of {0,1}^n, numbers k, C, slack, a list of families of C balls, a list of cores and a list of
// maximal sets M (both are sets of points). Statement to be proved: every V with S <= V <= A whose points are pairwise compatible contains one of
// the cores, or is contained in one of the sets M, or one of the families leaves at most `slack` points of V.
// Two points are incompatible if their distance is > k (>= 8 for k = 7), or if they are a pair excluded by the type of the root (type=).
// A line can have a fourth field, "f:K;K;..." with f <= 3 and lists of points K (isomorph rejection: the configurations of earlier branches, from
// verify_parity.py). Then only the V are in question that contain no image of a set K with at most f points outside S. An image is
// taken under any isometry of {0,1}^n, with fix=1 under those that keep the first point of K, which is 0 then. This program looks for the images itself:
// copies(). Every image is checked by the columns of its points, so none is wrong; one that is missed makes the statement harder to prove, not wrong.
//
// With joint=C1 (claim J): instead of S the line has "M;T", a set M of points of one parity and the chosen points T <= A; the points of A of this parity
// are in M. Statement: for every V with T <= V <= A and pairwise compatible points one of the families of C balls covers V, or one of the families of C1 balls (a line of C1 * n
// digits) leaves at most one point of V n M.
//
// With max=1 only the V are in question that are maximal: let W be the points of the parity of S (claim B), the points of the parity of k and of
// weight <= k (claim A, type=), or M and all points of the other parity (claim J). Every point of W is in V or has a distance > k from some
// point of V. This is no loss of generality: a set of points of W with distances <= k lies in a maximal one, and what is to be
// proved for the larger set (a cover, a cover up to one point, to lie in a set M) holds for its subsets.
//
// Suppose V is a counterexample. Then for every family F with the set H = A \ (balls of F):  |V n H| >= slack + 1;  for every core K: K is not in V;
// for every M: V has a point in A \ M;  no two incompatible points are in V;  S <= V. For claim J: |V n H| >= 1 for a family of C balls and
// |V n M \ (balls of F)| >= 2 for a family of C1 balls. With max=1: |V n H| >= 1 for every y in W and H = y and the points of A at a distance > k
// from y. This program computes the sets H itself, in integers, and shows that these constraints
// contradict each other: it divides into cases "x in V, the earlier points of the same set H not in V", and for a case with few free
// points it lets the CDCL solver of the engine (cdcl.h) find a refutation. The solver is not trusted: it only writes down clauses, and
// every one of them is checked here by unit propagation (rup), up to the empty clause. The trusted part is therefore: reading, the sets H,
// copies(), probe(), divide(), rup().
//
// usage: check_sub n k C open|closed slack LEAVES FAM [type=T] [joint=C1] [max=1] [fix=1] [threads=N] [D=60] [only=NAME] [stats=1]
//   LEAVES: lines "name points A [f:K;K;...]" written by the verifier of the upper tree: chosen points, A as hexadecimal digits (four points each)
//   FAM: blocks "= name f c", f families (C * n digits), c lines "! core" or "% maximal set"; the last block of a name counts
// Prints one line for every problem that fails, "CORE points" and "SET points" for every core and maximal set that was used, and "ALL OK n" if
// everything is proved.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "cdcl.h"

static int n, k, C, slack_, D = 60, type_ = -1, joint_ = 0;
static bool open_, max_ = false, fix_ = false;

static int digit(char c) { return c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'z' ? c - 'a' + 10 : c >= 'A' && c <= 'Z' ? c - 'A' + 36 : -1; }

static bool compatible(int x, int y) {
    const int d = __builtin_popcount(x ^ y), a = __builtin_popcount(x), b = __builtin_popcount(y);
    if (d > k) return false;
    // type T of claim A: no point of weight k has a partner of weight < 2 T + 1 at distance k - 1 (both of the parity of k)
    if (type_ >= 0 && d == k - 1 && ((a == k && b % 2 == k % 2 && b < 2 * type_ + 1) || (b == k && a % 2 == k % 2 && a < 2 * type_ + 1))) return false;
    return true;
}

struct Problem {
    std::string name;
    std::vector<int> S, M;
    std::string A, confs;
    std::vector<std::string> fam;
    std::vector<std::vector<int>> cores, bigs;
    bool found = false;
};
static std::vector<int> numbers(const std::string& s) {
    std::vector<int> r;
    std::stringstream f(s);
    for (std::string t; std::getline(f, t, ',');) r.push_back(std::atoi(t.c_str()));
    return r;
}

static std::atomic<long> cubes_{0}, clauses_{0}, divided_{0};

template <int NW>
struct Checker {
    typedef std::array<uint64_t, NW> W;
    typedef std::array<uint64_t, 2> Q;  // sets of free points of a case, at most 128
    static bool has(const W& a, int i) { return a[i >> 6] >> (i & 63) & 1; }
    static void set(W& a, int i) { a[i >> 6] |= 1ull << (i & 63); }
    static void reset(W& a, int i) { a[i >> 6] &= ~(1ull << (i & 63)); }
    static int count(const W& a) { int c = 0; for (int z = 0; z < NW; z++) c += __builtin_popcountll(a[z]); return c; }
    static int common(const W& a, const W& b) { int c = 0; for (int z = 0; z < NW; z++) c += __builtin_popcountll(a[z] & b[z]); return c; }
    static W meet(const W& a, const W& b) { W r; for (int z = 0; z < NW; z++) r[z] = a[z] & b[z]; return r; }
    static int size(const Q& a) { return __builtin_popcountll(a[0]) + __builtin_popcountll(a[1]); }

    std::vector<int> id;
    std::vector<W> bad;  // incompatible points
    struct Set { W h; int need; bool first; };  // |V n h| >= need; first: the solver gets it from the start
    std::vector<Set> sets;
    std::vector<W> cores;

    bool prove(const Problem& p, std::string& why) {
        std::vector<int> at(1 << n, -1);
        for (int x = 0; x < 1 << n; x++) {
            const int d = digit(p.A[x / 4]);
            if (d < 0 || d > 15) return why = "digits of A", false;
            if (d >> (x & 3) & 1) at[x] = (int)id.size(), id.push_back(x);
        }
        const int N = (int)id.size();
        W T{}, P{}, M{};
        for (int s : p.S) {
            if (s < 0 || s >= 1 << n || at[s] < 0) return why = "a point of S is not in A", false;
            set(T, at[s]);
        }
        std::vector<char> in_m(1 << n, 0);
        for (int s : p.M) {
            if (s < 0 || s >= 1 << n) return why = "a point of M", false;
            in_m[s] = 1;
            if (at[s] >= 0) set(M, at[s]);
        }
        if (joint_) {
            if (p.M.empty() || !p.cores.empty() || !p.bigs.empty()) return why = "not a problem of claim J", false;
            for (int i = 0; i < N; i++) if (((__builtin_popcount(id[i]) ^ __builtin_popcount(p.M[0])) & 1) == 0 && !has(M, i)) return why = "A has other points of the parity of M", false;
            for (int s : p.M) if ((__builtin_popcount(s) ^ __builtin_popcount(p.M[0])) & 1) return why = "two parities in M", false;
        }
        bad.assign(N, W{});
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) if (i != j && !compatible(id[i], id[j])) set(bad[i], j);
        W out{};  // points that are not in V because of an image with only them outside S
        if (!p.confs.empty()) {
            if (joint_ || p.confs.size() < 3 || p.confs[1] != ':' || p.confs[0] < '1' || p.confs[0] > '3') return why = "configurations", false;
            std::stringstream lists(p.confs.substr(2));
            for (std::string t; std::getline(lists, t, ';');) {
                const std::vector<int> K = numbers(t);
                for (int x : K) if (x < 0 || x >= 1 << n) return why = "a point of a configuration", false;
                if (K.size() > 30 || (fix_ && (K[0] || at[0] < 0 || !has(T, at[0])))) return why = "configuration", false;
                if (copies(K, T, at, p.confs[0] - '0', out)) return true;  // S contains one
            }
        }
        for (int i = 0; i < N; i++) if (!has(T, i) && !common(bad[i], T) && !has(out, i)) set(P, i);
        for (int i = 0; i < N; i++) if (has(T, i) && common(bad[i], T)) return true;  // S itself is impossible
        std::vector<int> all;
        if (max_ && !joint_ && p.S.empty()) return why = "max=1 needs points", false;
        for (int y = 0; max_ && y < 1 << n; y++) {
            const int w = __builtin_popcount(y);
            const bool same = ((w ^ __builtin_popcount(joint_ ? p.M[0] : p.S[0])) & 1) == 0, in = joint_ ? !same || in_m[y] : type_ >= 0 ? w % 2 == k % 2 && w <= k : same;
            if (!in) continue;
            W h{};
            for (int i = 0; i < N; i++) if (id[i] == y || __builtin_popcount(id[i] ^ y) > k) set(h, i);
            all.push_back((int)sets.size()), sets.push_back({h, 1, true});
        }
        std::set<W> known, known2;
        for (const std::string& f : p.fam) {
            const bool half = joint_ && (int)f.size() == joint_ * n;
            if (!half && (int)f.size() != C * n) return why = "length of a family", false;
            W h{};
            for (int i = 0; i < N; i++) {
                bool in = half && !has(M, i);
                for (int c = 0; c < (half ? joint_ : C) && !in; c++) {
                    long s = 0;
                    for (int q = 0; q < n; q++) {
                        const int a = digit(f[c * n + q]);
                        if (a < 0 || a > D) return why = "centre", false;
                        const long t = (long)D * (id[i] >> q & 1) - a;
                        s += t * t;
                    }
                    in = open_ ? 4 * s < (long)k * D * D : 4 * s <= (long)k * D * D;
                }
                if (!in) set(h, i);
            }
            if (half ? known2.insert(h).second : known.insert(h).second) all.push_back((int)sets.size()), sets.push_back({h, half ? 2 : slack_ + 1, false});
        }
        for (auto& c : p.cores) {
            W q{};
            bool in = true;
            for (int x : c) if (x < 0 || x >= 1 << n || at[x] < 0) in = false; else set(q, at[x]);
            if (in) cores.push_back(q);  // otherwise no V <= A contains it
        }
        for (auto& c : p.bigs) {  // V has a point outside
            W q{};
            for (int x : c) if (x >= 0 && x < 1 << n && at[x] >= 0) set(q, at[x]);
            W h{};
            for (int i = 0; i < N; i++) if (!has(q, i)) set(h, i);
            all.push_back((int)sets.size()), sets.push_back({h, 1, false});
        }
        probe(T, P);
        return divide(T, P, all, bad, why);
    }

    // Columns of a list of points, up to the complement: two lists of the same length are images of each other in their orders if and only if these agree.
    static std::vector<uint32_t> columns(const std::vector<int>& y) {
        std::vector<uint32_t> c(n, 0);
        const uint32_t all = (1u << y.size()) - 1;
        for (int i = 0; i < n; i++) {
            for (size_t j = 0; j < y.size(); j++) c[i] |= (uint32_t)(y[j] >> i & 1) << j;
            if (c[i] & 1) c[i] ^= all;
        }
        std::sort(c.begin(), c.end());
        return c;
    }
    // The images of K with at most f points outside T: pairs go to `bad`, triples to `tri`, single points to `out`. True if T contains an image.
    bool copies(const std::vector<int>& K, const W& T, const std::vector<int>& at, int f, W& out) {
        const int s = (int)K.size(), N = (int)id.size();
        const std::vector<uint32_t> want = columns(K);
        std::vector<int> S, im(s, -1), open;
        for (int i = 0; i < N; i++) if (has(T, i)) S.push_back(i);
        if (ring.empty()) {
            ring.assign((size_t)N * (n + 1), W{});
            for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) if (!has(T, j)) set(ring[(size_t)i * (n + 1) + __builtin_popcount(id[i] ^ id[j])], j);
        }
        std::vector<char> used(N, 0);
        bool inside = false;
        auto dist = [&](int i, int j) { return __builtin_popcount(K[i] ^ K[j]); };
        auto points = [&] {
            std::vector<int> y(s);
            for (int i = 0; i < s; i++) y[i] = id[im[i]];
            return y;
        };
        auto fill = [&](auto& self, size_t q) -> void {  // the images of open[q], open[q + 1], ...
            if (q == open.size()) {
                if (columns(points()) != want) return;
                if (q == 0) inside = true;
                else if (q == 1) set(out, im[open[0]]);
                else if (q == 2) set(bad[im[open[0]]], im[open[1]]), set(bad[im[open[1]]], im[open[0]]);
                else {
                    if (tri.empty()) tri.assign((size_t)N * N, W{});
                    for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) if (a != b) set(tri[(size_t)im[open[a]] * N + im[open[b]]], im[open[3 - a - b]]);
                }
                return;
            }
            const int i = open[q];
            W c;
            for (int z = 0; z < NW; z++) c[z] = ~0ull;
            bool any = false;
            for (int j = 0; j < s; j++) if (im[j] >= 0) c = meet(c, ring[(size_t)im[j] * (n + 1) + dist(i, j)]), any = true;
            if (!any) for (int z = 0; z < NW; z++) c[z] = 0;
            if (!any) for (int v = 0; v < N; v++) if (!has(T, v)) set(c, v);
            for (int z = 0; z < NW; z++) for (uint64_t x = c[z]; x; x &= x - 1) im[i] = z * 64 + __builtin_ctzll(x), self(self, q + 1), im[i] = -1;
        };
        auto go = [&](auto& self, int i) -> void {  // K[i] goes to a point of T, or stays open
            if (i == s) {
                std::vector<int> x, y;  // the closed part first: most assignments fail here
                for (int j = 0; j < s; j++) if (im[j] >= 0) x.push_back(K[j]), y.push_back(id[im[j]]);
                if (columns(x) == columns(y)) fill(fill, 0);
                return;
            }
            for (int v : S) {
                if (used[v] || (fix_ && i == 0 && v != at[0])) continue;
                bool ok = true;
                for (int j = 0; j < i && ok; j++) if (im[j] >= 0) ok = __builtin_popcount(id[v] ^ id[im[j]]) == dist(i, j);
                if (!ok) continue;
                used[v] = 1, im[i] = v, self(self, i + 1), used[v] = 0, im[i] = -1;
            }
            if ((int)open.size() < f && !(fix_ && i == 0)) open.push_back(i), self(self, i + 1), open.pop_back();
        };
        go(go, 0);
        return inside;
    }
    std::vector<W> ring;  // point, distance -> the points outside T
    std::vector<W> tri;   // two points -> those that are not in V together with both

    // Points x of P that contradict a constraint at once: x in V leaves too few free points in it. They are not in V.
    void probe(const W& T, W& P) const {
        for (bool ch = true; ch;) {
            ch = false;
            for (int x = 0; x < (int)id.size(); x++) {
                if (!has(P, x)) continue;
                W U;
                for (int z = 0; z < NW; z++) U[z] = T[z] | (P[z] & ~bad[x][z]);
                for (const Set& s : sets) if (common(s.h, U) < s.need) {
                    reset(P, x), ch = true;
                    break;
                }
            }
        }
    }

    // No counterexample V with T <= V <= T + P?
    bool divide(const W& T, const W& P, const std::vector<int>& sets_in, const std::vector<W>& bad, std::string& why) {
        for (auto& c : cores) if (common(c, T) == count(c)) return true;
        std::vector<std::pair<int, int>> live;  // the constraints that T does not satisfy
        for (int i : sets_in) {
            const int need = sets[i].need - common(sets[i].h, T);
            if (need <= 0) continue;
            const int c = common(sets[i].h, P);
            if (c < need) return true;
            live.push_back({c - need, i});
        }
        if (live.empty()) return why = "no constraint left", false;
        std::sort(live.begin(), live.end());
        const int np = count(P);
        if (np <= 116) {
            const int r = refute(T, P, live, bad);
            if (r == 1) return true;
            if (r == 0) return why = "the constraints can be satisfied", false;
        }
        divided_++;
        // the division with the least sum of exp(0.07 * free points)
        std::vector<int> best;
        double cost = 1e300;
        for (size_t q = 0; q < live.size() && q < 12; q++) {
            const W h = meet(sets[live[q].second].h, P);
            const int need = sets[live[q].second].need - common(sets[live[q].second].h, T);
            std::vector<std::pair<int, int>> o;
            for (int i = 0; i < (int)id.size(); i++) if (has(h, i)) o.push_back({np - common(P, bad[i]), i});
            std::sort(o.begin(), o.end());
            o.resize(o.size() - (need - 1));  // V contains `need` points of h, so one that is not among the last need - 1
            W R = P;
            double s = 0;
            std::vector<int> x;
            for (auto& [c, i] : o) {
                reset(R, i), x.push_back(i);
                s += std::exp(0.07 * (count(R) - common(R, bad[i]) - np));
            }
            if (s < cost) cost = s, best = x;
        }
        std::vector<int> rest;
        for (auto& [c, i] : live) rest.push_back(i);
        W R = P;
        for (int x : best) {  // x in V, the points before it not
            reset(R, x);
            W T2 = T, P2;
            set(T2, x);
            for (int z = 0; z < NW; z++) P2[z] = R[z] & ~bad[x][z];
            if (tri.empty()) {
                if (!divide(T2, P2, rest, bad, why)) return false;
                continue;
            }
            std::vector<W> b2 = bad;  // the triples with x are pairs now
            for (int i = 0; i < (int)id.size(); i++) if (has(P2, i)) for (int z = 0; z < NW; z++) b2[i][z] |= tri[(size_t)x * id.size() + i][z];
            if (!divide(T2, P2, rest, b2, why)) return false;
        }
        return true;
    }

    // ---- a case with at most 128 free points ----
    struct Need { Q h; int m; };
    struct Clause { Q pos, neg; };
    std::vector<Need> needs;
    std::vector<Q> kill, inc, three;  // cores without the points of T; incompatible points; two points -> those that are not in V together with both
    std::vector<Clause> learned;
    static bool none(const Q& a) { return !(a[0] | a[1]); }

    // Unit propagation from "the points t are in V, the points f are not": does it end in a contradiction?
    bool rup(Q t, Q f) const {
        Q seen{};
        while (true) {
            for (Q x{t[0] & ~seen[0], t[1] & ~seen[1]}; !none(x);) {
                const int i = x[0] ? __builtin_ctzll(x[0]) : 64 + __builtin_ctzll(x[1]);
                if (i < 64) x[0] &= x[0] - 1; else x[1] &= x[1] - 1;
                f[0] |= inc[i][0], f[1] |= inc[i][1];
                if (three.empty()) continue;
                for (Q y = t; !none(y);) {
                    const int j = y[0] ? __builtin_ctzll(y[0]) : 64 + __builtin_ctzll(y[1]);
                    if (j < 64) y[0] &= y[0] - 1; else y[1] &= y[1] - 1;
                    const Q& h = three[(size_t)i * inc.size() + j];
                    f[0] |= h[0], f[1] |= h[1];
                }
            }
            seen = t;
            if ((t[0] & f[0]) | (t[1] & f[1])) return true;
            const Q t0 = t, f0 = f;
            for (const Need& c : needs) {
                const Q a{c.h[0] & ~f[0], c.h[1] & ~f[1]};
                const int m = size(a);
                if (m < c.m) return true;
                if (m == c.m) t[0] |= a[0], t[1] |= a[1];
            }
            for (const Q& c : kill) {
                if ((c[0] & f[0]) | (c[1] & f[1])) continue;
                const Q a{c[0] & ~t[0], c[1] & ~t[1]};
                const int m = size(a);
                if (!m) return true;
                if (m == 1) f[0] |= a[0], f[1] |= a[1];
            }
            for (const Clause& c : learned) {
                if ((c.pos[0] & t[0]) | (c.pos[1] & t[1]) | (c.neg[0] & f[0]) | (c.neg[1] & f[1])) continue;
                const Q a{c.pos[0] & ~f[0], c.pos[1] & ~f[1]}, b{c.neg[0] & ~t[0], c.neg[1] & ~t[1]};
                const int m = size(a) + size(b);
                if (!m) return true;
                if (m == 1) t[0] |= a[0], t[1] |= a[1], f[0] |= b[0], f[1] |= b[1];
            }
            if ((t[0] & f[0]) | (t[1] & f[1])) return true;
            if (t == t0 && f == f0) return false;
        }
    }
    // 1: refuted and checked, 0: a solution exists, -1: not decided
    int refute(const W& T, const W& P, const std::vector<std::pair<int, int>>& live, const std::vector<W>& bad) {
        cubes_++;
        std::vector<int> pts, pos(id.size(), -1);
        for (int i = 0; i < (int)id.size(); i++) if (has(P, i)) pos[i] = (int)pts.size(), pts.push_back(i);
        const int m = (int)pts.size();
        auto down = [&](const W& a) {
            Q q{};
            for (int z = 0; z < NW; z++) for (uint64_t x = a[z] & P[z]; x; x &= x - 1) { const int i = pos[z * 64 + __builtin_ctzll(x)]; q[i >> 6] |= 1ull << (i & 63); }
            return q;
        };
        auto lits = [&](const Q& q, int neg) {
            std::vector<int> l;
            for (int i = 0; i < m; i++) if (q[i >> 6] >> (i & 63) & 1) l.push_back(2 * i + neg);
            return l;
        };
        cdcl::Options opt;
        opt.phase = 2, opt.glue = 3, opt.keep = 2000, opt.more = 300, opt.deep = true;
        cdcl::Solver sat(m, opt);
        std::vector<std::vector<int>> proof;
        sat.proof = &proof;
        needs.clear(), kill.clear(), learned.clear(), inc.assign(m, Q{});
        for (int i = 0; i < m; i++) {
            inc[i] = down(bad[pts[i]]);
            for (int j = 0; j < i; j++) if (inc[i][j >> 6] >> (j & 63) & 1) sat.add({2 * i + 1, 2 * j + 1});
        }
        three.clear();
        if (!tri.empty()) {
            three.assign((size_t)m * m, Q{});
            for (int i = 0; i < m; i++) for (int j = 0; j < i; j++) {
                if (inc[i][j >> 6] >> (j & 63) & 1) continue;
                Q q = down(tri[(size_t)pts[i] * id.size() + pts[j]]);
                q[0] &= ~(inc[i][0] | inc[j][0]), q[1] &= ~(inc[i][1] | inc[j][1]);
                if (none(q)) continue;
                three[(size_t)i * m + j] = three[(size_t)j * m + i] = q;
                for (int l = 0; l < j; l++) if (q[l >> 6] >> (l & 63) & 1) sat.add({2 * i + 1, 2 * j + 1, 2 * l + 1});
            }
        }
        for (auto& c : cores) {
            bool in = true;
            for (int z = 0; z < NW; z++) in &= !(c[z] & ~(T[z] | P[z]));
            if (in) kill.push_back(down(c)), sat.add(lits(kill.back(), 1));
        }
        std::vector<char> used(live.size(), 0);
        auto give = [&](size_t q) {
            used[q] = 1;
            const Need c{down(sets[live[q].second].h), sets[live[q].second].need - common(sets[live[q].second].h, T)};
            needs.push_back(c);
            if (c.m == 1) sat.add(lits(c.h, 0));
            else if (c.m == 2) sat.add_two(lits(c.h, 0));
            else std::fprintf(stderr, "slack\n"), std::exit(2);
        };
        for (size_t q = 0; q < live.size(); q++) if (q < 40 || sets[live[q].second].first) give(q);
        while (true) {
            const int r = sat.solve(6000 - sat.conflicts);
            if (r < 0 || (r && sat.conflicts >= 6000)) return -1;
            if (r == 0) break;
            W E = T;
            for (int i = 0; i < m; i++) if (sat.model[i]) set(E, pts[i]);
            int more = 0;
            for (size_t q = 0; q < live.size() && more < 10; q++) if (!used[q] && common(sets[live[q].second].h, E) < sets[live[q].second].need) give(q), more++;
            if (!more) return 0;
        }
        for (auto& c : proof) {
            Clause l{};
            for (int q : c) (q & 1 ? l.neg : l.pos)[(q >> 1) >> 6] |= 1ull << ((q >> 1) & 63);
            if (!rup(l.neg, l.pos)) return -1;  // not a consequence that unit propagation sees: the case is divided further
            learned.push_back(l);
        }
        clauses_ += (long)proof.size();
        return rup(Q{}, Q{}) ? 1 : -1;
    }
};

int main(int argc, char** argv) {
    if (argc < 8) return std::fprintf(stderr, "usage: check_sub n k C open|closed slack LEAVES FAM [type=T] [threads=N] [D=60]\n"), 2;
    n = std::atoi(argv[1]), k = std::atoi(argv[2]), C = std::atoi(argv[3]), open_ = !std::strcmp(argv[4], "open"), slack_ = std::atoi(argv[5]);
    int threads = 1;
    bool stats = false;
    std::string only;
    for (int i = 8; i < argc; i++) {
        const std::string a = argv[i];
        if (a.rfind("type=", 0) == 0) type_ = std::atoi(&a[5]);
        else if (a.rfind("threads=", 0) == 0) threads = std::atoi(&a[8]);
        else if (a.rfind("D=", 0) == 0) D = std::atoi(&a[2]);
        else if (a.rfind("joint=", 0) == 0) joint_ = std::atoi(&a[6]);
        else if (a == "max=1") max_ = true;
        else if (a == "fix=1") fix_ = true;
        else if (a.rfind("only=", 0) == 0) only = a.substr(5);
        else if (a == "stats=1") stats = true;
        else return std::fprintf(stderr, "unknown option %s\n", argv[i]), 2;
    }
    if (n < 1 || n > 10 || slack_ < 0 || slack_ > 1 || (joint_ && (joint_ == C || slack_))) return std::fprintf(stderr, "n or slack\n"), 2;
    std::vector<Problem> work;
    std::map<std::string, size_t> place;
    std::ifstream f(argv[6]);
    for (std::string line; std::getline(f, line);) {
        std::stringstream fields(line);
        std::string a, b, c, d, more;
        if (!(fields >> a >> b >> c)) return std::printf("bad line: %s\n", line.c_str()), 1;
        fields >> d;
        if (fields >> more) return std::printf("bad line for %s\n", a.c_str()), 1;
        if (!only.empty() && a != only) continue;
        Problem p;
        p.name = a, p.A = c, p.confs = d;
        if (joint_) {
            const size_t q = b.find(';');
            p.M = numbers(b.substr(0, q));
            if (q != std::string::npos) p.S = numbers(b.substr(q + 1));
        } else if (b != "-") {
            p.S = numbers(b);
        }
        if ((int)c.size() != (1 << n) / 4 || place.count(a)) return std::printf("bad line for %s\n", a.c_str()), 1;
        place[a] = work.size(), work.push_back(p);
    }
    std::ifstream g(argv[7]);
    Problem* cur = nullptr;
    long left = 0, lcore = 0;
    for (std::string l; std::getline(g, l);) {
        if (!l.empty() && l[0] == '=') {
            std::stringstream s(l.substr(1));
            std::string name;
            long a = 0, b = 0;
            s >> name >> a >> b;
            auto it = place.find(name);
            cur = it == place.end() ? nullptr : &work[it->second];
            if (cur) cur->fam.clear(), cur->cores.clear(), cur->bigs.clear(), cur->found = true;
            left = a, lcore = b;
        } else if (!l.empty() && (l[0] == '!' || l[0] == '%')) {
            if (cur && lcore-- > 0) (l[0] == '!' ? cur->cores : cur->bigs).push_back(numbers(l.substr(2)));
        } else if (cur && left-- > 0) {
            cur->fam.push_back(l);
        }
    }
    std::atomic<size_t> next{0};
    std::atomic<long> ok{0}, wrong{0};
    std::mutex mu;
    std::vector<std::thread> th;
    for (int t = 0; t < threads; t++)
        th.emplace_back([&] {
            for (size_t i; (i = next++) < work.size();) {
                const Problem& p = work[i];
                std::string why = p.found ? "" : "no block";
                const auto t0 = std::chrono::steady_clock::now();
                bool good = false;
                if (p.found) {
                    int N = 0;
                    for (char c : p.A) N += __builtin_popcount((unsigned)std::max(0, digit(c)));
                    good = N <= 128 ? Checker<2>().prove(p, why) : N <= 192 ? Checker<3>().prove(p, why) : N <= 256 ? Checker<4>().prove(p, why)
                         : N <= 320 ? Checker<5>().prove(p, why) : N <= 384 ? Checker<6>().prove(p, why) : N <= 512 ? Checker<8>().prove(p, why) : Checker<16>().prove(p, why);
                }
                (good ? ok : wrong)++;
                std::lock_guard<std::mutex> l(mu);
                if (!good) std::printf("FAILED %s: %s\n", p.name.c_str(), why.c_str());
                if (stats) std::printf("%s %zu families %.3f s\n", p.name.c_str(), p.fam.size(), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
                if (good) for (auto* list : {&p.cores, &p.bigs}) for (auto& c : *list) {
                    std::printf(list == &p.cores ? "CORE " : "SET ");
                    for (size_t j = 0; j < c.size(); j++) std::printf("%s%d", j ? "," : "", c[j]);
                    std::printf("\n");
                }
            }
        });
    for (auto& t : th) t.join();
    std::printf("%ld problems proved, %ld not; %ld cases, %ld divisions, %ld clauses checked\n", (long)ok, (long)wrong, (long)cubes_, (long)divided_, (long)clauses_);
    if (!wrong && ok == (long)work.size()) std::printf("ALL OK %zu\n", work.size());
    return wrong ? 1 : 0;
}
