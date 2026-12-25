// The whole subtree of a node (S, A), closed with one common store of covers.
//
// Question: does every V with S <= V <= A of squared diameter <= k have C balls that leave at most `slack` of its points?
// A family F of C balls that leaves the points H of A answers it for all V but those with more than slack points in H. These are the
// constraints of the subtree:
//   (1) two points at a squared distance > k are not both in V, and also the pairs and triples of forbid();  (2) S <= V;  (3) more than slack points of H_F are in V, for every family F.
// The subtree is closed when they contradict each other. Then the list of the families alone is the certificate: a checker computes
// the sets H_F and shows the contradiction with a solver of its own; it need not know how the families were found.
//
// The search: a cube (S, P) (points in V; points that are still free) with few free points goes to a CDCL solver. Its solution E is a set
// for which no family is known yet: a local search over the traces of the dictionary on A finds one, which gives a new constraint. If
// the solver needs too many conflicts, or if there are many free points, the cube is divided by the points of a small set H_F.
// The table of traces and the families are common to all cubes, so most cubes need only a few new families.
// A set E for which the search fails is reduced to a minimal one ("core") and excluded: constraint (4): V does not contain the core. The cores
// are part of the result: they must be dealt with in another way.
// With `big` a set E without a family is extended to a maximal set M of pairwise compatible points of `world` instead: constraint (4'): V is not
// inside M, that is, one point of A - M is in V. The sets M are part of the result, too.
// With `maximal` only the V are in question that are maximal in `world`: for a point y of `world` either y is in V or a point at a distance > k from y
// is: constraint (5). It is no loss of generality if every larger set has what is to be proved for V.
// Side families (`side`, used for claim J): families of fewer balls that concern the points of `half` only and may leave one of them. Only the V
// are in question for which all of them leave two points of V in `half`.
#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <functional>
#include <memory>
#include <unordered_map>
#include <vector>

#include "canon.h"
#include "cdcl.h"
#include "disc.h"
#include "polish.h"

namespace gt {

struct SubParams {
    int top = 125;       // free points up to which the solver is tried
    long conf = 4000;    // its limit of conflicts; then the cube is divided
    int first = 20;      // families given to the solver at once
    int batch = 8;       // families of the store added for one solution
    int cand = 8;        // sets compared for a division
    double alpha = 0.07; // the size of a subtree grows like exp(alpha * free points)
    int starts = 6, moves = 40, pmoves = 30, wE = 30, ext = 10, tries = 5;
    int after = 100;     // starts after the first one that covers E
    bool lazy = false;   // no repair if E is covered
    double care = 0;     // > 0: these three are used while the solver takes less than `care` times the seconds of the searches, otherwise all starts, 15 moves
    int calm = 15;       // moves without progress that end a search
    int split = 60;      // moves of the search for better families before a division
    int cap = 20000;     // traces
    double eff = 0;      // > 0: before a division families are searched for eff * exp(alpha * (free points - top)) seconds, with full care,
    double most = 0.5;   // but not longer than this
    int slack = 0;
    int maxcores = 1000; // more cores: give up
    bool big = false;    // maximal sets instead of cores
    int effort = 64;     // the long search for a maximal set
    int quick = 1;       // tries for a set before it is extended
    int lcap = 2000;      // the number of traces for the long search
    bool maximal = false;
    int quad = 0;        // > 0: so many copies of excluded configurations are taken from one solution
    cdcl::Options sat;
};

struct SubStats {
    long maps = 0, copies = 0, triples = 0, cubes = 0, tried = 0, limits = 0, divided = 0, given = 0, used = 0, searches = 0, found = 0, better = 0, conflicts = 0;
    int cores = 0, depth = 0, bigs = 0, longs = 0, lib = 0;  // bigs: maximal sets without a family, lib: families for maximal sets, longs: long searches
    double tlong = 0, tcopy = 0;
    double tsearch = 0, tsat = 0, ttable = 0, secs = 0;
    void operator+=(const SubStats& o) {
        maps += o.maps, copies += o.copies, tcopy += o.tcopy, triples += o.triples, cubes += o.cubes, tried += o.tried, limits += o.limits, divided += o.divided, given += o.given, used += o.used, searches += o.searches, found += o.found;
        better += o.better, conflicts += o.conflicts, cores += o.cores, bigs += o.bigs, longs += o.longs, lib += o.lib, tlong += o.tlong, depth = std::max(depth, o.depth);
        tsearch += o.tsearch, tsat += o.tsat, ttable += o.ttable, secs += o.secs;
    }
};

template <int NW>
class SubTree {
   public:
    typedef std::array<uint64_t, NW> W;
    typedef std::vector<gls::Centre> Balls;
    static constexpr int MAXC = 16;

    SubTree(const Universe& U, const Dict& d, const std::vector<int>& use, const std::vector<Bits>& far, int C, int k, bool open, int D, const SubParams& p,
            const std::vector<int>& S, const Bits& A)
        : U_(U), d_(d), use_(use), far_(far), C_(C), k_(k), D_(D), open_(open), p_(p), T_(gls::threshold(k, D, open)), A_(A), at_(U.V, -1) {
        A.each([&](int v) { at_[v] = (int)id_.size(), id_.push_back(v); });
        N_ = (int)id_.size();
        for (int i = 0; i < N_; i++) set(full_, i);
        for (int s : S) set(S0_, at_[s]);
        near_.assign(N_, W{});
        for (int i = 0; i < N_; i++) for (int j = 0; j < N_; j++) if (i != j && !far[id_[i]][id_[j]]) set(near_[i], j);
    }
    SubStats stats;
    Bits world;  // for `big`: the points that V may have
    Library* lib = nullptr;
    Bits half;   // for side families
    // A side family for the points E, P of `half` (points in V, free points): the balls and what they cover.
    std::function<bool(const Bits& E, const Bits& P, Balls& c, Bits& cov)> side;
    // As a source of side families: C balls that leave at most slack points of E and few of P.
    bool family(const Bits& E, const Bits& P, gls::Rng& r, int factor, Balls& c, Bits& cov) {
        rng_ = &r;
        W e{}, p{};
        E.each([&](int v) { set(e, at_[v]); });
        P.each([&](int v) { set(p, at_[v]); });
        std::vector<int> near;  // the best of the families at hand
        for (size_t i = 0; i < fam_.size(); i++) if (minus(e, fam_[i].cov) <= p_.slack) near.push_back((int)i);
        int best = -1, left = 1 << 30;
        for (int i : near) if (const int m = pc_left(p, i) + minus(e, fam_[i].cov); m < left) left = m, best = i;
        if (left > p_.slack) {
            const int i = search(e, p, near, p_.moves, factor);
            if (i >= 0 && pc_left(p, i) + minus(e, fam_[i].cov) < left) best = i;
        }
        if (best < 0) return false;
        c = balls(best), cov = Bits();
        each(fam_[best].cov, [&](int i) { cov.set(id_[i]); });
        return true;
    }
    // Not both a and one of the points `ex` are in V, for reasons that the caller knows.
    void forbid(int a, const Bits& ex) {
        ex.each([&](int b) { reset(near_[at_[a]], at_[b]), reset(near_[at_[b]], at_[a]); });
    }
    // Not all of a, b and one of the points `ex`. In a cube with a point x in V a triple with x is a pair.
    void forbid(int a, int b, const Bits& ex) {
        if (tri_.empty()) tri_.assign((size_t)N_ * N_, W{});
        const int i = at_[a], j = at_[b];
        ex.each([&](int v) {
            const int l = at_[v];
            set(tri_[(size_t)i * N_ + j], l), set(tri_[(size_t)j * N_ + i], l), set(tri_[(size_t)i * N_ + l], j);
            set(tri_[(size_t)l * N_ + i], j), set(tri_[(size_t)j * N_ + l], i), set(tri_[(size_t)l * N_ + j], i);
        });
    }
    // Configurations of which V contains no copy, that is, no image under an isometry that keeps the points `fixed`. Copies with four points outside
    // S are looked for in every solution of the solver (at most `quad` of them at a time) and excluded.
    struct Config { std::vector<int> x; uint64_t code; };
    struct Excluded { W w; int conf; std::vector<int> y; bool need; };  // the points outside S; the images of the points of the configuration
    std::vector<Config> confs;
    std::vector<int> fixed;
    std::function<uint64_t(const int*, int)> code;  // of an ordered configuration: equal codes mean that an isometry maps one to the other
    std::vector<Excluded> ex_;
    void prepare_copies(size_t most) {
        std::vector<int> S;
        each(S0_, [&](int i) { S.push_back(id_[i]); });
        ring_.assign((size_t)N_ * (U_.n + 1), W{});
        for (int i = 0; i < N_; i++) for (int j = 0; j < N_; j++) if (i != j) set(ring_[(size_t)i * (U_.n + 1) + U_.d2(id_[i], id_[j])], j);
        std::unordered_map<uint64_t, char> seen;
        for (size_t c = 0; c < confs.size(); c++) {
            const std::vector<int>& x = confs[c].x;
            const int s = (int)x.size();
            if (s < 4) continue;
            std::vector<int> im(s, -1), T, Y;
            std::vector<char> used(S.size(), 0);
            std::vector<int> open;
            auto finish = [&] {
                T.clear(), Y.clear();
                for (int i = 0; i < s; i++) if (im[i] >= 0) T.push_back(x[i]), Y.push_back(S[im[i]]);
                if (!T.empty() && code(T.data(), (int)T.size()) != code(Y.data(), (int)Y.size())) return;
                Map m;
                m.conf = (int)c;
                uint64_t h = 1, tm = 0;
                uint64_t hc[4];
                for (int i = 0; i < s; i++) if (im[i] >= 0) tm |= 1ull << im[i];
                for (int q = 0; q < 4; q++) {
                    const int i = open[q];
                    W w;
                    for (int z = 0; z < NW; z++) w[z] = full_[z] & ~S0_[z];
                    for (int j = 0; j < s; j++) if (im[j] >= 0) {
                        const W& r = ring_[(size_t)at_[S[im[j]]] * (U_.n + 1) + U_.d2(x[i], x[j])];
                        for (int z = 0; z < NW; z++) w[z] &= r[z];
                    }
                    for (int p : fixed) each(w, [&](int v) { if (U_.d2(id_[v], p) != U_.d2(x[i], p)) reset(w, v); });
                    if (!pc(w)) return;
                    m.free[q] = i, m.cand[q] = w, hc[q] = hash(w);
                }
                h = tm * 0x9E3779B97F4A7C15ull + c;
                for (int q = 0; q < 4; q++) {
                    h += (hc[q] ^ hc[q] >> 31) * 0xBF58476D1CE4E5B9ull;
                    for (int r = 0; r < q; r++) {
                        uint64_t a = (hc[q] + hc[r]) * 0x94D049BB133111EBull + (uint64_t)U_.d2(x[open[q]], x[open[r]]);
                        a = (a ^ a >> 29) * 0x9E3779B97F4A7C15ull, h += a ^ a >> 32;
                    }
                }
                if (!seen.emplace(h, 1).second) return;
                m.im = im;
                maps_.push_back(m);
            };
            std::function<void(int)> go = [&](int i) {
                if (maps_.size() >= most) return;
                if (i == s) {
                    if (open.size() == 4) finish();
                    return;
                }
                for (size_t p = 0; p < S.size(); p++) {
                    if (used[p]) continue;
                    bool ok = true;
                    for (int f : fixed) ok = ok && U_.d2(S[p], f) == U_.d2(x[i], f);
                    for (int j = 0; j < i && ok; j++) if (im[j] >= 0) ok = U_.d2(S[p], S[im[j]]) == U_.d2(x[i], x[j]);
                    if (!ok) continue;
                    used[p] = 1, im[i] = (int)p;
                    go(i + 1);
                    used[p] = 0, im[i] = -1;
                }
                if (open.size() < 4) open.push_back(i), go(i + 1), open.pop_back();
            };
            go(0);
        }
        spts_ = S;
        stats.maps = (long)maps_.size();
    }
    // New copies inside E, at most `quad`.
    int copies(const W& E, gls::Rng& r) {
        if (maps_.empty()) return 0;
        const double t = now();
        int found = 0;
        const size_t M = maps_.size(), from = (size_t)r.below((int)M);
        for (size_t q = 0; q < M && found < p_.quad; q++) {
            const Map& m = maps_[(from + q) % M];
            W c[4];
            int n[4], o[4] = {0, 1, 2, 3};
            bool ok = true;
            for (int i = 0; i < 4 && ok; i++) {
                for (int z = 0; z < NW; z++) c[i][z] = m.cand[i][z] & E[z];
                ok = (n[i] = pc(c[i])) > 0;
            }
            if (!ok) continue;
            std::sort(o, o + 4, [&](int a, int b) { return n[a] < n[b]; });
            const std::vector<int>& x = confs[m.conf].x;
            auto ring = [&](int p, int a, int b) -> const W& { return ring_[(size_t)p * (U_.n + 1) + U_.d2(x[m.free[a]], x[m.free[b]])]; };
            int y[4], here = 0;
            each(c[o[0]], [&](int a) {
                if (here || found >= p_.quad) return;
                y[o[0]] = a;
                W c1, c2, c3;
                for (int z = 0; z < NW; z++) c1[z] = c[o[1]][z] & ring(a, o[0], o[1])[z], c2[z] = c[o[2]][z] & ring(a, o[0], o[2])[z], c3[z] = c[o[3]][z] & ring(a, o[0], o[3])[z];
                each(c1, [&](int b) {
                    if (here || found >= p_.quad) return;
                    y[o[1]] = b;
                    W d2, d3;
                    for (int z = 0; z < NW; z++) d2[z] = c2[z] & ring(b, o[1], o[2])[z], d3[z] = c3[z] & ring(b, o[1], o[3])[z];
                    each(d2, [&](int e) {
                        if (here || found >= p_.quad) return;
                        y[o[2]] = e;
                        W f3;
                        for (int z = 0; z < NW; z++) f3[z] = d3[z] & ring(e, o[2], o[3])[z];
                        each(f3, [&](int g) {
                            if (here || found >= p_.quad) return;
                            y[o[3]] = g;
                            Excluded ex{W{}, m.conf, std::vector<int>(x.size()), false};
                            for (size_t i = 0; i < x.size(); i++) if (m.im[i] >= 0) ex.y[i] = spts_[m.im[i]];
                            for (int i = 0; i < 4; i++) ex.y[m.free[i]] = id_[y[i]], set(ex.w, y[i]);
                            if (code(ex.y.data(), (int)ex.y.size()) != confs[m.conf].code) return;
                            if (!exknown_.emplace(hash(ex.w), 1).second) return;
                            ex_.push_back(ex), found++, here = 1;
                        });
                    });
                });
            });
        }
        stats.tcopy += now() - t, stats.copies += found;
        return found;
    }
    // A family known from elsewhere; it is kept if it leaves at most slack points of S.
    void give(const Balls& c, const Bits& cov) {
        W w{};
        for (int i = 0; i < N_; i++) if (cov[id_[i]]) set(w, i);
        if (minus(S0_, w) > p_.slack) return;
        fam_.push_back({w, {}, false, false, p_.slack, -1, false}), cen0_.push_back(c), own_.push_back((int)cen0_.size() - 1), stats.given++;
    }
    // 1: closed (with `cores()`), -1: the time is over or too many cores
    int run(double maxsec, gls::Rng& r) {
        t0_ = now(), max_ = maxsec, rng_ = &r;
        W P;
        for (int z = 0; z < NW; z++) P[z] = full_[z] & ~S0_[z];
        std::vector<int> list(fam_.size());
        for (size_t i = 0; i < list.size(); i++) list[i] = (int)i;
        for (int i = 0; i < N_; i++) if (half[id_[i]]) set(half_, i);
        if (p_.maximal && !started_) world.each([&](int y) {
            Family f{full_, {}, true, false, 0, -2, false};
            bool idle = false;  // V has such a point anyway
            for (int i = 0; i < N_; i++) if (id_[i] == y || U_.d2(id_[i], y) > k_) reset(f.cov, i), idle = idle || has(S0_, i);
            if (!idle) list.push_back((int)fam_.size()), fam_.push_back(f), own_.push_back(-1);
        });
        started_ = true;  // a second call goes on with the families of the first one
        const int ok = solve(S0_, P, std::move(list), 0, W{}, near_);
        stats.secs += now() - t0_;
        stats.cores = (int)cores_.size();
        return ok;
    }
    // The families that the proof uses, the new ones among them, the cores as points of the universe.
    std::vector<Balls> proof() const {
        std::vector<Balls> r;
        for (size_t i = 0; i < fam_.size(); i++) if (fam_[i].need && fam_[i].big == -1) r.push_back(balls((int)i));
        return r;
    }
    std::vector<Balls> fresh() const {
        std::vector<Balls> r;
        for (size_t i = 0; i < fam_.size(); i++) if (own_[i] < 0 && fam_[i].big == -1) r.push_back(balls((int)i));
        return r;
    }
    std::vector<std::vector<int>> bigs() const {
        std::vector<std::vector<int>> r;
        for (auto& f : fam_) if (f.need && f.big >= 0) r.push_back(big_[f.big]);
        return r;
    }
    std::vector<std::vector<int>> cores() const {
        std::vector<std::vector<int>> r;
        for (auto& c : cores_) r.push_back(points(c));
        return r;
    }

   private:
    // b: traces, known if `traced`; V has more than `slack` points outside cov; big: place in big_ of a maximal set, -1: C balls
    struct Family { W cov; std::array<int, MAXC> b; bool traced, need; int slack, big; bool side; };
    const Universe& U_;
    const Dict& d_;
    const std::vector<int>& use_;
    const std::vector<Bits>& far_;
    int C_, k_, D_;
    bool open_;
    SubParams p_;
    long T_;
    Bits A_;
    std::vector<int> at_, id_;
    int N_ = 0;
    W full_{}, S0_{}, half_{};
    std::vector<W> near_;  // points that may be in V together with a point
    struct Map { int conf; std::array<int, 4> free; std::array<W, 4> cand; std::vector<int> im; };  // a part of a configuration in S, and where the other four points can be
    std::vector<Map> maps_;
    std::vector<int> spts_;
    std::vector<W> ring_;  // point, distance -> points
    std::unordered_map<uint64_t, char> exknown_;
    std::vector<W> tri_;   // a, b -> the points that are not in V together with both
    bool started_ = false;
    std::vector<Family> fam_;
    std::vector<int> own_;       // place in cen0_ of a family that was given, -1: found here
    std::vector<Balls> cen0_;
    std::vector<W> cores_;
    std::vector<std::vector<int>> big_;
    std::vector<W> s_;           // traces
    std::vector<gls::Centre> cen_;
    std::vector<std::vector<int>> with_;
    std::unordered_map<uint64_t, int> known_;
    bool ready_ = false;
    gls::Rng* rng_ = nullptr;
    double t0_ = 0, max_ = 0;
    std::vector<int> stamp_;
    int call_ = 0, after_ = 0, calm_ = 0;
    bool lazy_ = false, careful_ = false;

    static double now() { return 1e-9 * (double)clock_gettime_nsec_np(CLOCK_UPTIME_RAW); }
    static void set(W& a, int i) { a[i >> 6] |= 1ull << (i & 63); }
    static void reset(W& a, int i) { a[i >> 6] &= ~(1ull << (i & 63)); }
    static bool has(const W& a, int i) { return a[i >> 6] >> (i & 63) & 1; }
    static int pc(const W& a) { int c = 0; for (int z = 0; z < NW; z++) c += __builtin_popcountll(a[z]); return c; }
    static int minus(const W& a, const W& b) { int c = 0; for (int z = 0; z < NW; z++) c += __builtin_popcountll(a[z] & ~b[z]); return c; }
    static int both(const W& a, const W& b) { int c = 0; for (int z = 0; z < NW; z++) c += __builtin_popcountll(a[z] & b[z]); return c; }
    template <class F> static void each(const W& a, F f) { for (int z = 0; z < NW; z++) for (uint64_t x = a[z]; x; x &= x - 1) f(z * 64 + __builtin_ctzll(x)); }
    std::vector<int> points(const W& a) const {
        std::vector<int> r;
        each(a, [&](int i) { r.push_back(id_[i]); });
        return r;
    }
    Balls balls(int f) const {
        if (own_[f] >= 0) return cen0_[own_[f]];
        Balls c;
        for (int j = 0; j < C_; j++) c.push_back(cen_[fam_[f].b[j]]);
        return c;
    }
    long sq(const gls::Centre& a, int v) const {
        long s = 0;
        for (int j = 0; j < U_.n; j++) s += ((long)D_ * U_.pt[v][j] - a[j]) * ((long)D_ * U_.pt[v][j] - a[j]);
        return s;
    }

    // ---- traces ----
    static uint64_t hash(const W& a) {
        uint64_t h = 1;
        for (int z = 0; z < NW; z++) h = (h ^ a[z]) * 0x9E3779B97F4A7C15ull, h ^= h >> 29;
        return h;
    }
    int add_trace(const W& w, const gls::Centre& c, bool check) {
        const uint64_t h = hash(w);
        auto it = known_.find(h);
        if (it != known_.end()) return it->second;
        if (check) {  // inside an earlier (larger) one: compare with those that contain its rarest point
            int x = -1;
            each(w, [&](int v) { if (x < 0 || with_[v].size() < with_[x].size()) x = v; });
            for (int i : with_[x]) {
                bool in = true;
                for (int z = 0; z < NW && in; z++) in = !(w[z] & ~s_[i][z]);
                if (in) return -1;
            }
        }
        const int i = (int)s_.size();
        known_[h] = i, s_.push_back(w), cen_.push_back(c);
        each(w, [&](int v) { with_[v].push_back(i); });
        return i;
    }
    int trace_of(const gls::Centre& a) {
        W w{};
        for (int i = 0; i < N_; i++) if (sq(a, id_[i]) <= T_) set(w, i);
        return add_trace(w, a, false);
    }
    void table() {
        if (ready_) return;
        ready_ = true;
        const double t = now();
        std::vector<std::pair<int, int>> o;
        for (int least : {3, 1})  // sets with small balls only, such as points at mutual distances k: all traces
            if (o.empty()) for (int i : use_) if (const int c = d_.cov[i].count_and(A_); c >= least) o.push_back({-c, i});
        std::stable_sort(o.begin(), o.end(), [](auto& a, auto& b) { return a.first < b.first; });
        with_.assign(N_, {});
        for (auto& [c, i] : o) {
            if ((int)s_.size() >= p_.cap) break;
            W w{};
            (d_.cov[i] & A_).each([&](int v) { set(w, at_[v]); });
            add_trace(w, d_.centre(i), true);
        }
        stats.ttable += now() - t;
    }
    void trace(int f) {  // the traces of the balls of a family
        if (fam_[f].traced) return;
        const Balls& c = cen0_[own_[f]];
        for (int j = 0; j < C_; j++) fam_[f].b[j] = trace_of(c[j]);
        fam_[f].traced = true;
    }

    // ---- search for a family ----
    // Leaves at most slack points of E and few points of the free set P. Returns its place in fam_, -1: none found.
    int search(const W& E, const W& P, const std::vector<int>& list, int moves, int factor) {
        const double t = now();
        stats.searches++;
        table();
        const bool full = careful_ || (p_.care > 0 && stats.tsat > p_.care * stats.tsearch);
        after_ = full ? 100 : p_.after, calm_ = full ? 15 : p_.calm, lazy_ = full ? false : p_.lazy;
        W all;
        for (int z = 0; z < NW; z++) all[z] = E[z] | P[z];
        auto cost = [&](const W& un) {
            int c = 0, e = 0;
            for (int z = 0; z < NW; z++) c += __builtin_popcountll(un[z] & all[z]), e += __builtin_popcountll(un[z] & E[z]);
            return c + p_.wE * std::max(0, e - p_.slack);
        };
        std::array<int, MAXC> best{};
        int bc = 1 << 30;
        auto keep = [&](const std::array<int, MAXC>& b, int c) { if (c < bc) bc = c, best = b; };
        std::vector<std::pair<int, int>> top;
        auto offer = [&](int i) {
            if (fam_[i].big != -1 || fam_[i].side) return;
            W un;
            for (int z = 0; z < NW; z++) un[z] = ~fam_[i].cov[z];
            const int c = cost(un);
            if ((int)top.size() < p_.starts || c < top.back().first) {
                top.push_back({c, i});
                for (size_t j = top.size() - 1; j > 0 && top[j] < top[j - 1]; j--) std::swap(top[j], top[j - 1]);
                if ((int)top.size() > p_.starts) top.pop_back();
            }
        };
        if (list.empty()) for (size_t i = 0; i < fam_.size(); i++) offer((int)i);
        else for (int i : list) offer(i);
        std::vector<std::array<int, MAXC>> from;
        for (auto& q : top) trace(q.second), from.push_back(fam_[q.second].b);
        while ((int)from.size() < (factor > 1 ? p_.starts + 2 : 1)) {  // greedy
            W un = all;
            std::array<int, MAXC> b{};
            for (int j = 0; j < C_; j++) {
                int bv = -1;
                for (int q = 0; q < 400; q++) {
                    const int i = (int)rng_->below((int)s_.size());
                    int c = 0;
                    for (int z = 0; z < NW; z++) c += __builtin_popcountll(un[z] & s_[i][z]) + p_.wE * __builtin_popcountll(un[z] & E[z] & s_[i][z]);
                    if (c > bv) bv = c, b[j] = i;
                }
                for (int z = 0; z < NW; z++) un[z] &= ~s_[b[j]][z];
            }
            from.push_back(b);
        }
        int more = after_;
        for (auto& b : from) {
            tabu(E, all, b, moves * factor, keep);
            if (!bc || (bc < p_.wE && more-- <= 0)) break;
        }
        // repair of the best family by smallest enclosing balls
        if (bc && p_.pmoves && !(lazy_ && bc < p_.wE)) {
            std::vector<int> ids, w;
            each(all, [&](int i) { ids.push_back(id_[i]), w.push_back(has(E, i) ? p_.wE + 1 : 1); });
            Polish m(U_.n, U_.V, U_.pt, U_.dist, ids, w, C_, k_, open_, D_, U_.amax);
            m.ext = p_.ext;
            for (int q = 0; q < (factor > 1 ? 4 : 1); q++) {
                Balls c;
                for (int j = 0; j < C_; j++) c.push_back(cen_[(q ? from[q % from.size()] : best)[j]]);
                m.set_centres(c);
                Balls got;
                m.run(p_.pmoves * factor, *rng_, [&](const Balls& c2, const std::vector<int>& un) {
                    int e = 0;
                    for (int x : un) e += w[x] > 1;
                    const int v = (int)un.size() + p_.wE * std::max(0, e - p_.slack);
                    if (v < bc) bc = v, got = c2;
                    return v == 0;
                });
                if (!got.empty()) for (int j = 0; j < C_; j++) best[j] = trace_of(got[j]);
            }
        }
        Family f{W{}, best, true, false, p_.slack, -1, false};
        for (int j = 0; j < C_; j++) for (int z = 0; z < NW; z++) f.cov[z] |= s_[best[j]][z];
        stats.tsearch += now() - t;
        if (minus(E, f.cov) > p_.slack) return -1;
        fam_.push_back(f), own_.push_back(-1), stats.found++;
        return (int)fam_.size() - 1;
    }
    template <class F>
    void tabu(const W& E, const W& all, std::array<int, MAXC> cur, int moves, F keep) {
        gls::Rng& r = *rng_;
        int tb[MAXC] = {}, base[MAXC], js[MAXC], ee[MAXC];
        W ex[MAXC];
        int top = 1 << 30, since = 0;
        for (int it = 1; it <= moves && since < calm_; it++, since++) {
            W one{}, two{}, un;
            for (int j = 0; j < C_; j++) for (int z = 0; z < NW; z++) two[z] |= one[z] & s_[cur[j]][z], one[z] |= s_[cur[j]][z];
            for (int z = 0; z < NW; z++) un[z] = all[z] & ~one[z];
            const int e0 = both(un, E), c = pc(un) + p_.wE * std::max(0, e0 - p_.slack);
            if (c < top) top = c, since = 0;
            keep(cur, c);
            if (!c || (p_.slack && c <= p_.slack)) return;
            // a random uncovered point, of E if there are too many of these
            W pick;
            int m = 0;
            if (e0 > p_.slack) for (int z = 0; z < NW; z++) pick[z] = un[z] & E[z], m += __builtin_popcountll(pick[z]);
            else pick = un, m = pc(un);
            int k = (int)r.below(m), x = 0;
            for (int z = 0; z < NW; z++) {
                const int q = __builtin_popcountll(pick[z]);
                if (k < q) {
                    uint64_t y = pick[z];
                    while (k--) y &= y - 1;
                    x = z * 64 + __builtin_ctzll(y);
                    break;
                }
                k -= q;
            }
            int nj = 0;
            for (int j = 0; j < C_; j++) {
                if (tb[j] > it) continue;
                for (int z = 0; z < NW; z++) ex[nj][z] = un[z] | (s_[cur[j]][z] & ~two[z] & all[z]);
                base[nj] = pc(ex[nj]), ee[nj] = both(ex[nj], E) - p_.slack, js[nj++] = j;
            }
            int bv = 1 << 30, bi = -1, bj = 0, ties = 0;
            for (int i : with_[x]) {
                const W& a = s_[i];
                for (int q = 0; q < nj; q++) {
                    int v = 0, e = 0;
                    for (int z = 0; z < NW; z++) {
                        const uint64_t y = a[z] & ex[q][z];
                        v += __builtin_popcountll(y), e += __builtin_popcountll(y & E[z]);
                    }
                    v = base[q] - v + p_.wE * std::max(0, ee[q] - e);
                    if (v < bv) bv = v, bi = i, bj = q, ties = 1;
                    else if (v == bv && r.below(++ties) == 0) bi = i, bj = q;
                }
            }
            if (bi < 0) return;
            cur[js[bj]] = bi, tb[js[bj]] = it + 1 + (int)r.below(3);
        }
    }
    int need(int i, const W& S) const { return fam_[i].slack + 1 - minus(S, fam_[i].cov); }
    // A set E that a short search does not cover: it is extended to a maximal set M. If the library or a long search has a family for M, that is
    // the answer for E, too. Otherwise the constraint is that V is not inside M.
    int extend(const W& E) {
        std::vector<int> M = points(E);
        Bits c = world;
        for (int x : M) c.reset(x);
        for (int x : M) c = c.minus(far_[x]);
        while (!c.none()) {  // the point that is compatible with most of the others
            int b = -1, x = 0, ties = 0;
            c.each([&](int v) {
                const int d = c.count_minus(far_[v]);
                if (d > b) b = d, x = v, ties = 1;
                else if (d == b && rng_->below(++ties) == 0) x = v;
            });
            M.push_back(x), c.reset(x), c = c.minus(far_[x]);
        }
        std::sort(M.begin(), M.end());
        if (lib) {
            const Canonizer q(M, U_.n);
            Balls c;
            int known = lib->look(q.best, U_.n, D_, c);
            if (known < 0) {
                const double t = now();
                Bits m;
                for (int x : M) m.set(x);
                SubParams ps = p_;
                ps.cap = std::min(ps.cap, p_.lcap), ps.lazy = false, ps.care = 0, ps.starts = 6, ps.calm = 15, ps.after = 0, ps.moves = 60, ps.pmoves = 60;
                SubTree<3> long_(U_, d_, use_, far_, C_, k_, open_, D_, ps, {}, m);
                Bits cov;
                for (int f = 1; f <= p_.effort && known < 0; f *= 4) if (long_.family(Bits(), m, *rng_, f, c, cov) && m.count_minus(cov) <= p_.slack) known = 1;
                lib->learn(q.best, U_.n, D_, known == 1 ? &c : nullptr);
                stats.tlong += now() - t, stats.longs++;
            }
            if (known == 1) {
                W w{};
                for (int i = 0; i < N_; i++) for (auto& b : c) if (sq(b, id_[i]) <= T_) { set(w, i); break; }
                if (minus(E, w) <= p_.slack) {
                    fam_.push_back({w, {}, false, false, p_.slack, -1, false}), cen0_.push_back(c), own_.push_back((int)cen0_.size() - 1), stats.lib++;
                    return (int)fam_.size() - 1;
                }
            }
        }
        Family f{W{}, {}, true, false, 0, (int)big_.size(), false};
        for (int x : M) if (at_[x] >= 0) set(f.cov, at_[x]);
        big_.push_back(M), stats.bigs++;
        fam_.push_back(f), own_.push_back(-1);
        return (int)fam_.size() - 1;
    }
    // A set E that no search covers: a minimal one of this kind.
    W reduce(W E) {
        const std::vector<int> none;
        std::vector<int> pts;
        each(E, [&](int i) { pts.push_back(i); });
        for (int x : pts) {
            W L = E;
            reset(L, x);
            if (search(L, W{}, none, p_.moves, 1) < 0 && search(L, W{}, none, p_.moves, 4) < 0) E = L;
        }
        return E;
    }

    // ---- the cubes ----
    int solve(const W& S, W P, std::vector<int> list, int depth, const W& before, const std::vector<W>& near0) {
        if (now() - t0_ > max_ || (int)cores_.size() > p_.maxcores) return -1;
        stats.cubes++, stats.depth = std::max(stats.depth, depth);
        std::vector<W> mine;
        if (!ex_.empty() && depth) {
            for (bool ch = true; ch;) {
                ch = false;
                for (auto& e : ex_) {
                    const int c = minus(e.w, S);
                    if (c > 2) continue;
                    if (!c) return e.need = true, 1;
                    W r;
                    bool in = true;
                    for (int z = 0; z < NW; z++) r[z] = e.w[z] & ~S[z], in = in && !(r[z] & ~P[z]);
                    if (!in) continue;
                    if (c == 1) {
                        for (int z = 0; z < NW; z++) P[z] &= ~r[z];
                        e.need = ch = true;
                    } else {
                        int a = -1, b = -1;
                        each(r, [&](int v) { a = b, b = v; });
                        if (mine.empty()) mine = near0;
                        if (has(mine[a], b)) reset(mine[a], b), reset(mine[b], a), e.need = true;
                    }
                }
            }
        }
        const std::vector<W>& near = mine.empty() ? near0 : mine;
        for (auto& c : cores_) if (!minus(c, S)) return 1;
        const int np = pc(P);
        const size_t seen = fam_.size();
        W now2{};
        if (side) {
            for (int z = 0; z < NW; z++) now2[z] = (S[z] | P[z]) & half_[z];
            if (now2 != before) {  // fewer points of `half` than in the cube above
                Bits e, p, cov;
                each(S, [&](int i) { if (has(half_, i)) e.set(id_[i]); });
                each(P, [&](int i) { if (has(half_, i)) p.set(id_[i]); });
                Balls c;
                if (side(e, p, c, cov)) {
                    Family f{W{}, {}, false, false, 1, -1, true};
                    for (int i = 0; i < N_; i++) if (!has(half_, i) || cov[id_[i]]) set(f.cov, i);
                    fam_.push_back(f), cen0_.push_back(c), own_.push_back((int)cen0_.size() - 1);
                    const int i = (int)fam_.size() - 1;
                    if (need(i, S) > 0) {
                        if (pc_left(P, i) < need(i, S)) return fam_[i].need = true, 1;
                        list.push_back(i);
                    }
                }
            }
        }
        for (int i : list) if (pc_left(P, i) < need(i, S)) return fam_[i].need = true, 1;
        if (np <= p_.top) {
            const int q = clauses(S, P, list, near);
            if (q) return q;
        }
        stats.divided++;
        auto main = [&] { for (int i : list) if (fam_[i].big == -1 && !fam_[i].side) return true; return false; };
        for (int f = 1; f <= 64 && !main(); f *= 2) {
            const int i = search(S, P, list, p_.split, f);
            if (i >= 0) list.push_back(i);
            else if (!list.empty() && f >= 8) break;
        }
        if (list.empty()) {
            if (!p_.big) return cores_.push_back(reduce(S)), 1;
            list.push_back(extend(S));
        }
        // more families for this cube, among them those that were found by the solver's part
        for (size_t i = seen; i < fam_.size(); i++) if (need((int)i, S) > 0 && (list.empty() || list.back() < (int)i)) list.push_back((int)i);
        if (p_.eff > 0) {
            const double t = now(), budget = std::min(p_.most, p_.eff * std::exp(p_.alpha * (np - p_.top)));
            careful_ = true;
            for (int f = 1; f <= 1024; f *= 2) {
                const int i = search(S, P, list, p_.split, f);
                if (i >= 0) {
                    list.push_back(i), stats.better++;
                    if (pc_left(P, i) < need(i, S)) break;
                }
                if (now() - t > budget) break;
            }
            careful_ = false;
        } else if (p_.split) {
            const int i = search(S, P, list, p_.split, 1);
            if (i >= 0) list.push_back(i), stats.better++;
        }
        // the best set
        int x[64 * NW], n = 0, y[64 * NW], ny = 0, bf = -1;
        double bc = 1e300;
        std::vector<std::pair<int, int>> o;
        for (int i : list) o.push_back({pc_left(P, i), i});
        const size_t K = std::min(o.size(), (size_t)p_.cand);
        std::partial_sort(o.begin(), o.begin() + (long)K, o.end());
        for (size_t q = 0; q < K; q++) {
            const int i = o[q].second;
            W h;
            for (int z = 0; z < NW; z++) h[z] = P[z] & ~fam_[i].cov[z];
            const double c = order(P, h, np, need(i, S), y, ny, bc, near);
            if (c < bc) bc = c, n = ny, bf = i, std::copy(y, y + ny, x);
        }
        fam_[bf].need = true;
        W Q = P;
        std::vector<W> n2;
        for (int j = 0; j < n; j++) {
            W S2 = S, P2;
            set(S2, x[j]), reset(Q, x[j]);
            for (int z = 0; z < NW; z++) P2[z] = Q[z] & near[x[j]][z];
            if (!tri_.empty()) {
                n2 = near;
                const W* t = &tri_[(size_t)x[j] * N_];
                each(P2, [&](int i) { for (int z = 0; z < NW; z++) n2[i][z] &= ~t[i][z]; });
            }
            std::vector<int> l2;
            for (int i : list) if (need(i, S2) > 0) l2.push_back(i);
            for (size_t i = std::max(seen, list.empty() ? (size_t)0 : (size_t)list.back() + 1); i < fam_.size(); i++) if (need((int)i, S2) > 0) l2.push_back((int)i);
            const int q = solve(S2, P2, std::move(l2), depth + 1, now2, tri_.empty() ? near : n2);
            if (q != 1) return q;
        }
        return 1;
    }
    int pc_left(const W& P, int i) const { return minus(P, fam_[i].cov); }
    // The children of a division by the set h of which V contains at least `need` points: child j contains x_j and none of x_1, ..., x_(j-1).
    double order(const W& P, const W& h, int np, int need, int* x, int& n, double bound, const std::vector<W>& near) const {
        std::pair<int, int> o[64 * NW];
        n = 0;
        each(h, [&](int v) { o[n++] = {both(P, near[v]), v}; });
        std::sort(o, o + n);
        W Q = P;
        double s = 0;
        n = std::max(0, n - (need - 1));
        for (int j = 0; j < n; j++) {
            const int v = o[j].second;
            reset(Q, v);
            s += std::exp(p_.alpha * (both(Q, near[v]) - np));
            if (s >= bound) return s;
            x[j] = v;
        }
        return s;
    }
    // 1: closed, 0: the limit of conflicts is reached, -1: the time is over
    int clauses(const W& S, const W& P, const std::vector<int>& list, const std::vector<W>& near) {
        stats.tried++;
        std::vector<int> pos(N_, -1), pts;
        each(P, [&](int i) { pos[i] = (int)pts.size(), pts.push_back(i); });
        cdcl::Solver sat((int)pts.size(), p_.sat);
        for (size_t a = 0; a < pts.size(); a++) {
            W q;
            for (int z = 0; z < NW; z++) q[z] = P[z] & ~near[pts[a]][z];
            each(q, [&](int b) { if (b < pts[a]) sat.add({2 * (int)a + 1, 2 * pos[b] + 1}); });
        }
        if (!tri_.empty())
            for (int a : pts) for (int b : pts) {
                if (b >= a) break;
                if (!has(near[a], b)) continue;
                const W& t = tri_[(size_t)a * N_ + b];
                for (int z = 0; z <= b >> 6; z++)
                    for (uint64_t x = t[z] & P[z] & near[a][z] & near[b][z]; x; x &= x - 1) {
                        const int c = z * 64 + __builtin_ctzll(x);
                        if (c >= b) break;
                        sat.add({2 * pos[a] + 1, 2 * pos[b] + 1, 2 * pos[c] + 1}), stats.triples++;
                    }
            }
        size_t kc = 0;
        auto exclude = [&] {
            for (; kc < cores_.size(); kc++) {
                const W& c = cores_[kc];
                std::vector<int> l;
                bool in = true;
                each(c, [&](int i) { if (!has(S, i)) { if (pos[i] < 0) in = false; else l.push_back(2 * pos[i] + 1); } });
                if (in) sat.add(l);
            }
        };
        exclude();
        size_t kx = 0;
        std::vector<size_t> exused;
        auto sets = [&] {
            for (; kx < ex_.size(); kx++) {
                std::vector<int> l;
                bool in = true;
                each(ex_[kx].w, [&](int i) { if (!has(S, i)) { if (pos[i] < 0) in = false; else l.push_back(2 * pos[i] + 1); } });
                if (in) sat.add(l), exused.push_back(kx);
            }
        };
        sets();
        call_++;
        stamp_.resize(fam_.size(), 0);
        std::vector<int> used;
        auto add = [&](int f) {
            stamp_[f] = call_, used.push_back(f), stats.used++;
            std::vector<int> l;
            for (int z = 0; z < NW; z++) for (uint64_t h = P[z] & ~fam_[f].cov[z]; h; h &= h - 1) l.push_back(2 * pos[z * 64 + __builtin_ctzll(h)]);
            if (need(f, S) > 1) sat.add_two(l);
            else sat.add(l);
        };
        std::vector<std::pair<int, int>> o;
        for (int i : list) if (fam_[i].big == -2) add(i); else o.push_back({pc_left(P, i), i});
        size_t m = std::min(o.size(), (size_t)p_.first);
        std::partial_sort(o.begin(), o.begin() + (long)m, o.end());
        for (size_t q = 0; q < m; q++) add(o[q].second);
        const size_t from = fam_.size();
        long left = p_.conf;
        while (true) {
            double t = now();
            const long c0 = sat.conflicts;
            const int q = sat.solve(left);
            left -= sat.conflicts - c0, stats.conflicts += sat.conflicts - c0;
            t = now() - t, stats.tsat += t;
            if (q == 0) {
                for (int f : used) fam_[f].need = true;
                for (size_t i : exused) ex_[i].need = true;
                return 1;
            }
            if (q < 0 || left <= 0) return stats.limits++, 0;
            if (now() - t0_ > max_ || (int)cores_.size() > p_.maxcores) return -1;
            W E = S;
            for (size_t i = 0; i < pts.size(); i++) if (sat.model[i]) set(E, pts[i]);
            // families that cover E
            o.clear();
            for (int i : list) if (stamp_[i] != call_ && need(i, E) > 0) o.push_back({pc_left(P, i), i});
            for (size_t i = from; i < fam_.size(); i++) if (stamp_[i] != call_ && need((int)i, E) > 0) o.push_back({pc_left(P, (int)i), (int)i});
            if (!o.empty()) {
                m = std::min(o.size(), (size_t)p_.batch);
                std::partial_sort(o.begin(), o.begin() + (long)m, o.end());
                for (size_t z = 0; z < m; z++) add(o[z].second);
                continue;
            }
            if (p_.quad && copies(E, *rng_)) {
                sets();
                continue;
            }
            int f = search(E, P, list, p_.moves, 1);
            for (int z = 1; z < (p_.big ? p_.quick : p_.tries) && f < 0; z++) f = search(E, P, list, p_.moves, 2 << z);
            if (f < 0 && p_.big) f = extend(E);
            if (f < 0) {
                cores_.push_back(reduce(E));
                stamp_.resize(fam_.size(), 0);
                exclude();
                continue;
            }
            stamp_.resize(fam_.size(), 0);
            add(f);
        }
    }
};

}  // namespace gt
