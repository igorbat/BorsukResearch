// In-process k-colouring local search: TabuCol (Galinier-Hao tenure), PartialCol (Bloechliger-Zufferey),
// HEAD (Moalic-Gondran: 2 individuals + 2 elites, GPX crossover, TabuCol). Non-deterministic in the sense
// that only the seed fixes the run; a returned colouring must still be checked by the caller (col_check.h).
// v3: copied from experiments/heur/ (where it was written and measured, see experiments/heur/NOTES.md).
//
// Conventions: vertices 0..n-1, colours 0..k-1, -1 = uncoloured (hints, PartialCol states).
// pinned[v] >= 0 pins v to that colour (base vertices); pinned vertices never move.
#pragma once

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <utility>
#include <vector>

namespace colls {

struct Graph {
    int n = 0;
    std::vector<int> off{0};  // CSR offsets, size n+1
    std::vector<int> adj;
    long long edges() const { return (long long)adj.size() / 2; }
};

inline Graph graph_from_edges(int n, const std::vector<std::pair<int, int>>& E) {
    Graph g;
    g.n = n;
    g.off.assign(n + 1, 0);
    for (auto& e : E) { g.off[e.first + 1]++; g.off[e.second + 1]++; }
    for (int i = 0; i < n; i++) g.off[i + 1] += g.off[i];
    g.adj.resize(g.off[n]);
    std::vector<int> fill(g.off.begin(), g.off.end() - 1);
    for (auto& e : E) { g.adj[fill[e.first]++] = e.second; g.adj[fill[e.second]++] = e.first; }
    return g;
}

struct Rng {
    uint64_t s[4];
    static uint64_t splitmix(uint64_t& x) {
        uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    explicit Rng(uint64_t seed = 1) { for (auto& x : s) x = splitmix(seed); }
    static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    uint64_t next() {
        uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    uint32_t below(uint32_t n) { return (uint32_t)(((next() >> 32) * (uint64_t)n) >> 32); }
};

using Clock = std::chrono::steady_clock;
struct Deadline {
    Clock::time_point t;
    static Deadline in(double sec) {
        return {Clock::now() + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(sec))};
    }
    bool passed() const { return Clock::now() >= t; }
};
inline double secs_since(Clock::time_point t0) {
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

inline long long count_conflicts(const Graph& g, const std::vector<int>& col) {
    long long f = 0;
    for (int v = 0; v < g.n; v++)
        for (int e = g.off[v]; e < g.off[v + 1]; e++)
            if (g.adj[e] > v && col[g.adj[e]] == col[v] && col[v] >= 0) f++;
    return f;
}

// Completes a (partial) colouring in DSATUR order (most distinct neighbour colours, then degree,
// random ties); each vertex takes the colour with the fewest already-coloured neighbours of that colour.
// Pinned vertices are forced first. Vertices that already have a colour keep it.
inline void greedy_complete(const Graph& g, int k, const std::vector<int>& pinned, std::vector<int>& col, Rng& rng,
                            const std::vector<uint32_t>* allow = nullptr, bool first_fit = false) {
    const int n = g.n;
    col.resize(n, -1);
    for (int v = 0; v < n; v++) if (pinned[v] >= 0) col[v] = pinned[v];
    std::vector<int> gam((size_t)n * k, 0), sat(n, 0), todo;
    for (int v = 0; v < n; v++) {
        if (col[v] < 0) { todo.push_back(v); continue; }
        for (int e = g.off[v]; e < g.off[v + 1]; e++)
            if (gam[(size_t)g.adj[e] * k + col[v]]++ == 0) sat[g.adj[e]]++;
    }
    while (!todo.empty()) {
        size_t bi = 0;
        unsigned nt = 0;
        for (size_t i = 0; i < todo.size(); i++) {
            int v = todo[i], b = todo[bi];
            long long kv = (long long)sat[v] * 100000 + (g.off[v + 1] - g.off[v]);
            long long kb = (long long)sat[b] * 100000 + (g.off[b + 1] - g.off[b]);
            if (i == 0 || kv > kb) { bi = i; nt = 1; }
            else if (kv == kb && rng.below(++nt) == 0) bi = i;
        }
        int v = todo[bi];
        todo[bi] = todo.back();
        todo.pop_back();
        int bc = 0, bg = INT_MAX;
        unsigned nc = 0;
        for (int c = 0; c < k; c++) {
            if (allow && !((*allow)[v] >> c & 1)) continue;
            int x = gam[(size_t)v * k + c];
            if (x < bg) { bg = x; bc = c; nc = 1; }
            else if (x == bg && !first_fit && rng.below(++nc) == 0) bc = c;
        }
        col[v] = bc;
        for (int e = g.off[v]; e < g.off[v + 1]; e++)
            if (gam[(size_t)g.adj[e] * k + bc]++ == 0) sat[g.adj[e]]++;
    }
}

inline std::vector<int> random_colouring(int n, int k, const std::vector<int>& pinned, Rng& rng) {
    std::vector<int> c(n);
    for (int v = 0; v < n; v++) c[v] = pinned[v] >= 0 ? pinned[v] : (int)rng.below(k);
    return c;
}

// ---------------------------------------------------------------- TabuCol
// Minimises the number of monochromatic edges f over complete colourings. Move = recolour a conflicting
// vertex; best non-tabu move (aspiration: improves on the best f of this run), random ties;
// tenure = U(0..9) + 0.6 * (#conflicting vertices) [Galinier & Hao 1999].
class TabuCol {
public:
    TabuCol(const Graph& g, int k, const std::vector<int>& pinned)
        : g_(g), k_(k), pinned_(pinned), gam_((size_t)g.n * k), tabu_((size_t)g.n * k), pos_(g.n), conf_(g.n) {}

    void set(const std::vector<int>& col) {
        const int n = g_.n, k = k_;
        col_ = col;
        for (int v = 0; v < n; v++) if (pinned_[v] >= 0) col_[v] = pinned_[v];
        std::fill(gam_.begin(), gam_.end(), 0);
        std::fill(tabu_.begin(), tabu_.end(), 0);
        f_ = 0;
        for (int v = 0; v < n; v++)
            for (int e = g_.off[v]; e < g_.off[v + 1]; e++) gam_[(size_t)v * k + col_[g_.adj[e]]]++;
        nconf_ = 0;
        for (int v = 0; v < n; v++) {
            f_ += gam_[(size_t)v * k + col_[v]];
            pos_[v] = pinned_[v] >= 0 ? -2 : -1;
            if (pos_[v] == -1 && gam_[(size_t)v * k + col_[v]] > 0) conf_add(v);
        }
        f_ /= 2;
        iter_ = 0;
        best_f_ = f_;
        best_col_ = col_;
    }

    // Runs until f == 0, max_iters more iterations or the deadline. Returns the best f of this run.
    long long run(long long max_iters, const Deadline& dl, Rng& rng) {
        const int k = k_;
        const long long stop = iter_ + max_iters;
        while (f_ > 0 && nconf_ > 0 && iter_ < stop) {
            if ((iter_ & 255) == 0 && dl.passed()) break;
            int bd = INT_MAX, bv = -1, bc = -1;
            unsigned nt = 0;
            for (int i = 0; i < nconf_; i++) {
                const int v = conf_[i], cv = col_[v];
                const int* gv = &gam_[(size_t)v * k];
                const long long* tv = &tabu_[(size_t)v * k];
                const int g0 = gv[cv];
                const uint32_t am = allow ? (*allow)[v] : 0xFFFFFFFFu;
                for (int c = 0; c < k; c++) {
                    if (c == cv || !(am >> c & 1)) continue;
                    const int d = gv[c] - g0;
                    if (d > bd) continue;
                    if (tv[c] > iter_ && f_ + d >= best_f_) continue;
                    if (d < bd) { bd = d; bv = v; bc = c; nt = 1; }
                    else if (rng.below(++nt) == 0) { bv = v; bc = c; }
                }
            }
            if (bv < 0) {  // every move tabu, none aspirates: random recolouring of a conflicting vertex
                bv = conf_[rng.below(nconf_)];
                int opts[32], no = 0;
                for (int c = 0; c < k; c++)
                    if (c != col_[bv] && (!allow || ((*allow)[bv] >> c & 1))) opts[no++] = c;
                if (no == 0) { iter_++; continue; }
                bc = opts[rng.below(no)];
            }
            const int old = col_[bv];
            apply(bv, bc);
            tabu_[(size_t)bv * k + old] = iter_ + (long long)rng.below(ten_L) + (long long)(ten_lambda * nconf_);
            iter_++;
            if (f_ < best_f_) { best_f_ = f_; best_col_ = col_; }
        }
        return best_f_;
    }

    long long f() const { return f_; }
    long long best_f() const { return best_f_; }
    long long iters() const { return iter_; }
    const std::vector<uint32_t>* allow = nullptr;  // optional per-vertex allowed colours (bit c)
    int ten_L = 10;            // tenure = U(0..ten_L-1) + ten_lambda * #conflicting vertices
    double ten_lambda = 0.6;
    const std::vector<int>& col() const { return col_; }
    const std::vector<int>& best() const { return best_col_; }

private:
    const Graph& g_;
    const int k_;
    const std::vector<int>& pinned_;
    std::vector<int> col_, best_col_, gam_;
    std::vector<long long> tabu_;
    std::vector<int> pos_, conf_;  // conflicting movable vertices; pos_ -1 = not listed, -2 = pinned
    int nconf_ = 0;
    long long f_ = 0, best_f_ = 0, iter_ = 0;

    void conf_add(int v) { if (pos_[v] == -1) { pos_[v] = nconf_; conf_[nconf_++] = v; } }
    void conf_del(int v) {
        const int p = pos_[v];
        if (p < 0) return;
        const int w = conf_[--nconf_];
        conf_[p] = w; pos_[w] = p; pos_[v] = -1;
    }
    void apply(int v, int c) {
        const int k = k_, old = col_[v];
        int* gv = &gam_[(size_t)v * k];
        f_ += gv[c] - gv[old];
        col_[v] = c;
        for (int e = g_.off[v]; e < g_.off[v + 1]; e++) {
            const int u = g_.adj[e], cu = col_[u];
            int* gu = &gam_[(size_t)u * k];
            if (--gu[old] == 0 && cu == old) conf_del(u);
            if (++gu[c] == 1 && cu == c) conf_add(u);
        }
        if (gv[c] == 0) conf_del(v); else conf_add(v);
    }
};

// ---------------------------------------------------------------- PartialCol
// Legal partial colourings, minimises #uncoloured. Move = give an uncoloured vertex v colour c and
// uncolour its c-coloured neighbours (they may not take c back for the tenure). Moves that would uncolour
// a pinned vertex are forbidden. Tenure = U(0..9) + 0.6 * #uncoloured.
class PartialCol {
public:
    PartialCol(const Graph& g, int k, const std::vector<int>& pinned)
        : g_(g), k_(k), pinned_(pinned), gam_((size_t)g.n * k), fix_((size_t)g.n * k, 0),
          tabu_((size_t)g.n * k), pos_(g.n), unc_(g.n) {
        for (int v = 0; v < g.n; v++)
            if (pinned[v] >= 0)
                for (int e = g.off[v]; e < g.off[v + 1]; e++) fix_[(size_t)g.adj[e] * k + pinned[v]]++;
    }

    // col: complete or partial (-1); monochromatic edges are resolved by uncolouring the movable endpoint
    // with the most conflicts first.
    void set(const std::vector<int>& col) {
        const int n = g_.n, k = k_;
        col_ = col;
        for (int v = 0; v < n; v++) if (pinned_[v] >= 0) col_[v] = pinned_[v];
        std::vector<int> cc(n, 0);
        for (int v = 0; v < n; v++)
            if (col_[v] >= 0)
                for (int e = g_.off[v]; e < g_.off[v + 1]; e++) cc[v] += col_[g_.adj[e]] == col_[v];
        for (;;) {
            int bv = -1;
            for (int v = 0; v < n; v++)
                if (pinned_[v] < 0 && col_[v] >= 0 && cc[v] > 0 && (bv < 0 || cc[v] > cc[bv])) bv = v;
            if (bv < 0) break;
            for (int e = g_.off[bv]; e < g_.off[bv + 1]; e++) if (col_[g_.adj[e]] == col_[bv]) cc[g_.adj[e]]--;
            cc[bv] = 0;
            col_[bv] = -1;
        }
        std::fill(gam_.begin(), gam_.end(), 0);
        std::fill(tabu_.begin(), tabu_.end(), 0);
        nunc_ = 0;
        for (int v = 0; v < n; v++) {
            pos_[v] = -1;
            if (col_[v] < 0) unc_add(v);
            else for (int e = g_.off[v]; e < g_.off[v + 1]; e++) gam_[(size_t)g_.adj[e] * k + col_[v]]++;
        }
        iter_ = 0;
        best_u_ = nunc_;
        best_col_ = col_;
    }

    long long run(long long max_iters, const Deadline& dl, Rng& rng) {
        const int k = k_;
        const long long stop = iter_ + max_iters;
        while (nunc_ > 0 && iter_ < stop) {
            if ((iter_ & 255) == 0 && dl.passed()) break;
            int bd = INT_MAX, bv = -1, bc = -1;
            unsigned nt = 0;
            for (int i = 0; i < nunc_; i++) {
                const int v = unc_[i];
                const int* gv = &gam_[(size_t)v * k];
                const int* fv = &fix_[(size_t)v * k];
                const long long* tv = &tabu_[(size_t)v * k];
                for (int c = 0; c < k; c++) {
                    if (fv[c]) continue;
                    const int d = gv[c] - 1;
                    if (d > bd) continue;
                    if (tv[c] > iter_ && nunc_ + d >= best_u_) continue;
                    if (d < bd) { bd = d; bv = v; bc = c; nt = 1; }
                    else if (rng.below(++nt) == 0) { bv = v; bc = c; }
                }
            }
            if (bv < 0) {
                bv = unc_[rng.below(nunc_)];
                int allowed[64], na = 0;
                for (int c = 0; c < k; c++) if (!fix_[(size_t)bv * k + c]) allowed[na++] = c;
                if (na == 0) { iter_++; continue; }  // impossible vertex (pinned neighbours use all colours)
                bc = allowed[rng.below(na)];
            }
            const long long tt = (long long)rng.below(10) + (long long)(0.6 * nunc_);
            for (int e = g_.off[bv]; e < g_.off[bv + 1]; e++) {
                const int u = g_.adj[e];
                if (col_[u] == bc) { uncolour(u); tabu_[(size_t)u * k + bc] = iter_ + tt; }
            }
            colour(bv, bc);
            iter_++;
            if (nunc_ < best_u_) { best_u_ = nunc_; best_col_ = col_; }
        }
        return best_u_;
    }

    long long uncoloured() const { return nunc_; }
    long long best_u() const { return best_u_; }
    long long iters() const { return iter_; }
    const std::vector<int>& best() const { return best_col_; }

private:
    const Graph& g_;
    const int k_;
    const std::vector<int>& pinned_;
    std::vector<int> col_, best_col_, gam_, fix_;
    std::vector<long long> tabu_;
    std::vector<int> pos_, unc_;
    int nunc_ = 0;
    long long iter_ = 0, best_u_ = 0;

    void unc_add(int v) { if (pos_[v] < 0) { pos_[v] = nunc_; unc_[nunc_++] = v; } }
    void unc_del(int v) {
        const int p = pos_[v];
        if (p < 0) return;
        const int w = unc_[--nunc_];
        unc_[p] = w; pos_[w] = p; pos_[v] = -1;
    }
    void uncolour(int u) {
        const int c = col_[u];
        col_[u] = -1;
        for (int e = g_.off[u]; e < g_.off[u + 1]; e++) gam_[(size_t)g_.adj[e] * k_ + c]--;
        unc_add(u);
    }
    void colour(int v, int c) {
        col_[v] = c;
        for (int e = g_.off[v]; e < g_.off[v + 1]; e++) gam_[(size_t)g_.adj[e] * k_ + c]++;
        unc_del(v);
    }
};

// ---------------------------------------------------------------- GPX + HEAD
// Greedy partition crossover [Galinier & Hao 1999]: alternately take the largest remaining colour class
// of parent a / parent b, k times; leftovers get random colours. Class labels are then permuted so that
// pinned vertices keep their colours where possible (and are forced afterwards).
inline std::vector<int> gpx(const std::vector<int>& a, const std::vector<int>& b, int k,
                            const std::vector<int>& pinned, Rng& rng) {
    const int n = (int)a.size();
    std::vector<int> child(n, -1), sa(k, 0), sb(k, 0);
    std::vector<std::vector<int>> ca(k), cb(k);
    for (int v = 0; v < n; v++) { sa[a[v]]++; sb[b[v]]++; ca[a[v]].push_back(v); cb[b[v]].push_back(v); }
    for (int l = 0; l < k; l++) {
        const bool fa = (l % 2 == 0);
        std::vector<int>& S = fa ? sa : sb;
        std::vector<int>& So = fa ? sb : sa;
        const std::vector<int>& Po = fa ? b : a;
        const std::vector<std::vector<int>>& C = fa ? ca : cb;
        int bc = 0, bs = -1;
        unsigned nt = 0;
        for (int c = 0; c < k; c++) {
            if (S[c] > bs) { bs = S[c]; bc = c; nt = 1; }
            else if (S[c] == bs && rng.below(++nt) == 0) bc = c;
        }
        for (int v : C[bc]) if (child[v] < 0) { child[v] = l; So[Po[v]]--; }
        S[bc] = 0;
    }
    for (int v = 0; v < n; v++) if (child[v] < 0) child[v] = (int)rng.below(k);
    std::vector<int> perm(k, -1), used(k, 0);
    for (int v = 0; v < n; v++)
        if (pinned[v] >= 0 && perm[child[v]] < 0 && !used[pinned[v]]) { perm[child[v]] = pinned[v]; used[pinned[v]] = 1; }
    for (int l = 0, c = 0; l < k; l++)
        if (perm[l] < 0) { while (used[c]) c++; perm[l] = c; used[c] = 1; }
    for (int v = 0; v < n; v++) child[v] = pinned[v] >= 0 ? pinned[v] : perm[child[v]];
    return child;
}

// Partition distance upper bound (greedy class matching); 0 iff the two partitions are equal.
inline int partition_distance(const std::vector<int>& a, const std::vector<int>& b, int k) {
    std::vector<int> m((size_t)k * k, 0);
    for (size_t v = 0; v < a.size(); v++) m[(size_t)a[v] * k + b[v]]++;
    std::vector<char> ra(k, 0), rb(k, 0);
    int matched = 0;
    for (int t = 0; t < k; t++) {
        int bi = -1, bj = -1, bm = -1;
        for (int i = 0; i < k; i++) if (!ra[i])
            for (int j = 0; j < k; j++) if (!rb[j] && m[(size_t)i * k + j] > bm) { bm = m[(size_t)i * k + j]; bi = i; bj = j; }
        ra[bi] = rb[bj] = 1;
        matched += bm;
    }
    return (int)a.size() - matched;
}

struct LsResult {
    std::vector<int> col;  // best colouring found (complete; may have conflicts if f > 0)
    long long f = -1;      // monochromatic edges of col
    long long iters = 0;   // tabu iterations in total
    long long gens = 0;    // HEAD generations
    double seconds = 0;
};

using Progress = std::function<void(const char* what, long long f, long long iters, double secs)>;

struct TabuParams { int L = 10; double lambda = 0.6; };

// TabuCol from a (partial) hint or from scratch, one long run.
inline LsResult run_tabucol(const Graph& g, int k, const std::vector<int>& pinned, const std::vector<int>* hint,
                            const Deadline& dl, Rng& rng, long long max_iters = LLONG_MAX, const Progress& prog = {},
                            const TabuParams& tp = {}, const std::vector<uint32_t>* allow = nullptr) {
    auto t0 = Clock::now();
    std::vector<int> c = hint ? *hint : std::vector<int>(g.n, -1);
    if (allow)
        for (int v = 0; v < g.n; v++) if (c[v] >= 0 && !((*allow)[v] >> c[v] & 1)) c[v] = -1;
    greedy_complete(g, k, pinned, c, rng, allow);
    TabuCol tc(g, k, pinned);
    tc.allow = allow;
    tc.ten_L = tp.L;
    tc.ten_lambda = tp.lambda;
    tc.set(c);
    long long last_best = tc.best_f();
    if (prog) prog("tabu-start", last_best, 0, secs_since(t0));
    const long long slice = 1 << 14;
    while (tc.best_f() > 0 && tc.iters() < max_iters && !dl.passed()) {
        tc.run(std::min(slice, max_iters - tc.iters()), dl, rng);
        if (prog && tc.best_f() < last_best) { last_best = tc.best_f(); prog("tabu", last_best, tc.iters(), secs_since(t0)); }
    }
    LsResult r;
    r.col = tc.best();
    r.f = tc.best_f();
    r.iters = tc.iters();
    r.seconds = secs_since(t0);
    return r;
}

// Luby sequence 1,1,2,1,1,2,4,1,1,2,... (i >= 1)
inline long long luby(long long i) {
    for (long long k = 1;; k++) {
        if (i == (1LL << k) - 1) return 1LL << (k - 1);
        if (i < (1LL << k) - 1) return luby(i - (1LL << (k - 1)) + 1);
    }
}

// TabuCol with restarts: run r lasts unit * luby(r) iterations, from the hint (odd r) or from nothing (even r),
// completed by the randomised greedy. The run-time distribution of TabuCol on these graphs is heavy-tailed (a run either
// "collapses" to a colouring quickly or stays at hundreds of conflicts), so restarts matter.
inline LsResult run_tabucol_restarts(const Graph& g, int k, const std::vector<int>& pinned, const std::vector<int>* hint,
                                     const Deadline& dl, Rng& rng, long long unit, const Progress& prog = {},
                                     const TabuParams& tp = {}, const std::vector<uint32_t>* allow = nullptr,
                                     long long* restarts_out = nullptr, bool first_fit = false, bool alt_cold = true) {
    auto t0 = Clock::now();
    TabuCol tc(g, k, pinned);
    tc.allow = allow;
    tc.ten_L = tp.L;
    tc.ten_lambda = tp.lambda;
    LsResult best;
    best.f = LLONG_MAX;
    long long total = 0, r = 0;
    while (!dl.passed()) {
        r++;
        // with a hint and alt_cold: odd restarts start from the hint, even ones from scratch (a misleading hint
        // must not trap every restart); without alt_cold every restart starts from the hint
        std::vector<int> c = (hint && (!alt_cold || r % 2 == 1)) ? *hint : std::vector<int>(g.n, -1);
        if (allow)
            for (int v = 0; v < g.n; v++) if (c[v] >= 0 && !((*allow)[v] >> c[v] & 1)) c[v] = -1;
        greedy_complete(g, k, pinned, c, rng, allow, first_fit);
        tc.set(c);
        tc.run(unit * luby(r), dl, rng);
        total += tc.iters();
        if (tc.best_f() < best.f) {
            best.f = tc.best_f();
            best.col = tc.best();
            if (prog) prog("tabu-restart", best.f, total, secs_since(t0));
        }
        if (best.f == 0) break;
    }
    best.iters = total;
    best.gens = r;
    best.seconds = secs_since(t0);
    if (restarts_out) *restarts_out = r;
    return best;
}

// PartialCol; the best partial colouring is completed greedily for the result (f counts the conflicts).
inline LsResult run_partialcol(const Graph& g, int k, const std::vector<int>& pinned, const std::vector<int>* hint,
                               const Deadline& dl, Rng& rng, long long max_iters = LLONG_MAX, const Progress& prog = {}) {
    auto t0 = Clock::now();
    std::vector<int> c = hint ? *hint : std::vector<int>(g.n, -1);
    if (!hint) greedy_complete(g, k, pinned, c, rng);
    PartialCol pc(g, k, pinned);
    pc.set(c);
    long long last_best = pc.best_u();
    if (prog) prog("partial-start(uncoloured)", last_best, 0, secs_since(t0));
    const long long slice = 1 << 14;
    while (pc.best_u() > 0 && pc.iters() < max_iters && !dl.passed()) {
        pc.run(std::min(slice, max_iters - pc.iters()), dl, rng);
        if (prog && pc.best_u() < last_best) { last_best = pc.best_u(); prog("partial(uncoloured)", last_best, pc.iters(), secs_since(t0)); }
    }
    LsResult r;
    r.col = pc.best();
    greedy_complete(g, k, pinned, r.col, rng);
    r.f = count_conflicts(g, r.col);
    r.iters = pc.iters();
    r.seconds = secs_since(t0);
    return r;
}

// HEAD [Moalic & Gondran 2018]: two individuals, GPX both ways, TabuCol(iter_tc) on each child; elite1 = best
// of the current cycle, elite2 = best of the previous one; every `cycle` generations p1 <- elite2. If the two
// individuals coincide, p2 is re-seeded.
inline LsResult run_head(const Graph& g, int k, const std::vector<int>& pinned, const std::vector<int>* hint,
                         const Deadline& dl, Rng& rng, long long iter_tc, int cycle, const Progress& prog = {}) {
    auto t0 = Clock::now();
    TabuCol tc(g, k, pinned);
    LsResult best;
    best.f = LLONG_MAX;
    long long total_iters = 0;
    auto improve = [&](const std::vector<int>& c, std::vector<int>& out) -> long long {
        tc.set(c);
        tc.run(iter_tc, dl, rng);
        total_iters += tc.iters();
        out = tc.best();
        if (tc.best_f() < best.f) {
            best.f = tc.best_f();
            best.col = out;
            if (prog) prog("head", best.f, total_iters, secs_since(t0));
        }
        return tc.best_f();
    };
    auto fresh = [&](std::vector<int>& out) -> long long {
        std::vector<int> c = random_colouring(g.n, k, pinned, rng);
        return improve(c, out);
    };
    std::vector<int> p1, p2, e1, e2, c1, c2;
    long long f1, f2, fe1 = LLONG_MAX, fe2;
    if (hint) {
        std::vector<int> h = *hint;
        greedy_complete(g, k, pinned, h, rng);
        f1 = improve(h, p1);
    } else {
        f1 = fresh(p1);
    }
    f2 = fresh(p2);
    fe2 = fresh(e2);
    long long gen = 0;
    while (best.f > 0 && !dl.passed()) {
        gen++;
        c1 = gpx(p1, p2, k, pinned, rng);
        c2 = gpx(p2, p1, k, pinned, rng);
        f1 = improve(c1, p1);
        if (best.f == 0 || dl.passed()) break;
        f2 = improve(c2, p2);
        if (f1 < fe1) { fe1 = f1; e1 = p1; }
        if (f2 < fe1) { fe1 = f2; e1 = p2; }
        if (gen % cycle == 0) {
            p1 = e2; f1 = fe2;
            e2 = e1; fe2 = fe1;
            fe1 = LLONG_MAX;
        }
        if (partition_distance(p1, p2, k) == 0) f2 = fresh(p2);
    }
    best.iters = total_iters;
    best.gens = gen;
    best.seconds = secs_since(t0);
    return best;
}

// ---------------------------------------------------------------- simulated annealing
// Conflict-minimising annealing: pick a conflicting vertex (or, with prob. 1/2, any movable vertex), a random
// other colour, accept with min(1, exp(-delta/T)); T falls geometrically from T0 to T1 over the time budget
// `horizon` seconds (then stays at T1 until the deadline).
inline LsResult run_sa(const Graph& g, int k, const std::vector<int>& pinned, const std::vector<int>* hint,
                       const Deadline& dl, Rng& rng, double T0, double T1, double horizon, const Progress& prog = {}) {
    auto t0 = Clock::now();
    const int n = g.n;
    std::vector<int> col = hint ? *hint : std::vector<int>(n, -1);
    greedy_complete(g, k, pinned, col, rng);
    std::vector<int> gam((size_t)n * k, 0), pos(n, -1), conf(n), movable;
    for (int v = 0; v < n; v++) {
        for (int e = g.off[v]; e < g.off[v + 1]; e++) gam[(size_t)v * k + col[g.adj[e]]]++;
        if (pinned[v] < 0) movable.push_back(v);
    }
    int nconf = 0;
    long long f = 0;
    auto cadd = [&](int v) { if (pos[v] == -1) { pos[v] = nconf; conf[nconf++] = v; } };
    auto cdel = [&](int v) { int p = pos[v]; if (p < 0) return; int w = conf[--nconf]; conf[p] = w; pos[w] = p; pos[v] = -1; };
    for (int v = 0; v < n; v++) {
        f += gam[(size_t)v * k + col[v]];
        if (pinned[v] >= 0) pos[v] = -2;
        else if (gam[(size_t)v * k + col[v]] > 0) cadd(v);
    }
    f /= 2;
    LsResult r;
    r.col = col;
    r.f = f;
    if (prog) prog("sa-start", f, 0, secs_since(t0));
    int maxdeg = 1;
    for (int v = 0; v < n; v++) maxdeg = std::max(maxdeg, g.off[v + 1] - g.off[v]);
    std::vector<uint32_t> acc(maxdeg + 2);  // acceptance threshold * 2^32 for delta = 0..maxdeg+1
    double T = T0;
    auto set_T = [&](double t) {
        T = t;
        for (int dd = 0; dd < (int)acc.size(); dd++) {
            double p = dd == 0 ? 1.0 : std::exp(-dd / T);
            acc[dd] = p >= 1.0 ? 0xFFFFFFFFu : (uint32_t)(p * 4294967296.0);
        }
    };
    set_T(T0);
    long long it = 0;
    while (f > 0 && !movable.empty()) {
        if ((it & 4095) == 0) {
            if (dl.passed()) break;
            double el = secs_since(t0), fr = std::min(1.0, el / horizon);
            set_T(T0 * std::pow(T1 / T0, fr));
        }
        it++;
        int v = (nconf > 0 && rng.below(2)) ? conf[rng.below(nconf)] : movable[rng.below((uint32_t)movable.size())];
        int old = col[v], c = (int)rng.below(k - 1);
        if (c >= old) c++;
        int* gv = &gam[(size_t)v * k];
        int dd = gv[c] - gv[old];
        if (dd > 0 && (uint32_t)(rng.next() >> 32) >= acc[std::min(dd, maxdeg + 1)]) continue;
        f += dd;
        col[v] = c;
        for (int e = g.off[v]; e < g.off[v + 1]; e++) {
            const int u = g.adj[e], cu = col[u];
            int* gu = &gam[(size_t)u * k];
            if (--gu[old] == 0 && cu == old) cdel(u);
            if (++gu[c] == 1 && cu == c) cadd(u);
        }
        if (gv[c] == 0) cdel(v); else cadd(v);
        if (f < r.f) {
            r.f = f;
            r.col = col;
            if (prog && (f < 50 || (f % 50) == 0)) prog("sa", f, it, secs_since(t0));
        }
    }
    r.iters = it;
    r.seconds = secs_since(t0);
    return r;
}

}  // namespace colls
