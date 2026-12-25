// A tree search below a node (S, A) that uses the families of C balls found before ("store") for almost all of its nodes.
//
// A family F of C balls that covers the chosen points leaves H = P - F of the free points P: every V of the node that F does not cover has
// a point in H. A node is closed if some family leaves nothing; otherwise the search branches on the points of a cheap H. Looking through
// the store costs microseconds, a search for a new family about a millisecond. So every node is first tried with a small budget of nodes
// and with the store only; if that fails, new families are looked for at this node (by the repair of polish.h, from the best families of
// the store), and the children are treated in the same way.
#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <vector>

#include "polish.h"

namespace gt {

struct FastParams {
    long budget = 300;    // nodes for a first try with the store only
    int starts = 4;       // families from which a search starts
    int moves = 100;      // moves from each of them
    int cand = 8;         // hitting sets that are compared
    double alpha = 0.08;  // the size of a subtree grows like exp(alpha * points)
    int wb = 20, ext = 10;
    int most = 40;        // families that leave more points are not kept
};

struct FastStats {
    long nodes = 0, tries = 0, fails = 0, searches = 0, hits = 0, kept = 0, depth = 0, cores = 0;
    double tsearch = 0, secs = 0;
};

// Families of C balls: the centres and the points of the universe that they cover.
template <class Bits>
struct FastStore {
    std::vector<Bits> cov;
    std::vector<std::vector<gls::Centre>> fam;
};

template <int NW, class Universe, class Bits>
class FastTree {
   public:
    typedef std::array<uint64_t, NW> W;
    FastTree(const Universe& U, FastStore<Bits>& store, const std::vector<Bits>& far, int C, int k, bool open, int D, const FastParams& p, const std::vector<int>& S, const Bits& A)
        : U_(U), st_(store), C_(C), D_(D), p_(p), T_(gls::threshold(k, D, open)) {
        std::vector<int> at(U.V, -1);
        for (int s : S) at[s] = (int)id_.size(), id_.push_back(s);
        ns_ = (int)S.size();
        A.each([&](int v) { if (at[v] < 0) at[v] = (int)id_.size(), id_.push_back(v); });
        N_ = (int)id_.size();
        ok_.assign(N_, W{});
        for (int i = 0; i < N_; i++) for (int j = 0; j < N_; j++) if (i != j && !far[id_[i]][id_[j]]) set(ok_[i], j);
        for (int i = ns_; i < N_; i++) set(P0_, i);
        for (int i = 0; i < ns_; i++) set(S0_, i);
        for (size_t i = 0; i < store.cov.size(); i++) take(i);
        std::vector<int> w(N_, 1);
        m_ = std::make_unique<Polish>(U.n, U.V, U.pt, U.dist, id_, w, C, k, open, D, U.amax);
        m_->ext = p.ext;
    }
    FastStats stats;
    bool run(gls::Rng& r, double maxsec) {
        t0_ = now(), max_ = maxsec, rng_ = &r;
        const bool ok = solve(S0_, P0_, 0);
        stats.secs = now() - t0_;
        return ok;
    }

   private:
    const Universe& U_;
    FastStore<Bits>& st_;
    int C_, D_, N_ = 0, ns_ = 0;
    FastParams p_;
    long T_;
    std::vector<int> id_;
    std::vector<W> ok_;
    W P0_{}, S0_{};
    std::vector<W> H_;          // the points of A (S included) that a family leaves
    std::vector<int> from_;     // its place in the store
    std::unique_ptr<Polish> m_;
    std::vector<std::vector<W>> lev_;  // lists of the quick search, by depth
    gls::Rng* rng_ = nullptr;
    double t0_ = 0, max_ = 0;

    static double now() { return 1e-9 * (double)clock_gettime_nsec_np(CLOCK_UPTIME_RAW); }
    static void set(W& a, int i) { a[i >> 6] |= 1ull << (i & 63); }
    static bool has(const W& a, int i) { return a[i >> 6] >> (i & 63) & 1; }
    static int pc(const W& a) { int c = 0; for (int z = 0; z < NW; z++) c += __builtin_popcountll(a[z]); return c; }
    static bool none(const W& a) { uint64_t x = 0; for (int z = 0; z < NW; z++) x |= a[z]; return !x; }
    template <class F> static void each(const W& a, F f) { for (int z = 0; z < NW; z++) for (uint64_t x = a[z]; x; x &= x - 1) f(z * 64 + __builtin_ctzll(x)); }

    void take(size_t i) {  // family i of the store
        W h{};
        for (int q = 0; q < N_; q++) if (!st_.cov[i][id_[q]]) set(h, q);
        for (int z = 0; z < NW; z++) if (h[z] & S0_[z]) return;
        H_.push_back(h), from_.push_back((int)i);
    }
    // The order of the points of h for the children and the cost: child j loses the points far from x_j and x_1, ..., x_(j-1).
    double order(const W& P, const W& h, int np, int* x, int& n, double bound) const {
        std::pair<int, int> o[256];
        n = 0;
        each(h, [&](int v) {
            int c = 0;
            for (int z = 0; z < NW; z++) c += __builtin_popcountll(P[z] & ok_[v][z]);
            o[n++] = {c, v};
        });
        std::sort(o, o + n);
        W Q = P;
        double s = 0;
        for (int j = 0; j < n; j++) {
            const int v = o[j].second;
            int c = 0;
            for (int z = 0; z < NW; z++) c += __builtin_popcountll(Q[z] & ok_[v][z]);
            s += std::exp(p_.alpha * (c - np));
            if (s >= bound) return s;
            x[j] = v, Q[v >> 6] &= ~(1ull << (v & 63));
        }
        return s;
    }
    // list: the sets that the families leave, for those that cover the chosen points. 1: closed, 0: the budget is used up
    int quick(const W& P, const std::vector<W>& list, int depth, long& budget) {
        stats.nodes++;
        if (--budget < 0) return 0;
        if ((int)lev_.size() <= depth + 1) lev_.resize(depth + 8);
        const int np = pc(P);
        // the smallest sets
        int cnt[256];
        const int K = p_.cand;
        std::pair<int, int> best[33];
        int nb = 0;
        (void)cnt;
        for (size_t i = 0; i < list.size(); i++) {
            int c = 0;
            for (int z = 0; z < NW; z++) c += __builtin_popcountll(list[i][z] & P[z]);
            if (!c) return 1;
            if (nb < K || c < best[nb - 1].first) {
                int j = nb < K ? nb++ : nb - 1;
                for (; j > 0 && best[j - 1].first > c; j--) best[j] = best[j - 1];
                best[j] = {c, (int)i};
            }
        }
        if (!nb) return 0;
        int x[256], n = 0, y[256], ny = 0;
        double bc = 1e300;
        for (int q = 0; q < nb; q++) {
            W h;
            for (int z = 0; z < NW; z++) h[z] = list[best[q].second][z] & P[z];
            const double c = order(P, h, np, y, ny, bc);
            if (c < bc) bc = c, n = ny, std::copy(y, y + ny, x);
        }
        W Q = P;
        for (int j = 0; j < n; j++) {
            const int v = x[j];
            Q[v >> 6] &= ~(1ull << (v & 63));
            W R;
            for (int z = 0; z < NW; z++) R[z] = Q[z] & ok_[v][z];
            std::vector<W>& to = lev_[depth + 1];
            to.clear();
            bool shut = false;
            for (const W& h : list) {
                if (has(h, v)) continue;
                W g;
                uint64_t any = 0;
                for (int z = 0; z < NW; z++) any |= g[z] = h[z] & R[z];
                if (!any) { shut = true; break; }
                to.push_back(g);
            }
            if (shut) { stats.nodes++, budget--; continue; }
            const std::vector<W>& l2 = lev_[depth + 1];
            if (!quick(R, l2, depth + 1, budget)) return 0;
        }
        return 1;
    }
    bool solve(const W& S, const W& P, int depth) {
        if (now() - t0_ > max_) return false;
        stats.depth = std::max<long>(stats.depth, depth);
        std::vector<W> list;
        for (const W& h : H_) {
            uint64_t bad = 0;
            W g;
            for (int z = 0; z < NW; z++) bad |= h[z] & S[z], g[z] = h[z] & P[z];
            if (!bad) list.push_back(g);
        }
        long budget = p_.budget;
        stats.tries++;
        if (quick(P, list, 0, budget)) return true;
        stats.fails++;
        if (search(S, P, p_.moves)) return true;
        auto covered = [&] {
            for (const W& h : H_) {
                uint64_t bad = 0;
                for (int z = 0; z < NW; z++) bad |= h[z] & S[z];
                if (!bad) return true;
            }
            return false;
        };
        for (int mv = 2 * p_.moves; !covered(); mv *= 2) {
            if (mv > 200 * p_.moves) {
                stats.cores++;
                return false;
            }
            if (search(S, P, mv)) return true;
        }
        // branch on the best set of all
        const int np = pc(P);
        std::vector<std::pair<int, W>> o;
        for (const W& h : H_) {
            uint64_t bad = 0;
            W g;
            for (int z = 0; z < NW; z++) bad |= h[z] & S[z], g[z] = h[z] & P[z];
            if (!bad) o.push_back({pc(g), g});
        }
        if (o.empty()) return false;
        const size_t K = std::min<size_t>(o.size(), 4 * (size_t)p_.cand);
        std::partial_sort(o.begin(), o.begin() + (long)K, o.end(), [](auto& a, auto& b) { return a.first < b.first; });
        int x[256], n = 0, y[256], ny = 0;
        double bc = 1e300;
        for (size_t q = 0; q < K; q++) if (const double c = order(P, o[q].second, np, y, ny, bc); c < bc) bc = c, n = ny, std::copy(y, y + ny, x);
        std::vector<int> kids(x, x + n);
        W Q = P;
        for (int v : kids) {
            Q[v >> 6] &= ~(1ull << (v & 63));
            W R, T = S;
            for (int z = 0; z < NW; z++) R[z] = Q[z] & ok_[v][z];
            set(T, v);
            if (!solve(T, R, depth + 1)) return false;
        }
        return true;
    }
    // New families at the node; true: one of them covers S + P.
    bool search(const W& S, const W& P, int moves) {
        const double t = now();
        stats.searches++;
        std::vector<int> w(N_, 0);
        each(S, [&](int i) { w[i] = p_.wb; });
        each(P, [&](int i) { w[i] = 1; });
        m_->set_weights(w);
        std::vector<std::pair<int, int>> top;
        for (size_t i = 0; i < H_.size(); i++) {
            int c = 0;
            for (int z = 0; z < NW; z++) c += __builtin_popcountll(H_[i][z] & P[z]) + 3 * __builtin_popcountll(H_[i][z] & S[z]);
            if ((int)top.size() < p_.starts || c < top.back().first) {
                top.push_back({c, (int)i}), std::sort(top.begin(), top.end());
                if ((int)top.size() > p_.starts) top.pop_back();
            }
        }
        bool shut = false;
        std::vector<gls::Centre> cur(C_, gls::Centre(U_.n, (int16_t)(D_ * U_.amax/2)));
        for (int q = 0; q < std::max(1, (int)top.size()) && !shut; q++) {
            if (!top.empty()) cur = st_.fam[from_[top[q].second]];
            m_->set_centres(cur);
            int bv = 1 << 30;
            std::vector<gls::Centre> got;
            m_->run(moves, *rng_, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                int v = 0;
                for (int x : un) v += w[x];
                if (v < bv) {
                    bv = v;
                    if (v < p_.wb) got = c;
                }
                return shut = v == 0;
            });
            if (!got.empty() && bv <= p_.most) keep(got);
        }
        stats.hits += shut;
        stats.tsearch += now() - t;
        return shut;
    }
    void keep(const std::vector<gls::Centre>& c) {
        Bits cov;
        for (int v = 0; v < U_.V; v++)
            for (auto& a : c) {
                long s = 0;
                for (int i = 0; i < U_.n; i++) s += ((long)D_ * U_.pt[v][i] - a[i]) * ((long)D_ * U_.pt[v][i] - a[i]);
                if (s <= T_) { cov.set(v); break; }
            }
        st_.cov.push_back(cov), st_.fam.push_back(c), stats.kept++;
        take(st_.cov.size() - 1);
    }
};

}  // namespace gt
