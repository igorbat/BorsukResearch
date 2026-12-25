// Repair of a cover by smallest enclosing balls.
//
// State: C balls of the fixed radius with centres on the grid (1/D) Z^n. A move takes a random uncovered point x and looks at every
// ball j: the points that only j covers, together with x, have a smallest enclosing ball; if its radius is small enough, ball j moves
// there and nothing is lost, otherwise points on the boundary of that ball are given up one by one. The ball with the least loss
// moves, takes further points if there is room for them (ext), and may not move again for a few steps. Single precision is enough:
// a new centre is rounded to the grid and every point is checked again in integers, the engine checks the final cover once more, and
// the certificate is checked by independent programs anyway.
//
// A smallest enclosing ball is found with an active set ("core"): the centre of the smallest ball through the core has barycentric
// coordinates lam; a point with lam < 0 leaves the core, the farthest point outside the ball joins it. The linear system
//   sum_j 2 (p_i - p_0)(p_j - p_0) lam_j = |p_i - p_0|^2
// needs only distances between points; its factorization is extended when a point joins.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

#include "ls.h"

namespace gt {

class Polish {
public:
    static constexpr int MAXN = 16, MAXC = 64;
    typedef std::vector<uint64_t> Set;

    // ids: numbers of the points in the universe, pt: their coordinates, dist: table of the squared distances of the universe (V x V),
    // w: weights (a point of weight w counts w times when it is uncovered)
    Polish(int n, int V, const std::vector<std::vector<int>>& pt, const std::vector<uint8_t>& dist, const std::vector<int>& ids, const std::vector<int>& w,
           int C, int k, bool open, int D, int amax)
        : n_(n), C_(C), D_(D), amax_(amax), N_((int)ids.size()), nw_((N_ + 63) / 64), V_(V), open_(open), k_(k), T_((int)gls::threshold(k, D, open)),
          lim_(k * 0.25f + (open ? -1e-4f : 1e-4f)), dist_(dist), id_(ids), w_(w), f_(N_), s_(N_), b_(N_), g_(N_), bi_(N_ + 1), bq_(N_ + 1),
          far_((size_t)N_ * nw_), known_(N_, 0), one_(nw_), two_(nw_), new_(nw_), cov_(C, Set(nw_)), c_(C, gls::Centre(n, (int16_t)(D * amax / 2))), core_(C) {
        for (int p = 0; p < N_; p++)
            for (int i = 0; i < MAXN; i++) {
                const int x = i < n ? pt[ids[p]][i] : 0;
                f_[p].v[i] = (float)x, s_[p].v[i] = (int16_t)(D * x), b_[p].v[i] = (int8_t)x;
            }
    }
    void set_centres(const std::vector<gls::Centre>& c) {
        for (int j = 0; j < C_; j++) {
            if (j < (int)c.size()) c_[j] = c[j];
            P16 a{};
            for (int i = 0; i < n_; i++) a.v[i] = c_[j][i];
            cover(a, cov_[j]);
            core_[j].clear();
        }
    }
    const std::vector<gls::Centre>& centres() const { return c_; }
    int balls() const { return C_; }
    void set_weights(const std::vector<int>& w) { w_ = w; }
    int ext = 0;  // so many tries to add further points to the ball that moves: the uncovered ones first, then those covered once

    // Up to `moves` moves; offer(centres, uncovered points, by their places in `ids`) is called for every state that is as good as the
    // best one so far and returns true to stop. Returns the number of moves.
    template <class F>
    int run(int moves, gls::Rng& r, F offer) {
        return n_ <= 8 ? go<8>(moves, r, offer) : n_ <= 12 ? go<12>(moves, r, offer) : go<16>(moves, r, offer);
    }

private:
    struct alignas(64) PF { float v[MAXN]; };
    struct alignas(32) P16 { int16_t v[MAXN]; };
    struct alignas(16) P8 { int8_t v[MAXN]; };
    int n_, C_, D_, amax_, N_, nw_, V_;
    bool open_;
    int k_, T_;
    float lim_;  // bound of the squared radius; an open ball cannot have the radius of the bound itself
    const std::vector<uint8_t>& dist_;
    std::vector<int> id_, w_;
    std::vector<PF> f_;        // the points: single precision,
    std::vector<P16> s_;       // in units of the grid,
    std::vector<P8> b_;        // and as bytes
    std::vector<int> g_;       // squared distances of all points from the last centre, in units of the grid
    std::vector<int> bi_, bq_; // the set to be enclosed; that of the best move
    int bm_ = 0, qm_ = 0;
    std::vector<uint64_t> far_;  // points that cannot be in one ball with p, computed when needed
    std::vector<char> known_;
    Set one_, two_, new_;
    std::vector<Set> cov_;
    std::vector<gls::Centre> c_;
    std::vector<std::vector<int>> core_;  // points that determined the last ball
    std::vector<int> un_;

    int d2(int p, int q) const {
        const int8_t *a = b_[p].v, *b = b_[q].v;
        int s = 0;
        for (int i = 0; i < MAXN; i++) {
            const int t = a[i] - b[i];
            s += t * t;
        }
        return s;
    }
    const uint64_t* far(int p) {
        uint64_t* f = &far_[(size_t)p * nw_];
        if (!known_[p]) {
            known_[p] = 1;
            const uint8_t* d = &dist_[(size_t)id_[p] * V_];
            const int most = open_ ? k_ - 1 : k_;
            for (int q = 0; q < N_; q++) f[q >> 6] |= (uint64_t)(d[id_[q]] > most) << (q & 63);
        }
        return f;
    }
    static int apart(const P16& p, const P16& a) {
        int g = 0;
        for (int i = 0; i < MAXN; i++) {
            const int t = p.v[i] - a.v[i];
            g += t * t;
        }
        return g;
    }
    void cover(const P16& a, Set& s) {
        for (int p = 0; p < N_; p++) g_[p] = apart(s_[p], a);
        for (int z = 0; z < nw_; z++) {
            uint64_t b = 0;
            for (int p = 64 * z, e = std::min(N_, p + 64); p < e; p++) b |= (uint64_t)(g_[p] <= T_) << (p & 63);
            s[z] = b;
        }
    }
    template <int L>
    static float dist2(const float* a, const float* b) {
#pragma clang fp reassociate(on) contract(fast)
        float s = 0;
        for (int i = 0; i < L; i++) s += (a[i] - b[i]) * (a[i] - b[i]);
        return s;
    }

    // The core and the factorization of its linear system.
    struct Core {
        int m = 0;  // points
        int p[MAXN + 2];
        float e[MAXN + 1], inv[MAXN + 1], b[MAXN + 1];
        float u[MAXN + 1][MAXN + 1], q[MAXN + 1][MAXN + 1];  // rows k < column t; q = u / diagonal
    };
    bool append(Core& s, int x) const {  // false: x is affinely dependent on the core
        if (!s.m) return s.p[0] = x, s.m = 1, true;
        const int t = s.m - 1;
        const float et = (float)d2(s.p[0], x);
        float v[MAXN + 1], d = 2 * et, b = et;
        for (int i = 0; i < t; i++) v[i] = s.e[i] + et - (float)d2(s.p[i + 1], x);
        for (int k = 0; k < t; k++) {
            const float a = v[k], h = a * s.inv[k];
            for (int i = k + 1; i < t; i++) v[i] -= s.q[k][i] * a;
            d -= a * h, b -= h * s.b[k];
            s.u[k][t] = a, s.q[k][t] = h;
        }
        if (d < 1e-3f) return false;
        s.e[t] = et, s.inv[t] = 1 / d, s.b[t] = b;
        s.p[s.m++] = x;
        return true;
    }
    void erase(Core& s, int i) const {
        int rest[MAXN + 2], c = 0;
        for (int j = i + 1; j < s.m; j++) rest[c++] = s.p[j];
        s.m = i;
        for (int j = 0; j < c; j++) append(s, rest[j]);
    }
    void force(Core& s, int x) const {  // the oldest points go until x is independent
        while (!append(s, x)) erase(s, 0);
    }
    static void solve(const Core& s, float* lam) {
        float l0 = 1;
        for (int i = s.m - 2; i >= 0; i--) {
            float v = s.b[i];
            for (int j = i + 1; j < s.m - 1; j++) v -= s.u[i][j] * lam[j + 1];
            lam[i + 1] = v *= s.inv[i];
            l0 -= v;
        }
        lam[0] = l0;
    }

    // Smallest enclosing ball of the set bi_[0..bm_-1]; s: points of it that nearly determine the ball, updated. Stops as soon as the
    // squared radius is above the bound: the ball of the set is at least as large. lam: weights of the core.
    template <int L>
    float ball(Core& s, float* c, float* lam) const {
        for (int it = 0; it < 80; it++) {
            while (true) {  // the core with nonnegative weights
                solve(s, lam);
                int neg = -1;
                float least = -1e-5f;
                for (int i = 0; i < s.m; i++) if (lam[i] < least) least = lam[i], neg = i;
                if (neg < 0) break;
                erase(s, neg);
            }
            for (int i = 0; i < L; i++) c[i] = lam[0] * f_[s.p[0]].v[i];
            for (int j = 1; j < s.m; j++) {
                const float *x = f_[s.p[j]].v, a = lam[j];
                for (int i = 0; i < L; i++) c[i] += a * x[i];
            }
            const float r2 = dist2<L>(f_[s.p[0]].v, c);
            if (r2 > lim_) return r2;
            float fd = r2 + 1e-4f;
            int far = -1;
            for (int q = 0; q < bm_; q++) {
                const float d = dist2<L>(f_[bi_[q]].v, c);
                if (d > fd) fd = d, far = bi_[q];
            }
            if (far < 0) return r2;
            if (s.m == n_ + 1) {  // drop the point of least weight
                int at = 0;
                for (int i = 1; i < s.m; i++) if (lam[i] < lam[at]) at = i;
                erase(s, at);
            }
            force(s, far);
        }
        return 1e9;  // did not converge
    }

    // Centre on the grid near c whose ball contains the whole set, checked in integers.
    bool round(const float* c, P16& a) const {
        a = P16{};
        for (int i = 0; i < n_; i++) a.v[i] = (int16_t)std::min(std::max((int)std::lround(c[i] * D_), 0), D_ * amax_);
        int cur = 0;
        for (int q = 0; q < bm_; q++) cur = std::max(cur, apart(s_[bi_[q]], a));
        for (int pass = 0; pass < 4 && cur > T_; pass++) {
            bool ch = false;
            for (int i = 0; i < n_ && cur > T_; i++)
                for (int s = -1; s <= 1; s += 2) {
                    if (a.v[i] + s < 0 || a.v[i] + s > D_ * amax_) continue;
                    a.v[i] = (int16_t)(a.v[i] + s);
                    int v = 0;
                    for (int q = 0; q < bm_ && v < cur; q++) v = std::max(v, apart(s_[bi_[q]], a));
                    if (v < cur) {
                        cur = v, ch = true;
                        break;
                    }
                    a.v[i] = (int16_t)(a.v[i] - s);
                }
            if (!ch) break;
        }
        return cur <= T_;
    }

    struct Ball {  // a possible move
        P16 a;
        float c[MAXN], r2;
        int core[MAXN + 2], m;
    };
    void keep(const Core& s, const P16& a, const float* c, float r2, Ball& o) const {
        o.a = a, o.r2 = r2, o.m = s.m;
        std::copy(c, c + MAXN, o.c), std::copy(s.p, s.p + s.m, o.core);
    }

    // Makes the set smaller until it fits into a ball that contains x. Returns the lost weight, -1 if it is above `limit`.
    template <int L>
    long fit(int x, long limit, Core& s, Ball& o) {
        long loss = 0;
        float c[MAXN] = {}, lam[MAXN + 2];
        P16 a;
        while (true) {
            const float r2 = ball<L>(s, c, lam);
            if (r2 < lim_ && round(c, a)) return keep(s, a, c, r2, o), loss;
            // give up the point of the core with the largest influence on the radius
            int at = -1;
            float top = -1;
            for (int i = 0; i < s.m; i++)
                if (s.p[i] != x && lam[i] > top * (float)w_[s.p[i]]) top = lam[i] / (float)w_[s.p[i]], at = i;
            if (at < 0) return -1;
            const int p = s.p[at];
            loss += w_[p];
            if (loss > limit) return -1;
            int q = 0;
            while (bi_[q] != p) q++;
            bi_[q] = bi_[--bm_];
            erase(s, at);
        }
    }

    // Tries to add points to the set of the ball o: uncovered points, then points that only one other ball covers.
    template <int L>
    void extend(Ball& o, const Set& old, gls::Rng& r) {
        cover(o.a, new_);  // g_: distances of all points
        int key[MAXC], pt[MAXC], m = 0;
        const int cap = std::min(ext, MAXC);
        auto put = [&](int v, int p) {
            if (m == cap && v >= key[m - 1]) return;
            int i = m < cap ? m++ : m - 1;
            for (; i > 0 && key[i - 1] > v; i--) key[i] = key[i - 1], pt[i] = pt[i - 1];
            key[i] = v, pt[i] = p;
        };
        for (int p : un_) if (g_[p] > T_) put(g_[p] - (1 << 28), p);
        const int most = T_ + T_ / 3;
        const uint32_t jitter = (uint32_t)(T_ / 8 + 1);
        for (int z = 0; z < nw_; z++)
            for (uint64_t b = one_[z] & ~two_[z] & ~old[z] & ~new_[z]; b; b &= b - 1) {
                const int p = z * 64 + __builtin_ctzll(b);
                if (g_[p] < most) put(g_[p] + (int)r.below(jitter), p);
            }
        if (!m) return;
        bm_ = qm_;
        std::copy(bq_.begin(), bq_.begin() + qm_, bi_.begin());
        Core s;
        for (int i = 0; i < o.m; i++) append(s, o.core[i]);
        for (int q = 0; q < m; q++) {
            const int p = pt[q];
            if (apart(s_[p], o.a) <= T_) continue;
            // the ball of the set has centre c and radius r, p is at distance d > r: the ball of both has a radius >= (d^2 + r^2) / 2d
            const float d = dist2<L>(f_[p].v, o.c);
            if (d > o.r2 && (d + o.r2) * (d + o.r2) > 4 * d * lim_) continue;
            float c[MAXN] = {}, lam[MAXN + 2];
            P16 a;
            if (s.m == n_ + 1) {
                solve(s, lam);
                int at = 0;
                for (int i = 1; i < s.m; i++) if (lam[i] < lam[at]) at = i;
                erase(s, at);
            }
            force(s, p);
            bi_[bm_++] = p;
            const float r2 = ball<L>(s, c, lam);
            if (r2 < lim_ && round(c, a)) {
                keep(s, a, c, r2, o);
            } else {
                bm_--;
                s.m = 0;
                for (int i = 0; i < o.m; i++) append(s, o.core[i]);
            }
        }
    }

    template <int L, class F>
    int go(int moves, gls::Rng& r, F& offer) {
        int tabu[MAXC] = {};
        uint64_t order[MAXC];
        long best = -1;
        Ball b, t;
        Core s;
        for (int it = 1;; it++) {
            std::fill(one_.begin(), one_.end(), 0), std::fill(two_.begin(), two_.end(), 0);
            for (int j = 0; j < C_; j++)
                for (int z = 0; z < nw_; z++) two_[z] |= one_[z] & cov_[j][z], one_[z] |= cov_[j][z];
            un_.clear();
            long u = 0;
            for (int z = 0; z < nw_; z++) {
                const uint64_t all = z + 1 < nw_ || !(N_ & 63) ? ~0ull : (1ull << (N_ & 63)) - 1;
                for (uint64_t q = all & ~one_[z]; q; q &= q - 1) un_.push_back(z * 64 + __builtin_ctzll(q)), u += w_[un_.back()];
            }
            if (best < 0 || u <= best) {
                const bool better = u < best;
                best = u;
                if ((it > 1 || better || u == 0) && offer(c_, un_)) return it - 1;
            }
            if (!u || it > moves) return it - 1;
            // heavy points first
            int x = un_[r.below((uint32_t)un_.size())];
            for (int q = 0; q < 3 && w_[x] == 1; q++) x = un_[r.below((uint32_t)un_.size())];
            const uint64_t* fx = far(x);
            int m = 0;
            for (int j = 0; j < C_; j++) {
                if (tabu[j] > it) continue;
                uint64_t lost = 0;  // a ball that contains x cannot contain the points too far from x
                for (int z = 0; z < nw_; z++)
                    for (uint64_t q = cov_[j][z] & ~two_[z] & fx[z]; q; q &= q - 1) lost += (uint64_t)w_[z * 64 + __builtin_ctzll(q)];
                const uint64_t key = lost << 32 | (uint64_t)r.below(1 << 20) << 8 | (uint64_t)j;
                int i = m++;
                for (; i > 0 && order[i - 1] > key; i--) order[i] = order[i - 1];
                order[i] = key;
            }
            int bj = -1;
            long bl = 1l << 40;
            for (int i = 0; i < m; i++) {
                const long lost = (long)(order[i] >> 32);
                if (lost >= bl) break;
                const int j = (int)(order[i] & 255);
                bm_ = 0;  // the points that only ball j contains, without those too far from x, and x
                for (int z = 0; z < nw_; z++)
                    for (uint64_t q = cov_[j][z] & ~two_[z] & ~fx[z]; q; q &= q - 1) bi_[bm_++] = z * 64 + __builtin_ctzll(q);
                bi_[bm_++] = x;
                s.m = 0;
                for (int p : core_[j]) if (p != x && (cov_[j][p >> 6] & ~two_[p >> 6] & ~fx[p >> 6]) >> (p & 63) & 1 && s.m < n_) append(s, p);
                force(s, x);
                const long loss = fit<L>(x, bl - lost - 1, s, t);
                if (loss < 0) continue;
                bl = loss + lost, bj = j, b = t;
                qm_ = bm_;
                std::copy(bi_.begin(), bi_.begin() + bm_, bq_.begin());
                if (!bl) break;
            }
            if (bj < 0) {
                std::fill(tabu, tabu + C_, 0);
                continue;
            }
            if (ext > 0) extend<L>(b, cov_[bj], r);
            for (int i = 0; i < n_; i++) c_[bj][i] = b.a.v[i];
            core_[bj].assign(b.core, b.core + b.m);
            cover(b.a, cov_[bj]);
            tabu[bj] = it + 2 + (int)r.below(4);
        }
    }
};

}  // namespace gt
