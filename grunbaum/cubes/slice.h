// Local search for a cover by C balls of a dictionary, without any preparation for the set to be covered.
//
// For every point there is a bit column: the balls that contain it. How many points of a set each of the N balls contains is the sum of the
// columns of these points; the sums are formed for 64 balls per machine word (carry-save adders, the numbers are kept as bit slices). One move:
// a random uncovered point x, and among all balls that contain x and all balls of the cover that are not tabu the exchange that leaves the
// fewest points (or the least weight).
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <vector>

namespace gt {

struct Columns {
    int N = 0, NB = 0;  // balls, words per column (even)
    std::vector<uint64_t> w;
    const uint64_t* col(int v) const { return &w[(size_t)v * NB]; }
    void reserve(int V, int balls) {
        N = balls, NB = (balls + 127) / 128 * 2;
        w.assign((size_t)V * NB, 0);
    }
    void put(int i, const Bits& cov) {
        cov.each([&](int v) { w[(size_t)v * NB + (i >> 6)] |= 1ull << (i & 63); });
    }
    void take(int i, const Bits& cov) {
        cov.each([&](int v) { w[(size_t)v * NB + (i >> 6)] &= ~(1ull << (i & 63)); });
    }
};

// Bit-sliced counters for the NB * 64 balls of a set of columns.
struct Slices {
    static constexpr int L = 14;  // at least 3
    int NB = 0, top = 0;  // slices in use
    std::vector<uint64_t> s;
    void size(int nb) { if (nb != NB) NB = nb, s.assign((size_t)L * nb, 0); top = 0; }
    uint64_t* at(int l) { return &s[(size_t)l * NB]; }
    const uint64_t* at(int l) const { return &s[(size_t)l * NB]; }

    // sum of the columns c[0..m-1] and d[0..m-1] (the second part of the same balls' list, n2 words; may be missing)
    void count(const uint64_t* const* c, int n1, const uint64_t* const* d, int n2, int m) {
        top = 1;
        while (top < L && (1 << top) <= m) top++;
        for (int l = 0; l < top; l++) std::fill(at(l), at(l) + NB, 0);
        part(c, m, 0, n1);
        if (n2) part(d, m, n1, n2);
    }
    void part(const uint64_t* const* c, int m, int z0, int nb) {
        int i = 0;
        uint64_t* __restrict s0 = at(0) + z0;
        uint64_t* __restrict s1 = at(1) + z0;
        uint64_t* __restrict s2 = at(2) + z0;
        carry_.resize(NB);
        uint64_t* __restrict out = carry_.data();
        for (; i + 8 <= m; i += 8) {
            const uint64_t *a = c[i], *b = c[i + 1], *d = c[i + 2], *e = c[i + 3], *f = c[i + 4], *g = c[i + 5], *h = c[i + 6], *k = c[i + 7];
            for (int z = 0; z < nb; z++) {
                uint64_t x = s0[z], y = s1[z], v = s2[z];
                uint64_t u = x ^ a[z], t1 = (x & a[z]) | (u & b[z]);
                x = u ^ b[z];
                u = x ^ d[z];
                uint64_t t2 = (x & d[z]) | (u & e[z]);
                x = u ^ e[z];
                u = y ^ t1;
                uint64_t f1 = (y & t1) | (u & t2);
                y = u ^ t2;
                u = x ^ f[z], t1 = (x & f[z]) | (u & g[z]);
                x = u ^ g[z];
                u = x ^ h[z], t2 = (x & h[z]) | (u & k[z]);
                x = u ^ k[z];
                u = y ^ t1;
                uint64_t f2 = (y & t1) | (u & t2);
                y = u ^ t2;
                u = v ^ f1;
                out[z] = (v & f1) | (u & f2);
                v = u ^ f2;
                s0[z] = x, s1[z] = y, s2[z] = v;
            }
            ripple(3, z0, nb);
        }
        for (; i < m; i++) std::copy(c[i], c[i] + nb, out), ripple(0, z0, nb);
    }
    void ripple(int l, int z0, int nb) {
        uint64_t* __restrict out = carry_.data();
        for (; l < top; l++) {
            uint64_t* __restrict q = at(l) + z0;
            uint64_t any = 0;
            for (int z = 0; z < nb; z++) {
                const uint64_t r = q[z] & out[z];
                q[z] ^= out[z], out[z] = r, any |= r;
            }
            if (!any) break;
        }
    }
    void twice() {
        for (int l = std::min(top, L - 1); l > 0; l--) std::copy(at(l - 1), at(l - 1) + NB, at(l));
        std::fill(at(0), at(0) + NB, 0);
        top = std::min(L, top + 1);
    }
    void horner(const Slices& o) { twice(), add(o); }  // 2 * this + o
    void add(const Slices& o) {
        const int t = std::min(L, std::max(top, o.top) + 1);
        for (int l = top; l < t; l++) std::fill(at(l), at(l) + NB, 0);
        carry_.assign(NB, 0);
        uint64_t* __restrict k = carry_.data();
        for (int l = 0; l < t; l++) {
            uint64_t* __restrict q = at(l);
            if (l < o.top) {
                const uint64_t* __restrict p = o.at(l);
                for (int z = 0; z < NB; z++) {
                    const uint64_t u = q[z] ^ p[z], r = (q[z] & p[z]) | (u & k[z]);
                    q[z] = u ^ k[z], k[z] = r;
                }
            } else {
                for (int z = 0; z < NB; z++) {
                    const uint64_t r = q[z] & k[z];
                    q[z] ^= k[z], k[z] = r;
                }
            }
        }
        top = t;
    }
    // The largest sum a + b over the balls of the mask; out: the balls that reach it.
    static int best(const Slices& a, const Slices& b, const uint64_t* mask, uint64_t* __restrict out, std::vector<uint64_t>& tmp) {
        const int nb = a.NB, t = std::min(L, std::max(a.top, b.top) + 1);
        tmp.resize((size_t)(t + 2) * nb);
        uint64_t* __restrict k = &tmp[(size_t)t * nb];
        uint64_t* __restrict m = &tmp[(size_t)(t + 1) * nb];
        std::fill(k, k + nb, 0);
        for (int l = 0; l < t; l++) {
            uint64_t* __restrict q = &tmp[(size_t)l * nb];
            const uint64_t *x = l < a.top ? a.at(l) : nullptr, *y = l < b.top ? b.at(l) : nullptr;
            if (x && y)
                for (int z = 0; z < nb; z++) {
                    const uint64_t u = x[z] ^ y[z];
                    q[z] = u ^ k[z], k[z] = (x[z] & y[z]) | (u & k[z]);
                }
            else if (x || y) {
                const uint64_t* p = x ? x : y;
                for (int z = 0; z < nb; z++) q[z] = p[z] ^ k[z], k[z] &= p[z];
            } else {
                for (int z = 0; z < nb; z++) q[z] = k[z], k[z] = 0;
            }
        }
        std::copy(mask, mask + nb, out);
        int v = 0;
        for (int l = t - 1; l >= 0; l--) {
            const uint64_t* q = &tmp[(size_t)l * nb];
            uint64_t any = 0;
            for (int z = 0; z < nb; z++) m[z] = out[z] & q[z], any |= m[z];
            if (any) v |= 1 << l, std::copy(m, m + nb, out);
        }
        return v;
    }

private:
    std::vector<uint64_t> carry_;
};

// The balls: those of the dictionary (columns `base`, traces cov) and, after them, others (columns `more`, traces extra); the columns of the
// second kind may be missing.
struct Slice {
    const Columns& base;
    const std::vector<Bits>& cov;
    const Columns* more;
    const std::vector<Bits>* extra;
    const int C, N0, NB;
    Bits A;
    std::vector<Bits> level;   // level[b]: the points whose weight has the bit b; empty: all weights are 1
    std::vector<uint64_t> allowed;  // mask of the balls in use; empty: all

    Slice(const Columns& b, const std::vector<Bits>& c, const Columns* m, const std::vector<Bits>* e, const Bits& a, int balls)
        : base(b), cov(c), more(m), extra(e), C(balls), N0(b.NB * 64), NB(b.NB + (m ? m->NB : 0)), A(a) {}

    const Bits& trace(int i) const { return i < N0 ? cov[i] : (*extra)[i - N0]; }
    // here the second kind begins at N0, a multiple of 128; outside its numbers follow those of the dictionary
    std::vector<int> numbers(const std::vector<int>& ball) const {
        std::vector<int> o(ball);
        for (int& i : o) if (i >= N0) i += (int)cov.size() - N0;
        return o;
    }

    void set_weights(const std::vector<int>& w) {  // by point
        level.clear();
        A.each([&](int v) {
            for (int b = 0; w[v] >> b; b++) {
                if ((int)level.size() <= b) level.resize(b + 1);
                if (w[v] >> b & 1) level[b].set(v);
            }
        });
    }
    long uncovered_weight(const Bits& u) const {
        if (level.empty()) return u.count();
        long s = 0;
        for (size_t b = 0; b < level.size(); b++) s += (long)u.count_and(level[b]) << b;
        return s;
    }
    // counters of the points of Q for all balls
    void sums(const Bits& Q, Slices& s) {
        s.size(NB);
        if (level.empty()) return gather(Q, s);
        gather(Q & level.back(), s);
        for (int b = (int)level.size() - 2; b >= 0; b--) {
            const Bits q = Q & level[b];
            if (q.none()) s.twice();
            else part_.size(NB), gather(q, part_), s.horner(part_);
        }
    }
    void gather(const Bits& Q, Slices& s) {
        ptr_.clear(), ptr2_.clear();
        Q.each([&](int v) { ptr_.push_back(base.col(v)); });
        if (more) Q.each([&](int v) { ptr2_.push_back(more->col(v)); });
        s.count(ptr_.data(), base.NB, ptr2_.data(), more ? more->NB : 0, (int)ptr_.size());
    }
    void column(int v, std::vector<uint64_t>& o) const {
        o.resize(NB);
        std::copy(base.col(v), base.col(v) + base.NB, o.begin());
        if (more) std::copy(more->col(v), more->col(v) + more->NB, o.begin() + base.NB);
        if (!allowed.empty()) for (int z = 0; z < NB; z++) o[z] &= allowed[z];
    }
    static int pick(const uint64_t* m, int nb, gls::Rng& r) {
        int c = 0;
        for (int z = 0; z < nb; z++) c += __builtin_popcountll(m[z]);
        if (!c) return -1;
        int k = (int)r.below(c);
        for (int z = 0; z < nb; z++) {
            const int q = __builtin_popcountll(m[z]);
            if (k < q) {
                uint64_t w = m[z];
                while (k--) w &= w - 1;
                return z * 64 + __builtin_ctzll(w);
            }
            k -= q;
        }
        return -1;
    }

    // A randomized greedy cover: each ball is the best one among those that contain a random uncovered point.
    void greedy(std::vector<int>& cur, gls::Rng& r) {
        Bits un = A;
        cur.assign(C, 0);
        zero_.size(NB), zero_.top = 1;
        std::fill(zero_.at(0), zero_.at(0) + NB, 0);
        out_.resize(NB);
        for (int j = 0; j < C; j++) {
            if (un.none()) {
                cur[j] = j ? cur[0] : 0;
                continue;
            }
            const int x = random_point(un, r);
            column(x, mask_);
            sums(un, un_);
            Slices::best(un_, zero_, mask_.data(), out_.data(), tmp_);
            const int i = pick(out_.data(), NB, r);
            cur[j] = i < 0 ? 0 : i;
            un = un.minus(trace(cur[j]));
        }
    }
    // Some balls of cur are replaced: q random ones, each by one of the best balls that contain a random uncovered point.
    void shake(std::vector<int>& cur, int q, gls::Rng& r) {
        for (int a = 0; a < q; a++) std::swap(cur[a], cur[a + r.below(C - a)]);
        Bits un = A;
        for (int j = q; j < C; j++) un = un.minus(trace(cur[j]));
        zero_.size(NB), zero_.top = 1;
        std::fill(zero_.at(0), zero_.at(0) + NB, 0);
        out_.resize(NB);
        for (int j = 0; j < q && !un.none(); j++) {
            column(random_point(un, r), mask_);
            sums(un, un_);
            Slices::best(un_, zero_, mask_.data(), out_.data(), tmp_);
            const int i = pick(out_.data(), NB, r);
            if (i >= 0) cur[j] = i;
            un = un.minus(trace(cur[j]));
        }
    }
    static int random_point(const Bits& u, gls::Rng& r) {
        int k = (int)r.below(u.count());
        for (int z = 0; z < Bits::NW; z++) {
            const int c = __builtin_popcountll(u.w[z]);
            if (k < c) {
                uint64_t w = u.w[z];
                while (k--) w &= w - 1;
                return z * 64 + __builtin_ctzll(w);
            }
            k -= c;
        }
        return -1;
    }

    // From the cover cur: exchanges until `idle` moves in a row bring no new best state, `moves` moves are made or stop() is true.
    // offer(balls, uncovered points, weight) is called for every state that is as good as the best one so far, and returns true to stop.
    template <class F, class G>
    long search(std::vector<int> cur, long moves, long idle, gls::Rng& r, F offer, G stop) {
        std::vector<long> tabu(C, 0);
        std::vector<Bits> crit(C);
        crit_.resize(C);
        out_.resize(NB), pick_.resize(NB);
        long best = 1l << 40, since = 0, used = 0;
        for (long it = 1; used < moves && since < idle; it++, since++, used++) {
            Bits one, two;
            for (int j = 0; j < C; j++) {
                const Bits t = trace(cur[j]) & A;
                two = two | (one & t), one = one | t;
            }
            const Bits un = A.minus(one);
            const long u = uncovered_weight(un);
            if (u < best) since = 0;
            if (u <= best) {
                best = u;
                if (offer(cur, un, u)) return used;
            }
            if (un.none() || stop()) return used;
            column(random_point(un, r), mask_);
            sums(un, un_);
            long bv = -(1l << 40);
            int bj = -1, ties = 0;
            for (int j = 0; j < C; j++) {
                if (tabu[j] > it) continue;
                crit[j] = (trace(cur[j]) & one).minus(two);
                sums(crit[j], crit_[j]);
                const long v = Slices::best(un_, crit_[j], mask_.data(), out_.data(), tmp_) - uncovered_weight(crit[j]);
                if (v > bv) bv = v, bj = j, ties = 1, std::swap(out_, pick_);
                else if (v == bv && r.below(++ties) == 0) bj = j, std::swap(out_, pick_);
            }
            if (bj < 0) continue;
            const int i = pick(pick_.data(), NB, r);
            if (i < 0) break;
            cur[bj] = i;
            tabu[bj] = it + 2 + r.below(4);
        }
        return used;
    }

private:
    Slices un_, part_, zero_;
    std::vector<Slices> crit_;
    std::vector<uint64_t> mask_, out_, pick_, tmp_;
    std::vector<const uint64_t*> ptr_, ptr2_;
};

// A pool of balls found by other searches, as a second set of columns.
struct Extra {
    Columns col;
    std::vector<Bits> cov;
    std::vector<gls::Centre> cen;
    size_t next = 0;
    int most;
    Extra(int V, int m) : most(m) { col.reserve(V, m); }
    int put(const gls::Centre& c, const Bits& b) {  // the place of the ball
        for (size_t i = 0; i < cov.size(); i++) if (cov[i].count_minus(b) == 0 && b.count_minus(cov[i]) == 0) return (int)i;
        size_t at = cov.size();
        if ((int)at < most) cov.push_back(b), cen.push_back(c);
        else at = next, next = (next + 1) % cov.size(), col.take((int)at, cov[at]), cov[at] = b, cen[at] = c;
        col.put((int)at, b);
        return (int)at;
    }
};

}  // namespace gt
