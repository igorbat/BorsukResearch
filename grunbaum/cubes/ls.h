// Local search for covers by balls with centres on the grid (1/D) Z^n.
//
// A point x (integer vector) is covered by the ball with centre a/D iff sum_i (D x_i - a_i)^2 <= T, where T is the
// largest integer allowed: closed balls of squared radius k/4: T = floor(k D^2 / 4); open balls: the largest integer
// < k D^2 / 4. Everything is integer arithmetic, so a set of centres found here is an exact certificate.
//
// Simulated annealing over the C centres. Energy: sum over the points of w(x) * pen(excess(x)), where excess(x) =
// max(0, min_j d_j(x) - T) and pen(e) = [e > 0] * (ALPHA + e / SCALE). One evaluation of a one-coordinate move costs
// O(N / 8) NEON instructions.
#pragma once

#include <arm_neon.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace gls {

struct Rng {  // xorshift128+
    uint64_t s[2];
    explicit Rng(uint64_t seed = 1) {
        uint64_t z = seed * 0x9E3779B97F4A7C15ull + 0x1234567;
        for (auto& v : s) {
            z += 0x9E3779B97F4A7C15ull;
            uint64_t t = z;
            t = (t ^ (t >> 30)) * 0xBF58476D1CE4E5B9ull;
            t = (t ^ (t >> 27)) * 0x94D049BB133111EBull;
            v = t ^ (t >> 31);
        }
    }
    uint64_t next() {
        uint64_t a = s[0], b = s[1];
        s[0] = b;
        a ^= a << 23;
        s[1] = a ^ b ^ (a >> 17) ^ (b >> 26);
        return s[1] + b;
    }
    uint32_t below(uint32_t m) { return (uint32_t)(((next() >> 32) * (uint64_t)m) >> 32); }
    float unit() { return (float)((next() >> 40) * (1.0 / 16777216.0)); }
};

// Largest admissible integer value of sum (D x_i - a_i)^2 for squared radius k/4.
inline int threshold(int k, int D, bool open) {
    long num = (long)k * D * D;  // compare 4 * s with num
    return open ? (int)((num - 1) / 4) : (int)(num / 4);
}

using Centre = std::vector<int16_t>;

class Search {
   public:
    static constexpr int MAXN = 16;
    // pts: integer points with coordinates 0..amax (amax = 1 for the Boolean cube, 2 for {-1,0,1} shifted by +1)
    Search(int n, const std::vector<std::vector<int>>& pts, int C, int k, bool open, int D, int amax = 1)
        : n_(n), C_(C), D_(D), amax_(amax), T_(threshold(k, D, open)), M_((int)pts.size()) {
        N_ = (M_ + 7) / 8 * 8;
        coord_.assign((size_t)n * N_, 0);
        for (int x = 0; x < M_; x++)
            for (int i = 0; i < n; i++) coord_[(size_t)i * N_ + x] = (uint16_t)pts[x][i];
        w_.assign(N_, 0);
        for (int x = 0; x < M_; x++) w_[x] = 1;
        d_.assign((size_t)C * N_, 0);
        m1_.assign(N_, 0);
        m2_.assign(N_, 0);
        arg_.assign(N_, 0);
        tmp_.assign(N_, 0);
        a_.assign(C, Centre(n, 0));
        best_ = a_;
        if ((long)n * D * D * amax * amax > 65535) {
            std::fprintf(stderr, "gls: grid too fine for uint16\n");
            std::exit(2);
        }
    }

    int npoints() const { return M_; }
    void set_weight(int x, int w) { w_[x] = (uint16_t)w; }  // 0: the point need not be covered
    int weight(int x) const { return w_[x]; }

    void random_start(Rng& r) {
        for (auto& c : a_)
            for (auto& v : c) v = (int16_t)(r.below(2) ? D_ * amax_ / 2 : (int)r.below(D_ * amax_ + 1));
        rebuild();
    }
    // Centres near random points of positive weight.
    void seeded_start(Rng& r) {
        std::vector<int> act;
        for (int x = 0; x < M_; x++)
            if (w_[x]) act.push_back(x);
        for (auto& c : a_) {
            if (act.empty()) break;
            int x = act[r.below(act.size())];
            for (int i = 0; i < n_; i++) {
                int t = coord_[(size_t)i * N_ + x] * D_;
                int u = (int)r.below(D_ * amax_ + 1);
                c[i] = (int16_t)(t + (u - t) / 3);
            }
        }
        rebuild();
    }
    void set_centres(const std::vector<Centre>& c) {
        a_ = c;
        a_.resize(C_, Centre(n_, (int16_t)(D_ / 2)));
        rebuild();
    }
    const std::vector<Centre>& centres() const { return a_; }
    const std::vector<Centre>& best_centres() const { return best_; }
    long best_uncovered() const { return best_unc_; }

    // Weighted number of uncovered points for the current state.
    long uncovered_weight() const {
        long s = 0;
        for (int x = 0; x < M_; x++)
            if (m1_[x] > T_) s += w_[x];
        return s;
    }

    // Annealing: `steps` proposals, temperature from t0 to t1 geometrically. Returns true if everything of positive
    // weight is covered. best_centres() = state with the least uncovered weight seen.
    bool anneal(Rng& r, long steps, float t0, float t1) {
        energy_ = total_energy();
        best_unc_ = uncovered_weight();
        best_ = a_;
        if (best_unc_ == 0) return true;
        const float decay = std::pow(t1 / t0, 1.0f / (float)std::max(1L, steps / 256));
        float t = t0;
        for (long s = 0; s < steps; s++) {
            if ((s & 255) == 255) t *= decay;
            if ((int)r.below(16) >= pull16) {  // one coordinate
                int j = r.below(C_), i = r.below(n_);
                int cur = a_[j][i], nv;
                int q = (int)r.below(16);
                if (q >= jump16 + unif16) {
                    int st = 1 + (int)r.below(maxstep);
                    nv = r.below(2) ? cur + st : cur - st;
                } else if (q < jump16) {
                    nv = (int)r.below(2 * amax_ + 1) * D_ / 2;
                } else {
                    nv = (int)r.below(D_ * amax_ + 1);
                }
                nv = std::min(std::max(nv, 0), D_ * amax_);
                if (nv == cur) continue;
                float e = eval_coord(j, i, nv);
                if (accept(e, t, r)) {
                    a_[j][i] = (int16_t)nv;
                    commit(j, e);
                    if (note_best()) return true;
                }
            } else {  // pull a ball towards an uncovered point
                int x = random_uncovered(r);
                if (x < 0) continue;
                int j = r.below(C_);
                Centre c = a_[j];
                int num = 1 + (int)r.below(4);  // step 1/8 .. 1/2
                for (int i = 0; i < n_; i++) {
                    int tx = coord_[(size_t)i * N_ + x] * D_;
                    c[i] = (int16_t)(c[i] + (tx - c[i]) * num / 8);
                }
                float e = eval_full(j, c);
                if (accept(e, t, r)) {
                    a_[j] = c;
                    commit(j, e);
                    if (note_best()) return true;
                }
            }
        }
        return false;
    }

    // Iterated local search from the current centres: move one ball next to an uncovered point (or just reheat), anneal
    // briefly at a low temperature, keep the result if it is not worse. best_centres() = best state seen.
    bool ils(Rng& r, int rounds, long steps, float t0, float t1, int swap_pct = 70) {
        std::vector<Centre> cur = a_, top = a_;
        long cu = uncovered_weight(), tu = cu;
        for (int q = 0; q < rounds && tu > 0; q++) {
            if (q) set_centres(cur);
            if ((int)r.below(100) < swap_pct) swap_move(r);
            anneal(r, steps, t0, t1);
            if (best_unc_ <= cu) cu = best_unc_, cur = best_;
            if (best_unc_ < tu) tu = best_unc_, top = best_;
        }
        best_ = top;
        best_unc_ = tu;
        return tu == 0;
    }

    // Move one ball (usually the least useful one) next to a random uncovered point.
    void swap_move(Rng& r) {
        const int x = random_uncovered(r);
        if (x < 0) return;
        const int j = r.below(3) ? least_useful(r) : (int)r.below(C_);
        Centre c = a_[j];
        const int num = (int)r.below(5);
        for (int i = 0; i < n_; i++) {
            int tx = coord_[(size_t)i * N_ + x] * D_, mid = D_ * amax_ / 2;
            c[i] = (int16_t)(tx + (mid - tx) * (num + (int)r.below(4)) / 7);
        }
        a_[j] = c;
        rebuild();
    }

    // Ball with the least weight of points that only it covers (random tie-breaking).
    int least_useful(Rng& r) const {
        std::vector<long> priv(C_, 0);
        for (int x = 0; x < M_; x++)
            if (m1_[x] <= T_ && m2_[x] > T_) priv[arg_[x]] += w_[x];
        int b = 0, ties = 0;
        for (int j = 0; j < C_; j++) {
            if (priv[j] < priv[b]) b = j, ties = 1;
            else if (priv[j] == priv[b] && r.below(++ties) == 0) b = j;
        }
        return b;
    }

    // Exact re-check from scratch: which points does the family of centres leave uncovered?
    std::vector<int> uncovered(const std::vector<Centre>& c) const {
        std::vector<int> out;
        for (int x = 0; x < M_; x++) {
            bool cov = false;
            for (const auto& a : c) {
                long s = 0;
                for (int i = 0; i < n_; i++) {
                    long t = (long)D_ * coord_[(size_t)i * N_ + x] - a[i];
                    s += t * t;
                }
                if (s <= T_) {
                    cov = true;
                    break;
                }
            }
            if (!cov) out.push_back(x);
        }
        return out;
    }

    int pull16 = 3;    // share (of 16) of the moves that pull a ball towards an uncovered point
    int maxstep = 6;   // largest step of a one-coordinate move
    int jump16 = 0;    // share (of 16) of the one-coordinate moves that jump to 0, 1/2 or 1
    int unif16 = 0;    // share of those that jump to a uniform value
    float alpha = 0.05f;  // cost of an uncovered point beyond its excess (in units of squared length)

   private:
    int n_, C_, D_, amax_, T_, M_, N_;
    std::vector<uint16_t> coord_, w_, d_, m1_, m2_, arg_, tmp_;
    std::vector<Centre> a_, best_;
    long best_unc_ = 0;
    float energy_ = 0;

    bool accept(float e, float t, Rng& r) { return e <= energy_ || r.unit() < std::exp((energy_ - e) / t); }

    bool note_best() {
        long u = uncovered_weight_fast();
        if (u < best_unc_) {
            best_unc_ = u;
            best_ = a_;
        }
        return u == 0;
    }

    long uncovered_weight_fast() const {
        uint32x4_t acc = vdupq_n_u32(0);
        const uint16x8_t T = vdupq_n_u16((uint16_t)T_);
        for (int x = 0; x < N_; x += 8) {
            uint16x8_t u = vcgtq_u16(vld1q_u16(&m1_[x]), T);
            acc = vpadalq_u16(acc, vandq_u16(u, vld1q_u16(&w_[x])));
        }
        return vaddvq_u32(acc);
    }

    // Energy with the distances of ball j replaced by nd (already in tmp_).
    float energy_with(int j) const {
        const uint16x8_t T = vdupq_n_u16((uint16_t)T_), J = vdupq_n_u16((uint16_t)j);
        uint32x4_t acc_e = vdupq_n_u32(0), acc_c = vdupq_n_u32(0);
        for (int x = 0; x < N_; x += 8) {
            uint16x8_t om = vbslq_u16(vceqq_u16(vld1q_u16(&arg_[x]), J), vld1q_u16(&m2_[x]), vld1q_u16(&m1_[x]));
            uint16x8_t nm = vminq_u16(om, vld1q_u16(&tmp_[x]));
            uint16x8_t ex = vqsubq_u16(nm, T);
            uint16x8_t w = vld1q_u16(&w_[x]);
            uint16x8_t un = vandq_u16(vcgtq_u16(nm, T), w);
            acc_c = vpadalq_u16(acc_c, un);
            acc_e = vmlal_u16(acc_e, vget_low_u16(ex), vget_low_u16(un));
            acc_e = vmlal_high_u16(acc_e, ex, un);
        }
        return alpha * (float)vaddvq_u32(acc_c) + (float)vaddvq_u32(acc_e) / (float)(D_ * D_);
    }

    float eval_coord(int j, int i, int nv) {
        const int cur = a_[j][i];
        // (D x - nv)^2 - (D x - cur)^2 = (cur - nv) (2 D x - cur - nv)
        const uint16_t c0 = (uint16_t)((cur - nv) * (-cur - nv)), c1 = (uint16_t)((cur - nv) * 2 * D_);
        const uint16x8_t C0 = vdupq_n_u16(c0), C1 = vdupq_n_u16(c1);
        const uint16_t *d = &d_[(size_t)j * N_], *co = &coord_[(size_t)i * N_];
        for (int x = 0; x < N_; x += 8)
            vst1q_u16(&tmp_[x], vaddq_u16(vmlaq_u16(vld1q_u16(d + x), vld1q_u16(co + x), C1), C0));
        return energy_with(j);
    }

    void distances(const Centre& c, uint16_t* out) const {
        std::memset(out, 0, sizeof(uint16_t) * N_);
        for (int i = 0; i < n_; i++) {
            const uint16_t* co = &coord_[(size_t)i * N_];
            const uint16x8_t A = vdupq_n_u16((uint16_t)c[i]), DD = vdupq_n_u16((uint16_t)D_);
            for (int x = 0; x < N_; x += 8) {
                uint16x8_t t = vsubq_u16(vmulq_u16(vld1q_u16(co + x), DD), A);
                vst1q_u16(out + x, vmlaq_u16(vld1q_u16(out + x), t, t));
            }
        }
    }

    float eval_full(int j, const Centre& c) {
        distances(c, tmp_.data());
        return energy_with(j);
    }

    void commit(int j, float e) {  // tmp_ holds the new distances of ball j
        std::memcpy(&d_[(size_t)j * N_], tmp_.data(), sizeof(uint16_t) * N_);
        energy_ = e;
        minima();
    }

    void minima() {
        for (int x = 0; x < N_; x += 8) {
            uint16x8_t a = vld1q_u16(&d_[x]), b = vdupq_n_u16(0xFFFF), g = vdupq_n_u16(0);
            for (int j = 1; j < C_; j++) {
                uint16x8_t v = vld1q_u16(&d_[(size_t)j * N_ + x]);
                uint16x8_t lt = vcltq_u16(v, a);
                b = vminq_u16(b, vmaxq_u16(v, a));
                a = vminq_u16(a, v);
                g = vbslq_u16(lt, vdupq_n_u16((uint16_t)j), g);
            }
            vst1q_u16(&m1_[x], a);
            vst1q_u16(&m2_[x], b);
            vst1q_u16(&arg_[x], g);
        }
    }

    void rebuild() {
        for (int j = 0; j < C_; j++) distances(a_[j], &d_[(size_t)j * N_]);
        minima();
        energy_ = total_energy();
    }

    float total_energy() const {
        double s = 0;
        for (int x = 0; x < M_; x++)
            if (w_[x] && m1_[x] > T_) s += w_[x] * (alpha + (double)(m1_[x] - T_) / (D_ * D_));
        return (float)s;
    }

    int random_uncovered(Rng& r) const {
        int st = r.below(M_);
        for (int q = 0; q < M_; q++) {
            int x = st + q < M_ ? st + q : st + q - M_;
            if (w_[x] && m1_[x] > T_) return x;
        }
        return -1;
    }
};

}  // namespace gls
