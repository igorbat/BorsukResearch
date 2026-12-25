// Annealing for covers by C balls taken from the list of ball types (ball_types.cpp), all types and all their images under the isometries of the cube.
//
// The dictionary search of disc.h keeps the point sets of the balls, so it is limited to types with small orbits. Here a ball is only a centre on the grid
// (1/D) Z^n; the points that it covers are computed when it is tried, 16-bit integers, 8 points at a time: with centred coordinates x and centre a/D
//   |D x - a|^2 <= T   <=>   2 <x, a> - D |x|^2 >= (|a|^2 - T) / D.
// A move gives one ball another centre: two coordinates exchanged, a sign changed, another type in the same position, a random ball. The cost is the weight of
// the points that no ball covers. Covers found here are suggestions; the engine computes what they cover again.
#pragma once
#include <arm_neon.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "disc.h"

namespace gt {

struct BallTypes {
    int n = 0, D = 0, lost = 0;  // lost: types that no centre of the grid covers completely; they are left out
    long T = 0;
    std::vector<std::vector<int>> c;  // centres on the grid, relative to the centre of the cube, sorted by absolute value, descending
    std::vector<int> size;

    std::map<std::vector<int>, int> at;                     // number of a type
    mutable std::mutex mu;
    mutable std::vector<double> uses;                       // how often a type was used by the best covers, with a start value
    mutable std::shared_ptr<const std::vector<int>> table;  // a type is drawn from here

    void add(const std::vector<int>& a, int points, double start) {
        if (!at.emplace(a, (int)c.size()).second) return;
        c.push_back(a), size.push_back(points), uses.push_back(start);
    }
    void draw_again() const {
        double sum = 0;
        for (double u : uses) sum += u;
        auto t = std::make_shared<std::vector<int>>();
        for (size_t i = 0; i < uses.size(); i++) for (int q = std::max(1, (int)(4096 * uses[i] / sum)); q > 0; q--) t->push_back((int)i);
        table = t;
    }
    std::shared_ptr<const std::vector<int>> choice() const {
        std::lock_guard<std::mutex> l(mu);
        return table;
    }
    void used(const std::vector<std::vector<int>>& cover) const {  // the balls of a good cover
        std::lock_guard<std::mutex> l(mu);
        for (std::vector<int> a : cover) {
            for (int& x : a) x = std::abs(x);
            std::sort(a.begin(), a.end(), [](int x, int y) { return x > y; });
            if (const auto i = at.find(a); i != at.end()) uses[(size_t)i->second] += 1;
        }
        if (++count % 16 == 0) draw_again();
    }
    mutable long count = 0;

    // The types of `first` (few and good ones, half_types.py) and then those of `file`.
    static std::shared_ptr<const BallTypes> get(const Universe& U, const std::string& first, const std::string& file, int k, bool open, int D) {
        auto r = std::make_shared<BallTypes>();
        for (const std::string& f : {first, file}) {
            const auto t = f.empty() ? nullptr : get(U, f, k, open, D);
            if (!t) continue;
            r->n = t->n, r->D = t->D, r->T = t->T, r->lost += t->lost;
            const int most = t->size.empty() ? 0 : *std::max_element(t->size.begin(), t->size.end());
            for (size_t i = 0; i < t->c.size(); i++) r->add(t->c[i], t->size[i], 5 * t->size[i] < 2 * most ? 2 : f == first ? 40 : 6);
        }
        if (r->c.empty()) return nullptr;
        r->draw_again();
        return r;
    }
    static std::shared_ptr<const BallTypes> get(const Universe& U, const std::string& file, int k, bool open, int D) {
        static std::map<std::string, std::shared_ptr<const BallTypes>> all;
        static std::mutex mu;
        std::lock_guard<std::mutex> l(mu);
        const std::string key = file + "#" + std::to_string(D) + (open ? "o" : "c");
        auto it = all.find(key);
        if (it != all.end()) return it->second;
        auto b = std::make_shared<BallTypes>();
        std::FILE* f = std::fopen(file.c_str(), "r");
        if (!f) return all[key] = nullptr;
        b->n = U.n, b->D = D, b->T = gls::threshold(k, D, open);
        char line[1024];
        while (std::fgets(line, sizeof line, f)) {
            std::vector<double> v;  // size, orbit, squared radius, centre in [0, amax / 2]
            for (char* p = line; (int)v.size() < 3 + U.n;) {
                char* e;
                const double x = std::strtod(p, &e);
                if (e == p) break;
                v.push_back(x), p = e;
            }
            if ((int)v.size() < 3 + U.n) continue;
            std::vector<double> c(v.begin() + 3, v.end());
            std::sort(c.begin(), c.end());
            std::vector<int> a = Dict::fit(U, c, v[2], b->T, D);
            if (a.empty()) { b->lost++; continue; }
            for (int& x : a) x = std::abs(2 * x - U.amax * D);  // twice the distance from the middle
            std::sort(a.begin(), a.end(), [](int x, int y) { return x > y; });
            b->add(a, (int)v[0], 1);
        }
        std::fclose(f);
        b->draw_again();
        return all[key] = b;
    }
};

class Anneal {
   public:
    long moves = 0, taken = 0;

    // ids: the points, w: their weights (at most 60000; the points that must be covered get a large one)
    Anneal(const Universe& U, const BallTypes& t, int C, const std::vector<int>& ids, const std::vector<uint16_t>& w) : U_(U), t_(t), C_(C), n_(U.n), pick_(t.choice()) {
        N_ = (int)ids.size(), V_ = (N_ + 7) >> 3;
        x_.assign((size_t)n_ * V_ * 8, 0), g_.assign((size_t)V_ * 8, 0), w_.assign((size_t)V_ * 8, 0);
        for (int p = 0; p < N_; p++) {
            int s = 0;
            for (int i = 0; i < n_; i++) {  // twice the centred coordinates: integers for amax = 1, 2
                const int y = 2 * U.pt[ids[p]][i] - U.amax;
                x_[(size_t)i * V_ * 8 + p] = (int16_t)y, s += y * y;
            }
            g_[p] = (int16_t)(-t.D * s), w_[p] = w[p];
        }
        cnt_.assign((size_t)V_ * 8, 0), in_.assign((size_t)C * V_ * 8, 0), ow_.assign((size_t)V_ * 8, 0);
        c_.assign(C, std::vector<int>(n_, 0));
    }

    // The centres, coordinates on the grid as in the rest of the engine (0 .. amax D).
    std::vector<gls::Centre> centres(const std::vector<std::vector<int>>& c) const {
        std::vector<gls::Centre> r;
        for (auto& a : c) {
            gls::Centre e(n_);
            for (int i = 0; i < n_; i++) e[i] = (int16_t)((a[i] + U_.amax * t_.D) >> 1);
            r.push_back(e);
        }
        return r;
    }
    void start(const std::vector<gls::Centre>& c) {
        for (int j = 0; j < C_; j++) for (int i = 0; i < n_; i++) c_[j][i] = c[j][0] < 0 ? 0 : 2 * c[j][i] - U_.amax * t_.D;
        rebuild();
    }
    void random_start(gls::Rng& r) {
        for (int j = 0; j < C_; j++) {  // the best of a few random balls, one after another
            std::vector<int> best;
            long low = 1l << 60;
            rebuild(j);
            others(j);
            for (int q = 0; q < 200; q++) {
                const std::vector<int> a = random_ball(r);
                const long v = value(a, 1l << 60);
                if (v < low) low = v, best = a;
            }
            c_[j] = best;
            rebuild(j + 1);
        }
    }
    long cost() const { return cost_; }
    const std::vector<std::vector<int>>& now_at() const { return c_; }

    // `moves` moves with the temperature falling from hot to cold (in units of the weights). offer(cost, centres, best) is called for a new best state and now and
    // then for one that is almost as good; it returns true to stop.
    template <class F>
    void run(long moves, double hot, double cold, gls::Rng& r, F offer) {
        const auto& T = t_.c;
        long best = 1l << 60;
        double temp = hot;
        int last = -1, since = 0;
        std::vector<int> a(n_);
        for (long it = 0; it < moves; it++) {
            if ((it & 63) == 0) temp = hot * std::pow(cold / hot, (double)it / (double)moves);
            const int j = (int)r.below(C_), kind = (int)r.below(20);
            a = c_[j];
            if (kind < 12) {
                for (int q = (int)r.below(2); q >= 0; q--) {
                    const int e = (int)r.below(n_), f = (int)r.below(n_);
                    if (e == f) a[e] = -a[e];
                    else { std::swap(a[e], a[f]); if (r.below(4) == 0) a[e] = -a[e]; }
                }
            } else if (kind < 19) {  // another type in the same position
                int o[16];
                for (int i = 0; i < n_; i++) o[i] = i;
                std::sort(o, o + n_, [&](int p, int q) { return std::abs(a[p]) > std::abs(a[q]); });
                const std::vector<int>& t = T[(size_t)(*pick_)[r.below((uint32_t)pick_->size())]];
                for (int i = 0; i < n_; i++) {
                    const int v = a[o[i]];
                    a[o[i]] = v < 0 || (v == 0 && r.below(2)) ? -t[i] : t[i];
                }
            } else {
                a = random_ball(r);
            }
            if (a == c_[j]) continue;
            if (j != last) others(j), last = j;
            const long most = cost_ + (long)(-temp * std::log(r.unit() + 1e-12f));
            const long v = value(a, most);
            this->moves++;
            if (v > most) continue;
            taken++, c_[j] = a, cost_ = v;
            place(j);
            since++;
            if (cost_ < best || (since >= 60 && 5 * cost_ < 6 * best)) {
                const bool b = cost_ < best;
                best = std::min(best, cost_), since = 0;
                if (offer(cost_, c_, b)) return;
            }
        }
    }

   private:
    const Universe& U_;
    const BallTypes& t_;
    int C_, n_, N_ = 0, V_ = 0;
    std::shared_ptr<const std::vector<int>> pick_;
    std::vector<int16_t> x_, g_;
    std::vector<uint16_t> w_, cnt_, in_, ow_;  // weights; number of balls that contain a point; membership (all ones or 0); weight if no other ball contains it
    std::vector<std::vector<int>> c_;
    long cost_ = 0;

    std::vector<int> random_ball(gls::Rng& r) const {
        std::vector<int> a = t_.c[(size_t)(*pick_)[r.below((uint32_t)pick_->size())]];
        for (int i = n_ - 1; i > 0; i--) std::swap(a[i], a[r.below(i + 1)]);
        for (int& v : a) if (r.below(2)) v = -v;
        return a;
    }
    // Both the coordinates and the centres are doubled: |D x - a|^2 <= T  <=>  |2 D x - 2 a|^2 <= 4 T  <=>  2 <2x, 2a> - D |2x|^2 >= (|2a|^2 - 4 T) / D.
    int16_t bound(const std::vector<int>& a) const {
        long s = -4 * t_.T;
        for (int v : a) s += (long)v * v;
        const long D = t_.D;
        return (int16_t)(s >= 0 ? (s + D - 1) / D : -((-s) / D));
    }
    template <class F>
    void each(const std::vector<int>& a, F f) const {  // f(number of the vector, all ones for the points outside of the ball)
        const int16x8_t b = vdupq_n_s16(bound(a));
        int16x8_t m[16];
        for (int i = 0; i < n_; i++) m[i] = vdupq_n_s16((int16_t)(2 * a[i]));
        for (int v = 0; v < V_; v++) {
            int16x8_t s = vld1q_s16(&g_[(size_t)v * 8]);
            for (int i = 0; i < n_; i++) s = vmlaq_s16(s, vld1q_s16(&x_[((size_t)i * V_ + v) * 8]), m[i]);
            if (!f(v, vcltq_s16(s, b))) return;
        }
    }
    long value(const std::vector<int>& a, long most) const {
        uint32x4_t sum = vdupq_n_u32(0);
        long r = 0;
        bool full = true;
        each(a, [&](int v, uint16x8_t out) {
            sum = vpadalq_u16(sum, vandq_u16(out, vld1q_u16(&ow_[(size_t)v * 8])));
            if ((v & 31) == 31 && (long)vaddvq_u32(sum) > most) return full = false;
            return true;
        });
        r = vaddvq_u32(sum);
        return full ? r : 1l << 60;
    }
    void others(int j) {
        const uint16_t* in = &in_[(size_t)j * V_ * 8];
        for (int v = 0; v < V_; v++) {
            const uint16x8_t c = vaddq_u16(vld1q_u16(&cnt_[(size_t)v * 8]), vld1q_u16(in + v * 8));  // in: -1
            vst1q_u16(&ow_[(size_t)v * 8], vandq_u16(vceqzq_u16(c), vld1q_u16(&w_[(size_t)v * 8])));
        }
    }
    void place(int j) {  // the ball j has moved
        uint16_t* in = &in_[(size_t)j * V_ * 8];
        each(c_[j], [&](int v, uint16x8_t out) {
            const uint16x8_t now = vmvnq_u16(out);
            vst1q_u16(&cnt_[(size_t)v * 8], vsubq_u16(vaddq_u16(vld1q_u16(&cnt_[(size_t)v * 8]), vld1q_u16(in + v * 8)), now));
            vst1q_u16(in + v * 8, now);
            return true;
        });
    }
    void rebuild(int upto = -1) {  // the first `upto` balls; -1: all
        if (upto < 0) upto = C_;
        std::fill(cnt_.begin(), cnt_.end(), 0), std::fill(in_.begin(), in_.end(), 0);
        for (int j = 0; j < upto; j++) place(j);
        cost_ = 0;
        for (int p = 0; p < N_; p++) if (!cnt_[p]) cost_ += w_[p];
    }
};

}  // namespace gt
