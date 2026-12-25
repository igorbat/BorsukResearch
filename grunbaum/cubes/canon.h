// Canonical form of a set of points of {0,1}^n (n <= 16) under the isometries of the cube, and a library of maximal sets of small diameter: for each
// type a family of balls that covers it (up to `slack` points), or the note that no search found one. A help for the search only.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <map>
#include <mutex>
#include <string>
#include <vector>

#include "ls.h"

namespace gt {

struct Canon {
    std::vector<uint16_t> form;    // the sorted images x -> the number whose bit j is bit order[j] of x ^ origin
    int origin = 0;
    std::array<uint8_t, 16> order{};
};

class Canonizer {
   public:
    Canonizer(const std::vector<int>& K, int n) : K_(K), n_(n) {
        in_.assign(1 << n, 0);
        for (int x : K_) in_[x] = 1;
        // origins with the rarest distance profile only
        std::vector<std::array<uint8_t, 17>> prof(K_.size());
        std::map<std::array<uint8_t, 17>, int> cnt;
        for (size_t i = 0; i < K_.size(); i++) {
            prof[i].fill(0);
            for (int y : K_) prof[i][__builtin_popcount(K_[i] ^ y)]++;
            cnt[prof[i]]++;
        }
        const std::array<uint8_t, 17>* rare = nullptr;
        int least = 1 << 30;
        for (auto& [q, c] : cnt) if (c < least) least = c, rare = &q;
        for (size_t i = 0; i < K_.size(); i++) if (prof[i] == *rare) {
            p_ = K_[i];
            rows_.clear();
            for (int x : K_) rows_.push_back(x ^ p_);
            std::vector<int> col(n_, 0), row;
            for (int x : rows_) row.push_back(__builtin_popcount(x));
            refine(col, row);
            search(col, row);
        }
    }
    Canon best;

   private:
    std::vector<int> K_;
    int n_, p_ = 0;
    std::vector<char> in_;
    std::vector<int> rows_;

    static uint64_t mix(uint64_t h) { return h = (h ^ (h >> 31)) * 0x9E3779B97F4A7C15ull, h ^ (h >> 29); }
    static void rank(std::vector<uint64_t>& v, std::vector<int>& out) {
        std::vector<uint64_t> s = v;
        std::sort(s.begin(), s.end()), s.erase(std::unique(s.begin(), s.end()), s.end());
        for (size_t i = 0; i < v.size(); i++) out[i] = (int)(std::lower_bound(s.begin(), s.end(), v[i]) - s.begin());
    }
    static int classes(const std::vector<int>& c) { return 1 + *std::max_element(c.begin(), c.end()); }
    // Colours by the colours of the neighbours in the incidence of coordinates and points, until nothing changes. The order of the colours
    // depends on the isometry type only: a new colour is a hash of the old one and of a symmetric sum over the neighbours.
    void refine(std::vector<int>& col, std::vector<int>& row) const {
        int a = 0, b = 0;
        while (true) {
            std::vector<uint64_t> c2(n_), r2(rows_.size());
            for (int i = 0; i < n_; i++) {
                uint64_t s = 0;
                for (size_t r = 0; r < rows_.size(); r++) if (rows_[r] >> i & 1) s += mix(row[r] + 1);
                c2[i] = ((uint64_t)col[i] << 40) + (mix(s) >> 24);
            }
            rank(c2, col);
            for (size_t r = 0; r < rows_.size(); r++) {
                uint64_t s = 0;
                for (int i = 0; i < n_; i++) if (rows_[r] >> i & 1) s += mix(col[i] + 1);
                r2[r] = ((uint64_t)row[r] << 40) + (mix(s) >> 24);
            }
            rank(r2, row);
            const int x = classes(col), y = classes(row);
            if (x == a && y == b) return;
            a = x, b = y;
        }
    }
    bool twins(int i, int j) const {  // does the exchange of two coordinates map the set onto itself?
        for (int x : rows_) if ((x >> i & 1) != (x >> j & 1) && !in_[(x ^ (1 << i) ^ (1 << j)) ^ p_]) return false;
        return true;
    }
    void search(const std::vector<int>& col, const std::vector<int>& row) {
        std::vector<int> num(n_, 0);
        for (int c : col) num[c]++;
        int many = -1;
        for (int c = 0; c < n_ && many < 0; c++) if (num[c] > 1) many = c;
        if (many < 0) {
            Canon q;
            q.origin = p_;
            for (int i = 0; i < n_; i++) q.order[col[i]] = (uint8_t)i;
            for (int x : rows_) {
                int y = 0;
                for (int j = 0; j < n_; j++) y |= (x >> q.order[j] & 1) << j;
                q.form.push_back((uint16_t)y);
            }
            std::sort(q.form.begin(), q.form.end());
            if (best.form.empty() || q.form < best.form) best = q;
            return;
        }
        std::vector<int> tried;
        for (int m = 0; m < n_; m++) {
            if (col[m] != many) continue;
            bool same = false;
            for (int t : tried) same = same || twins(t, m);
            if (same) continue;
            tried.push_back(m);
            std::vector<int> c(n_), r = row;
            for (int i = 0; i < n_; i++) c[i] = 2 * col[i] + (col[i] == many && i != m);
            std::vector<uint64_t> v(c.begin(), c.end());
            rank(v, c);
            refine(c, r);
            search(c, r);
        }
    }
};

struct Library {
    struct Entry { bool good = false; std::vector<gls::Centre> balls; long hits = 0; };
    std::mutex mu;
    std::map<std::vector<uint16_t>, Entry> all;
    long asked = 0, found = 0;

    // -1: unknown, 0: no family is known after a long search, 1: `c` is a family for the set with this canonical form
    int look(const Canon& q, int n, int D, std::vector<gls::Centre>& c) {
        std::lock_guard<std::mutex> l(mu);
        asked++;
        auto it = all.find(q.form);
        if (it == all.end()) return -1;
        found++, it->second.hits++;
        if (!it->second.good) return 0;
        c = it->second.balls;
        for (auto& b : c) {
            gls::Centre a(n);
            for (int j = 0; j < n; j++) a[q.order[j]] = (int16_t)(q.origin >> q.order[j] & 1 ? D - b[j] : b[j]);
            b = a;
        }
        return 1;
    }
    void learn(const Canon& q, int n, int D, const std::vector<gls::Centre>* c) {
        Entry e;
        if (c) {
            e.good = true, e.balls = *c;
            for (auto& b : e.balls) {
                gls::Centre a(n);
                for (int j = 0; j < n; j++) a[j] = (int16_t)(q.origin >> q.order[j] & 1 ? D - b[q.order[j]] : b[q.order[j]]);
                b = a;
            }
        }
        std::lock_guard<std::mutex> l(mu);
        auto [it, fresh] = all.emplace(q.form, e);
        if (!fresh && c && !it->second.good) it->second = e;
    }
};

}  // namespace gt
