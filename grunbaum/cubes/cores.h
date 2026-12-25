// Sets that C balls do not cover ("cores"): an exact test for small sets, types up to isometries of the Boolean cube, a library of types.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <mutex>
#include <vector>

namespace gt {

// All maximal subsets of at most 64 points of {0,1}^n that fit into a ball of squared radius < lim (open) or <= lim (closed), by the
// smallest enclosing balls in double precision, and a cover by C of them. Used by the search only: a set that is called a core by
// mistake costs time, nothing else.
class ExactCover {
   public:
    ExactCover(int n, const std::vector<int>& pts, int k, bool open) : n_(n), p_(pts), lim_(k * 0.25 + (open ? -1e-7 : 1e-7)) {
        const int N = (int)p_.size();
        ok_.assign(N, 0), ok3_.assign((size_t)N * N, 0);
        auto d = [&](int i, int j) { return (double)__builtin_popcount(p_[i] ^ p_[j]); };
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) if (i != j && d(i, j) * 0.25 < lim_) ok_[i] |= 1ull << j;
        for (int i = 0; i < N; i++) for (int j = 0; j < i; j++) {  // squared radius of a triangle with the squared sides x, y, z
            uint64_t m = 0;
            if (ok_[i] >> j & 1) for (uint64_t r = ok_[i] & ok_[j]; r; r &= r - 1) {
                const int l = __builtin_ctzll(r);
                double x = d(i, j), y = d(i, l), z = d(j, l);
                if (x < y) std::swap(x, y);
                if (x < z) std::swap(x, z);
                const double r2 = x >= y + z ? x * 0.25 : x * y * z/(2 * (x * y + y * z + z * x) - x * x - y * y - z * z);
                if (r2 < lim_) m |= 1ull << l;
            }
            ok3_[(size_t)i * N + j] = ok3_[(size_t)j * N + i] = m;
        }
        Ball none;
        std::vector<int> P;
        grow(P, 0, none, N == 64 ? ~0ull : (1ull << N) - 1, 0);
        has_.assign(N, {});
        for (uint64_t s : maxi_) for (uint64_t r = s; r; r &= r - 1) has_[__builtin_ctzll(r)].push_back(s);
    }
    // the parts as masks; false: C balls do not suffice
    bool cover(int C, std::vector<uint64_t>& parts) {
        parts.clear();
        const int N = (int)p_.size();
        return go(N == 64 ? ~0ull : (1ull << N) - 1, C, parts);
    }
    std::vector<double> centre(uint64_t s) const {
        std::vector<int> P;
        for (; s; s &= s - 1) P.push_back(p_[__builtin_ctzll(s)]);
        int T[17];
        const Ball b = ball(P, (int)P.size(), T, 0);
        return std::vector<double>(b.c, b.c + n_);
    }
    size_t sets() const { return maxi_.size(); }

   private:
    struct Ball { double c[16]; double r2 = -1; };
    int n_;
    std::vector<int> p_;
    double lim_;
    std::vector<uint64_t> ok_, ok3_, maxi_;
    std::vector<std::vector<uint64_t>> has_;

    bool sphere(const int* T, int k, Ball& b) const {  // the smallest ball with all points of T on its boundary
        b.r2 = -1;
        if (!k) return true;
        double a[17][18];
        const int m = k - 1;
        for (int i = 0; i < m; i++) {
            const int u = T[i + 1] ^ T[0];
            for (int j = 0; j < m; j++) a[i][j] = 2.0 * __builtin_popcount(u & (T[j + 1] ^ T[0]));  // 2 <p_i - p_0, p_j - p_0>
            a[i][m] = __builtin_popcount(u);
        }
        for (int i = 0; i < m; i++) {  // the matrix is positive semidefinite: no pivoting
            if (a[i][i] < 1e-9) return false;
            for (int r = i + 1; r < m; r++) {
                const double f = a[r][i]/a[i][i];
                if (f != 0) for (int c = i; c <= m; c++) a[r][c] -= f * a[i][c];
            }
        }
        double l[17];
        for (int i = m; i-- > 0;) {
            double v = a[i][m];
            for (int c = i + 1; c < m; c++) v -= a[i][c] * l[c];
            l[i] = v/a[i][i];
        }
        for (int t = 0; t < n_; t++) b.c[t] = T[0] >> t & 1;
        for (int i = 0; i < m; i++) for (int t = 0; t < n_; t++) b.c[t] += l[i] * ((T[i + 1] >> t & 1) - (T[0] >> t & 1));
        b.r2 = 0;
        for (int t = 0; t < n_; t++) { const double d = b.c[t] - (T[0] >> t & 1); b.r2 += d * d; }
        return true;
    }
    bool inside(const Ball& b, int x) const {
        if (b.r2 < 0) return false;
        double s = 0;
        for (int t = 0; t < n_; t++) { const double d = b.c[t] - (x >> t & 1); s += d * d; }
        return s <= b.r2 + 1e-9;
    }
    Ball ball(std::vector<int>& P, int m, int* T, int nt) const {  // Welzl, move to front; stops when the radius is too large
        Ball b;
        sphere(T, nt, b);
        if (nt == n_ + 1) return b;
        for (int i = 0; i < m; i++) if (!inside(b, P[i])) {
            const int x = P[i];
            T[nt] = x;
            Ball q;
            if (!sphere(T, nt + 1, q)) continue;
            if (q.r2 >= lim_) return q;
            b = ball(P, i, T, nt + 1);
            if (b.r2 >= lim_) return b;
            const auto at = std::find(P.begin(), P.begin() + i + 1, x);
            std::rotate(P.begin(), at, at + 1);
        }
        return b;
    }
    // P: the points of s, b: their smallest enclosing ball; cand: points that can still be added, excl: treated points that could be added
    void grow(std::vector<int>& P, uint64_t s, const Ball& b, uint64_t cand, uint64_t excl) {
        if (!cand && !excl) return maxi_.push_back(s);
        const int N = (int)p_.size();
        while (cand) {
            const int v = __builtin_ctzll(cand);
            cand &= cand - 1;
            uint64_t can = ok_[v];
            for (uint64_t r = s; r; r &= r - 1) can &= ok3_[(size_t)v * N + __builtin_ctzll(r)];
            int T[17] = {p_[v]};
            std::vector<int> Q = P;
            const Ball nb = P.empty() ? ball(Q, 0, T, 1) : inside(b, p_[v]) ? b : ball(Q, (int)Q.size(), T, 1);
            Q.push_back(p_[v]);
            auto fits = [&](int x) {
                if (inside(nb, p_[x])) return true;
                int U[17] = {p_[x]};
                return ball(Q, (int)Q.size(), U, 1).r2 < lim_;
            };
            uint64_t c2 = 0, e2 = 0;
            for (uint64_t r = cand & can; r; r &= r - 1) if (fits(__builtin_ctzll(r))) c2 |= r & -r;
            for (uint64_t r = excl & can; r; r &= r - 1) if (fits(__builtin_ctzll(r))) e2 |= r & -r;
            grow(Q, s | 1ull << v, nb, c2, e2);
            excl |= 1ull << v;
        }
    }
    bool go(uint64_t left, int C, std::vector<uint64_t>& parts) const {
        if (!left) return true;
        if (!C) return false;
        int most = 0, x = -1;
        size_t least = ~(size_t)0;
        for (uint64_t s : maxi_) most = std::max(most, __builtin_popcountll(s & left));
        if (most * C < __builtin_popcountll(left)) return false;
        for (uint64_t r = left; r; r &= r - 1) if (const int v = __builtin_ctzll(r); has_[v].size() < least) least = has_[v].size(), x = v;
        std::vector<uint64_t> o, d;
        for (uint64_t s : has_[x]) o.push_back(s & left);
        std::sort(o.begin(), o.end(), [](uint64_t a, uint64_t b) { const int p = __builtin_popcountll(a), q = __builtin_popcountll(b); return p != q ? p > q : a < b; });
        for (uint64_t s : o) {
            bool in = false;
            for (uint64_t q : d) if (!(s & ~q)) { in = true; break; }
            if (!in) d.push_back(s);
        }
        for (uint64_t s : d) {
            if (__builtin_popcountll(s) + (C - 1) * most < __builtin_popcountll(left)) break;  // the sets are sorted by size
            parts.push_back(s);
            if (go(left & ~s, C - 1, parts)) return true;
            parts.pop_back();
        }
        return false;
    }
};

// A copy of the set K inside E under the isometries of the cube {0,1}^n (translations and permutations of the coordinates): the images
// of the points of K in order. Backtracking; the multiset of the columns of (K_1, ..., K_j) decides whether a partial map extends.
class Embedding {
   public:
    static bool find(int n, const std::vector<int>& K, const std::vector<int>& E, std::vector<int>& image) {
        if (K.size() > E.size() || K.size() > 60) return false;
        Embedding f(n, K, E);
        return f.go(0) ? (image = f.im_, true) : false;
    }

   private:
    Embedding(int n, const std::vector<int>& K, const std::vector<int>& E) : n_(n), K_(K), E_(E), used_(E.size(), 0), ck_(K.size() + 1, Col(n, 0)), ce_(ck_) {
        // the number of points of K (of E) at every distance: a point of K may go only to a point with at least as many
        for (auto* q : {&K_, &E_}) {
            auto& t = q == &K_ ? pk_ : pe_;
            for (int x : *q) {
                std::array<int, 17> h{};
                for (int y : *q) h[__builtin_popcount(x ^ y)]++;
                t.push_back(h);
            }
        }
    }
    typedef std::vector<uint64_t> Col;
    int n_;
    std::vector<int> K_, E_, im_;
    std::vector<char> used_;
    std::vector<Col> ck_, ce_;
    std::vector<std::array<int, 17>> pk_, pe_;

    bool go(size_t j) {
        if (j == K_.size()) return true;
        for (size_t e = 0; e < E_.size(); e++) {
            if (used_[e]) continue;
            bool ok = true;
            for (size_t i = 0; i < j && ok; i++) ok = __builtin_popcount(K_[i] ^ K_[j]) == __builtin_popcount(im_[i] ^ E_[e]);
            for (int d = 0; d <= n_ && ok; d++) ok = pk_[j][d] <= pe_[e][d];
            if (!ok) continue;
            // columns relative to the first point
            const int a = j ? K_[j] ^ K_[0] : 0, b = j ? E_[e] ^ im_[0] : 0;
            for (int i = 0; i < n_; i++) ck_[j + 1][i] = ck_[j][i] * 2 + (a >> i & 1), ce_[j + 1][i] = ce_[j][i] * 2 + (b >> i & 1);
            Col u = ck_[j + 1], v = ce_[j + 1];
            std::sort(u.begin(), u.end()), std::sort(v.begin(), v.end());
            if (u != v) continue;
            used_[e] = 1, im_.push_back(E_[e]);
            if (go(j + 1)) return true;
            used_[e] = 0, im_.pop_back();
        }
        return false;
    }
};

// The types of cores found so far.
struct CoreLibrary {
    struct Type { std::vector<int> K; long seen = 0; };
    std::vector<Type> types;
    bool say = false;  // print every new type
    std::mutex mu;
    // the first type with a copy inside E
    int inside(int n, const std::vector<int>& E, std::vector<int>& image) {
        std::vector<std::vector<int>> all;
        {
            std::lock_guard<std::mutex> l(mu);
            for (auto& t : types) all.push_back(t.K);
        }
        for (size_t i = 0; i < all.size(); i++) if (Embedding::find(n, all[i], E, image)) {
            std::lock_guard<std::mutex> l(mu);
            types[i].seen++;
            return (int)i;
        }
        return -1;
    }
    int add(const std::vector<int>& K) {
        std::lock_guard<std::mutex> l(mu);
        types.push_back({K, 1});
        return (int)types.size() - 1;
    }
};

}  // namespace gt
