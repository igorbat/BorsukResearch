// Known covers and their images under the group of the root.
//
// A cover K of any node leaves some points U(K) of the admissible set A0 of the root. The group G of the root (permutations of coordinates inside the
// classes of equal columns of S0, changes of signs where all points of S0 are 0) keeps A0, so the image g(K) leaves g(U(K)); at a node with the
// admissible set A only the points of g(U(K)) in A count. Computing them takes a table look-up for every point of U(K), a few hundred in all, while one
// move of a search among balls goes through all points of A and thousands of balls. So the best image of the covers found so far is looked for first:
// from a random or an inherited element of G by exchanges of two coordinates and changes of signs.
//
// The library is common to all threads. It only suggests covers: every cover is checked by the engine and by the verifiers like any other.
#pragma once
#include <algorithm>
#include <array>
#include <atomic>
#include <fstream>
#include <memory>
#include <mutex>
#include <shared_mutex>
#include <sstream>
#include <unordered_set>
#include <vector>

#include "ls.h"

namespace gt {

struct Element { std::array<uint8_t, 16> from; std::array<int8_t, 16> sign; };  // (g x)_i = sign_i * x_from(i), coordinates relative to the centre of the cube

struct LibCover {
    std::vector<gls::Centre> c;
    std::vector<std::vector<int8_t>> x;  // the points of A0 that it leaves: x[i][p] = coordinate i of point p
    int size = 0;
    mutable std::atomic<long> wins{0}, tries{0};
};
struct ImageRef {
    std::shared_ptr<const LibCover> k;
    Element g;
    int u;
};

class CoverLibrary {
   public:
    CoverLibrary(const Universe& U, const std::vector<int>& S0, const Bits& A0, int D, size_t cap)
        : U_(U), A0_(A0), S0_(S0), D_(D), n_(U.n), shift_(U.amax == 1 ? 0 : 1), cap_(cap) {
        pw_[0] = 1;
        for (int i = 1; i < n_; i++) pw_[i] = (U.amax + 1) * pw_[i - 1];
        std::map<std::vector<int>, int> cls;
        for (int i = 0; i < n_; i++) {
            std::vector<int> col;
            bool zero = shift_ > 0;
            for (int s : S0) col.push_back(U.pt[s][i]), zero = zero && U.pt[s][i] == 1;
            cls_[i] = cls.emplace(col, (int)cls.size()).first->second, flip_[i] = zero;
        }
        for (int i = 0; i < n_; i++) {
            for (int j = i + 1; j < n_; j++) if (cls_[i] == cls_[j]) for (int a : {1, -1}) for (int b : {1, -1}) if ((a == 1 && b == 1) || flip_[i]) moves_.push_back({(uint8_t)i, (uint8_t)j, (int8_t)a, (int8_t)b});
            if (flip_[i]) moves_.push_back({(uint8_t)i, (uint8_t)i, -1, -1});
        }
        gls::Rng r(12345);
        for (auto& h : hd_) h = r.next();
    }
    bool useful() const { return !moves_.empty(); }
    size_t size() const {
        std::shared_lock<std::shared_mutex> l(mu_);
        return e_.size();
    }
    // left: the points of A0 that the balls leave. true: it was new (up to the group, by an invariant).
    bool add(const std::vector<gls::Centre>& c, const Bits& left, size_t most = 4000) {
        std::vector<int> p;
        left.each([&](int v) { p.push_back(v); });
        if (p.size() > most) return false;
        uint64_t key = 1;
        for (int v : p) {
            uint64_t h = 0;
            for (int s : S0_) h = h * 31 + hd_[U_.d2(v, s)];
            for (int w : p) h += hd_[64 + U_.d2(v, w)];
            h = (h ^ h >> 30) * 0xBF58476D1CE4E5B9ull, h = (h ^ h >> 27) * 0x94D049BB133111EBull;
            key += h ^ h >> 31;
        }
        {
            std::shared_lock<std::shared_mutex> l(mu_);
            if (known_.count(key)) return false;
        }
        auto e = std::make_shared<LibCover>();
        e->c = c, e->size = (int)p.size(), e->x.resize(n_);
        for (int i = 0; i < n_; i++) for (int v : p) e->x[i].push_back((int8_t)(U_.pt[v][i] - shift_));
        std::unique_lock<std::shared_mutex> l(mu_);
        if (!known_.insert(key).second) return false;
        if (e_.size() < cap_) {
            e_.push_back(e);
        } else {  // the worst of a few random ones goes
            size_t at = 0;
            double low = 1e300;
            for (int q = 0; q < 12; q++) {
                const size_t i = rng_.next() % e_.size();
                const double v = (e_[i]->wins + 1.0) / (e_[i]->tries + 30.0);
                if (v < low) low = v, at = i;
            }
            e_[at] = e;
        }
        added_++, version_++;
        return true;
    }
    // A cover outside the library.
    std::shared_ptr<const LibCover> single(const std::vector<gls::Centre>& c, const Bits& left) const {
        auto e = std::make_shared<LibCover>();
        e->c = c, e->size = left.count(), e->x.resize(n_);
        for (int i = 0; i < n_; i++) left.each([&](int v) { e->x[i].push_back((int8_t)(U_.pt[v][i] - shift_)); });
        return e;
    }
    Element identity() const {
        Element g{};
        for (int i = 0; i < n_; i++) g.from[i] = (uint8_t)i, g.sign[i] = 1;
        return g;
    }
    long version() const { return version_; }
    long added() const { return added_; }
    std::vector<std::shared_ptr<const LibCover>> all() const {
        std::shared_lock<std::shared_mutex> l(mu_);
        return e_;
    }
    Element random(gls::Rng& r) const {
        Element g{};
        for (int i = 0; i < n_; i++) g.from[i] = (uint8_t)i, g.sign[i] = flip_[i] && r.below(2) ? -1 : 1;
        for (int i = n_ - 1; i > 0; i--) {
            int m = 0, at[16];
            for (int j = 0; j <= i; j++) if (cls_[j] == cls_[i]) at[m++] = j;
            std::swap(g.from[i], g.from[at[r.below(m)]]);
        }
        return g;
    }
    // The weight of the points of g(U(k)); weight[v] = 0 for the points that do not count. code: the points.
    int value(const LibCover& k, const Element& g, const std::vector<uint8_t>& weight, std::vector<int>& code) const {
        const int N = k.size;
        code.assign(N, 0);
        for (int i = 0; i < n_; i++) {
            const int8_t* x = k.x[g.from[i]].data();
            const int c = pw_[i] * g.sign[i], o = pw_[i] * shift_;
            for (int p = 0; p < N; p++) code[p] += c * x[p] + o;
        }
        int s = 0;
        for (int p = 0; p < N; p++) s += weight[code[p]];
        return s;
    }
    // Moves to a local minimum; the value of g.
    int descend(const LibCover& k, Element& g, const std::vector<uint8_t>& weight, gls::Rng& r, std::vector<int>& code) const {
        const int N = k.size;
        int cur = value(k, g, weight, code);
        static thread_local std::vector<Move> mv;
        mv = moves_;
        const size_t M = mv.size();
        for (size_t q = 0, since = 0; since < M && cur; q++, since++) {
            const size_t at = q % M;
            if (at == 0) for (size_t i = M; i > 1; i--) std::swap(mv[i - 1], mv[r.below((int)i)]);
            const Move m = mv[at];
            const int8_t *xi = k.x[g.from[m.i]].data(), *xj = k.x[g.from[m.j]].data();
            int ci, cj;
            if (m.i == m.j) ci = -2 * pw_[m.i] * g.sign[m.i], cj = 0;
            else ci = g.sign[m.i] * (pw_[m.j] * m.a - pw_[m.i]), cj = g.sign[m.j] * (pw_[m.i] * m.b - pw_[m.j]);
            int now = 0;
            for (int p = 0; p < N && now <= cur;) {
                const int e = std::min(N, p + 32);
                for (; p < e; p++) now += weight[code[p] + ci * xi[p] + cj * xj[p]];
            }
            if (now > cur) continue;
            if (now < cur) since = 0;
            cur = now;
            for (int p = 0; p < N; p++) code[p] += ci * xi[p] + cj * xj[p];
            if (m.i == m.j) {
                g.sign[m.i] = (int8_t)-g.sign[m.i];
            } else {
                std::swap(g.from[m.i], g.from[m.j]);
                const int8_t si = g.sign[m.i], sj = g.sign[m.j];
                g.sign[m.i] = (int8_t)(sj * m.b), g.sign[m.j] = (int8_t)(si * m.a);
            }
        }
        return cur;
    }
    std::vector<gls::Centre> image(const std::vector<gls::Centre>& c, const Element& g) const {
        std::vector<gls::Centre> o = c;
        const int s = D_ * shift_;
        for (size_t j = 0; j < c.size(); j++) for (int i = 0; i < n_ && c[j][0] >= 0; i++) o[j][i] = (int16_t)(g.sign[i] * (c[j][g.from[i]] - s) + s);
        return o;
    }
    void save(const std::string& file) const {
        const auto a = all();
        {
            std::ofstream f(file + ".tmp");
            for (auto& e : a) {
                f << e->size;
                for (auto& c : e->c) { f << ' '; for (int i = 0; i < n_; i++) f << (i ? "," : "") << c[i]; }
                f << '\n';
            }
        }
        std::rename((file + ".tmp").c_str(), file.c_str());
    }
    static std::vector<std::vector<gls::Centre>> load(const std::string& file, int n) {
        std::vector<std::vector<gls::Centre>> all;
        std::ifstream f(file);
        for (std::string line, w; std::getline(f, line);) {
            std::stringstream q(line);
            q >> w;
            std::vector<gls::Centre> c;
            while (q >> w) {
                gls::Centre a(n);
                std::stringstream e(w);
                std::string v;
                for (int i = 0; i < n && std::getline(e, v, ','); i++) a[i] = (int16_t)std::atoi(v.c_str());
                c.push_back(a);
            }
            if (!c.empty()) all.push_back(c);
        }
        return all;
    }

   private:
    struct Move { uint8_t i, j; int8_t a, b; };  // the images of the coordinates i and j are exchanged, with signs; i = j: the sign of i is changed
    const Universe& U_;
    Bits A0_;
    std::vector<int> S0_;
    int D_, n_, shift_;
    size_t cap_;
    int pw_[16], cls_[16];
    bool flip_[16];
    std::vector<Move> moves_;
    uint64_t hd_[256];
    mutable std::shared_mutex mu_;
    std::vector<std::shared_ptr<const LibCover>> e_;
    std::unordered_set<uint64_t> known_;
    gls::Rng rng_{777};
    std::atomic<long> version_{0}, added_{0};
};

}  // namespace gt
