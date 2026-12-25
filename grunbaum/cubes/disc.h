// Local search for a cover by C balls taken from a dictionary of maximal balls.
//
// Dictionary: images under the isometries of the cube of the types listed by ball_types.cpp (those with small orbits). A ball is a
// centre on the grid (1/D) Z^n and the set of points it covers, computed in integers. Nothing depends on its completeness.
// Search: C balls; a move takes a random uncovered point and the best pair (ball to give up, ball of the dictionary that contains
// the point); tabu for the balls just placed; restarts from a randomized greedy cover.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <string>
#include <vector>

namespace gt {

struct Dict {
    int n = 0, types = 0, coarse = 0;  // coarse: types that no centre of the grid covers
    std::vector<Bits> cov;
    std::vector<int16_t> cen;  // n numbers per ball

    size_t size() const { return cov.size(); }
    gls::Centre centre(int i) const { return gls::Centre(cen.begin() + (size_t)i * n, cen.begin() + (size_t)(i + 1) * n); }

    // One copy per file for all solvers of the program; nullptr if the file cannot be read.
    static std::shared_ptr<const Dict> get(const Universe& U, const std::string& file, double maxorb, int k, bool open, int D) {
        static std::map<std::string, std::shared_ptr<const Dict>> all;
        static std::mutex mu;
        std::lock_guard<std::mutex> l(mu);
        auto it = all.find(file);
        if (it != all.end()) return it->second;
        auto d = std::make_shared<Dict>();
        return all[file] = d->load(U, file, maxorb, k, open, D) ? d : nullptr;
    }

    bool load(const Universe& U, const std::string& file, double maxorb, int k, bool open, int D) {
        std::FILE* f = std::fopen(file.c_str(), "r");
        if (!f) return false;
        n = U.n;
        std::set<std::vector<int>> known;
        std::string line;
        for (int ch; (ch = std::fgetc(f)) != EOF;) {
            if (ch != '\n') {
                line += (char)ch;
                continue;
            }
            std::vector<double> v;  // size, orbit, squared radius, centre
            for (char* p = &line[0]; (int)v.size() < 3 + n;) {
                char* e;
                const double x = std::strtod(p, &e);
                if (e == p) break;
                v.push_back(x), p = e;
            }
            line.clear();
            if ((int)v.size() < 3 + n || v[1] > maxorb) continue;
            std::vector<double> c(v.begin() + 3, v.end());
            std::sort(c.begin(), c.end());
            std::vector<int> a = fit(U, c, v[2], gls::threshold(k, D, open), D);
            if (a.empty()) {
                coarse++;
                continue;
            }
            std::sort(a.begin(), a.end());
            if (known.insert(a).second) types++, images(U, a, gls::threshold(k, D, open), D);
        }
        std::fclose(f);
        return true;
    }

public:
    // Centre on the grid whose ball covers all points at squared distance <= r2 from c, with equal numbers for equal coordinates.
    static std::vector<int> fit(const Universe& U, const std::vector<double>& c, double r2, long T, int D) {
        const int n = U.n;
        std::vector<int> cls(n, 0), best, a(n);
        for (int i = 1; i < n; i++) cls[i] = cls[i - 1] + (c[i] - c[i - 1] > 1e-4);
        std::vector<int> pts;
        for (int x = 0; x < U.V; x++) {
            double s = 0;
            for (int i = 0; i < n; i++) s += (U.pt[x][i] - c[i]) * (U.pt[x][i] - c[i]);
            if (s <= r2 + 2e-4) pts.push_back(x);
        }
        const int H = cls[n - 1] + 1, w = H <= 4 ? 2 : 1;
        std::vector<int> off(H, -w);
        long bs = -1;
        for (bool more = true; more;) {
            for (int i = 0; i < n; i++) a[i] = std::min(std::max((int)std::lround(c[i] * D) + off[cls[i]], 0), U.amax * D);
            long worst = 0;
            for (size_t j = 0; j < pts.size() && T - worst > bs; j++) {
                long s = 0;
                for (int i = 0; i < n; i++) s += (long)(D * U.pt[pts[j]][i] - a[i]) * (D * U.pt[pts[j]][i] - a[i]);
                worst = std::max(worst, s);
            }
            if (T - worst > bs) bs = T - worst, best = a;
            more = false;
            for (int h = 0; h < H && !more; h++) {
                if (off[h] < w) off[h]++, more = true;
                else off[h] = -w;
            }
        }
        return best;
    }

    // All images of the sorted centre a: distinct arrangements, reflections of the coordinates that are not in the middle.
    void images(const Universe& U, std::vector<int> a, long T, int D) {
        const int q = U.amax + 1, h = n >> 1;
        int nl = 1;
        for (int i = 0; i < h; i++) nl *= q;
        const int nh = U.V / nl;
        std::vector<int> lo(nl), hi(nh);
        do {
            int mid = 0;
            for (int i = 0; i < n; i++) mid |= (2 * a[i] == U.amax * D) << i;
            for (int fl = 0; fl < 1 << n; fl++) {
                if (fl & mid) continue;
                std::vector<int> c(a);
                for (int i = 0; i < n; i++) if (fl >> i & 1) c[i] = U.amax * D - c[i];
                for (int x = 0; x < nl; x++) {  // the points x < nl have zeros in the coordinates h, ..., n-1
                    lo[x] = 0;
                    for (int i = 0; i < h; i++) lo[x] += (D * U.pt[x][i] - c[i]) * (D * U.pt[x][i] - c[i]);
                }
                for (int x = 0; x < nh; x++) {
                    hi[x] = 0;
                    for (int i = h; i < n; i++) hi[x] += (D * U.pt[x * nl][i] - c[i]) * (D * U.pt[x * nl][i] - c[i]);
                }
                Bits b;
                for (int y = 0, x = 0; y < nh; y++)
                    for (int z = 0; z < nl; z++, x++) b.w[x >> 6] |= (uint64_t)(lo[z] + hi[y] <= T) << (x & 63);
                cov.push_back(b);
                for (int i = 0; i < n; i++) cen.push_back((int16_t)c[i]);
            }
        } while (std::next_permutation(a.begin(), a.end()));
    }
};

// Points to be covered: bits 0 .. M-1; a point of weight w is represented by w bits, so the search prefers to cover it.
template <int NW>
struct Disc {
    typedef std::array<uint64_t, NW> W;
    std::vector<W> s;
    std::vector<int> id;                  // index in the dictionary
    std::vector<std::vector<int>> with;   // balls that contain a bit
    int M = 0, C;
    W full{}, first{};                    // first: one bit per point
    std::vector<int> point;               // bit -> point

    static int pc(const W& a) {
        int c = 0;
        for (int z = 0; z < NW; z++) c += __builtin_popcountll(a[z]);
        return c;
    }

    // use: numbers of the balls to choose from; more: other balls, all of them are used, their numbers follow those of the dictionary
    Disc(const Dict& d, const std::vector<int>& use, const std::vector<Bits>& more, const Bits& A, const Bits& B, int wB, int C_, int cap) : C(C_) {
        std::vector<int> at(MAXV, -1), len(MAXV, 0);
        A.each([&](int v) {
            at[v] = M, len[v] = B[v] ? wB : 1;
            for (int q = 0; q < len[v]; q++) point.push_back(v), full[M >> 6] |= 1ull << (M & 63), M++;
            first[at[v] >> 6] |= 1ull << (at[v] & 63);
        });
        // the `cap` largest traces, without repetitions
        const size_t N0 = use.size();
        std::vector<int> c(N0);
        std::vector<long> h(MAXV + 1, 0);
        for (size_t i = 0; i < N0; i++) h[c[i] = d.cov[use[i]].count_and(A)]++;
        int least = MAXV;
        for (long tot = 0; least > 2 && tot + h[least] <= cap; least--) tot += h[least];
        std::vector<std::pair<W, int>> t;
        auto trace = [&](const Bits& b, int number) {
            W w{};
            (b & A).each([&](int v) { for (int q = 0; q < len[v]; q++) w[(at[v] + q) >> 6] |= 1ull << ((at[v] + q) & 63); });
            t.emplace_back(w, number);
        };
        for (size_t i = 0; i < N0; i++) if (c[i] > least) trace(d.cov[use[i]], use[i]);
        for (size_t i = 0; i < more.size(); i++) if (more[i].count_and(A) > 2) trace(more[i], (int)(d.size() + i));
        std::sort(t.begin(), t.end());
        for (size_t i = 0; i < t.size(); i++)
            if (!i || t[i].first != t[i - 1].first) s.push_back(t[i].first), id.push_back(t[i].second);
        with.assign(M, {});
        for (size_t i = 0; i < s.size(); i++)
            for (int z = 0; z < NW; z++)
                for (uint64_t x = s[i][z]; x; x &= x - 1) with[z * 64 + __builtin_ctzll(x)].push_back((int)i);
    }

    // Calls offer(balls, uncovered points as a bit mask, their weighted number) for every state that is as good as the best one
    // so far; offer returns true to stop. Returns the number of moves.
    template <class F>
    long search(long moves, gls::Rng& r, F offer) {
        const int N = (int)s.size();
        if (!N) return 0;
        long used = 0;
        std::vector<int> cur(C), dcur(C);
        std::vector<long> tabu(C);
        std::vector<W> U(C);
        std::vector<int> js(C), base(C);
        int best = 1 << 30;
        while (used < moves) {
            W un = full;
            for (int j = 0; j < C; j++) {
                int b = 0, bc = -1;
                for (int q = 0; q < 400; q++) {
                    const int i = (int)r.below(N);
                    int c = 0;
                    for (int z = 0; z < NW; z++) c += __builtin_popcountll(s[i][z] & un[z]);
                    if (c > bc) bc = c, b = i;
                }
                cur[j] = b;
                for (int z = 0; z < NW; z++) un[z] &= ~s[b][z];
            }
            used += 5;
            std::fill(tabu.begin(), tabu.end(), 0);
            int top = 1 << 30;
            long since = 0;
            for (long it = 1; since < 1500 && used < moves; it++, since++, used++) {
                W one{}, two{};
                for (int j = 0; j < C; j++)
                    for (int z = 0; z < NW; z++) two[z] |= one[z] & s[cur[j]][z], one[z] |= s[cur[j]][z];
                for (int z = 0; z < NW; z++) un[z] = full[z] & ~one[z];
                const int u = pc(un);
                if (u < top) top = u, since = 0;
                if (u <= best) {
                    best = u;
                    for (int j = 0; j < C; j++) dcur[j] = id[cur[j]];
                    if (offer(dcur, un, u)) return used;
                }
                if (!u) return used;
                int k = (int)r.below(u), x = 0;
                for (int z = 0; z < NW; z++) {
                    const int c = __builtin_popcountll(un[z]);
                    if (k < c) {
                        uint64_t w = un[z];
                        while (k--) w &= w - 1;
                        x = z * 64 + __builtin_ctzll(w);
                        break;
                    }
                    k -= c;
                }
                int nj = 0;
                for (int j = 0; j < C; j++) {
                    if (tabu[j] > it) continue;
                    for (int z = 0; z < NW; z++) U[nj][z] = un[z] | (s[cur[j]][z] & ~two[z]);  // uncovered without ball j
                    base[nj] = pc(U[nj]), js[nj++] = j;
                }
                int bv = -1, bi = 0, bj = 0, ties = 0;
                for (int i : with[x]) {
                    const W& a = s[i];
                    for (int q = 0; q < nj; q++) {
                        int c = 1 << 20;
                        for (int z = 0; z < NW; z++) c += __builtin_popcountll(a[z] & U[q][z]);
                        c -= base[q];
                        if (c > bv) bv = c, bi = i, bj = q, ties = 1;
                        else if (c == bv && r.below(++ties) == 0) bi = i, bj = q;
                    }
                }
                if (bv < 0) break;
                cur[js[bj]] = bi;
                tabu[js[bj]] = it + 2 + r.below(4);
            }
        }
        return used;
    }
};

}  // namespace gt
