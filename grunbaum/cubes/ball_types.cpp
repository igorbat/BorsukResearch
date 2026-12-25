// Types (up to isometries of the cube) of the maximal subsets of {0,1}^n (q = 2) or {0,1,2}^n (q = 3) that fit into an open or
// closed ball of squared radius k/4. A maximal set consists of all points of its smallest enclosing ball, so a type is the centre
// of that ball up to isometries, with the radius.
// Random centres, then random extension to a maximal set. The list helps the search only (disc.h): nothing in a proof depends on
// it or on its completeness, so double precision is enough here.
// usage: ball_types n q k open|closed seconds file [threads=7]
// A line of the file: size, orbit size, squared radius, centre (n numbers in [0, (q-1)/2], sorted).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <random>
#include <thread>
#include <vector>
typedef std::vector<double> P;

struct Ball {
    P c;
    double r2 = -1;
};

struct Meb {
    int n;
    const std::vector<P>& pt;

    // Ball with all points of R on its boundary; false if they are affinely dependent.
    bool through(const std::vector<int>& R, Ball& b) const {
        if (R.empty()) return b.c.assign(n, 0), b.r2 = -1, true;
        const P& o = pt[R[0]];
        const int m = (int)R.size() - 1;
        double a[12][13];
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                a[i][j] = 0;
                for (int q = 0; q < n; q++) a[i][j] += 2 * (pt[R[i + 1]][q] - o[q]) * (pt[R[j + 1]][q] - o[q]);
            }
            a[i][m] = a[i][i] * 0.5;
        }
        for (int i = 0; i < m; i++) {
            int p = i;
            for (int j = i; j < m; j++) if (std::fabs(a[j][i]) > std::fabs(a[p][i])) p = j;
            if (std::fabs(a[p][i]) < 1e-9) return false;
            for (int q = 0; q <= m; q++) std::swap(a[i][q], a[p][q]);
            for (int j = 0; j < m; j++) {
                if (j == i) continue;
                const double f = a[j][i] / a[i][i];
                for (int q = i; q <= m; q++) a[j][q] -= f * a[i][q];
            }
        }
        b.c = o, b.r2 = 0;
        for (int i = 0; i < m; i++) for (int q = 0; q < n; q++) b.c[q] += a[i][m] / a[i][i] * (pt[R[i + 1]][q] - o[q]);
        for (int q = 0; q < n; q++) b.r2 += (b.c[q] - o[q]) * (b.c[q] - o[q]);
        return true;
    }
    double d2(int x, const P& c) const {
        double s = 0;
        for (int q = 0; q < n; q++) s += (pt[x][q] - c[q]) * (pt[x][q] - c[q]);
        return s;
    }
    void welzl(std::vector<int>& L, int N, std::vector<int>& R, Ball& b) const {
        if (!through(R, b) || (int)R.size() == n + 1) return;
        for (int i = 0; i < N; i++)
            if (const int x = L[i]; b.r2 < 0 || d2(x, b.c) > b.r2 + 1e-9) {
                R.push_back(x);
                welzl(L, i, R, b);
                R.pop_back();
                L.erase(L.begin() + i), L.insert(L.begin(), x);
            }
    }
    // Smallest enclosing ball of X and y; core: a few points that determine it (kept between calls).
    Ball run(const std::vector<int>& X, int y, std::vector<int> core, std::vector<int>* out = nullptr) const {
        if (y >= 0) core.push_back(y);
        for (;;) {
            Ball b;
            std::vector<int> L = core, R;
            welzl(L, (int)L.size(), R, b);
            int far = -1;
            double fd = b.r2 + 1e-9;
            for (int x : X)
                if (const double d = d2(x, b.c); d > fd) fd = d, far = x;
            if (far < 0) {
                core.erase(std::remove_if(core.begin(), core.end(), [&](int x) { return d2(x, b.c) < b.r2 - 1e-7; }), core.end());
                if (out) *out = core;
                return b;
            }
            core.push_back(far);
        }
    }
};

int main(int argc, char** argv) {
    if (argc < 7) return std::fprintf(stderr, "usage: ball_types n q k open|closed seconds file [threads=7]\n"), 2;
    const int n = std::atoi(argv[1]), q = std::atoi(argv[2]), k = std::atoi(argv[3]), nt = argc > 7 ? std::atoi(argv[7]) : 7;
    const bool open = argv[4][0] == 'o';
    const double lim = std::atof(argv[5]), Rq = k * 0.25, top = q - 1;
    int V = 1;
    for (int i = 0; i < n; i++) V *= q;
    std::vector<P> pt(V, P(n));
    for (int x = 0; x < V; x++) for (int i = 0, y = x; i < n; i++, y /= q) pt[x][i] = y % q;
    const Meb M{n, pt};
    auto fits = [&](double r2) { return open ? r2 < Rq - 1e-6 : r2 < Rq + 1e-6; };
    struct T { long cnt = 0; size_t size; double r2, orbit; };
    std::map<std::vector<long>, T> types;  // key: the sorted centre in units of 1e-5
    std::mutex mu;
    long total = 0;
    const auto t0 = std::chrono::steady_clock::now();
    auto work = [&](int t) {
        std::mt19937_64 g(t + 1);
        std::uniform_real_distribution<double> U(0, 1);
        while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < lim) {
            // a centre with few different coordinates
            P lv(1 + g() % 3), c(n);
            for (auto& v : lv) v = g() % 3 ? U(g) * top : 0.5 * (g() % (2 * q - 1));
            for (auto& v : c) v = lv[g() % lv.size()] + (g() % 8 ? 0 : 0.02 * U(g));
            std::vector<int> X, core;
            std::vector<char> in(V, 0);
            for (int x = 0; x < V; x++) if (M.d2(x, c) < Rq - 1e-6) X.push_back(x), in[x] = 1;
            if ((int)X.size() < 2) continue;
            Ball b = M.run(X, -1, {X[0]}, &core);
            for (bool ch = true; ch;) {
                ch = false;
                for (int x = 0; x < V; x++) if (!in[x] && M.d2(x, b.c) <= b.r2 + 1e-7) in[x] = 1, X.push_back(x);
                std::vector<int> cand;
                for (int x = 0; x < V; x++) {
                    if (in[x]) continue;
                    const double D2 = M.d2(x, b.c), h = (D2 - b.r2) * 0.5;  // the ball of X + x has r2 >= b.r2 + h^2 / D2
                    if (fits(b.r2 + h * h / D2 - 1e-7)) cand.push_back(x);
                }
                std::shuffle(cand.begin(), cand.end(), g);
                for (int y : cand) {
                    std::vector<int> cr;
                    const Ball e = M.run(X, y, core, &cr);
                    if (!fits(e.r2)) continue;
                    b = e, core = cr, X.push_back(y), in[y] = 1, ch = true;
                    break;
                }
            }
            std::vector<long> key(n);
            for (int i = 0; i < n; i++) key[i] = std::lround(std::min(b.c[i], top - b.c[i]) * 1e5);
            std::sort(key.begin(), key.end());
            std::lock_guard<std::mutex> l(mu);
            total++;
            T& z = types[key];
            if (z.cnt++) continue;
            z.r2 = b.r2, z.size = X.size(), z.orbit = 1;
            for (int i = 0, run = 0; i < n; i++) {
                run = i && key[i] == key[i - 1] ? run + 1 : 1;
                z.orbit *= (i + 1.0) / run * (std::labs(2 * key[i] - std::lround(top * 1e5)) <= 1 ? 1 : 2);
            }
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < nt; t++) th.emplace_back(work, t);
    for (auto& t : th) t.join();
    std::vector<std::pair<std::vector<long>, T>> v(types.begin(), types.end());
    std::sort(v.begin(), v.end(), [](auto& a, auto& b) { return a.second.orbit != b.second.orbit ? a.second.orbit < b.second.orbit : a.second.size > b.second.size; });
    std::FILE* f = std::fopen(argv[6], "w");
    if (!f) return std::perror(argv[6]), 2;
    double sum = 0;
    long once = 0;
    for (auto& [c, z] : v) {
        std::fprintf(f, "%zu %.0f %.6f", z.size, z.orbit, z.r2);
        for (long x : c) std::fprintf(f, " %.5f", x * 1e-5);
        std::fprintf(f, "\n");
        sum += z.orbit, once += z.cnt == 1;
    }
    std::fclose(f);
    std::printf("n=%d q=%d k=%d %s: %ld samples, %zu types (seen once: %ld), %.3g sets; smallest orbits (size x orbit):", n, q, k, argv[4], total,
                v.size(), once, sum);
    for (size_t i = 0; i < v.size() && i < 9; i++) std::printf(" %zux%.0f", v[i].second.size, v[i].second.orbit);
    std::printf("\n");
}
