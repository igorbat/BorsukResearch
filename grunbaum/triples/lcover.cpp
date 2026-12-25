// lcover n w TYPES C seconds threads [maxorb, 200000 by default] [seed, 1 by default]: covers of all w-subsets of {1..n} by C images of the families of TYPES (local search with tabu).
// Prints the least number of sets left uncovered; a full cover is printed, one line BALL for each ball (see covers.py).
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>
constexpr int W = 16;  // 1024 sets at most
struct B {
    std::array<uint64_t, W> a{};
    void set(int i) { a[i >> 6] |= 1ull << (i & 63); }
    bool operator[](int i) const { return a[i >> 6] >> (i & 63) & 1; }
    bool operator==(const B& o) const { return a == o.a; }
};
struct H { size_t operator()(const B& b) const { uint64_t h = 1469598103934665603ull; for (uint64_t x : b.a) h = (h ^ x) * 1099511628211ull, h ^= h >> 29; return h; } };
int main(int argc, char** argv) {
    const int n = std::atoi(argv[1]), w = std::atoi(argv[2]), C = std::atoi(argv[4]), T = std::atoi(argv[6]);
    const double secs = std::atof(argv[5]);
    const size_t maxorb = argc > 7 ? (size_t)std::atof(argv[7]) : 200000;
    const uint64_t seed = argc > 8 ? (uint64_t)std::atol(argv[8]) : 1;
    std::vector<uint32_t> set;
    std::vector<int> idx(1u << n, -1);
    for (uint32_t m = 0; m < 1u << n; m++) if (__builtin_popcount(m) == w) idx[m] = (int)set.size(), set.push_back(m);
    const int V = (int)set.size(), words = (V + 63) / 64;
    // the permutation (i i+1) on the sets
    std::vector<std::vector<int>> gen;
    for (int i = 0; i + 1 < n; i++) {
        std::vector<int> g((size_t)V);
        for (int v = 0; v < V; v++) { uint32_t m = set[(size_t)v]; const uint32_t a = m >> i & 1, b = m >> (i + 1) & 1; m &= ~(3u << i); g[(size_t)v] = idx[m | b << i | a << (i + 1)]; }
        gen.push_back(g);
    }
    std::vector<B> D;
    std::vector<int> type;
    std::ifstream in(argv[3]);
    std::mt19937_64 r0(seed);
    int t = 0;
    for (std::string l; std::getline(in, l); t++) {
        B b;
        std::stringstream s(l);
        for (std::string x; s >> x;) b.set(idx[(uint32_t)std::stoul(x, nullptr, 16)]);
        std::unordered_set<B, H> seen{b};
        std::vector<B> orb{b};
        for (size_t q = 0; q < orb.size() && orb.size() < maxorb; q++) for (auto& g : gen) {
            B c;
            for (int i = 0; i < words; i++) for (uint64_t x = orb[q].a[(size_t)i]; x; x &= x - 1) c.set(g[(size_t)(64 * i + __builtin_ctzll(x))]);
            if (seen.insert(c).second) orb.push_back(c);
        }
        std::printf("type %d: %zu images%s\n", t, orb.size(), orb.size() >= maxorb ? " (cut)" : "");
        for (auto& c : orb) D.push_back(c), type.push_back(t);
    }
    std::vector<std::vector<int>> has((size_t)V);
    for (size_t d = 0; d < D.size(); d++) for (int v = 0; v < V; v++) if (D[d][v]) has[(size_t)v].push_back((int)d);
    std::printf("n=%d w=%d C=%d: %d sets, %zu balls, %zu contain a given set\n", n, w, C, V, D.size(), has[0].size());
    std::fflush(stdout);
    std::atomic<int> best{V};
    std::atomic<long> steps{0};
    std::mutex mu;
    std::vector<int> sol;
    const auto t0 = std::chrono::steady_clock::now();
    auto now = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    auto work = [&](int id) {
        std::mt19937_64 r(seed * 7919 + (uint64_t)id);
        while (now() < secs && best > 0) {
            std::vector<int> cur((size_t)C);
            for (int& x : cur) x = (int)(r() % D.size());
            std::vector<int> tabu((size_t)C, 0);
            int mine = V;
            long last = 0;
            for (long it = 1; now() < secs && best > 0 && it - last < 3000; it++) {
                steps++;
                B one, two;  // covered at least once, at least twice
                for (int x : cur) for (int i = 0; i < words; i++) two.a[(size_t)i] |= one.a[(size_t)i] & D[(size_t)x].a[(size_t)i], one.a[(size_t)i] |= D[(size_t)x].a[(size_t)i];
                std::vector<int> open;
                for (int v = 0; v < V; v++) if (!one[v]) open.push_back(v);
                if ((int)open.size() < mine) mine = (int)open.size(), last = it;
                if (mine < best) {
                    std::lock_guard<std::mutex> g(mu);
                    if (mine < best) best = mine, sol = cur;
                }
                if (open.empty()) return;
                const int x = open[r() % open.size()];
                std::vector<B> only((size_t)C);
                std::vector<int> size((size_t)C);
                for (int j = 0; j < C; j++) for (int i = 0; i < words; i++) only[(size_t)j].a[(size_t)i] = D[(size_t)cur[(size_t)j]].a[(size_t)i] & ~two.a[(size_t)i], size[(size_t)j] += __builtin_popcountll(only[(size_t)j].a[(size_t)i]);
                int bv = 1 << 30, bj = 0, bb = 0, ties = 0;
                const auto& list = has[(size_t)x];
                const size_t many = std::min<size_t>(list.size(), 4000), from = r() % list.size();
                for (size_t q = 0; q < many; q++) {
                    const int b = list[(from + q * (list.size() / many)) % list.size()];
                    const B& y = D[(size_t)b];
                    int gain = 0;
                    for (int i = 0; i < words; i++) gain += __builtin_popcountll(y.a[(size_t)i] & ~one.a[(size_t)i]);
                    for (int j = 0; j < C; j++) if (tabu[(size_t)j] < it) {
                        if (size[(size_t)j] - gain - size[(size_t)j] > bv) continue;
                        int keep = 0;
                        for (int i = 0; i < words; i++) keep += __builtin_popcountll(only[(size_t)j].a[(size_t)i] & y.a[(size_t)i]);
                        const int v = size[(size_t)j] - keep - gain;
                        if (v < bv) bv = v, bj = j, bb = b, ties = 1;
                        else if (v == bv && r() % (uint64_t)++ties == 0) bj = j, bb = b;
                    }
                }
                cur[(size_t)bj] = bb, tabu[(size_t)bj] = (int)(it + 1 + (long)(r() % 4));
            }
        }
    };
    std::vector<std::thread> th;
    for (int i = 0; i < T; i++) th.emplace_back(work, i);
    for (auto& x : th) x.join();
    std::printf("C=%d: least number left %d, %ld steps, %.1f s; types used:", C, best.load(), steps.load(), now());
    for (int x : sol) std::printf(" %d", type[(size_t)x]);
    std::printf("\n");
    if (best == 0) for (int x : sol) {  // one ball per line, its sets as hexadecimal masks
        std::printf("BALL");
        for (int v = 0; v < V; v++) if (D[(size_t)x][v]) std::printf(" %x", set[(size_t)v]);
        std::printf("\n");
    }
}
