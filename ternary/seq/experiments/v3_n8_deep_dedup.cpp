#include <iostream>
#include <vector>
#include <utility>
#include "../core.h"
#include "../sat.h"
#include "../bruteforce.h"

const int N = 8;
const int N3 = POW3[N];

std::string KISSAT;
std::string FILENAME;
const int TL = 5;

const std::vector<std::pair<int,int>> BAD_PAIRS = {
    {0, 6},
    {0, 8},
    {0, 10},
    {0, 12},
    {0, 14},
    {0, 16},
    {0, 18},
    {1, 4},
    {1, 6},
    {1, 8},
    {1, 10},
    {1, 12},
    {1, 14},
    {1, 16},
    {1, 18},
    {2, 4},
    {2, 8},
    {2, 10},
    {2, 12},
    {2, 14},
    {2, 16},
    {3, 4},
    {3, 8},
    {3, 12},
    {3, 14},
    {4, 4},
    {4, 8},
    {4, 12},
    {5, 4},
    {5, 8},
};

int main(int argc, char** argv) {
    KISSAT = argc > 1 ? argv[1] : "/Users/ibatmanov/personal/science/kissat/build/kissat";
    FILENAME = std::string(argc > 2 ? argv[2] : "build") + "/v3_n8_deep_dedup.txt";
    std::vector<FuncPtr101> filters = {is_within_101, min_zeros_filter};
    std::string command = KISSAT + " " + FILENAME + " -q --time=" + std::to_string(TL);

    for (auto [d, k2] : BAD_PAIRS) {
        std::cout << "\n========== d=" << d << " k2=" << k2 << " ==========" << std::endl;

        int start = -1;
        for (int i = 0; i < N3; i++) {
            if (num_zeros(i, N) == d) { start = i; break; }
        }

        std::vector<int> base = {start};

        std::vector<int> all_rem;
        for (int i = 0; i < N3; i++) {
            if (i == start) continue;
            if (is_allowed_101(i, base, N, k2, filters, d))
                all_rem.push_back(i);
        }

        // Sort by max_elimination (greedy)
        std::vector<int> sorted = reorder_by_max_elimination_101(all_rem, 0, static_cast<int>(all_rem.size()), N, k2);

        int total = static_cast<int>(sorted.size());
        std::cout << "Start: " << start << ", remaining: " << total << std::endl;

        // Binary search: lo..right of sorted are kept, try to color {start} + sorted[mid..total)
        // lo=0 means keep all, hi=total/2
        int lo = 0, hi = total / 2;

        while (lo < hi) {
            int mid = (lo + hi) / 2;
            std::vector<int> verts = {start};
            verts.insert(verts.end(), sorted.begin() + mid, sorted.end());

            bool ok = is_colorable_101(verts, 1, N + 1, k2, N, KISSAT, FILENAME, TL);
            if (ok) {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }

        int chunk_size = lo + 5;
        std::cout << "Boundary: drop " << lo << ", chunk_size=" << chunk_size << std::endl;

        // Run bruteforce once with this chunk_size, dedup ENABLED
        std::map<int, int> results;
        ConfQueue101 q;
        q.add(Conf101(base, sorted));

        BruteforceSolver101 solver(results, q, filters, command, FILENAME,
                                   N, k2, base.size(), chunk_size, "max_elimination");
        solver.set_extra(d);
        // dedup is enabled by default
        solver.run();
    }

    return 0;
}
