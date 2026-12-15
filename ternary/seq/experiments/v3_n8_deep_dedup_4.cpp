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
const int TL = 1;
const int TL_RETRY = 5;

// All hellish from _3 + pending from _2 (after d=3,k=12 was in progress).
// Strong dedup enabled.
// Order: easier → harder.
const std::vector<std::pair<int,int>> BAD_PAIRS = {
    // Small, high d
    {4, 4}, {5, 4}, {4, 8}, {5, 8}, {4, 12},
    // d=3 moderate
    {3, 14},
    // Medium d=1,2 with k2=8,10
    {1, 8}, {2, 8}, {1, 10}, {2, 10},
    // Big and sparse
    {0, 18}, {1, 18},
    // Medium-large
    {0, 14}, {2, 14}, {2, 16}, {0, 16}, {1, 14}, {1, 16},
    // Densest (k2=12 series)
    {0, 12}, {3, 12}, {1, 12}, {2, 12},
};

int main(int argc, char** argv) {
    KISSAT = argc > 1 ? argv[1] : "/Users/ibatmanov/personal/science/kissat/build/kissat";
    FILENAME = std::string(argc > 2 ? argv[2] : "build") + "/v3_n8_deep_dedup_4.txt";
    std::vector<FuncPtr101> filters = {is_within_101, min_zeros_filter};
    std::string command = KISSAT + " " + FILENAME + " -q --time=" + std::to_string(TL);
    std::string retry_command = KISSAT + " " + FILENAME + " -q --time=" + std::to_string(TL_RETRY);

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

        std::vector<int> sorted = reorder_by_max_elimination_101(all_rem, 0, static_cast<int>(all_rem.size()), N, k2);

        int total = static_cast<int>(sorted.size());
        std::cout << "Start: " << start << ", remaining: " << total << std::endl;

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

        int chunk_size = (total >= 2000) ? lo + 100 : lo + 50;
        std::cout << "Boundary: drop " << lo << ", chunk_size=" << chunk_size << std::endl;

        std::map<int, int> results;
        ConfQueue101 q;
        q.add(Conf101(base, sorted));

        BruteforceSolver101 solver(results, q, filters, command, FILENAME,
                                   N, k2, base.size(), chunk_size, "max_elimination");
        solver.set_extra(d);
        solver.set_strong_dedup(true);
        solver.set_retry_command(retry_command);
        solver.run();
    }

    return 0;
}
