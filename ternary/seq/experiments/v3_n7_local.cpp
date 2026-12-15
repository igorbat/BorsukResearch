#include <iostream>
#include <vector>
#include <set>
#include "../core.h"
#include "../sat.h"

const int N = 7;
const int N3 = POW3[N];

std::string KISSAT;
std::string FILENAME;

int main(int argc, char** argv) {
    KISSAT = argc > 1 ? argv[1] : "/Users/ibatmanov/personal/science/kissat/build/kissat";
    FILENAME = std::string(argc > 2 ? argv[2] : "build") + "/v3_n7.txt";
    std::vector<FuncPtr101> filters = {is_within_101, min_zeros_filter};
    std::vector<std::pair<int,int>> all_bad;

    for (int d = 0; d <= N; d++) {
        std::cout << "\n========== corner_degree d=" << d << " (num_zeros >= " << d << ") ==========" << std::endl;

        int start = -1;
        for (int i = 0; i < N3; i++) {
            if (num_zeros(i, N) == d) { start = i; break; }
        }
        if (start == -1) {
            std::cout << "No vertex with num_zeros=" << d << ", skip" << std::endl;
            continue;
        }

        std::vector<int> base = {start};

        std::set<int> k2_set;
        for (int i = 0; i < N3; i++) {
            if (i == start) continue;
            int dd = dist2(start, i, N);
            if (is_allowed_101(i, base, N, dd, filters, d))
                k2_set.insert(dd);
        }

        std::vector<int> failed_k2;

        for (int k2 : k2_set) {
            std::vector<int> verts = {start};
            for (int i = 0; i < N3; i++) {
                if (i == start) continue;
                if (is_allowed_101(i, base, N, k2, filters, d))
                    verts.push_back(i);
            }

            if (verts.size() <= 1) continue;

            int edges = 0;
            for (size_t a = 0; a < verts.size(); a++)
                for (size_t b = a + 1; b < verts.size(); b++)
                    if (dist2(verts[a], verts[b], N) == k2) edges++;

            std::cout << "k2=" << k2 << ": " << verts.size() << " verts, " << edges << " edges -> ";
            std::cout.flush();

            if (edges == 0) {
                std::cout << "no edges, trivially 1-colorable" << std::endl;
                continue;
            }

            bool ok = is_colorable_101(verts, 1, N + 1, k2, N, KISSAT, FILENAME, 5);
            if (ok) {
                std::cout << "SAT in " << N + 1 << " colors" << std::endl;
            } else {
                std::cout << "FAILED (UNSAT/TIMEOUT) in " << N + 1 << " colors" << std::endl;
                failed_k2.push_back(k2);
            }
        }

        std::cout << "--- Failed k2 for d=" << d << ": ";
        if (failed_k2.empty()) {
            std::cout << "None!" << std::endl;
        } else {
            for (int k2 : failed_k2) std::cout << k2 << " ";
            std::cout << std::endl;
        }
        for (int k2 : failed_k2) all_bad.push_back({d, k2});
    }

    std::cout << "\n=== Copy-paste for _deep ===" << std::endl;
    std::cout << "const std::vector<std::pair<int,int>> BAD_PAIRS = {" << std::endl;
    for (auto [d, k2] : all_bad) {
        std::cout << "    {" << d << ", " << k2 << "}," << std::endl;
    }
    std::cout << "};" << std::endl;

    return 0;
}
