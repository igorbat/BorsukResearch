// Independent from-scratch check of a colouring of a vertex set of {-1,0,1}^n: no engine code, no adjacency
// from the search. Decodes every vertex id (trit t_i = (v / 3^i) % 3, coordinate t_i - 1), recomputes the
// squared distance of every pair, counts monochromatic pairs at distance^2 == k2, checks colours are in
// 1..ncolors, ids are distinct and the first `tip` vertices (base) carry colours 1..tip.
#pragma once

#include <string>
#include <vector>

namespace colcheck {

struct Report {
    bool ok = false;
    long long pairs_checked = 0, edges = 0, conflicts = 0;
    std::string msg;
};

inline Report check_colouring(const std::vector<int>& verts, const std::vector<int>& colours, int n, int k2,
                              int ncolors, int tip) {
    Report r;
    const size_t N = verts.size();
    if (colours.size() != N) { r.msg = "size mismatch"; return r; }
    std::vector<signed char> x(N * (size_t)n);
    int maxid = 1;
    for (int i = 0; i < n; i++) maxid *= 3;
    std::vector<char> seen((size_t)maxid, 0);
    for (size_t a = 0; a < N; a++) {
        int v = verts[a];
        if (v < 0 || v >= maxid) { r.msg = "vertex id out of range"; return r; }
        if (seen[(size_t)v]++) { r.msg = "duplicate vertex " + std::to_string(v); return r; }
        for (int i = 0; i < n; i++) { x[a * n + i] = (signed char)(v % 3 - 1); v /= 3; }
        if (colours[a] < 1 || colours[a] > ncolors) { r.msg = "colour out of range at " + std::to_string(a); return r; }
    }
    for (int i = 0; i < tip && i < (int)N; i++)
        if (colours[i] != i + 1) { r.msg = "base vertex " + std::to_string(i) + " has colour " + std::to_string(colours[i]); return r; }
    for (size_t a = 0; a < N; a++) {
        const signed char* xa = &x[a * n];
        for (size_t b = a + 1; b < N; b++) {
            const signed char* xb = &x[b * n];
            int s = 0;
            for (int i = 0; i < n; i++) { int d = xa[i] - xb[i]; s += d * d; }
            r.pairs_checked++;
            if (s == k2) {
                r.edges++;
                if (colours[a] == colours[b]) r.conflicts++;
            }
        }
    }
    r.ok = r.conflicts == 0;
    r.msg = r.ok ? "OK" : std::to_string(r.conflicts) + " monochromatic pairs";
    return r;
}

}  // namespace colcheck
