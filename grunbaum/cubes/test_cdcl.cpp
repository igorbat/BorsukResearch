// Test of cdcl.h: random formulas with clauses and excluded pairs. The answers with and without set_pairs() agree, every model satisfies the
// formula, every refutation is checked step by step, and the clauses that it names are contradictory by themselves.
// usage: test_cdcl [formulas] [seed]
#include <cstdio>
#include <cstdlib>
#include <set>

#include "cdcl.h"
#include "ls.h"

typedef std::vector<cdcl::Lit> Clause;

static bool follows(const cdcl::Solver::Derived& d, const std::vector<Clause>& given, const std::vector<Clause>& derived, const std::vector<std::vector<char>>& pair, int n) {
    std::vector<signed char> val(2 * n, 0);
    auto yes = [&](int l) { val[l] = 1, val[l ^ 1] = -1; };
    for (int l : d.c) yes(l ^ 1);
    for (int64_t s : d.why) {
        const int64_t x = cdcl::Solver::number(s);
        Clause c;
        if (cdcl::Solver::kind(s) == cdcl::Solver::PAIRED) {
            const int v = (int)(x / n), u = (int)(x % n);
            if (!pair[v][u]) return false;
            c = {2 * v + 1, 2 * u + 1};
        } else c = cdcl::Solver::kind(s) == cdcl::Solver::GIVEN ? given[x] : derived[x];
        int open = 0, last = -1;
        bool sat = false;
        for (int l : c) if (val[l] > 0) sat = true; else if (!val[l] && l != last) open++, last = l;
        if (sat || open > 1) { std::printf("a step without effect\n"); return false; }
        if (open == 0) return true;
        yes(last);
    }
    return false;
}

int main(int argc, char** argv) {
    const int runs = argc > 1 ? std::atoi(argv[1]) : 200;
    gls::Rng r(argc > 2 ? std::atoi(argv[2]) : 1);
    int sat = 0, unsat = 0;
    long given_all = 0, needed_all = 0, steps = 0;
    for (int run = 0; run < runs; run++) {
        const int n = 40 + r.below(80), wide = 4 + r.below(8);
        std::vector<Clause> f;
        std::vector<std::vector<char>> pair(n, std::vector<char>(n, 0));
        std::vector<std::vector<int>> adj(n);
        const int per = 10 + r.below(25);  // per cent of excluded pairs
        for (int a = 0; a < n; a++) for (int b = 0; b < a; b++) if (r.below(100) < per) pair[a][b] = pair[b][a] = 1, adj[a].push_back(b), adj[b].push_back(a);
        cdcl::Options o;
        o.phase = r.below(4), o.glue = r.below(2) * 3, o.keep = 100 + r.below(1000), o.more = r.below(2) * 100, o.deep = r.below(2), o.track = 2, o.lazy = r.below(2);
        const bool plain = o.lazy;  // lazy variables are allowed only if no clause that is given has a negation
        cdcl::Solver A(n, o);
        A.set_pairs(adj);
        o.track = 0, o.lazy = false;
        cdcl::Solver B(n, o);
        for (int a = 0; a < n; a++) for (int b : adj[a]) if (b < a) B.add({2 * a + 1, 2 * b + 1});
        int s = 1;
        for (int step = 0; s == 1 && step < 2000; step++) {  // clauses are added until there is a contradiction, some between the calls
            const int more = 1 + r.below(12);
            for (int q = 0; q < more; q++) {
                Clause c;
                const int w = std::max<int>(1, wide - 2 + (int)r.below(5) - (r.below(40) == 0 ? wide : 0));
                for (int z = 0; z < w; z++) c.push_back(2 * r.below(n) + (!plain && r.below(12) == 0));
                f.push_back(c), A.add(c), B.add(c);
            }
            do s = A.solve(r.below(3) ? -1 : 20); while (s < 0);
            const int t = B.solve();
            if (s != t) return std::printf("answers %d %d\n", s, t), 1;
            if (s == 1) {
                sat++;
                for (auto& c : f) {
                    bool ok = false;
                    for (int l : c) ok = ok || A.model[l >> 1] == !(l & 1);
                    if (!ok) return std::printf("a model violates a clause\n"), 1;
                }
                for (int a = 0; a < n; a++) for (int b : adj[a]) if (A.model[a] && A.model[b]) return std::printf("a model has an excluded pair\n"), 1;
            }
        }
        if (s) continue;
        unsat++;
        std::vector<Clause> derived;
        const auto p = A.refutation();
        for (auto& d : p) {
            if (!follows(d, f, derived, pair, n)) return std::printf("run %d: a derived clause does not follow\n", run), 1;
            derived.resize(d.id + 1), derived[d.id] = d.c, steps += (long)d.why.size();
        }
        if (p.empty() || !p.back().c.empty()) return std::printf("no empty clause\n"), 1;
        const auto need = A.needed();
        cdcl::Solver C(n, o);
        C.set_pairs(adj);
        for (int i : need) C.add(f[i]);
        if (C.solve() != 0) return std::printf("the needed clauses are not contradictory\n"), 1;
        given_all += (long)f.size(), needed_all += (long)need.size();
    }
    std::printf("ALL OK: %d models, %d refutations, %ld of %ld clauses needed, %ld steps\n", sat, unsat, needed_all, given_all, steps);
}
