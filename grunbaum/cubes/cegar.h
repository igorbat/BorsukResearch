// Closing a node (S, A) with a SAT solver instead of a tree.
//
// Question: is every V with S <= V <= A of squared diameter <= k covered by C balls? Variables: the points of A \ S. Clauses:
//   pairs of points at squared distance > k exclude each other;
//   a family K of C balls that covers S leaves H = A \ K: every V that K does not cover contains a point of H.
// The solver proposes a set E that satisfies all clauses found so far; a local search looks for C balls that cover E and leave as
// little of A as possible, which gives the next clause. The node is closed when the clauses are unsatisfiable: then every V is covered
// by one of the families. If no family is found for E, the set E is returned as a possible hard core.
#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <memory>
#include <unordered_map>
#include <string>
#include <vector>

#include "cdcl.h"
#include "cores.h"
#include "disc.h"
#include "polish.h"

namespace gt {

struct CegarParams {
    int cap = 20000;    // traces of the dictionary
    int starts = 4;     // families of the pool from which a search starts
    int moves = 30;     // moves of a search over the traces
    int pmoves = 100;   // moves of a repair
    int wE = 30;        // weight of the points of E
    int ext = 10;
    int tries = 3;      // searches, each twice as long as the last one, before the exact test
    CoreLibrary* lib = nullptr;  // not null: cores are reduced, compared with the library and excluded, and the search goes on
    cdcl::Options sat;
    bool sure = false;  // the exact test (slow for more than 30 points); otherwise a set for which the searches fail is called a core
    int slack = 0;      // a family may leave so many points of E (0 or 1)
    int batch = 4;      // families of the store added for one set E
    std::vector<std::vector<int>>* log = nullptr;  // tests: all clauses
    double drop = 0;    // > 0: seconds for the reduction of a set that no family covers
};

// Families of C balls found by one worker, for all its nodes: the clause of a family holds for every node whose S it covers.
struct FamilyStore {
    explicit FamilyStore(size_t cap) : cap_(cap) {}
    std::vector<Bits> cov;
    std::vector<std::vector<gls::Centre>> fam;
    void put(const std::vector<gls::Centre>& f, const Bits& c) {
        if (cov.size() < cap_) return cov.push_back(c), fam.push_back(f);
        cov[next_] = c, fam[next_] = f, next_ = (next_ + 1) % cap_;
    }

   private:
    size_t cap_, next_ = 0;
};

struct CegarResult {
    int status = -1;  // 1: closed, 0: a core was found, -1: limit
    long iters = 0, conflicts = 0;
    double secs = 0, tsat = 0, tcov = 0, sumH = 0;
    int vars = 0, traces = 0, balls = 0;
    std::vector<int> core;
    long exact = 0, cores = 0, news = 0;  // exact tests, cores excluded, new types
    long stored = 0, useful = 0, found = 0;  // families of the store that cover S; those that gave a clause; families found by a search
    double tset = 0;                         // seconds for the table of traces
    double texact = 0;
};

template <int NW>
class Cegar {
   public:
    typedef std::array<uint64_t, NW> W;
    Cegar(const Universe& U, const Dict& d, const std::vector<int>& use, const std::vector<Bits>& far, int C, int k, bool open, int D, const CegarParams& p,
          const std::vector<int>& S, const Bits& A, FamilyStore* store = nullptr)
        : at_(U.V, -1), k_(k), open_(open), store_(store), d_(d), use_(use), U_(U), C_(C), D_(D), p_(p), T_(gls::threshold(k, D, open)), S_(S) {
        std::vector<int>& at = at_;
        A.each([&](int v) { at[v] = (int)id_.size(), id_.push_back(v); });
        N_ = (int)id_.size();
        for (int i = 0; i < N_; i++) full_[i >> 6] |= 1ull << (i & 63);
        for (int s : S) B_[at[s] >> 6] |= 1ull << (at[s] & 63);
        sat_ = std::make_unique<cdcl::Solver>(N_, p.sat);
        for (int s : S) sat_->add({2 * at[s]});
        if (p_.log) for (int s : S) p_.log->push_back({2 * at[s]});
        for (int i = 0; i < N_; i++) (far[id_[i]] & A).each([&](int y) { if (at[y] < i) { sat_->add({2 * i + 1, 2 * at[y] + 1}); if (p_.log) p_.log->push_back({2 * i + 1, 2 * at[y] + 1}); } });
        A_ = A;
        if (store_) {
            Bits need;
            for (int v : S) need.set(v);
            for (size_t i = 0; i < store_->cov.size(); i++) if (need.count_minus(store_->cov[i]) <= p_.slack) {
                Family f{};
                f.from = (int)i;
                for (int q = 0; q < N_; q++) if (store_->cov[i][id_[q]]) f.cov[q >> 6] |= 1ull << (q & 63);
                pool_.push_back(std::move(f));
            }
            stored_ = pool_.size();
        }
    }
    // The table for the search: the largest traces of the dictionary, none inside another; made when the first search needs it.
    void table() {
        if (ready_) return;
        ready_ = true;
        const double t = now();
        std::vector<std::pair<int, int>> o;
        for (int i : use_) if (const int c = d_.cov[i].count_and(A_); c > 2) o.push_back({-c, i});
        std::stable_sort(o.begin(), o.end(), [](auto& a, auto& b) { return a.first < b.first; });
        with_.assign(N_, {});
        for (auto& [c, i] : o) {
            if ((int)s_.size() >= p_.cap) break;
            W w{};
            (d_.cov[i] & A_).each([&](int v) { w[at_[v] >> 6] |= 1ull << (at_[v] & 63); });
            add_trace(w, d_.centre(i), true);
        }
        std::vector<int> weight(N_, 1);
        polish_ = std::make_unique<Polish>(U_.n, U_.V, U_.pt, U_.dist, id_, weight, C_, k_, open_, D_, U_.amax);
        polish_->ext = p_.ext;
        own_ = N_ ? (int)s_.size() : 0;
        tset_ = now() - t;
    }

    // families: the centres of every family that gave a clause, in order
    CegarResult run(double maxsec, gls::Rng& r, std::vector<std::vector<gls::Centre>>* families = nullptr) {
        CegarResult res;
        const double t0 = now();
        res.vars = N_, res.stored = (long)stored_;
        while (true) {
            double t = now();
            const int q = sat_->solve(20000);
            res.tsat += now() - t;
            if (q == 0) {
                res.status = 1;
                break;
            }
            if (now() - t0 > maxsec) break;
            if (q < 0) continue;
            W E{};
            for (int i = 0; i < N_; i++) if (sat_->model[i]) E[i >> 6] |= 1ull << (i & 63);
            t = now();
            // families of the store that cover E: those that leave the fewest points
            if (stored_) {
                std::vector<std::pair<int, int>> ok;
                for (size_t i = 0; i < stored_; i++) {
                    Family& f = pool_[i];
                    if (f.used) continue;
                    int c = 0, bad = 0;
                    for (int z = 0; z < NW; z++) bad += __builtin_popcountll(E[z] & ~f.cov[z]), c += __builtin_popcountll(full_[z] & ~f.cov[z]);
                    if (bad <= p_.slack) ok.push_back({c, (int)i});
                }
                if (!ok.empty()) {
                    const size_t m = std::min(ok.size(), (size_t)std::max(1, p_.batch));
                    std::partial_sort(ok.begin(), ok.begin() + (long)m, ok.end());
                    for (size_t q = 0; q < m; q++) {
                        Family& f = pool_[ok[q].second];
                        f.used = true, res.useful++;
                        clause(f.cov, res);
                        if (families) families->push_back(store_->fam[f.from]);
                    }
                    res.tcov += now() - t, res.iters++;
                    continue;
                }
            }
            table();
            std::vector<int> best;
            bool found = cover(E, best, r, 1);
            for (int q = 1; q < p_.tries && !found; q++) found = cover(E, best, r, 2 << q);
            res.tcov += now() - t;
            res.iters++;
            if (!found) {
                t = now();
                std::vector<int> K = list(E);
                std::vector<int> image;
                int type = -1;
                if (p_.lib && (type = p_.lib->inside(U_.n, K, image)) >= 0) {
                    K = image, res.cores++;
                } else if (p_.sure && exact(K, best)) {
                    found = true;
                } else {
                    // a minimal core; the points with many close neighbours are tried first, without them the test is fast
                    std::vector<std::pair<int, int>> o;
                    for (int x : K) {
                        int near = 0;
                        for (int y : K) near += 1 << std::max(0, 12 - 2 * __builtin_popcount(x ^ y));
                        o.push_back({-near, x});
                    }
                    std::sort(o.begin(), o.end());
                    for (size_t i = 0; i < K.size(); i++) K[i] = o[i].second;
                    for (size_t i = 0; i < K.size();) {
                        std::vector<int> L = K, b;
                        L.erase(L.begin() + (long)i);
                        W e{};
                        for (int x : L) e[at_[x] >> 6] |= 1ull << (at_[x] & 63);
                        if (cover(e, b, r, 1) || cover(e, b, r, 3) || (p_.sure && exact(L, b))) i++;
                        else K = L;
                    }
                    res.cores++, res.core = K;
                    if (p_.lib) {
                        p_.lib->add(K), res.news++;
                        if (p_.lib->say) { std::string l = "TYPE " + std::to_string(K.size()) + ":"; for (int x : K) l += " " + std::to_string(x); std::printf("%s\n", l.c_str()); }
                    }
                }
                res.exact++, res.texact += now() - t;
                if (!found) {
                    if (!p_.lib) {
                        res.status = 0;
                        break;
                    }
                    std::vector<int> c;
                    for (int x : K) c.push_back(2 * at_[x] + 1);
                    sat_->add(c);
                    continue;
                }
            }
            res.found++;
            W cov{};
            for (int b : best) for (int z = 0; z < NW; z++) cov[z] |= s_[b][z];
            clause(cov, res);
            Family f{};
            f.cov = cov, f.b = best, f.used = true;
            pool_.push_back(f);
            std::vector<gls::Centre> c;
            for (int b : best) c.push_back(cen_[b]);
            if (store_) {
                Bits all;
                for (auto& x : c) for (int v = 0; v < U_.V; v++) if (!all[v] && sq(x, v) <= T_) all.set(v);
                store_->put(c, all);
            }
            if (families) families->push_back(c);
        }
        res.traces = own_, res.tset = tset_;
        res.conflicts = sat_->conflicts, res.secs = now() - t0, res.balls = (int)s_.size() - own_;
        return res;
    }

   private:
    std::vector<int> at_;
    int k_;
    bool open_;
    FamilyStore* store_;
    const Dict& d_;
    const std::vector<int>& use_;
    Bits A_;
    size_t stored_ = 0;  // the first families of pool_ come from the store
    bool ready_ = false;
    double tset_ = 0;
    std::vector<int> list(const W& E) const {
        std::vector<int> L;
        for (int i = 0; i < N_; i++) if (E[i >> 6] >> (i & 63) & 1) L.push_back(id_[i]);
        return L;
    }
    // C balls with centres on the grid that cover L, if the exact test finds a cover
    bool exact(const std::vector<int>& L, std::vector<int>& best) {
        if (L.size() > 60) return false;
        ExactCover x(U_.n, L, k_, open_);
        std::vector<uint64_t> parts;
        if (!x.cover(C_, parts)) return false;
        std::vector<int> b;
        W un{};
        for (int v : L) un[at_[v] >> 6] |= 1ull << (at_[v] & 63);
        for (uint64_t g : parts) {
            gls::Centre a(U_.n);
            const std::vector<double> c = x.centre(g);
            for (int i = 0; i < U_.n; i++) a[i] = (int16_t)std::lround(c[i] * D_);
            b.push_back(trace_of(a));
            for (int z = 0; z < NW; z++) un[z] &= ~s_[b.back()][z];
        }
        while ((int)b.size() < C_) b.push_back(b[0]);
        for (int z = 0; z < NW; z++) if (un[z]) return false;  // rounding: the cover is not on the grid
        best = b;
        return true;
    }
    struct Family { W cov; std::vector<int> b; int from = -1; bool used = false; };  // b: traces; from: place in the store
    const Universe& U_;
    int C_, D_, N_ = 0, own_ = 0;
    CegarParams p_;
    long T_;
    std::vector<int> S_, id_;
    W full_{}, B_{};
    std::vector<W> s_;                    // traces on A
    std::vector<gls::Centre> cen_;
    std::vector<std::vector<int>> with_;  // traces that contain a point
    std::unordered_map<uint64_t, int> known_;
    std::vector<Family> pool_;
    std::unique_ptr<cdcl::Solver> sat_;
    std::unique_ptr<Polish> polish_;

    void clause(const W& cov, CegarResult& res) {
        std::vector<int> c;
        for (int z = 0; z < NW; z++) for (uint64_t x = full_[z] & ~cov[z]; x; x &= x - 1) c.push_back(2 * (z * 64 + __builtin_ctzll(x)));
        res.sumH += (double)c.size();
        if (p_.slack) sat_->add_two(c);
        else sat_->add(c);
        if (p_.log) p_.log->push_back(c);
    }
    long sq(const gls::Centre& a, int v) const {
        long s = 0;
        for (int j = 0; j < U_.n; j++) s += ((long)D_ * U_.pt[v][j] - a[j]) * ((long)D_ * U_.pt[v][j] - a[j]);
        return s;
    }

    static double now() { return 1e-9 * (double)clock_gettime_nsec_np(CLOCK_UPTIME_RAW); }
    static int pc(const W& a) {
        int c = 0;
        for (int z = 0; z < NW; z++) c += __builtin_popcountll(a[z]);
        return c;
    }
    static uint64_t hash(const W& a) {
        uint64_t h = 1;
        for (int z = 0; z < NW; z++) h = (h ^ a[z]) * 0x9E3779B97F4A7C15ull, h ^= h >> 29;
        return h;
    }
    int add_trace(const W& w, const gls::Centre& c, bool check) {
        const uint64_t h = hash(w);
        auto it = known_.find(h);
        if (it != known_.end()) return it->second;
        if (check) {  // inside an earlier (larger) one: compare with those that contain its rarest point
            int x = -1;
            for (int z = 0; z < NW; z++) for (uint64_t y = w[z]; y; y &= y - 1) if (const int v = z * 64 + __builtin_ctzll(y); x < 0 || with_[v].size() < with_[x].size()) x = v;
            for (int i : with_[x]) {
                bool in = true;
                for (int z = 0; z < NW && in; z++) in = !(w[z] & ~s_[i][z]);
                if (in) return -1;
            }
        }
        const int i = (int)s_.size();
        known_[h] = i, s_.push_back(w), cen_.push_back(c);
        for (int z = 0; z < NW; z++) for (uint64_t y = w[z]; y; y &= y - 1) with_[z * 64 + __builtin_ctzll(y)].push_back(i);
        return i;
    }
    int cost(const W& un, const W& E) const {
        int c = 0;
        for (int z = 0; z < NW; z++) c += __builtin_popcountll(un[z]) + p_.wE * __builtin_popcountll(un[z] & E[z]);
        return c;
    }
    W left(const std::vector<int>& b) const {
        W u = full_;
        for (int i : b) for (int z = 0; z < NW; z++) u[z] &= ~s_[i][z];
        return u;
    }
    // C traces that cover E and leave few points; f: factor for the numbers of moves
    bool cover(const W& E, std::vector<int>& best, gls::Rng& r, int f) {
        int bc = 1 << 30;
        auto keep = [&](const std::vector<int>& b, int c) { if (c < bc) bc = c, best = b; };
        std::vector<std::pair<int, int>> top;
        for (size_t i = 0; i < pool_.size(); i++) {
            int c = 0;
            for (int z = 0; z < NW; z++) c += __builtin_popcountll(full_[z] & ~pool_[i].cov[z]) + p_.wE * __builtin_popcountll(E[z] & ~pool_[i].cov[z]);
            if ((int)top.size() < p_.starts || c < top.back().first) {
                top.push_back({c, (int)i}), std::sort(top.begin(), top.end());
                if ((int)top.size() > p_.starts) top.pop_back();
            }
        }
        std::vector<std::vector<int>> from;
        for (auto& t : top) {
            Family& f = pool_[t.second];
            if (f.b.empty()) for (auto& a : store_->fam[f.from]) f.b.push_back(trace_of(a));
            from.push_back(f.b);
        }
        while ((int)from.size() < (f > 1 ? p_.starts + 2 : 1)) {  // greedy
            W un = full_;
            std::vector<int> b(C_);
            for (int j = 0; j < C_; j++) {
                int bv = -1;
                for (int q = 0; q < 400; q++) {
                    const int i = (int)r.below((int)s_.size());
                    int c = 0;
                    for (int z = 0; z < NW; z++) c += __builtin_popcountll(un[z] & s_[i][z]) + p_.wE * __builtin_popcountll(un[z] & E[z] & s_[i][z]);
                    if (c > bv) bv = c, b[j] = i;
                }
                for (int z = 0; z < NW; z++) un[z] &= ~s_[b[j]][z];
            }
            from.push_back(b);
        }
        for (auto& b : from) tabu(E, b, r, p_.moves * f, keep);
        // repair of the best family
        std::vector<int> w(N_);
        for (int i = 0; i < N_; i++) w[i] = E[i >> 6] >> (i & 63) & 1 ? p_.wE + 1 : 1;
        polish_->set_weights(w);
        for (int q = 0; q < (f > 1 ? 4 : 1); q++) {
            std::vector<gls::Centre> c;
            for (int i : q ? from[q % from.size()] : best) c.push_back(cen_[i]);
            polish_->set_centres(c);
            std::vector<gls::Centre> got;
            polish_->run(p_.pmoves * f, r, [&](const std::vector<gls::Centre>& c2, const std::vector<int>& un) {
                int v = 0;
                for (int x : un) v += w[x];
                if (v < bc) bc = v, got = c2;
                return v == 0;
            });
            if (!got.empty()) {
                best.clear();
                for (auto& a : got) best.push_back(trace_of(a));
            }
        }
        const W u = left(best);
        int bad = 0;
        for (int z = 0; z < NW; z++) bad += __builtin_popcountll(u[z] & E[z]);
        return bad <= p_.slack;
    }
    int trace_of(const gls::Centre& a) {
        W w{};
        for (int i = 0; i < N_; i++) {
            if (sq(a, id_[i]) <= T_) w[i >> 6] |= 1ull << (i & 63);
        }
        return add_trace(w, a, false);
    }
    template <class F>
    void tabu(const W& E, std::vector<int> cur, gls::Rng& r, int moves, F keep) {
        std::vector<int> tb(C_, 0);
        std::vector<W> ex(C_);
        std::vector<int> base(C_), js(C_);
        int top = 1 << 30, since = 0;
        for (int it = 1; it <= moves && since < 15; it++, since++) {
            W one{}, two{}, un;
            for (int j = 0; j < C_; j++) for (int z = 0; z < NW; z++) two[z] |= one[z] & s_[cur[j]][z], one[z] |= s_[cur[j]][z];
            for (int z = 0; z < NW; z++) un[z] = full_[z] & ~one[z];
            const int c = cost(un, E);
            if (c < top) top = c, since = 0;
            keep(cur, c);
            if (!c) return;
            // a random uncovered point, of E if there is one
            W pick;
            int m = 0;
            for (int z = 0; z < NW; z++) pick[z] = un[z] & E[z], m += __builtin_popcountll(pick[z]);
            if (!m) pick = un, m = pc(un);
            int k = (int)r.below(m), x = 0;
            for (int z = 0; z < NW; z++) {
                const int q = __builtin_popcountll(pick[z]);
                if (k < q) {
                    uint64_t y = pick[z];
                    while (k--) y &= y - 1;
                    x = z * 64 + __builtin_ctzll(y);
                    break;
                }
                k -= q;
            }
            int nj = 0;
            for (int j = 0; j < C_; j++) {
                if (tb[j] > it) continue;
                for (int z = 0; z < NW; z++) ex[nj][z] = un[z] | (s_[cur[j]][z] & ~two[z]);
                base[nj] = cost(ex[nj], E), js[nj++] = j;
            }
            int bv = 1 << 30, bi = -1, bj = 0, ties = 0;
            for (int i : with_[x]) {
                const W& a = s_[i];
                for (int q = 0; q < nj; q++) {
                    int v = base[q];
                    for (int z = 0; z < NW; z++) {
                        const uint64_t y = a[z] & ex[q][z];
                        v -= __builtin_popcountll(y) + p_.wE * __builtin_popcountll(y & E[z]);
                    }
                    if (v < bv) bv = v, bi = i, bj = q, ties = 1;
                    else if (v == bv && r.below(++ties) == 0) bi = i, bj = q;
                }
            }
            if (bi < 0) return;
            cur[js[bj]] = bi, tb[js[bj]] = it + 1 + (int)r.below(3);
        }
    }
};

}  // namespace gt
