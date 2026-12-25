// A small incremental CDCL solver: two watched literals, first UIP learning with minimization, VSIDS, Luby restarts, activity-based
// deletion of learned clauses. Clauses may be added between the calls of solve(). Literal: 2 * variable + (1 if negated).
// If `proof` is set, every learned clause is appended to it (each one follows from the clauses before it by unit propagation).
//
// With opt.track > 0 the solver remembers how every learned clause was derived. After solve() == 0 refutation() lists the derived clauses that lead to
// the contradiction, the empty clause last, each with the steps of a unit propagation that proves it: from the negation of the clause every step, a
// given clause, an earlier derived clause or a pair of set_pairs(), makes one more literal true, and the last one is violated. needed() gives the
// numbers of the given clauses among them.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace cdcl {

typedef int Lit;

struct Options {
    int phase = 0;         // first value of a variable: 0 false, 1 true, 2: the last value it had (false at the start), 3: the same, true at the start
    int keep = 20000;      // learned clauses before the first reduction,
    int more = 0;          // added after every reduction (0: 5 per cent)
    int glue = 0;          // > 0: clauses with at most so many levels are never deleted; the others are ordered by levels, then by activity
    double decay = 0.95;   // of the activities of the variables
    int restart = 100;     // unit of the Luby sequence
    bool deep = false;     // recursive minimization of the learned clauses
    int track = 0;         // 1: remember the derivations, 2: the derived clauses too
    int sample = 0;        // see Solver::open
    bool lazy = false;     // a variable takes part only from the first clause on that contains it. For formulas in which the clauses that are given have no negations: a variable without a clause may be false
};

class Solver {
   public:
    Options opt;
    explicit Solver(int n, const Options& o = Options()) : opt(o), n_(n), val_(2 * n, 0), level_(n, 0), reason_(n, -1), phase_(n, 0), act_(n, 0), pos_(n, -1), seen_(n, 0), watch_(2 * n), tpos_(n, 0), unit_(n, -1), noted_(n, 0), W_((n + 63) / 64), live_(W_, o.lazy ? 0 : ~0ull), yes_(W_, 0), no_(W_, 0) {
        if (!o.lazy) for (int v = 0; v < n; v++) push(v);
        maxl_ = o.keep;
        if (o.phase == 1 || o.phase == 3) phase_.assign(n, 1);
    }
    long conflicts = 0, decisions = 0;
    std::vector<char> model;                         // value of every variable after solve() == 1
    std::vector<int> path;                           // after solve() == -1: the variables that were true, in the order of the trail
    // opt.sample > 0: at every such conflict one level of the branch is chosen; open[v]: in how many of these samples v was not false there
    std::vector<uint32_t> open;
    long samples = 0;
    std::vector<std::vector<Lit>>* proof = nullptr;
    bool ok() const { return ok_; }
    int learned() const { return (int)learnt_.size(); }
    void bump_var(int v, double f = 1) { bump(v, f); }
    void set_phase(int v, bool t) { phase_[v] = t; }

    // The steps of a derivation: a given clause (its number in the order of the calls of add(), from 0), a derived clause (its number), or a pair: v is
    // true, so u is not.
    enum Kind { GIVEN = 0, DERIVED = 1, PAIRED = 2 };
    static int kind(int64_t s) { return (int)(s & 3); }
    static int64_t number(int64_t s) { return s >> 2; }  // PAIRED: v * n + u
    struct Derived { std::vector<Lit> c; std::vector<int64_t> why; int64_t id; };  // c only with track = 2
    std::vector<Derived> refutation() const {
        std::vector<Derived> r;
        if (ok_ || der_.empty()) return r;
        std::vector<char> in(der_.size(), 0);
        in.back() = 1;
        for (size_t d = der_.size(); d-- > 0;) if (in[d]) for (size_t i = der_[d].a; i < der_[d].b; i++) if (kind(why_[i]) == DERIVED) in[(size_t)number(why_[i])] = 1;
        for (size_t d = 0; d < der_.size(); d++) if (in[d]) {
            r.push_back({{}, {why_.begin() + (long)der_[d].a, why_.begin() + (long)der_[d].b}, (int64_t)d});
            if (opt.track > 1) r.back().c.assign(dlits_.begin() + (long)der_[d].l, dlits_.begin() + (long)(d + 1 < der_.size() ? der_[d + 1].l : dlits_.size()));
        }
        return r;
    }
    std::vector<int> needed() const {
        std::vector<int> r;
        for (auto& d : refutation()) for (int64_t s : d.why) if (kind(s) == GIVEN) r.push_back((int)number(s));
        std::sort(r.begin(), r.end());
        r.erase(std::unique(r.begin(), r.end()), r.end());
        return r;
    }

    // Adds a clause (at level 0). Returns false if the formula became unsatisfiable.
    bool add(std::vector<Lit> c) {
        const int64_t id = 4 * given_++;
        if (!ok_) return false;
        cancel(0);
        if (opt.lazy) for (Lit q : c) if (!(live_[q >> 7] >> ((q >> 1) & 63) & 1)) join(q >> 1);
        std::sort(c.begin(), c.end());
        size_t k = 0;
        for (size_t i = 0; i < c.size(); i++) {
            if (i && c[i] == c[i - 1]) continue;
            if ((i && (c[i] & 1) && c[i] == c[i - 1] + 1) || val_[c[i]] > 0) return forget(), true;  // a tautology or satisfied
            if (val_[c[i]] < 0) {
                if (opt.track) note_unit(c[i] >> 1);
                continue;
            }
            c[k++] = c[i];
        }
        c.resize(k);
        if (k > 1) {
            const int64_t own = opt.track && !units_.empty() ? derive(c, id) : id;
            attach(make(c, false, own));
            return true;
        }
        if (k == 0) {
            if (opt.track) derive({}, id);
            return ok_ = false;
        }
        const int64_t own = opt.track ? derive(c, id) : -1;
        enqueue(c[0], -1);
        unit_[c[0] >> 1] = own;
        const int bad = propagate();
        if (bad != -1 && opt.track) end(bad);
        return ok_ = bad == -1;
    }

    // The variables v and u are not both true, for every u of adj[v] (and v is in adj[u]). They are kept apart from the clauses: the reason of a
    // literal that follows from such a pair is -2 - (the variable that is true).
    void set_pairs(const std::vector<std::vector<int>>& adj) {
        own_.assign((size_t)n_ * W_, 0);
        for (int v = 0; v < (int)adj.size(); v++) for (int u : adj[v]) own_[(size_t)v * W_ + (u >> 6)] |= 1ull << (u & 63);
        set_rows(own_.data(), (size_t)W_, nullptr);
    }
    // The same by rows of bits that belong to the caller: bit u of the row far + v * stride, or of more[v] (if it is not null).
    void set_rows(const uint64_t* far, size_t stride, const uint64_t* const* more) { far_ = far, stride_ = stride, more_ = more; }

    // At least two of the literals are true. Such a constraint watches three literals that are not false; it stands for the clauses
    // that one gets by leaving out one literal, and in the analysis of a conflict it is read as the one that is needed. Not with opt.track.
    bool add_two(std::vector<Lit> c) {
        if (!ok_) return false;
        if (two_.empty()) two_.resize(2 * (size_t)n_);
        cancel(0);
        std::sort(c.begin(), c.end());
        size_t k = 0;
        int yes = 0;
        for (size_t i = 0; i < c.size(); i++) {
            if (val_[c[i]] > 0) yes++;
            else if (val_[c[i]] == 0) c[k++] = c[i];
        }
        c.resize(k);
        if (yes >= 2) return true;
        if (yes == 1) return add(c);
        if (k < 2) return ok_ = false;
        if (k == 2) return add({c[0]}) && add({c[1]});
        const int r = (int)mem_.size();
        mem_.push_back((int)k), mem_.push_back(-2), mem_.push_back(0), mem_.push_back(0), mem_.push_back(0), mem_.push_back(2);
        mem_.insert(mem_.end(), c.begin(), c.end());
        for (int z = 0; z < 3; z++) two_[c[z] ^ 1].push_back(r);
        return true;
    }

    // 1: satisfiable (see model), 0: unsatisfiable, -1: the limit of conflicts is reached
    int solve(long limit = -1) {
        if (!ok_) return 0;
        cancel(0);
        long start = conflicts, next = opt.restart * luby(++restarts_), here = 0;
        while (true) {
            const int c = propagate();
            if (c != -1) {
                conflicts++, here++;
                if (level() == 0) {
                    if (opt.track) end(c);
                    return ok_ = false, 0;
                }
                if (opt.sample && conflicts % opt.sample == 0) take_sample();
                analyze(c);
                if (proof) proof->push_back(out_);
                const int64_t own = opt.track ? derive(out_, source(c)) : -1;
                cancel(back_);
                if (out_.size() == 1) {
                    enqueue(out_[0], -1);
                    unit_[out_[0] >> 1] = own;
                } else {
                    const int r = make(out_, true, own);
                    mem_[r + 1] = std::max(1, glue_);
                    attach(r);
                    enqueue(out_[0], r);
                }
                vinc_ *= 1/opt.decay, cinc_ *= 1/0.999;
                if (vinc_ > 1e100) {
                    for (auto& a : act_) a *= 1e-100;
                    vinc_ *= 1e-100;
                }
                if (cinc_ > 1e30f) {
                    for (int q : learnt_) cact(q) *= 1e-30f;
                    cinc_ *= 1e-30f;
                }
            } else {
                if (limit >= 0 && conflicts - start > limit) {
                    path.clear();
                    for (size_t i = lim_.empty() ? trail_.size() : lim_[0]; i < trail_.size(); i++) if (!(trail_[i] & 1)) path.push_back(trail_[i] >> 1);
                    return cancel(0), -1;
                }
                if (here >= next) {
                    here = 0, next = opt.restart * luby(++restarts_);
                    cancel(0);
                    if ((int)learnt_.size() > maxl_) reduce();
                    continue;
                }
                int v = -1;
                while (!heap_.empty()) {
                    const int u = pop();
                    if (!val_[2 * u]) {
                        v = u;
                        break;
                    }
                }
                if (v < 0) {
                    model.assign(n_, 0);
                    for (int u = 0; u < n_; u++) model[u] = val_[2 * u] > 0;
                    cancel(0);
                    return 1;
                }
                decisions++;
                lim_.push_back((int)trail_.size());
                enqueue(2 * v + !phase_[v], -1);
            }
        }
    }

   private:
    struct Watch { int c; Lit block; };
    int n_, back_ = 0, qhead_ = 0, maxl_ = 20000;
    long restarts_ = 0;
    bool ok_ = true;
    double vinc_ = 1;
    float cinc_ = 1;
    static constexpr int HD = 6;  // words before the literals of a clause
    std::vector<int> mem_;  // clause: size, learned flag, activity, its number as a step of a derivation (two words), where the last search for a watch ended, literals
    std::vector<signed char> val_;
    std::vector<int> level_, reason_;
    std::vector<char> phase_;
    std::vector<double> act_;
    std::vector<int> heap_, pos_;
    std::vector<char> seen_;
    std::vector<std::vector<Watch>> watch_;
    std::vector<std::vector<int>> two_;  // the constraints of add_two() that watch a literal
    std::vector<Lit> trail_, out_;
    std::vector<int> lim_, learnt_, clear_;
    std::vector<std::pair<int, int>> stack_;
    std::vector<long> mark_;
    long stamp_ = 0;
    int glue_ = 1;
    // derivations (opt.track)
    struct Der { size_t a, b, l; };
    int64_t given_ = 0;
    std::vector<Der> der_;         // the steps why_[a .. b), the literals from dlits_[l] on
    std::vector<int64_t> why_;
    std::vector<Lit> dlits_;
    std::vector<int> tpos_;        // place of a variable in the trail
    std::vector<int64_t> unit_;    // the step that gives the value of a variable at level 0
    std::vector<int> used_, units_;  // variables whose reasons, or whose values at level 0, are needed for the clause that is derived now
    std::vector<char> noted_;
    void note_unit(int v) { if (!(noted_[v] & 1)) noted_[v] |= 1, units_.push_back(v); }
    void note_reason(int v) {
        if (noted_[v] & 2) return;
        noted_[v] |= 2, used_.push_back(v);
        note_units(reason_[v], v);
    }
    void note_units(int r, int v) { others(r, v, [&](Lit q) { if (level_[q >> 1] == 0) note_unit(q >> 1); }); }  // the literals of r that are false at level 0
    int64_t clause_id(int r) const { return (int64_t)((uint64_t)(uint32_t)mem_[r + 3] | (uint64_t)(uint32_t)mem_[r + 4] << 32); }
    int64_t source(int r) const { return r == PAIR ? 4 * ((int64_t)first_ * n_ + pair_) + PAIRED : clause_id(r); }
    // A new derived clause c: the values at level 0, the reasons in the order of the trail, then the step `last`.
    int64_t derive(const std::vector<Lit>& c, int64_t last) {
        const size_t a = why_.size();
        for (int v : units_) why_.push_back(unit_[v]);
        std::sort(used_.begin(), used_.end(), [&](int x, int y) { return tpos_[x] < tpos_[y]; });
        for (int v : used_) why_.push_back(reason_[v] < -1 ? 4 * ((int64_t)(-2 - reason_[v]) * n_ + v) + PAIRED : clause_id(reason_[v]));
        why_.push_back(last);
        for (int v : units_) noted_[v] = 0;
        for (int v : used_) noted_[v] = 0;
        units_.clear(), used_.clear();
        der_.push_back({a, why_.size(), dlits_.size()});
        if (opt.track > 1) dlits_.insert(dlits_.end(), c.begin(), c.end());
        return 4 * (int64_t)(der_.size() - 1) + DERIVED;
    }
    void forget() {
        for (int v : units_) noted_[v] = 0;
        units_.clear();
    }
    void end(int c) {  // a conflict at level 0
        if (c == PAIR) note_unit(pair_), note_unit(first_);
        else note_units(c, -1);
        derive({}, source(c));
    }
    int W_;
    std::vector<uint64_t> live_, yes_, no_, own_;  // the variables that take part, the true and the false ones; rows made by set_pairs()
    const uint64_t* far_ = nullptr;
    size_t stride_ = 0;
    const uint64_t* const* more_ = nullptr;
    void join(int v) {  // at level 0
        live_[v >> 6] |= 1ull << (v & 63);
        push(v);
        if (!far_) return;
        const uint64_t *f = far_ + (size_t)v * stride_, *m = more_ ? more_[v] : nullptr;
        for (int w = 0; w < W_; w++) if (const uint64_t r = (f[w] | (m ? m[w] : 0)) & yes_[w]) return enqueue(2 * v + 1, -2 - (w * 64 + __builtin_ctzll(r)));
    }
    uint64_t dice_ = 88172645463325252ull;
    void take_sample() {
        if (open.empty()) open.assign((size_t)n_, 0);
        dice_ ^= dice_ << 13, dice_ ^= dice_ >> 7, dice_ ^= dice_ << 17;
        const int at = 1 + (int)(dice_ % (uint64_t)level());  // the state after `at` decisions
        std::vector<uint64_t> no((size_t)W_, 0);
        const size_t end = at < level() ? (size_t)lim_[(size_t)at] : trail_.size();
        for (size_t i = 0; i < end; i++) if (trail_[i] & 1) no[(size_t)(trail_[i] >> 7)] |= 1ull << ((trail_[i] >> 1) & 63);
        for (int w = 0; w < W_; w++) for (uint64_t q = live_[(size_t)w] & ~no[(size_t)w]; q; q &= q - 1) open[(size_t)(w * 64 + __builtin_ctzll(q))]++;
        samples++;
    }
    int pair_ = -1, first_ = -1;  // propagate() == PAIR: these two variables are true and exclude each other
    static constexpr int PAIR = 1 << 30;
    // Calls f for the literals of the reason r other than the implied one (they are false).
    template <class F> void others(int r, int v, F f) const {
        if (r < -1) return f(2 * (-2 - r) + 1);
        const int* l = &mem_[r + HD];
        for (int k = 0; k < mem_[r]; k++) if (l[k] >> 1 != v) f(l[k]);
    }

    int level() const { return (int)lim_.size(); }
    float& cact(int c) { return *reinterpret_cast<float*>(&mem_[c + 2]); }
    static long luby(long i) {
        long k = 1;
        while ((1L << k) - 1 < i) k++;
        while ((1L << k) - 1 != i) {
            i -= (1L << (k - 1)) - 1;
            k = 1;
            while ((1L << k) - 1 < i) k++;
        }
        return 1L << (k - 1);
    }
    int make(const std::vector<Lit>& c, bool learned, int64_t id) {
        const int r = (int)mem_.size();
        mem_.push_back((int)c.size()), mem_.push_back(learned), mem_.push_back(0), mem_.push_back((int)(uint32_t)(uint64_t)id), mem_.push_back((int)(uint32_t)((uint64_t)id >> 32)), mem_.push_back(2);
        mem_.insert(mem_.end(), c.begin(), c.end());
        if (learned) cact(r) = cinc_, learnt_.push_back(r);
        return r;
    }
    void attach(int c) {
        const int* l = &mem_[c + HD];
        watch_[l[0] ^ 1].push_back({c, l[1]}), watch_[l[1] ^ 1].push_back({c, l[0]});
    }
    void enqueue(Lit p, int why) {
        val_[p] = 1, val_[p ^ 1] = -1;
        (p & 1 ? no_ : yes_)[p >> 7] |= 1ull << ((p >> 1) & 63);
        level_[p >> 1] = level(), reason_[p >> 1] = why, tpos_[p >> 1] = (int)trail_.size();
        trail_.push_back(p);
        if (opt.track && why != -1 && level() == 0) {  // a value for good
            note_units(why, p >> 1);
            unit_[p >> 1] = derive({p}, why < -1 ? 4 * ((int64_t)(-2 - why) * n_ + (p >> 1)) + PAIRED : clause_id(why));
        }
    }
    int propagate() {
        while (qhead_ < (int)trail_.size()) {
            const Lit p = trail_[qhead_++];  // p is true: visit the clauses that watch its negation
            if (!(p & 1) && far_) {
                const int v = p >> 1;
                const uint64_t *f = far_ + (size_t)v * stride_, *m = more_ ? more_[v] : nullptr;
                for (int w = 0; w < W_; w++) {
                    const uint64_t r = (m ? f[w] | m[w] : f[w]) & live_[w] & ~no_[w];
                    if (!r) continue;
                    if (const uint64_t bad = r & yes_[w]) return pair_ = w * 64 + __builtin_ctzll(bad), first_ = v, qhead_ = (int)trail_.size(), PAIR;
                    for (uint64_t q = r; q; q &= q - 1) enqueue(2 * (w * 64 + __builtin_ctzll(q)) + 1, -2 - v);
                }
            }
            auto& w = watch_[p];
            size_t j = 0;
            for (size_t i = 0; i < w.size(); i++) {
                if (val_[w[i].block] > 0) {
                    w[j++] = w[i];
                    continue;
                }
                const int c = w[i].c, size = mem_[c];
                int* l = &mem_[c + HD];
                if (l[0] == (p ^ 1)) std::swap(l[0], l[1]);
                if (val_[l[0]] > 0) {
                    w[j++] = {c, l[0]};
                    continue;
                }
                const int from = mem_[c + 5];  // where the last search ended
                int k = from;
                while (k < size && val_[l[k]] < 0) k++;
                if (k >= size) {
                    k = 2;
                    while (k < from && val_[l[k]] < 0) k++;
                    if (k >= from) k = size;
                }
                if (k < size) {
                    mem_[c + 5] = k;
                    std::swap(l[1], l[k]);
                    watch_[l[1] ^ 1].push_back({c, l[0]});
                    continue;
                }
                w[j++] = {c, l[0]};
                if (val_[l[0]] < 0) {
                    for (i++; i < w.size(); i++) w[j++] = w[i];
                    w.resize(j);
                    qhead_ = (int)trail_.size();
                    return c;
                }
                enqueue(l[0], c);
            }
            w.resize(j);
            if (two_.empty()) continue;
            auto& t = two_[p];
            j = 0;
            for (size_t i = 0; i < t.size(); i++) {
                const int c = t[i], size = mem_[c];
                int* l = &mem_[c + HD];
                if (l[0] == (p ^ 1)) std::swap(l[0], l[2]);
                else if (l[1] == (p ^ 1)) std::swap(l[1], l[2]);
                bool moved = false;
                for (int k = 3; k < size; k++)
                    if (val_[l[k]] >= 0) {
                        std::swap(l[2], l[k]);
                        two_[l[2] ^ 1].push_back(c);
                        moved = true;
                        break;
                    }
                if (moved) continue;
                t[j++] = c;
                if (val_[l[0]] < 0 || val_[l[1]] < 0) {
                    for (i++; i < t.size(); i++) t[j++] = t[i];
                    t.resize(j);
                    qhead_ = (int)trail_.size();
                    return c;
                }
                if (!val_[l[0]]) enqueue(l[0], c);
                if (!val_[l[1]]) enqueue(l[1], c);
            }
            t.resize(j);
        }
        return -1;
    }
    void cancel(int to) {
        if (level() <= to) return;
        for (int i = (int)trail_.size(); i-- > lim_[to];) {
            const int v = trail_[i] >> 1;
            if (opt.phase > 1) phase_[v] = val_[2 * v] > 0;
            val_[2 * v] = val_[2 * v + 1] = 0;
            (trail_[i] & 1 ? no_ : yes_)[v >> 6] &= ~(1ull << (v & 63));
            if (pos_[v] < 0) push(v);
        }
        trail_.resize(lim_[to]), lim_.resize(to), qhead_ = (int)trail_.size();
    }
    void analyze(int c) {
        if (opt.track) {
            if (c == PAIR) { for (int v : {pair_, first_}) if (level_[v] == 0) note_unit(v); }
            else note_units(c, -1);
        }
        out_.assign(1, 0);
        int open = 0, i = (int)trail_.size();
        Lit p = -1;
        auto visit = [&](Lit q) {
            const int v = q >> 1;
            if (val_[q] >= 0 || seen_[v] || level_[v] == 0) return;  // the literals that are not false do not belong to the reason
            seen_[v] = 1, clear_.push_back(v), bump(v, 1);
            if (level_[v] == level()) open++;
            else out_.push_back(q);
        };
        do {
            if (c == PAIR) {
                visit(2 * pair_ + 1), visit(2 * first_ + 1);
            } else if (c < -1) {
                visit(2 * (-2 - c) + 1);
            } else {
                if (mem_[c + 1] > 0) cact(c) += cinc_;
                const int* l = &mem_[c + HD];
                for (int k = 0; k < mem_[c]; k++) visit(l[k]);
            }
            while (!seen_[trail_[--i] >> 1]) {}
            p = trail_[i], c = reason_[p >> 1];
            seen_[p >> 1] = 0, open--;
            if (opt.track && open > 0) note_reason(p >> 1);
        } while (open > 0);
        out_[0] = p ^ 1;
        size_t j = 1;  // drop the literals implied by the others
        for (size_t k = 1; k < out_.size(); k++) {
            const int r = reason_[out_[k] >> 1];
            bool need = r == -1;
            if (!need && opt.deep) {
                need = !implied(out_[k] >> 1);
            } else if (!need) others(r, out_[k] >> 1, [&](Lit q) { if (val_[q] < 0 && !seen_[q >> 1] && level_[q >> 1] > 0) need = true; });
            if (need) out_[j++] = out_[k];
            else if (opt.track) note_reason(out_[k] >> 1);
        }
        out_.resize(j);
        if (opt.glue > 0) {  // the number of levels
            stamp_++;
            glue_ = 0;
            for (Lit q : out_) {
                const int l = level_[q >> 1];
                if ((int)mark_.size() <= l) mark_.resize(l + 1, 0);
                if (mark_[l] != stamp_) mark_[l] = stamp_, glue_++;
            }
        }
        for (int v : clear_) seen_[v] = 0;
        clear_.clear();
        back_ = 0;
        if (out_.size() > 1) {
            size_t m = 1;
            for (size_t k = 2; k < out_.size(); k++) if (level_[out_[k] >> 1] > level_[out_[m] >> 1]) m = k;
            std::swap(out_[1], out_[m]);
            back_ = level_[out_[1] >> 1];
        }
    }
    // Is the literal of v implied by the marked ones? (depth-first through the reasons; seen: 1 marked, 2 implied, 3 not)
    bool implied(int v) {
        std::vector<std::pair<int, int>>& st = stack_;
        st.clear(), st.push_back({v, 0});
        while (!st.empty()) {
            auto& [u, z] = st.back();
            const int r = reason_[u];
            bool down = false, bad = false;
            for (const int size = r < -1 ? 1 : mem_[r]; z < size; z++) {
                const Lit q = r < -1 ? 2 * (-2 - r) + 1 : mem_[r + HD + z];
                const int w = q >> 1;
                if (val_[q] >= 0 || level_[w] == 0 || seen_[w] == 1 || seen_[w] == 2) continue;
                if (seen_[w] == 3 || reason_[w] == -1) { bad = true; break; }
                const int next = w;
                z++;
                st.push_back({next, 0});
                down = true;
                break;
            }
            if (down) continue;
            if (bad) {
                for (auto& [x, y] : st) if (x != v && seen_[x] == 0) seen_[x] = 3, clear_.push_back(x);
                return false;
            }
            const int x = u;
            st.pop_back();
            if (x != v && opt.track) note_reason(x);
            if (x != v && seen_[x] == 0) seen_[x] = 2, clear_.push_back(x);
        }
        return true;
    }
    void reduce() {  // at level 0: half of the learned clauses with the least activity
        if (opt.glue > 0) std::sort(learnt_.begin(), learnt_.end(), [&](int a, int b) {
            const int ga = mem_[a + 1] <= opt.glue ? 0 : mem_[a + 1], gb = mem_[b + 1] <= opt.glue ? 0 : mem_[b + 1];
            return ga != gb ? ga < gb : cact(a) > cact(b);
        });
        else std::sort(learnt_.begin(), learnt_.end(), [&](int a, int b) { return cact(a) > cact(b); });
        std::vector<int> all, old = std::move(mem_);
        std::vector<char> keep;
        std::vector<int> good;
        for (size_t i = 0; i < learnt_.size(); i++) if (i < learnt_.size()/2 || old[learnt_[i]] <= 3) good.push_back(learnt_[i]);
        std::sort(good.begin(), good.end());
        mem_.clear(), learnt_.clear();
        for (auto& w : watch_) w.clear();
        for (auto& w : two_) w.clear();
        size_t g = 0;
        for (size_t c = 0; c < old.size(); c += HD + (size_t)old[c]) {
            const bool l = old[c + 1] > 0, pair = old[c + 1] == -2;
            if (l) {
                while (g < good.size() && good[g] < (int)c) g++;
                if (g >= good.size() || good[g] != (int)c) continue;
            }
            const int r = (int)mem_.size();
            mem_.insert(mem_.end(), old.begin() + (long)c, old.begin() + (long)c + HD + old[c]);
            // the watches must not be false at level 0
            int* q = &mem_[r + HD];
            int k = 0;
            int sat = 0;
            for (int z = 0; z < mem_[r]; z++) sat += val_[q[z]] > 0;
            if (sat > pair) {
                mem_.resize(r);
                continue;
            }
            for (int z = 0; z < mem_[r] && k < 2 + pair; z++) if (val_[q[z]] >= 0) std::swap(q[k++], q[z]);
            mem_[r + 5] = 2;
            if (pair) {
                for (int z = 0; z < 3; z++) two_[q[z] ^ 1].push_back(r);
                continue;
            }
            if (l) learnt_.push_back(r);
            attach(r);
        }
        for (Lit p : trail_) reason_[p >> 1] = -1;
        maxl_ = opt.more ? maxl_ + opt.more : maxl_ * 21/20;
    }
    void bump(int v, double f) {
        act_[v] += vinc_ * f;
        if (pos_[v] >= 0) up(pos_[v]);
    }
    // binary heap by activity
    void up(int i) {
        const int v = heap_[i];
        while (i > 0 && act_[heap_[(i - 1) >> 1]] < act_[v]) heap_[i] = heap_[(i - 1) >> 1], pos_[heap_[i]] = i, i = (i - 1) >> 1;
        heap_[i] = v, pos_[v] = i;
    }
    void push(int v) { heap_.push_back(v), pos_[v] = (int)heap_.size() - 1, up(pos_[v]); }
    int pop() {
        const int r = heap_[0], v = heap_.back();
        heap_.pop_back(), pos_[r] = -1;
        if (!heap_.empty()) {
            size_t i = 0;
            while (true) {
                size_t c = 2 * i + 1;
                if (c >= heap_.size()) break;
                if (c + 1 < heap_.size() && act_[heap_[c + 1]] > act_[heap_[c]]) c++;
                if (act_[heap_[c]] <= act_[v]) break;
                heap_[i] = heap_[c], pos_[heap_[i]] = (int)i, i = c;
            }
            heap_[i] = v, pos_[v] = (int)i;
        }
        return r;
    }
};

}  // namespace cdcl
