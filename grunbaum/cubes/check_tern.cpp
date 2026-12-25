// Independent check of the nodes of a cover tree for {-1,0,1}^n that the engine closed by clauses (records of kind s).
//
// Points are numbers in base 3, the digits 0, 1, 2 stand for -1, 0, 1. Distances are squared. G0 is the group of the signed permutations of the
// coordinates that fix the point s of the root.
//
// A problem comes from the verifier of the tree (verify_iso.py), which has applied its rules: the chosen points p_1, ..., p_d, sets B <= A with the
// chosen points in B, and the earlier configurations {p_1, ..., p_(l-1), r}. Statement to be proved:
//
//   every V with B <= V <= A, all distances in V at most k, that contains no image under G0 of an earlier configuration is covered by one of the
//   families of C balls that the record lists.
//
// Suppose V is a counterexample. Then
//   (1) two points at a distance > k are not both in V;
//   (2) two points x, y are not both in V if x, y and some chosen points form an image of an earlier configuration: see images();
//   (3) for every listed family V has a point of A that its balls do not contain.
// This program finds the pairs (1) and (2) and the sets of (3) itself, in integers. The points of A minus B are Boolean variables, (3) gives clauses and
// (1), (2) give excluded pairs. The solver cdcl.h finds a contradiction; it is not trusted. It names the steps of a unit propagation for every clause that it
// derived, and follows() goes through all of them up to the empty clause.
//
// An image is accepted only if the two ordered configurations have the same columns up to the order and the sign: the column of a coordinate i
// is (s_i, x_i, y_i, ...). This is so if and only if an element of G0 maps one onto the other (signs of columns with s_i != 0 cannot differ, for s_i is the
// same in both). An image that images() overlooks makes the statement harder to prove, not wrong. So what must be right is: reading, columns(), the test of
// the balls, follows().
//
// A family in the record is written as "number:element": the line of this number (hexadecimal, from 0) of the file of covers, which has C * n centres of
// two digits in base 62 (or one, if 2 D <= 61), a coordinate being the number divided by D, minus 1; and a signed permutation of the coordinates, one digit
// for every i: 2 * from(i) + (1 for a change of the sign), so that coordinate i of the image is +- coordinate from(i). Every signed permutation is allowed: the
// image of C balls consists of C balls.
//
// usage: check_tern n k C open|closed D s CERT COV [threads=N] [stats=1] < LEAVES
//   LEAVES: lines "name chosen A B confs", points separated by commas, A and B as hexadecimal digits (four points each), confs = "-" or a list
//   "l:r,r,...;l:r,..." of the representatives r before p_l
// Prints one line for every problem that is not proved, and "ALL OK n" if all n are.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#include "cdcl.h"

static int n, k, C, D, s0, V;
static bool open_;
static std::vector<std::vector<int>> pt;  // coordinates -1, 0, 1

static int digit(char c) { return c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'z' ? c - 'a' + 10 : c >= 'A' && c <= 'Z' ? c - 'A' + 36 : -1; }
static int dist(int x, int y) {
    int d = 0;
    for (int i = 0; i < n; i++) d += (pt[(size_t)x][(size_t)i] - pt[(size_t)y][(size_t)i]) * (pt[(size_t)x][(size_t)i] - pt[(size_t)y][(size_t)i]);
    return d;
}

// The columns of (s, x[0], x[1], ...), each up to its sign, in ascending order.
static std::vector<int64_t> columns(const std::vector<int>& x) {
    std::vector<int64_t> c((size_t)n);
    for (int i = 0; i < n; i++) {
        int64_t a = pt[(size_t)s0][(size_t)i];
        for (int v : x) a = 3 * a + pt[(size_t)v][(size_t)i];  // digits -1, 0, 1: a change of the sign gives -a
        c[(size_t)i] = a < 0 ? -a : a;
    }
    std::sort(c.begin(), c.end());
    return c;
}

typedef std::vector<uint64_t> Set;
static bool has(const Set& a, int i) { return a[(size_t)i >> 6] >> (i & 63) & 1; }
static void put(Set& a, int i) { a[(size_t)i >> 6] |= 1ull << (i & 63); }

// The type of an ordered pair of points: pairs of different types are not images of each other. Only a filter: columns() decides.
static std::vector<uint16_t> type_;
static uint16_t type(int x, int y) { return type_[(size_t)x * (size_t)V + (size_t)y]; }
static void make_types() {
    type_.assign((size_t)V * (size_t)V, 0);
    std::unordered_map<uint64_t, uint16_t> seen;
    for (int x = 0; x < V; x++) for (int y = 0; y < V; y++) {
        uint64_t h = 0;  // how often each column (s_i, x_i, y_i) occurs, up to the sign: 14 classes, four bits each
        for (int i = 0; i < n; i++) {
            const int a = 9 * pt[(size_t)s0][(size_t)i] + 3 * pt[(size_t)x][(size_t)i] + pt[(size_t)y][(size_t)i];
            h += 1ull << 4 * (a < 0 ? -a : a);
        }
        type_[(size_t)x * (size_t)V + (size_t)y] = seen.emplace(h, (uint16_t)seen.size()).first->second;
    }
}

struct Problem {
    std::string name;
    std::vector<int> S;
    std::string A, B;
    std::vector<std::vector<int>> conf;  // earlier configurations
};

struct Checker {
    const std::vector<std::string>& covers;
    std::vector<int> id, at;  // the free points and their numbers
    std::vector<Set> no;      // the points that are not in V together with a free point
    explicit Checker(const std::vector<std::string>& c) : covers(c) {}

    // Pairs of free points that form an image of K with some points of S. The points of K are sent to points of S one after another, two of them to free
    // points at the end.
    void images(const std::vector<int>& K, const std::vector<int>& S) {
        const int m = (int)K.size();
        std::vector<int> im((size_t)m, -1);
        const std::vector<int64_t> want = columns(K);
        auto fits = [&](int i, int v) {
            if (type(v, v) != type(K[(size_t)i], K[(size_t)i])) return false;
            for (int j = 0; j < m; j++) if (j != i && im[(size_t)j] >= 0 && type(im[(size_t)j], v) != type(K[(size_t)j], K[(size_t)i])) return false;
            return true;
        };
        auto fill = [&](int a, int b) {
            std::vector<int> x, y;
            for (int v : id) {
                if (fits(a, v)) x.push_back(v);
                if (fits(b, v)) y.push_back(v);
            }
            const uint16_t t = type(K[(size_t)a], K[(size_t)b]);
            for (int v : x) for (int w : y) {
                if (v == w || type(v, w) != t || has(no[(size_t)at[(size_t)v]], at[(size_t)w])) continue;
                im[(size_t)a] = v, im[(size_t)b] = w;
                if (columns(im) == want) put(no[(size_t)at[(size_t)v]], at[(size_t)w]), put(no[(size_t)at[(size_t)w]], at[(size_t)v]);
            }
            im[(size_t)a] = im[(size_t)b] = -1;
        };
        auto go = [&](auto& self, int i, int a, int b) -> void {  // a, b: the points of K that are left over so far
            if (i == m) {
                if (b >= 0) fill(a, b);
                return;
            }
            for (int v : S) {
                if (std::find(im.begin(), im.end(), v) != im.end() || !fits(i, v)) continue;
                im[(size_t)i] = v;
                self(self, i + 1, a, b);
                im[(size_t)i] = -1;
            }
            if (a < 0) self(self, i + 1, i, b);
            else if (b < 0) self(self, i + 1, a, i);
        };
        go(go, 0, -1, -1);
    }

    // The points of A that the balls of a family leave; false: not a family of C balls.
    bool left_by(const std::string& ref, const std::vector<int>& A, std::vector<int>& left) const {
        const size_t q = ref.find(':');
        if (q == std::string::npos || (int)ref.size() != (int)q + 1 + n) return false;
        char* end = nullptr;
        const unsigned long num = std::strtoul(ref.c_str(), &end, 16);
        if (q == 0 || end != ref.c_str() + q || num >= covers.size()) return false;
        const std::string& c = covers[num];
        const int w = 2 * D > 61 ? 2 : 1;
        if ((int)c.size() != C * n * w) return false;
        std::vector<int> from((size_t)n), sign((size_t)n), hit((size_t)n, 0);
        for (int i = 0; i < n; i++) {
            const int g = digit(ref[q + 1 + (size_t)i]);
            if (g < 0 || g >= 2 * n || hit[(size_t)(g / 2)]++) return false;
            from[(size_t)i] = g / 2, sign[(size_t)i] = g % 2 ? -1 : 1;
        }
        std::vector<int> centre((size_t)(C * n));  // D * coordinate
        for (int j = 0; j < C; j++) for (int i = 0; i < n; i++) {
            const char* p = &c[(size_t)((j * n + from[(size_t)i]) * w)];
            const int a = digit(p[0]), b = w == 2 ? digit(p[1]) : 0;
            if (a < 0 || b < 0) return false;
            centre[(size_t)(j * n + i)] = sign[(size_t)i] * ((w == 2 ? 62 * a + b : a) - D);
        }
        left.clear();
        for (int v : A) {
            bool in = false;
            for (int j = 0; j < C && !in; j++) {
                int64_t d = 0;
                for (int i = 0; i < n; i++) {
                    const int64_t t = (int64_t)D * pt[(size_t)v][(size_t)i] - centre[(size_t)(j * n + i)];
                    d += t * t;
                }
                in = open_ ? 4 * d < (int64_t)k * D * D : 4 * d <= (int64_t)k * D * D;  // the diameter of a ball is the square root of k
            }
            if (!in) left.push_back(v);
        }
        return true;
    }

    // Does the clause c follow from the clauses before it? Its literals are assumed to be false; then every step must have at most one literal
    // that is not false, which becomes true, until a step has none.
    static bool follows(const std::vector<int>& c, const std::vector<int64_t>& why, const std::vector<std::vector<int>>& given, const std::vector<std::vector<int>>& derived, const std::vector<char>& known,
                        const std::vector<Set>& no, std::vector<signed char>& val, std::vector<int>& set) {
        const int N = (int)no.size();
        bool end = false, bad = false;
        auto yes = [&](int l) { if (!val[(size_t)l]) val[(size_t)l] = 1, val[(size_t)(l ^ 1)] = -1, set.push_back(l); };
        for (int l : c) if (val[(size_t)(l ^ 1)] < 0) bad = true; else yes(l ^ 1);  // no clause with x and not x
        std::vector<int> two(2);
        for (size_t z = 0; z < why.size() && !end && !bad; z++) {
            const int64_t x = cdcl::Solver::number(why[z]);
            const std::vector<int>* d = &two;
            if (cdcl::Solver::kind(why[z]) == cdcl::Solver::PAIRED) {
                const int64_t v = x / N, u = x % N;
                if (v < 0 || v >= N || !has(no[(size_t)v], (int)u)) { bad = true; break; }
                two = {(int)(2 * v + 1), (int)(2 * u + 1)};
            } else if (cdcl::Solver::kind(why[z]) == cdcl::Solver::GIVEN) {
                if (x < 0 || x >= (int64_t)given.size()) { bad = true; break; }
                d = &given[(size_t)x];
            } else {
                if (x < 0 || x >= (int64_t)derived.size() || !known[(size_t)x]) { bad = true; break; }
                d = &derived[(size_t)x];
            }
            int open = 0, last = -1;
            for (int l : *d) if (val[(size_t)l] >= 0) {
                if (l != last) open++;
                last = l;
            }
            if (open == 0) end = true;
            else if (open == 1) yes(last);
        }
        for (int l : set) val[(size_t)l] = val[(size_t)(l ^ 1)] = 0;
        set.clear();
        return end && !bad;
    }

    long pairs = 0, steps = 0, conflicts = 0;
    double tpairs = 0, tcov = 0, tsat = 0, tcheck = 0;

    bool prove(const Problem& p, const std::string& record, std::string& why) {
        auto clock = [] { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
        double t0 = clock();
        std::vector<int> A;
        std::vector<char> in((size_t)V, 0), forced((size_t)V, 0);
        if ((int)p.A.size() != (V + 3) / 4 || p.B.size() != p.A.size()) return why = "length of A or B", false;
        for (int v = 0; v < V; v++) {
            const int a = digit(p.A[(size_t)v / 4]), b = digit(p.B[(size_t)v / 4]);
            if (a < 0 || a > 15 || b < 0 || b > 15) return why = "digits of A or B", false;
            in[(size_t)v] = a >> (v & 3) & 1, forced[(size_t)v] = b >> (v & 3) & 1;
            if (forced[(size_t)v] && !in[(size_t)v]) return why = "B is not in A", false;
            if (in[(size_t)v]) A.push_back(v);
        }
        for (int v : p.S) if (v < 0 || v >= V || !forced[(size_t)v]) return why = "a chosen point is not in B", false;
        at.assign((size_t)V, -1), id.clear();
        for (int v : A) if (!forced[(size_t)v]) at[(size_t)v] = (int)id.size(), id.push_back(v);
        const int N = (int)id.size();
        no.assign((size_t)N, Set(((size_t)N + 63) / 64, 0));
        for (int i = 0; i < N; i++) for (int j = 0; j < i; j++) if (dist(id[(size_t)i], id[(size_t)j]) > k) put(no[(size_t)i], j), put(no[(size_t)j], i);
        for (auto& K : p.conf) images(K, p.S);
        tpairs = clock() - t0, t0 = clock();
        std::vector<std::vector<int>> given;
        std::stringstream refs(record);
        for (std::string r; std::getline(refs, r, ',');) {
            std::vector<int> left, c;
            if (!left_by(r, A, left)) return why = "the family " + r, false;
            bool met = false;  // B has a point that is not covered: nothing is said about V
            for (int v : left) if (forced[(size_t)v]) met = true; else c.push_back(2 * at[(size_t)v]);
            if (!met) given.push_back(c);
        }
        tcov = clock() - t0, t0 = clock();
        cdcl::Options o;
        o.phase = 1, o.glue = 3, o.keep = 3000, o.more = 300, o.deep = true, o.track = 2;
        cdcl::Solver sat(N, o);
        std::vector<std::vector<int>> adj((size_t)N);
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) if (has(no[(size_t)i], j)) adj[(size_t)i].push_back(j), pairs++;
        pairs /= 2;
        sat.set_pairs(adj);
        for (auto& c : given) sat.add(c);
        if (sat.solve() != 0) return why = "the conditions do not contradict each other", false;
        conflicts = sat.conflicts, tsat = clock() - t0, t0 = clock();
        std::vector<std::vector<int>> derived;
        std::vector<char> known;
        std::vector<signed char> val(2 * (size_t)N, 0);
        std::vector<int> set;
        bool empty = false;
        for (auto& d : sat.refutation()) {
            for (int l : d.c) if (l < 0 || l >= 2 * N) return why = "a literal", false;
            if (!follows(d.c, d.why, given, derived, known, no, val, set)) return why = "a derived clause does not follow", false;
            steps += (long)d.why.size();
            derived.resize((size_t)d.id + 1), known.resize((size_t)d.id + 1, 0);
            derived[(size_t)d.id] = d.c, known[(size_t)d.id] = 1;
            empty = d.c.empty();
            if (empty) break;
        }
        tcheck = clock() - t0;
        if (!empty) return why = "no contradiction", false;
        return true;
    }
};

static bool numbers(const std::string& s, std::vector<int>& r) {
    std::stringstream f(s);
    for (std::string t; std::getline(f, t, ',');) {
        char* end = nullptr;
        const long v = std::strtol(t.c_str(), &end, 10);
        if (t.empty() || *end || v < 0 || v >= V) return false;
        r.push_back((int)v);
    }
    return true;
}

static bool parse(const std::string& line, Problem& p) {
    std::stringstream f(line);
    std::string s, conf, more;
    if (!(f >> p.name >> s >> p.A >> p.B >> conf) || f >> more || !numbers(s, p.S)) return false;
    if (conf == "-") return true;
    std::stringstream g(conf);
    for (std::string t; std::getline(g, t, ';');) {
        const size_t q = t.find(':');
        if (q == std::string::npos) return false;
        const int l = std::atoi(t.c_str());
        std::vector<int> reps;
        if (l < 2 || l > (int)p.S.size() || l > 30 || !numbers(t.substr(q + 1), reps)) return false;
        for (int r : reps) {
            std::vector<int> K(p.S.begin(), p.S.begin() + (l - 1));
            K.push_back(r);
            p.conf.push_back(K);
        }
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 9) return std::fprintf(stderr, "usage: check_tern n k C open|closed D s CERT COV [threads=N] [stats=1] < LEAVES\n"), 2;
    n = std::atoi(argv[1]), k = std::atoi(argv[2]), C = std::atoi(argv[3]), open_ = !std::strcmp(argv[4], "open"), D = std::atoi(argv[5]), s0 = std::atoi(argv[6]);
    if (!open_ && std::strcmp(argv[4], "closed")) return std::fprintf(stderr, "open or closed\n"), 2;
    int threads = 1;
    bool stats = false;
    for (int i = 9; i < argc; i++) {
        const std::string a = argv[i];
        if (a.rfind("threads=", 0) == 0) threads = std::max(1, std::atoi(&a[8]));
        else if (a == "stats=1") stats = true;
        else return std::fprintf(stderr, "unknown option %s\n", argv[i]), 2;
    }
    V = 1;
    for (int i = 0; i < n; i++) V *= 3;
    if (n < 1 || n > 8 || C < 1 || D < 1 || D > 1000 || k < 1 || s0 < 0 || s0 >= V) return std::fprintf(stderr, "numbers\n"), 2;
    for (int x = 0; x < V; x++) {
        std::vector<int> c;
        for (int i = 0, y = x; i < n; i++, y /= 3) c.push_back(y % 3 - 1);
        pt.push_back(c);
    }
    make_types();
    // the records of kind s and the covers
    std::unordered_map<std::string, std::string> rec;
    std::ifstream f(argv[7]);
    for (std::string l; std::getline(f, l);) {
        const size_t a = l.find(' ');
        if (l.empty() || l[0] == '#' || a == std::string::npos || l.compare(a, 3, " s ")) continue;
        const size_t b = l.find(' ', a + 3);
        rec[l.substr(0, a)] = l.substr(a + 3, b == std::string::npos ? b : b - a - 3);
    }
    std::vector<std::string> covers;
    std::ifstream g(argv[8]);
    for (std::string l; std::getline(g, l);) covers.push_back(l);
    // the problems come from the standard input while the workers are busy
    std::mutex mu;
    std::condition_variable more, room;
    std::deque<std::string> lines;
    bool over = false;
    std::atomic<long> ok{0}, wrong{0};
    std::vector<std::thread> th;
    for (int t = 0; t < threads; t++)
        th.emplace_back([&] {
            while (true) {
                std::string line;
                {
                    std::unique_lock<std::mutex> l(mu);
                    more.wait(l, [&] { return over || !lines.empty(); });
                    if (lines.empty()) return;
                    line = std::move(lines.front());
                    lines.pop_front();
                }
                room.notify_one();
                Problem p;
                std::string why;
                Checker c(covers);
                bool good = false;
                if (!parse(line, p)) why = "bad line";
                else if (auto it = rec.find(p.name); it == rec.end()) why = "no record";
                else good = c.prove(p, it->second, why);
                (good ? ok : wrong)++;
                if (good && !stats) continue;
                std::lock_guard<std::mutex> l(mu);
                if (!good) std::printf("FAILED %s: %s\n", p.name.c_str(), why.c_str());
                if (stats) std::printf("%s %zu free points, %ld pairs, %ld conflicts, %ld steps; s: pairs %.3f covers %.3f solver %.3f steps %.3f\n", p.name.c_str(), c.id.size(), c.pairs, c.conflicts, c.steps, c.tpairs, c.tcov, c.tsat, c.tcheck);
            }
        });
    for (std::string line; std::getline(std::cin, line);) {
        std::unique_lock<std::mutex> l(mu);
        room.wait(l, [&] { return lines.size() < 1000; });
        lines.push_back(std::move(line));
        more.notify_one();
    }
    {
        std::lock_guard<std::mutex> l(mu);
        over = true;
    }
    more.notify_all();
    for (auto& t : th) t.join();
    if (wrong) return std::printf("%ld problems proved, %ld not\n", (long)ok, (long)wrong), 1;
    std::printf("ALL OK %ld\n", (long)ok);
}
