// Cover-branching tree search for the Grünbaum problem on a finite "universe" U of integer points.
//
// Question for one root: is every set V in the family F(root) coverable by C balls of squared radius k/4 (open or
// closed)? F(root) = all V with S0 <= V <= A0 that are (i) of squared diameter <= k, (ii) inclusion-maximal in U with
// (i), (iii) such that every point of V has a partner in V at squared distance >= m.
//
// Node = (S, E): S = chosen points (S0 first), E = excluded points; it stands for the V in F(root) with S <= V and V
// disjoint from E. B <= V <= A = B + P is derived from (S, E) by the closure rules (monotone, so the fixpoint is unique):
//   R1  p in P with d2(p, b) > k for some b in B          -> p leaves A
//   R2  v in A without a partner in A at distance2 >= m    -> v leaves A; the node is closed if v is in B
//   R3  x outside A at distance2 <= k from all of A        -> the node is closed (no V in it is maximal)
//   R4  p in P at distance2 <= k from all of A             -> p moves to B (maximality)
// A node is closed by the rules, or branches on a hitting set H (every V of the node meets H):
//   kind 'c'  a family of C balls covering B; H = the points of P it leaves uncovered. H empty: the node is closed.
//   kind 'e'  v in B without a partner in B; H = its possible partners in P (R2)
//   kind 'm'  x outside A compatible with all of B; H = the points of P at distance2 > k from x (maximality)
//   kind 'd'  (roots with deg > 1: every point c of the cube has at least deg points of V at distance2 >= m) c with b < deg such points
//             in B; H = the other such points of A except deg - b - 1 of them
//   kind 'x'  x in P; H = x and the points of P at distance2 > k from x (maximality: V contains x or a point that keeps x out)
// Children: H meets the orbits O_1, ..., O_r of G = the pointwise stabilizer of S among the signed coordinate
// permutations; child i chooses the representative of O_i and excludes O_1, ..., O_{i-1}. G preserves the family of
// the node, so nothing is lost.
//
// With iso = E >= 2 the symmetry of the root is used in full. G0 = the group of the root (it fixes the points of S0). A
// configuration is a set of chosen points S \ S0; two of them are isomorphic if an element of G0 maps one onto the other.
//   children: the points of H are merged if they give isomorphic configurations (sizes up to E; pointwise orbits above E);
//   R6  p in P such that p and some chosen points of the node form a configuration isomorphic to that of an earlier sibling
//       of the node or of one of its ancestors (size up to E) -> p leaves A
// Why nothing is lost: let V be in the family of a node N with S = S_N, and i the least index such that V contains a
// configuration isomorphic to child i. An element of G0 moves it onto S_N + r_i; the image of V is in the family of the
// root, contains child i and no configuration isomorphic to an earlier child, and it needs as many balls as V.
//
// With full = 1 (Boolean cube only) the group is the whole isometry group of the problem, not only the group of the root:
//   m = k: the family {V maximal of diameter k, every point has a partner at distance k} is invariant under all isometries of
//     the cube (translations and permutations), and V contains a pair at distance k. So the points of S0 are ordinary points
//     of a configuration: a configuration is the set of all points of S, and any pair of V at distance k may play S0;
//   m < k: 0 is a point of least eccentricity m and stays special; t is any point of V at distance m from it. The group is the
//     group of all coordinate permutations and t is an ordinary point of a configuration.
// The argument above does not change: the least child i such that V contains a configuration isomorphic to it.
//
// Units (units = 1). A family K of C balls that leaves H = A \ K uncovered says: every V of the node that K does not cover meets H.
// If H is one point x, then x belongs to every such V: x is forced (it joins B) and the rules are applied again; if H is empty the
// node is closed. The local search meets many K with one or two uncovered points, and every such K is valid in the whole subtree
// too, so the list of them is handed to the children. The record of a node begins with the families used for forcing, in order.
// Why this is right: for V in the family of a node either V is covered by a family recorded in the node or above it, or V contains
// all forced points and lies in A. Moving V by an isometry (see below) changes neither the number of balls it needs nor the
// membership in the family, which is defined by S and by the excluded configurations only.
//
// Every processed node is one line of the certificate file. The file is append-only and is also the checkpoint: on
// restart recorded nodes are replayed without any search. verify_tree.py re-checks a finished file independently.
#pragma once

#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include <array>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <deque>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <set>
#include <shared_mutex>
#include <string>
#include <thread>
#include <unordered_map>

#include "ls.h"
#include "polish.h"

#ifndef MAXV
#define MAXV 1024
#endif

namespace gt {

struct Bits {
    static constexpr int NW = (MAXV + 63) / 64;
    uint64_t w[NW];
    Bits() { std::memset(w, 0, sizeof w); }
    bool operator[](int i) const { return w[i >> 6] >> (i & 63) & 1; }
    void set(int i) { w[i >> 6] |= 1ull << (i & 63); }
    void reset(int i) { w[i >> 6] &= ~(1ull << (i & 63)); }
    bool none() const {
        uint64_t s = 0;
        for (int i = 0; i < NW; i++) s |= w[i];
        return !s;
    }
    int count() const {
        int s = 0;
        for (int i = 0; i < NW; i++) s += __builtin_popcountll(w[i]);
        return s;
    }
    bool meets(const Bits& o) const {
        uint64_t s = 0;
        for (int i = 0; i < NW; i++) s |= w[i] & o.w[i];
        return s;
    }
    int count_and(const Bits& o) const {
        int s = 0;
        for (int i = 0; i < NW; i++) s += __builtin_popcountll(w[i] & o.w[i]);
        return s;
    }
    int count_minus(const Bits& o) const {
        int s = 0;
        for (int i = 0; i < NW; i++) s += __builtin_popcountll(w[i] & ~o.w[i]);
        return s;
    }
    Bits operator&(const Bits& o) const { Bits r; for (int i = 0; i < NW; i++) r.w[i] = w[i] & o.w[i]; return r; }
    Bits operator|(const Bits& o) const { Bits r; for (int i = 0; i < NW; i++) r.w[i] = w[i] | o.w[i]; return r; }
    Bits minus(const Bits& o) const { Bits r; for (int i = 0; i < NW; i++) r.w[i] = w[i] & ~o.w[i]; return r; }
    template <class F>
    void each(F f) const {
        for (int i = 0; i < NW; i++)
            for (uint64_t x = w[i]; x; x &= x - 1) f(i * 64 + __builtin_ctzll(x));
    }
};

inline double now() { return 1e-9 * (double)clock_gettime_nsec_np(CLOCK_UPTIME_RAW); }

// The universe: all points of {0,1}^n (amax = 1) or {-1,0,1}^n (amax = 2, stored shifted by +1), code = base-(amax+1).
struct Universe {
    int n, amax, V;
    std::vector<std::vector<int>> pt;  // shifted coordinates
    std::vector<uint8_t> dist;         // table of squared distances
    Universe(int n_, int amax_) : n(n_), amax(amax_) {
        V = 1;
        for (int i = 0; i < n; i++) V *= amax + 1;
        if (V > MAXV) std::fprintf(stderr, "recompile with -DMAXV=%d\n", V), std::exit(2);
        pt.assign(V, std::vector<int>(n));
        for (int x = 0; x < V; x++)
            for (int i = 0, y = x; i < n; i++, y /= amax + 1) pt[x][i] = y % (amax + 1);
        dist.resize((size_t)V * V);
        for (int u = 0; u < V; u++)
            for (int v = 0; v < V; v++) {
                int s = 0;
                for (int i = 0; i < n; i++) s += (pt[u][i] - pt[v][i]) * (pt[u][i] - pt[v][i]);
                dist[(size_t)u * V + v] = (uint8_t)s;
            }
    }
    int code(const std::vector<int>& p) const {
        int x = 0;
        for (int i = n - 1; i >= 0; i--) x = x * (amax + 1) + p[i];
        return x;
    }
    int d2(int u, int v) const { return dist[(size_t)u * V + v]; }
    // Orbit representatives (least code) of all points under the pointwise stabilizer of S. Boolean cube: coordinate
    // permutations; ternary cube: signed permutations. With `sw` (Boolean only): also x -> x xor sw.
    std::vector<int> orbits(const std::vector<int>& S, int sw = 0) const {
        std::vector<int> sgn(n, 1), cls(n);
        std::map<std::vector<int>, int> ids;
        std::vector<char> zero;
        for (int i = 0; i < n; i++) {
            std::vector<int> col;
            for (int s : S) col.push_back(amax == 2 ? pt[s][i] - 1 : pt[s][i]);
            if (amax == 2) {
                auto it = std::find_if(col.begin(), col.end(), [](int v) { return v != 0; });
                if (it != col.end() && *it < 0) {
                    sgn[i] = -1;
                    for (int& v : col) v = -v;
                }
            }
            auto r = ids.emplace(col, (int)ids.size());
            cls[i] = r.first->second;
            if (r.second) zero.push_back(amax == 2 && std::all_of(col.begin(), col.end(), [](int v) { return v == 0; }));
        }
        const int K = ids.size();
        std::map<std::vector<int>, int> key;
        std::vector<int> rep(V);
        for (int x = 0; x < V; x++) {
            std::vector<int> c(2 * K, 0);
            for (int i = 0; i < n; i++) {
                int v = amax == 2 ? (pt[x][i] - 1) * sgn[i] : pt[x][i];
                if (zero[cls[i]]) v = std::abs(v);
                if (v == 1) c[2 * cls[i]]++;
                if (v == -1) c[2 * cls[i] + 1]++;
            }
            rep[x] = key.emplace(c, x).first->second;  // x ascending: the first one is the least code
        }
        if (sw)
            for (int x = 0; x < V; x++) rep[x] = std::min(rep[rep[x] ^ sw], rep[x]);
        return rep;
    }
};

// The points of the cube in the ball around a (T: bound of the squared distance in units of the grid): the squared distance is the sum of the parts of two halves of the coordinates. The points with
// the same second half are a run of consecutive numbers, and which of them belong to the ball depends on a rank only.
inline Bits points_of(const Universe& U_, const gls::Centre& a, long T, int D_) {
    const int q = U_.amax + 1, h = U_.n >> 1;
    int lo[256], hi[1024], nl = 1, nh = 1;
    auto table = [&](int* t, int& m, int from, int to) {
        t[0] = 0, m = 1;
        for (int i = from; i < to; i++) {
            for (int v = q - 1; v >= 0; v--) {
                const int d = (D_ * v - a[i]) * (D_ * v - a[i]);
                for (int z = 0; z < m; z++) t[v * m + z] = t[z] + d;
            }
            m *= q;
        }
    };
    table(lo, nl, 0, h), table(hi, nh, h, U_.n);
    int order[256], val[256];
    std::iota(order, order + nl, 0);
    std::sort(order, order + nl, [&](int x, int y) { return lo[x] < lo[y]; });
    constexpr int R = 4;
    uint64_t mask[257][R] = {};
    const int words = (nl + 63) / 64;
    for (int r = 0; r < nl; r++) {
        for (int z = 0; z < words; z++) mask[r + 1][z] = mask[r][z];
        mask[r + 1][order[r] >> 6] |= 1ull << (order[r] & 63), val[r] = lo[order[r]];
    }
    Bits b;
    for (int y = 0, x = 0; y < nh; y++, x += nl) {
        const int r = (int)(std::upper_bound(val, val + nl, (int)(T - hi[y])) - val);
        if (!r) continue;
        const int s = x & 63;
        for (int z = 0; z < words; z++) {
            const int w = (x >> 6) + z;
            b.w[w] |= mask[r][z] << s;
            if (s && w + 1 < Bits::NW) b.w[w + 1] |= mask[r][z] >> (64 - s);
        }
    }
    return b;
}
}  // namespace gt
#include "disc.h"
#include "slice.h"
#include "images.h"
#include "anneal.h"
#include "cegar.h"
#include "fast.h"
#include "sub.h"
namespace gt {

struct Params {
    int threads = 7;
    std::string dict2;           // annealing: a second file of types, those with the best chances (half_types.py)
    std::string dict;            // file of ball types (ball_types.cpp): the search over a dictionary of balls comes first
    double maxorb = 2e4;         // only the types with at most so many images
    int dcap = 12000;            // number of balls of the dictionary used in a node (the largest ones)
    int dmoves = 100;            // moves of that search counted as one round
    int rpolish = 10;            // rounds of annealing from the best cover found in the dictionary
    int meb = 0;                 // moves of the repair by smallest enclosing balls (polish.h) between the dictionary and the annealing
    int pre = 0, prepool = 2;    // the same repair, `pre` moves, before the dictionary: from the parent's cover and `prepool` covers of the pool
    int strong = 0;              // strong branching: the children of the `strong` cheapest hitting sets are tried (rules, then a repair of
    int smoves = 30;             // `smoves` moves) and the set with the least expected cost of the children is taken,
    double smin = 0;             // if the expected cost of the node is at least smin
    int dmin = 8;                // balls of the dictionary with fewer points of the root are left out (tests on small cubes: 1)
    int ring = 0;                // every worker keeps its last covers (found for a node, or the best one of a node that is branched): they
                                 // close neighbouring nodes at once or are the starts of the repair; the common pool is used only if this is 0
    double effort = 0;           // > 0: the search for a cover may take this share of the expected cost of the subtree (processor time of the
    double tmin = 0.003, tmax = 2;  // thread), between tmin and tmax seconds: repairs and the dictionary in turn, longer and longer
    double topsec = 0;           // nodes of depth <= topd are searched for at least topsec * topdec^depth seconds with the whole dictionary: their
    int topd = 4;                // covers decide how large the tree becomes, and at the start nothing is known about the cost of their subtrees
    double topdec = 1;
    double prior = 0;            // > 0: before anything is known the cost of a subtree is taken as prior * kids^kpow * exp(2 |P|/1000 - 2) milliseconds
    int rkeep = 1;               // a branched node puts so many of its covers into the ring: those that leave the fewest points
    int slice = 0;               // > 0: the search over the dictionary is that of slice.h: the whole dictionary, no preparation; a round ends after
    int sfix = 200;              // `slice` moves without progress and is followed by sfix moves of the repair
    int images = 0;              // > 0: the covers found so far are kept in a library (images.h); a node starts from their best images under the
                                 // group of the root and hands so many of them to its children
    int imin = 8;                // descents from random images, at least
    double ishare = 0.5;         // of the time of the node goes to the images
    int icap = 1500;             // covers in the library
    std::string ilib;            // more covers to begin with (a file NAME.lib of another run)
    double wimg = 0.004;         // look-ahead: seconds for the images at a child
    double train = 0;            // > 0: random dives for so many seconds fill the library before the search starts
    double tnode = 0.4;          // seconds for a node of such a dive
    int tdeep = 9;               // and the greatest depth of a dive
    int gkids = 0;               // > 0: below the depth `greedy` the children are chosen in the same way if the best cover leaves so many classes;
    double gfrac = 0.1;          // the time is then at most this part of the mean cost of such subtrees
    double cdl = 0;              // > 0: experiments: the top node (option only) is given to learn_close for so many seconds
    double ksub = 0;             // > 0: a node whose best cover leaves few points is given to learn_close for so many seconds
    double kleft = 40;           // the greatest number of these points
    double khope = 0.3;          // no attempts at a depth and with a number of points left where fewer succeed
    double kshare = 0.3, kleast = 1;  // the attempt may take this part of the expected cost of the children, but at least kleast seconds
    int cphase = 2, cbatch = 4, clong = 80;
    double cimg = 0.003, cpol = 0.003, cpre = 0.05, cbal = 0.5;
    int cstart = 200, climit = 2000;
    int rounds = 4;              // orders of the children and annealing for them in turn
    double crowd = 0.5;          // time for this annealing relative to the time for the orders
    double gprice = 1e300;       // greedy_children() also at deeper nodes whose children cost so much
    int akeep = 30;              // annealing: so many covers of a run go to the stock
    double ashare = 0.05, amin = 0.03, amax = 10, aexact = 10;  // annealing: part of the price of the children that it may cost, least and most seconds; from this price on the children are looked at with the rules
    int sdepth = 0;              // from this depth on the children come from the stock, see expand_stock():
    int shits = 500;             // so many covers of B are wanted; if there are fewer, images are looked for,
    double sfill = 0.3;          // for so many seconds
    int slook = 1500, scand = 60;  // covers that are used for the prices; covers whose points may become the children
    double kfirst = 0.1;         // the solver runs so long before the prices are computed; with them its time is at most kshare times the price of the children
    double ebase = 0.005, epow = 2;  // first guess: a child of which e points are left costs ebase (1 + e)^epow seconds
    int cglue = 3, ckeep = 3000, crestart = 100;  // options of the solver
    double cdecay = 0.95;
    int csample = 0;             // > 0: every such conflict is a sample for improve_open()
    double cflat = 4;            // there: the weight of a point that is never open, against 256 for one that always is
    int csa = 0;                 // > 0: better covers for a branch of the solver by annealing with so many moves
    int cspare = 0;              // > 0: the covers beyond cuse are looked through first when the solver needs a cover, and so many are added
    int cuse = 0;                // > 0: of the covers from the stock the solver gets only so many, those with the best chances
    double cprior = 4;           // weight of the general record against that of the cover itself
    int cstock = 3000;           // so many covers at most are taken from the stock,
    double stock = 2e5;          // which holds so many
    bool stockfile = false;      // save it at the end and begin with it
    std::string cnf;             // directory for the formulas of learn_close
    std::string bench;           // file with the names of nodes of kind 's': see bench_
    double plan = 0;             // > 0: for so many seconds * pdec^depth many orders of the children are tried at the nodes up to the depth `greedy`
    double pdec = 0.5;
    double pmore = 0.4;          // seconds for the same below the depth `greedy`
    double peach = 0.008;        // seconds for a child in such a trial
    int greedy = -1;             // nodes up to this depth choose their children one after another (greedy_children)
    double gsec = 5, gdec = 0.5; // for gsec * gdec^depth seconds at most,
    double gcand = 0.3;          // and for so many seconds for one child in one round at most
    double gpow = 2;             // the cost of a child of which u points are left is taken as (1 + u)^gpow,
    double gshare = 0.15;        // and a child that the cover does not need is taken if it costs less than this share of those that it needs
    int shakes = 3;              // the next round starts from the best cover with 1 to `shakes` of its balls chosen anew
    int again = 60;              // after so many rounds without a better cover: back to the best one, or (every second time) a new start
    int wlook = 0;               // > 0: the cost of a child is estimated from what the best of so many covers at hand leave of its points: as
    double wpow = 2, wslope = 1; // (1 + number of points left)^wpow, times the factor for the number of its points with the slope times wslope;
    double wmin = 1e300;         // in the nodes with an expected cost of at least wmin
    int wdepth = 4;              // or of depth <= wdepth; there
    double wshare = 0.2, wmax = 5;  // wshare of the expected cost, at most wmax seconds, and in the nodes of depth <= wdepth at least
    double wsec = 1, wdec = 1;   // wsec * wdec^depth seconds are spent on covers that leave cheap children only (repairs with weights) and on
    int wtry = 200;              // covers for the children of the best sets, wtry moves for each
    double hshare = 1;           // half > 0: time for the families of one half relative to that for the families of C balls
    int clause = 0;              // nodes with |P| <= clause are closed by a SAT solver (cegar.h)
    double cegar = 0;            // experiments: seconds for a node closed by a SAT solver
    bool tri = false;            // (Boolean half problem, C balls) a set is good if C balls cover it, or if there are three of its points that do not fit
                                 // into one ball such that C balls cover all but any one of them; see expand_tri
    int tfam = 12;               // tri: families handed to the children
    bool two = false;           // tri: experiments: two points at distance k - 1 instead of three
    bool sigma = true;           // tri: the weaker condition for three points
    int tdict = 1;               // tri: use the dictionary
    int tmoves = 60;             // tri: moves of a repair for one point that may stay uncovered
    double finish = 0;           // slack = 1: seconds for the completion of a leaf, see complete()
    int slack = 0;               // only the V are in question of which every family of C balls leaves more than `slack` points
    CegarParams cg;
    int ddepth = 0;             // dump = 11: the sampled nodes of this depth
    FastParams fast;
    SubParams sub;
    int subat = 0;              // > 0: a node with so many chosen points or more is tried with the subtree solver (sub.h)
    int subp = 1000;            // only if it has at most so many free points
    double model = 0;           // sampling only: such a subtree is not searched, its time is model * exp(-23.86 + 0.1316 |A| + 1.034 min(|S|, 10)) (a fit, claim B)
    double sublim = 20;         // seconds for one node; then it is expanded and its children are tried
    double qsec = 1;            // sub.quad > 0: seconds with triples only
    int qmaps = 20000;
    double trip = 0;            // > 0: after so many seconds a subtree is told the triples, too
    int pairs = 0;              // > 0: a subtree with at least so many free points is told the pairs of points that the earlier configurations exclude
    int substore = 0;           // families of earlier subtrees that a thread keeps for the next ones
    int store = 0;               // every worker keeps so many families found for clauses and uses them in its next nodes
    double kpow = 0;             // > 0 (with effort): the expected cost of the subtree also depends on the best cover so far, as the number of
                                 // orbits it leaves to the power kpow (measured on two lenses of the open ten-cube: 1.85)
    int lone = 0;                // 1 (with effort): stop the search at a cover that leaves one orbit. The node then has one child, and the child
                                 // is not harder: every cover of the node is a cover of the child
    double adapt = 0;            // > 0: no fixed share; the next part of the search is made if, by the statistics of the nodes with the same |P|,
                                 // (chance to find a cover in it) * (cost of the subtree) > adapt * (cost of the part)
    int fam = 0;                 // almost complete covers handed over to the children: starts of the early repair and of the trials
    int ext = 0;                 // the repair: see Polish::ext
    int wb = 4;                  // the repair: weight of the points of B
    int grow = 0;                // the repair: every `grow` moves the uncovered points gain weight (0: never)
    int learn = 0;               // every worker keeps so many balls found by annealing and adds them to the dictionary of its next nodes
    int look = 0;                // a hitting set by the rules with at most so many points is probed first: if at most one child
                                 // survives the rules, the node branches on it without a search for a cover
    std::string only;            // tests: search only the branch below this node
    int units = 0;               // forced points from covers with one uncovered point (see the top of the file)
    int late = 200;              // the search goes on for so many good states after the first new unit
    int hmax = 3, clcap = 300;   // covers with at most hmax uncovered points are handed to the children, at most clcap of them
    int recent = 3000;           // every worker also tries its last covers in a new node
    int tdepth = 0, tless = 1;   // tests only: nodes of depth < tdepth are searched with `tless` balls fewer (larger trees)
    long rsteps = 20000;      // annealing steps per round of the iterated local search
    int rmin = 40, rmax = 3000;  // rounds per node
    double beta = 0.5;        // rounds = beta * (mean cost, in rounds, of the finished subtrees with the same |P|)
    int deep = 6;             // Boolean cube: from this level on configurations are compared without a table of all their orders
    int piv = 0;              // nodes with |P| >= piv branch also on a point x of P and the points that exclude it (kind 'x'); 0: never
    double celim = 0;         // cost of a child = exp(-celim * eliminated points); 0: fitted to the finished subtrees
    double gamma = 0;        // rounds spent on a cheaper hitting set = gamma * budget (0: the old way, by weights)
    int pool_cap = 40000, pool_images = 3;
    long max_nodes = 0, max_rounds = 0;  // stop (as with a STOP file) after so many new nodes / rounds of local search
    double max_secs = 0;                 // the same after so many seconds (time asleep is not counted)
    int rlen = 120, rwarm = 40;  // local search: rwarm rounds from the best known cover, then restarts of rlen rounds each
                                 // (rlen = 0: the old schedule, mostly from the cover of the parent)
    bool status = true;                  // write status.txt
    uint64_t seed = 1;
    int iso = 0;             // rule R6 and merged children up to this size of configurations (0: pointwise orbits only)
    int core = 0;            // experiments: a node whose B is not covered is a leaf
    bool modes = false;      // (Boolean cube) V = E + O, the points of even and of odd weight; see expand_modes
    int he = 0, ho = 0;      // modes: only the V that need more than he balls for E and more than ho for O are in question (0: not used)
    bool whole = true;       // modes: the families of C balls for the whole V are used too
    int full = 0;            // R6 under the whole isometry group (see the top of the file)
    bool logkids = false;    // with it: also the points left at every child of an expanded node
    bool nodelog = false;    // one line per expanded or closed node in NAME.nodelog (for tuning; not a certificate)
    int dump = 0;  // 1: print the features of replayed nodes, 2: also the sets A and B, 3: list the open nodes instead of a search,
                   // 4: list the nodes left at a stop
};

struct Root {
    int k, m;               // squared diameter; squared eccentricity bound of rule R2
    std::vector<int> S0;    // chosen points
    Bits A0;                // admissible points (S0 included)
    int sw = 0;             // Boolean, m = k: the translation by t swaps the two starting points
    int deg = 1;            // every point of V has at least this many partners
    Bits world;             // if not empty: V is maximal among the subsets of `world` only (V <= world)
    Bits gratis;            // modes: these points need no cover (some balls are already given to them)
    bool half = false;      // the points of S0 are ordinary points of a configuration although m < k
    bool all_free = false;  // all points of S0 are ordinary points of a configuration, the group is that of all isometries
    std::vector<Bits> apart;  // if not empty: apart[x]: points that are never in V together with x (besides those at a distance > k)
    int extra_point = -1;   // Boolean half problems with a flexible last ball: the point o of the other half (in S0)
    int clq = 0;            // > 0: V contains no more than clq points at mutual distances >= m (with nomax only)
    bool nomax = false;     // V need not be maximal: no rules R3, R4 and no kind 'm'
    bool own = false;       // with deg: the bound holds for the points of V only
    int near = -1;          // >= 0: every point of V has at most this many neighbours (points at distance 1) in V
    std::vector<int> ref;   // points that define the group of the root (it fixes each of them); empty: the first points of S0
    int free = 1;           // with ref: so many last points of S0 are ordinary points of a configuration
    bool rooted = false;  // 0 is a special point although m = k: no translations
    std::string name;       // file name stem
    std::vector<int> need;  // need[v]: least squared distance to a partner in rule R2 (empty: m for every point)
    std::string extra;      // appended to the header line of the certificate
};

class Solver {
   public:
    Solver(const Universe& U, const Root& R, int C, bool open, int D, const Params& p, const std::string& dir)
        : U_(U), R_(R), C_(C), D_(D), open_(open), p_(p), dir_(dir) {
        far_k_.resize(U.V);
        far_m_.resize(U.V);
        for (int x = 0; x < U.V; x++)
            for (int y = 0; y < U.V; y++) {
                int d = U.d2(x, y);
                if (d > R.k) far_k_[x].set(y);
                if (d >= (R.need.empty() ? R.m : R.need[x])) far_m_[x].set(y);
            }
        if (!R.apart.empty()) for (int x = 0; x < U.V; x++) far_k_[x] = far_k_[x] | R.apart[x];
        pool_.resize(p.pool_cap);
    }

    // Returns 1: closed, 0: stopped before the end, -1: unresolved leaves exist (possible counterexamples).
    int run(bool verbose) {
        t0_ = now();
        load();
        make_hash();
        load_dict(verbose);
        const std::string path = dir_ + "/" + R_.name + ".cert";
        out_ = std::fopen(path.c_str(), "a");
        if (!out_) std::fprintf(stderr, "cannot open %s\n", path.c_str()), std::exit(2);
        if (records_.empty() && std::ftell(out_) == 0)
            std::fprintf(out_, "# n=%d amax=%d k=%d m=%d C=%d mode=%s D=%d sw=%d S0=%s%s\n", U_.n, U_.amax, R_.k, R_.m, C_,
                         open_ ? "open" : "closed", D_, R_.sw, join(R_.S0).c_str(), R_.extra.c_str());
        if (lib_ && p_.train > 0 && records_.empty()) train(p_.train, verbose);
        if (lib_ && p_.stockfile) load_stock();
        if (!p_.bench.empty()) {
            std::ifstream f(p_.bench);
            for (std::string s; f >> s;) bench_.insert(s);
            stock_.join = bench_.empty();
        }
        if (p_.nodelog) log_ = std::fopen((dir_ + "/" + R_.name + ".nodelog").c_str(), "a");
        Node root;
        root.S = R_.S0;
        root.share = 1;
        root.A = R_.A0;
        {
            std::lock_guard<std::mutex> l(mu_);
            q_.push_back(std::move(root));
            pending_ = 1;
        }
        std::vector<std::thread> th;
        for (int t = 0; t < p_.threads; t++) th.emplace_back([this, t] { worker(t); });
        std::thread mon([this, verbose] { monitor(verbose); });
        for (auto& t : th) t.join();
        end_s_ = seconds();
        if (p_.dump == 4) for (auto& q : q_) std::printf("LEFT %s\n", q.path.empty() ? "/" : q.path.c_str());
        done_ = true;
        mon.join();
        std::fclose(out_);
        if (fam_) std::fclose(fam_), fam_ = nullptr;
        if (log_) std::fclose(log_);
        if (lib_ && lib_->size()) lib_->save(library_file());
        if (lib_ && p_.stockfile && bench_.empty()) save_stock();
        status(true);
        return unresolved_ ? -1 : stop_ ? 0 : 1;
    }

    std::atomic<long> nodes_{0}, closed_{0}, bycover_{0}, bypool_{0}, byrule_{0}, unresolved_{0}, replayed_{0}, lsruns_{0};
    std::atomic<long> gnodes_{0};  // nodes whose children were chosen one after another
    std::atomic<long> cln_{0}, clset_{0}, clst_{0}, clfd_{0}, clcore_{0}, clconf_{0}, cllim_{0};  // nodes closed by clauses, sets E, families of the store, found
    std::atomic<int> maxdepth_{0};
    std::mutex submu_;
    std::FILE* fam_ = nullptr;  // the families of the subtrees closed as a whole
    SubStats sub_;
    long subok_ = 0, subno_ = 0;
    std::atomic<long> looks_{0}, kinds_[4] = {}, polished_{0}, forced_{0}, looked_{0}, repaired_{0}, early_{0}, strong_{0}, heavy_{0};
    static constexpr int LEVELS = 6;
    std::atomic<long> made_[LEVELS + 1] = {}, over_[LEVELS + 1] = {};  // branches by depth: known, finished
    double seconds() const { return now() - t0_; }
    double fraction() const { return frac_; }
    double ls_seconds() const { return lst_; }
    bool stop_file() const {
        struct stat sb;
        return !stat((dir_ + "/STOP").c_str(), &sb);
    }

    // The root node with the store: `again` times, the store is kept.
    void test_fast(double maxsec, uint64_t seed, int again) {
        load_dict(false);
        gls::Rng rng(seed * 1000003);
        FastStore<Bits> store;
        Bits A = R_.A0, B, compat;
        if (!rules(R_.S0, A, B, compat)) return;
        for (int q = 0; q < again; q++) {
            const int N = A.count();
            auto go = [&](auto tree) {
                const bool ok = tree.run(rng, maxsec);
                const FastStats& t = tree.stats;
                std::printf("FAST %s |A|=%d: %s, %.2f s, %ld nodes, %ld tries, %ld failed, %ld searches (%.2f s), %ld closed by them, store %zu, depth %ld, cores %ld\n", R_.name.c_str(), N, ok ? "CLOSED" : "limit",
                            t.secs, t.nodes, t.tries, t.fails, t.searches, t.tsearch, t.hits, store.cov.size(), t.depth, t.cores);
            };
            if (N <= 128) go(FastTree<2, Universe, Bits>(U_, store, far_k_, C_, R_.k, open_, D_, p_.fast, R_.S0, A));
            else if (N <= 192) go(FastTree<3, Universe, Bits>(U_, store, far_k_, C_, R_.k, open_, D_, p_.fast, R_.S0, A));
            else if (N <= 256) go(FastTree<4, Universe, Bits>(U_, store, far_k_, C_, R_.k, open_, D_, p_.fast, R_.S0, A));
            else go(FastTree<8, Universe, Bits>(U_, store, far_k_, C_, R_.k, open_, D_, p_.fast, R_.S0, A));
        }
    }
    // The subtree of the root with one store of covers.
    std::pair<int, SubStats> test_sub(double maxsec, uint64_t seed) {
        load_dict(false);
        gls::Rng rng(seed * 1000003);
        Bits A = R_.A0, B, compat;
        if (!rules(R_.S0, A, B, compat)) return {1, SubStats()};
        SubResult r = close_subtree(R_.S0, A, maxsec, rng);
        if (p_.dump == 13) for (auto& c : r.cores) std::printf("CORE %zu %s\n", c.size(), join(c).c_str());
        if (p_.dump == 13) for (auto& c : r.bigs) std::printf("BIG %zu %s\n", c.size(), join(c).c_str());
        return {r.status, r.stats};
    }
    struct SubResult {
        int status = -1;
        SubStats stats;
        std::vector<std::vector<gls::Centre>> proof;
        std::vector<std::vector<int>> cores, bigs;
        std::vector<std::pair<int, std::vector<int>>> excluded;  // copies of configurations: number of the configuration, images of its points
        bool tri = false;  // the triples were computed
        long triples = 0;
        double ttri = 0;
    };
    SubResult close_root(double maxsec, gls::Rng& rng) {
        load_dict(false);
        return close_subtree(R_.S0, R_.A0, maxsec, rng);
    }
    std::string encoded(const std::vector<gls::Centre>& c) const { return enc(c); }
    static Library& library() {  // for the half problem: one number of balls and one slack in a program
        static Library l;
        return l;
    }
    typedef std::vector<std::pair<int, Bits>> Apart;  // a point and those that are not in V together with it
    typedef std::vector<std::pair<std::pair<int, int>, Bits>> Triples;  // two points and those that are not in V together with both
    struct More {  // what else is known, computed for hard nodes only
        std::function<Triples()> triples;
        std::vector<std::vector<int>> confs;  // the configurations of the earlier children
    };
    SubResult close_subtree(const std::vector<int>& S, const Bits& A, double maxsec, gls::Rng& rng, const Apart* ap = nullptr, const More* more = nullptr) {
        const int N = A.count();
        if (N > 4096) return SubResult();
        return N <= 128 ? subtree<2>(S, A, maxsec, rng, ap, more) : N <= 192 ? subtree<3>(S, A, maxsec, rng, ap, more) : N <= 256 ? subtree<4>(S, A, maxsec, rng, ap, more)
             : N <= 320 ? subtree<5>(S, A, maxsec, rng, ap, more) : N <= 384 ? subtree<6>(S, A, maxsec, rng, ap, more) : N <= 512 ? subtree<8>(S, A, maxsec, rng, ap, more)
             : N <= 768 ? subtree<12>(S, A, maxsec, rng, ap, more) : N <= 1024 ? subtree<16>(S, A, maxsec, rng, ap, more) : N <= 1536 ? subtree<24>(S, A, maxsec, rng, ap, more)
             : N <= 2048 ? subtree<32>(S, A, maxsec, rng, ap, more) : N <= 3072 ? subtree<48>(S, A, maxsec, rng, ap, more) : subtree<64>(S, A, maxsec, rng, ap, more);
    }
    template <int NW>
    SubResult subtree(const std::vector<int>& S, const Bits& A, double maxsec, gls::Rng& rng, const Apart* ap, const More* more) {
        static thread_local std::deque<std::pair<std::vector<gls::Centre>, Bits>> store;
        SubTree<NW> t(U_, *dic_, use_, far_k_, C_, R_.k, open_, D_, p_.sub, S, A);
        t.world = R_.world, t.lib = &library();
        if (t.world.none() && !R_.nomax) for (int v = 0; v < U_.V; v++) t.world.set(v);
        if (ap) for (auto& [a, ex] : *ap) t.forbid(a, ex);
        for (auto& [c, cov] : store) t.give(c, cov);
        SubResult r;
        r.status = t.run(more ? std::min(maxsec, p_.trip) : maxsec, rng);
        if (r.status == -1 && more && p_.trip < maxsec) {  // a hard one: the triples, too
            const double t0 = now();
            for (auto& [q, ex] : more->triples()) t.forbid(q.first, q.second, ex), r.triples += ex.count();
            r.ttri = now() - t0, r.tri = true;
            const double left = maxsec - p_.trip, first = p_.sub.quad > 0 ? std::min(left, p_.qsec) : left;
            r.status = t.run(first, rng);
            if (r.status == -1 && first < left) {  // and copies with four free points
                t.fixed = fixed_, t.code = [&](const int* x, int s) { return code_bits(x, s); };
                for (auto& x : more->confs) t.confs.push_back({x, code_bits(x.data(), (int)x.size())});
                t.prepare_copies((size_t)p_.qmaps);
                r.status = t.run(left - first, rng);
            }
        }
        for (auto& e : t.ex_) if (e.need) r.excluded.push_back({e.conf, e.y});
        r.stats = t.stats, r.cores = t.cores();
        if (r.status == 1) r.proof = t.proof();
        r.bigs = t.bigs();
        if (p_.substore > 0) for (auto& c : t.fresh()) {
            Bits un;
            uncovered_all(c, un);
            store.push_back({c, un});
            if ((int)store.size() > p_.substore) store.pop_front();
        }
        return r;
    }
    // Claim J for a maximal set M: every V whose points of the parity of M lie in M is covered by C balls, or its points in M are covered by
    // C1 balls up to one of them. V contains the points T and none of the points R (cases by the symmetry of M, see verify_parity.py). Points x of the other half for which M n N(x) is covered so are left out at once.
    struct JointResult {
        int status = -1, out = 0, A = 0;
        SubStats stats, side;
        std::vector<std::vector<gls::Centre>> proof;
    };
    JointResult close_joint(const std::vector<int>& M, const std::vector<int>& T, const std::vector<int>& R, int C1, double maxsec, gls::Rng& rng) {
        load_dict(false);
        JointResult r;
        Bits m, all, half, A, gone;
        for (int x : M) all.set(x);
        for (int x : R) gone.set(x);
        m = all.minus(gone);
        for (int t : T) m = m.minus(far_k_[t]);
        const auto parity = [&](int x) { int s = 0; for (int v : U_.pt[x]) s += v; return s & 1; };
        for (int x = 0; x < U_.V; x++) if (parity(x) == parity(M[0])) half.set(x);
        SubParams ps = p_.sub;
        ps.slack = 1, ps.starts = 4, ps.calm = 6, ps.after = 0, ps.lazy = true, ps.moves = 40, ps.pmoves = 30;
        SubTree<2> side(U_, *dic_, use_, far_k_, C1, R_.k, open_, D_, ps, {}, m);
        std::map<std::string, std::vector<gls::Centre>> first;
        A = m;
        for (int x = 0; x < U_.V; x++) {
            if (half[x] || gone[x]) continue;
            const Bits E = m.minus(far_k_[x]);
            std::vector<gls::Centre> c;
            Bits cov;
            bool good = false;
            for (int f = 1; f <= 4 && !good; f *= 2) good = side.family(Bits(), E, rng, f, c, cov) && E.count_minus(cov) <= 1;
            if (good) first[enc(c)] = c, r.out++;
            else A.set(x);
        }
        for (int t : T) A = A.minus(far_k_[t]);
        for (int t : T) A.set(t);
        r.A = A.count();
        auto go = [&](auto t) {
            t.half = half, t.world = all;
            for (int x = 0; x < U_.V; x++) if (!half[x]) t.world.set(x);
            t.side = [&](const Bits& E, const Bits& P, std::vector<gls::Centre>& c, Bits& cov) { return side.family(E, P, rng, 1, c, cov); };
            r.status = t.run(maxsec, rng), r.stats = t.stats, r.side = side.stats;
            if (!t.cores().empty()) r.status = 0;
            if (r.status == 1) {
                for (auto& [e, c] : first) r.proof.push_back(c);
                for (auto& c : t.proof()) r.proof.push_back(c);
            }
        };
        const int N = r.A;
        if (N <= 256) go(SubTree<4>(U_, *dic_, use_, far_k_, C_, R_.k, open_, D_, p_.sub, T, A));
        else if (N <= 320) go(SubTree<5>(U_, *dic_, use_, far_k_, C_, R_.k, open_, D_, p_.sub, T, A));
        else if (N <= 384) go(SubTree<6>(U_, *dic_, use_, far_k_, C_, R_.k, open_, D_, p_.sub, T, A));
        else if (N <= 448) go(SubTree<7>(U_, *dic_, use_, far_k_, C_, R_.k, open_, D_, p_.sub, T, A));
        else go(SubTree<10>(U_, *dic_, use_, far_k_, C_, R_.k, open_, D_, p_.sub, T, A));
        return r;
    }
    CegarResult test_clauses(double maxsec, uint64_t seed) {  // the root node by clauses
        load_dict(false);
        gls::Rng rng(seed);
        return close_by_clauses(R_.S0, R_.A0, maxsec, rng);
    }

    // Knuth's estimate of the tree. Nothing is written. A dive is a random path from the root; the next child is chosen with
    // probability proportional to a guess of the cost of its subtree, and the costs on the path are divided by the
    // probability of getting there: the sum is an unbiased estimate of the cost of the whole tree.
    struct Estimate {
        long dives = 0;
        double nodes = 0, rounds = 0, secs = 0, err = 0;  // means over the dives; err: standard error of secs
        int depth = 0;
    };
    Estimate estimate(int dives, double max_secs) {
        t0_ = now();
        make_hash();
        load_dict(false);
        std::atomic<int> left{dives};
        std::vector<double> sec;
        Estimate e;
        std::vector<std::thread> th;
        for (int t = 0; t < p_.threads; t++)
            th.emplace_back([&, t] {
                gls::Rng rng(p_.seed * 1000003 + t * 7919);
                while (left-- > 0 && (seconds() < max_secs || t == 0)) {
                    double nodes = 0, rounds = 0, secs = 0;
                    const int d = dive(rng, nodes, rounds, secs);
                    std::lock_guard<std::mutex> l(fmu_);
                    e.dives++, e.nodes += nodes, e.rounds += rounds, e.secs += secs, e.depth = std::max(e.depth, d);
                    sec.push_back(secs);
                    if (seconds() >= max_secs) break;
                }
            });
        for (auto& t : th) t.join();
        const double N = e.dives;
        e.nodes /= N, e.rounds /= N, e.secs /= N;
        for (double x : sec) e.err += (x - e.secs) * (x - e.secs);
        e.err = std::sqrt(e.err / N / std::max(1.0, N - 1));
        return e;
    }

    // Images of the covers of the library that leave points of small weight: the old ones first, then descents from random elements of the group, at
    // least p_.imin of them, until `secs` are over or one leaves nothing. out: the best ones, one for every set of points left. Returns the least weight.
    int picture(const std::vector<uint8_t>& weight, const std::vector<ImageRef>* old, double secs, gls::Rng& r, std::vector<ImageRef>& out, size_t most) const {
        struct Shelf { long serial = -1, version = -1; std::vector<std::shared_ptr<const LibCover>> all, won; size_t next = 0; };
        static thread_local Shelf s;
        if (s.serial != serial_) s = Shelf(), s.serial = serial_;
        if (s.version != lib_->version()) s.version = lib_->version(), s.all = lib_->all();
        const double t0 = cpu();
        std::vector<int> code;
        std::unordered_set<uint64_t> seen;
        out.clear();
        auto put = [&](const std::shared_ptr<const LibCover>& k, const Element& g, int u) {
            if (out.size() >= most && u >= out.back().u) return;
            uint64_t key = 0;
            for (int c : code) if (weight[c]) key += (c + 1) * 0x9E3779B97F4A7C15ull ^ (uint64_t)(c + 1) << 40;
            if (!seen.insert(key).second) return;
            size_t at = out.size();
            while (at && out[at - 1].u > u) at--;
            out.insert(out.begin() + at, ImageRef{k, g, u});
            if (out.size() > most) out.pop_back();
        };
        if (old) {
            std::vector<std::pair<int, size_t>> o;
            for (size_t i = 0; i < old->size(); i++) {
                const int u = lib_->value(*(*old)[i].k, (*old)[i].g, weight, code);
                put((*old)[i].k, (*old)[i].g, u), o.push_back({u, i});
            }
            std::sort(o.begin(), o.end());
            for (size_t i = 0; i < o.size() && i < 6 && (out.empty() || out[0].u); i++) {
                Element g = (*old)[o[i].second].g;
                const int u = lib_->descend(*(*old)[o[i].second].k, g, weight, r, code);
                put((*old)[o[i].second].k, g, u);
            }
        }
        if (!s.all.empty()) for (int q = 0; (out.empty() || out[0].u) && (q < p_.imin || cpu() - t0 < secs); q++) {
            const auto& k = q % 2 && !s.won.empty() ? s.won[r.below((int)s.won.size())] : s.all[r.below((int)s.all.size())];
            Element g = lib_->random(r);
            const int u = lib_->descend(*k, g, weight, r, code);
            k->tries++;
            put(k, g, u);
        }
        if (out.empty()) return 1 << 20;
        out[0].k->wins++;
        if (s.won.size() < 200) s.won.push_back(out[0].k);
        else s.won[s.next] = out[0].k, s.next = (s.next + 1) % 200;
        return out[0].u;
    }
    std::vector<gls::Centre> picture_cover(const ImageRef& i, const Bits& A, Bits& left) const {
        std::vector<int> code;
        static thread_local std::vector<uint8_t> none;
        none.assign(U_.V, 0);
        lib_->value(*i.k, i.g, none, code);
        left = Bits();
        for (int c : code) if (A[c]) left.set(c);
        return lib_->image(i.k->c, i.g);
    }
    std::unique_ptr<CoverLibrary> lib_;
    std::atomic<long> pictured_{0}, picnodes_{0};
    std::atomic<double> tpic_{0};

    // Iterated local search for a cover of the points ids with weights: a cover is improved by exchanges with the balls of the dictionary and the
    // learned ones, then repaired (m); some of its balls are chosen anew, and so on, until late() is true. offer(numbers of balls, uncovered points) and
    // leaves(centres, uncovered points) are told every state that is as good as the best one of its round; enough(): stop. Returns enough().
    template <class L, class O, class V, class E>
    bool iterate(Polish& m, const std::vector<int>& ids, const std::vector<int>& weight, const std::vector<gls::Centre>& from, gls::Rng& rng, L late, O offer, V leaves, E enough) {
        Learned& l = learned();
        if (!l.col.N) l.col.reserve(U_.V, p_.learn);
        Bits A;
        std::vector<int> w(U_.V, 0);
        int top_weight = 0;
        for (size_t i = 0; i < ids.size(); i++) A.set(ids[i]), w[ids[i]] = weight[i], top_weight = std::max(top_weight, weight[i]);
        const int balls = m.balls();
        Slice sl(*cols_, dic_->cov, &l.col, &l.cov, A, balls);
        if (top_weight > 1) sl.set_weights(w);
        std::vector<int> cur, now, best;
        auto places = [&](const std::vector<gls::Centre>& c) {
            std::vector<int> keep, o;
            for (auto* x : {&cur, &now, &best}) for (int i : *x) if (i >= sl.N0) keep.push_back(i - sl.N0);
            for (auto& a : c) o.push_back(sl.N0 + learn_ball(a, keep)), keep.push_back(o.back() - sl.N0);
            return o;
        };
        auto improve = [&](const std::vector<int>& start, std::vector<int>& out) {  // the weight of the points left
            long least = 1l << 40;
            out = start;
            bool stop = false;
            sl.search(start, 1000000, p_.slice, rng, [&](const std::vector<int>& x, const Bits& u, long v) {
                if (v < least) least = v, out = x;
                return stop = offer(sl.numbers(x), u);
            }, late);
            if (stop) return least;
            std::vector<gls::Centre> c, better;
            for (int i : out) c.push_back(i < sl.N0 ? dic_->centre(i) : l.cen[i - sl.N0]);
            m.set_centres(c);
            m.run(p_.sfix, rng, [&](const std::vector<gls::Centre>& q, const std::vector<int>& un) {
                long v = 0;
                Bits u;
                for (int p : un) v += weight[p], u.set(ids[p]);
                if (v < least) least = v, better = q;
                leaves(q, u);
                return enough();
            });
            if (!better.empty()) out = places(better);
            return least;
        };
        auto fresh = [&] {
            sl.greedy(cur, rng);
            const long v = improve(cur, now);
            cur = now;
            return v;
        };
        long cu, bu;
        if (from.empty()) cu = fresh();
        else cur = places(from), cu = improve(cur, now), cur = now;
        best = cur, bu = cu;
        bool other = false;
        for (int idle = 0; !enough() && !late(); idle++) {
            std::vector<int> y = cur;
            sl.shake(y, 1 + (int)rng.below(std::min(p_.shakes, balls)), rng);
            const long u = improve(y, now);
            if (u <= cu + cu / 20) cu = u, cur = now;
            if (u < bu) bu = u, best = now, idle = 0;
            if (idle >= p_.again && !enough()) {
                idle = 0;
                if ((other = !other)) cu = fresh();
                else cur = best, cu = bu;
            }
        }
        return enough();
    }
    // Chen's stratified sampling of the tree below the node `only` (the root by default). Nothing is written. At every depth the
    // open nodes are divided into strata by the size of P and by the number u of points that the cover of the parent leaves; at most
    // `reps` random nodes of each stratum are expanded for all of them (all, if they are not more). The weighted sum is an unbiased
    // estimate of the number of nodes and of the time. The estimates of the subtrees also fill the table of expected costs, so the
    // first samples (`skip` in each thread) are used only for that.
    struct Sampled {
        double nodes = 0, cpu = 0;
        long made = 0;  // nodes expanded for the sample
        int depth = 0;
        std::map<int, std::pair<double, double>> at;            // depth -> nodes, seconds
        std::map<std::string, std::pair<double, double>> kind;  // kind of the record -> nodes, seconds
    };
    std::vector<Sampled> sample(double secs, int width, int skip, int reps) {
        t0_ = now();
        load();
        make_hash();
        load_dict(false);
        std::vector<Sampled> all;
        std::vector<std::thread> th;
        for (int t = 0; t < p_.threads; t++)
            th.emplace_back([&, t] {
                gls::Rng rng(p_.seed * 1000003 + t * 7919);
                for (int i = 0; seconds() < secs || i <= skip; i++) {
                    const Sampled x = chen(rng, width, i < skip ? std::min(reps, 3) : reps);
                    std::lock_guard<std::mutex> l(fmu_);
                    if (i >= skip) all.push_back(x);
                    if (p_.dump == 5) std::printf("  sample %d of thread %d: %.3g nodes, %.4g thread-seconds, depth %d, %ld expanded, at %.0f s%s\n", i, t, x.nodes, x.cpu, x.depth, x.made, seconds(), i < skip ? " (not used)" : "");
                }
            });
        for (auto& t : th) t.join();
        return all;
    }

   private:
    std::map<std::pair<int, int>, std::pair<double, double>> val_;  // (depth, stratum) -> sum of the estimates of a subtree, their number
    std::mutex valmu_;
    Sampled chen(gls::Rng& rng, int width, int reps) {
        struct Rep {
            double w = 0;
            Node nd;
            int np = 0, left = 0;    // left: children
            char rec = 0;            // kind of the record
            std::string name;
            std::vector<int> S;
            int nb = 0;
            Bits A;
            double own = 0, kw = 0;  // seconds of the node itself; kw = 0: a leaf
            std::map<int, int> to;   // stratum of the next depth -> number of children in it
        };
        using Strata = std::map<int, std::vector<Rep>>;
        Sampled res;
        std::vector<Strata> lev(1);
        Rep r0;
        r0.w = 1, r0.nd.S = R_.S0, r0.nd.A = R_.A0;
        lev[0][0].push_back(std::move(r0));
        for (size_t d = 0; d < lev.size() && !lev[d].empty(); d++) {
            lev.emplace_back();
            const bool above = 2 * d < p_.only.size();  // on the way to the node `only`
            if (p_.dump == 6) {
                size_t n = 0;
                double w = 0;
                for (auto& [k, v] : lev[d]) for (Rep& x : v) n++, w += x.w;
                std::printf("    depth %zu: %zu strata, %zu nodes for %.3g, at %.1f s\n", d, lev[d].size(), n, w, seconds());
            }
            Strata next;
            for (auto& [key, stratum] : lev[d])
                for (Rep& r : stratum) {
                    const double c0 = cpu();
                    Bits A = r.nd.A, B, compat;
                    rules(r.nd.S, r.nd.F, A, B, compat);
                    r.np = A.count_minus(B);
                    Step st;
                    const std::string name = r.nd.path.empty() ? std::string(1, 47) : r.nd.path;
                    auto it = records_.find(name);
                    double guess = 0;
                    if (p_.model > 0 && !above && (int)r.nd.S.size() >= p_.subat) guess = p_.model * std::exp(-23.86 + 0.1316 * A.count() + 1.034 * std::min(10.0, (double)r.nd.S.size()));
                    if (guess > p_.sublim) guess = 0;
                    if (guess > 0) st.kind = 's', res.made++;
                    else if (above && it != records_.end()) {
                        st.kind = it->second.kind, st.reps = it->second.reps, st.orb = orbits(r.nd, A.minus(B)), st.warm = r.nd.warm;
                        if (st.kind == 'c') st.warm = std::make_shared<std::vector<gls::Centre>>(dec(it->second.data));
                    } else {
                        st = expand(r.nd, A, B, compat, rng), res.made++;
                        if (!st.reps.empty() && r.np <= p_.clause) {
                            CegarResult q;
                            if (p_.cegar < 0) q.status = 1;  // only counted
                            if (p_.dump == 12) {
                                std::string h;
                                for (int i = 0; i < U_.V; i += 4) h += "0123456789abcdef"[A[i] + 2 * A[i + 1] + 4 * A[i + 2] + 8 * A[i + 3]];
                                std::printf("PPS %.6g %s %s %d\n", r.w, join(r.nd.S).c_str(), h.c_str(), r.np);
                            }
                            else q = close_by_clauses(r.nd.S, A, p_.cegar > 0 ? p_.cegar : 60, rng);
                            st = Step();
                            st.kind = q.status == 1 ? 's' : q.status == 0 ? 'k' : 'l';
                            if (p_.dump == 9) std::printf("SAT %zu |P|=%d weight %.3g: %d, %ld sets, %ld conflicts, %.3f s (solver %.3f, covers %.3f, exact %.3f, all %.3f) cores %ld new %ld\n", d, r.np, r.w, q.status, q.iters, q.conflicts, q.secs, q.tsat, q.tcov, q.texact, cpu() - c0, q.cores, q.news);
                        }
                    }
                    double shut = 0;  // children closed by the rules
                    if (!st.reps.empty()) {
                        r.kw = std::pow((double)st.reps.size(), p_.kpow);
                        Bits cov;
                        if (st.warm) uncovered_all(*st.warm, cov);
                        for (Node& c : children(r.nd, st.reps, A, st.orb, st.warm)) {
                            c.imgs = st.imgs;
                            if (above && c.path != p_.only.substr(0, c.path.size())) continue;
                            Bits a = c.A, b, q;
                            if (!rules(c.S, c.F, a, b, q)) {
                                shut++;
                                continue;
                            }
                            const int k = a.count_minus(b)/width * 16 + (int)std::log2(1.0 + a.count_minus(cov));
                            r.to[k]++;
                            Rep x;
                            c.fam = st.fam, c.dead = st.dead;
                            x.w = r.w, x.nd = std::move(c);
                            next[k].push_back(std::move(x));
                        }
                    }
                    r.own = cpu() - c0 + guess;
                    r.S = r.nd.S, r.nb = B.count(), r.A = A;
                    if (p_.dump == 11 && (int)d == p_.ddepth) {
                        std::string h;
                        for (int i = 0; i < U_.V; i += 4) h += "0123456789abcdef"[A[i] + 2 * A[i + 1] + 4 * A[i + 2] + 8 * A[i + 3]];
                        std::printf("PPS %.6g %s %s %d\n", r.w, join(r.S).c_str(), h.c_str(), r.np);
                    }
                    r.name = r.nd.path, r.rec = st.kind, r.left = (int)st.reps.size();
                    r.nd = Node();
                    if (above) continue;
                    res.nodes += r.w * (1 + shut), res.cpu += r.w * r.own, res.depth = std::max(res.depth, (int)d);
                    auto add = [&](std::pair<double, double>& p) { p.first += r.w * (1 + shut), p.second += r.w * r.own; };
                    add(res.at[(int)d]);
                    add(res.kind[st.reps.empty() ? (st.kind == 'u' ? "core" : st.kind == 's' ? "sat" : st.kind == 'k' ? "satcore" : st.kind == 'l' ? "satlimit" : "leaf") : st.used == 1 ? "look" : std::string(1, st.kind)]);
                }
            // The nodes to expand are divided among the strata in proportion to their share of the cost in the earlier samples.
            std::map<int, int> quota;
            {
                std::lock_guard<std::mutex> l(valmu_);
                std::map<int, double> share;
                double sum = 0;
                for (auto& [k, v] : next) {
                    double w = 0;
                    for (auto& x : v) w += x.w;
                    auto it = val_.find({(int)d + 1, k});
                    if (it != val_.end()) sum += share[k] = w * it->second.first/it->second.second;
                }
                for (auto& [k, v] : next) {
                    const double q = sum > 0 ? 0.4 + 0.6 * (share.count(k) ? share[k]/sum * (double)next.size() : 1.0) : 1.0;  // a part is divided evenly
                    quota[k] = std::max(1, std::min((int)v.size(), (int)std::ceil(q * reps)));
                }
            }
            for (auto& [k, v] : next) {  // x stays with the probability min(1, w/tau), the sum of these = reps; its weight is then max(w, tau)
                auto& out = lev[d + 1][k];
                const int reps = quota[k];
                if ((int)v.size() <= reps) {
                    out = std::move(v);
                    continue;
                }
                double lo = 0, hi = 0;
                for (auto& x : v) hi += x.w;
                for (int i = 0; i < 60; i++) {
                    const double tau = 0.5 * (lo + hi);
                    double sum = 0;
                    for (auto& x : v) sum += std::min(1.0, x.w/tau);
                    (sum > reps ? lo : hi) = tau;
                }
                double acc = rng.unit();
                for (size_t i = v.size(); i > 1; i--) std::swap(v[i - 1], v[rng.below((int)i)]);
                for (auto& x : v) {
                    acc += std::min(1.0, x.w/hi);
                    if (acc < 1) continue;
                    acc -= 1;
                    x.w = std::max(x.w, hi);
                    out.push_back(std::move(x));
                }
            }
        }
        std::map<int, double> below, here;  // the mean cost of a subtree by stratum, from the last depth up
        for (size_t d = lev.size(); d-- > 0; below.swap(here), here.clear())
            for (auto& [key, stratum] : lev[d]) {
                double sum = 0, w = 0;
                for (Rep& r : stratum) {
                    double v = r.own;
                    for (auto& [k, num] : r.to) v += num * below[k];
                    sum += r.w * v, w += r.w;
                    if (r.kw > 0) add_cost(r.np, 1e5 * v, r.kw);
                    if (p_.dump == 8 && r.w * v > 0.02 * res.cpu) {
                        std::string h;
                        for (int i = 0; i < U_.V; i += 4) h += "0123456789abcdef"[r.A[i] + 2 * r.A[i + 1] + 4 * r.A[i + 2] + 8 * r.A[i + 3]];
                        std::printf("NODE %zu %s %s |B|=%d |P|=%d %c weight %.3g subtree %.3g thread-seconds\n", d, join(r.S).c_str(), h.c_str(), r.nb, r.np, r.rec, r.w, v);
                    }
                    if (p_.dump == 7 && 2 * d >= p_.only.size() && r.w * v > 0.01 * res.cpu)
                        std::printf("HEAVY %zu S=%s |B|=%d |P|=%d %c %d children, weight %.3g, %.3g thread-seconds, %.1f %% of the sample\n", d, join(r.S).c_str(), r.nb, r.np, r.rec, r.left, r.w, v, 100 * r.w * v/res.cpu);
                }
                if (w > 0) {
                    here[key] = sum/w;
                    std::lock_guard<std::mutex> l(valmu_);
                    auto& q = val_[{(int)d, key}];
                    q.first += sum/w, q.second += 1;
                }
            }
        return res;
    }

    struct Sub {  // cost of the subtree of an expanded node, in rounds
        std::shared_ptr<Sub> up;
        std::atomic<int> left{0};
        std::atomic<long> cost{0};
        std::atomic<bool> replayed{false};  // some node was read from the certificate: the cost is not known
        int np = 0, depth = 0;
        double kw = 1;  // the number of children to the power kpow
        int kids = 0, wleft = 0, est = -1;  // children; points that the best cover leaves; Node::est
        std::shared_ptr<const void> found;  // the covers found at the node (Stock::Part)
    };
    // Configurations of the children of one node, as a hash table: code of the ordered configuration -> least child index.
    struct Forbidden {
        std::shared_ptr<const Forbidden> up;  // one level higher
        int size = 0;                         // points in a configuration
        uint64_t mask = 0;
        std::vector<uint64_t> key;
        std::vector<int> val;
        void add(uint64_t k, int v) {
            uint64_t i = k & mask;
            while (val[i] >= 0 && key[i] != k) i = (i + 1) & mask;
            if (val[i] < 0 || v < val[i]) key[i] = k, val[i] = v;
        }
        int find(uint64_t k) const {  // least index or -1
            for (uint64_t i = k & mask; val[i] >= 0; i = (i + 1) & mask)
                if (key[i] == k) return val[i];
            return -1;
        }
        // Quick test: an invariant of a set of points under isometries, see Solver::dw_. tot: of the configuration of child i;
        // the table: of every nonempty subset of a configuration -> the children i it belongs to, bit min(i, 63).
        std::vector<uint32_t> tot, pkey;
        std::vector<uint32_t> rest;  // of the configuration of child i without two of its points, in the order (0,1), (0,2), (1,2), (0,3), ...
        std::vector<uint64_t> pval, sieve = std::vector<uint64_t>(1024, 0);  // sieve: a bitmap of the keys, for a fast answer "not there"
        uint32_t pmask = 0;
        static uint32_t spot(uint32_t k) { return (k * 2654435761u) >> 16; }
        bool sieved(uint32_t k) const { return sieve[spot(k) >> 6] >> (spot(k) & 63) & 1; }
        void padd(uint32_t k, int v) {
            sieve[spot(k) >> 6] |= 1ull << (spot(k) & 63);
            uint32_t i = k & pmask;
            while (pval[i] && pkey[i] != k) i = (i + 1) & pmask;
            pkey[i] = k, pval[i] |= 1ull << std::min(v, 63);
        }
        uint64_t part_of(uint32_t k) const {
            for (uint32_t i = k & pmask; pval[i]; i = (i + 1) & pmask)
                if (pkey[i] == k) return pval[i];
            return 0;
        }
        // Deep levels (Boolean cube): no table of all orders. base + rep[i]: the configuration of child i in this order; code: of this
        // order; deg: a finer invariant; bits: the invariants of all nonempty subsets of the configurations, as a bitmap.
        bool deep = false;
        std::vector<int> base, rep;
        std::vector<uint64_t> code, deg, bits;
        static constexpr int LOG = 20;
        bool may_be_part(uint32_t k) const {
            k = (k * 2654435761u) >> (32 - LOG);
            return bits[k >> 6] >> (k & 63) & 1;
        }
    };
    struct Cover {
        Bits cov;
        std::vector<gls::Centre> c;
    };
    using CoverP = std::shared_ptr<const Cover>;
    using Covers = std::vector<CoverP>;
    struct Node {
        std::shared_ptr<Sub> sub;  // of the parent
        std::vector<int> S;
        Bits A;  // admissible points before the rules are applied
        Bits F;  // forced points (units)
        std::shared_ptr<const Covers> cl;  // covers with few uncovered points, found above
        std::string path;
        std::shared_ptr<std::vector<gls::Centre>> warm;
        std::shared_ptr<const Covers> fam;      // almost complete covers found in the parent
        std::shared_ptr<const std::vector<ImageRef>> imgs;  // good images of known covers, found in the parent
        std::shared_ptr<const Forbidden> forb;  // of the siblings of the node and of its ancestors
        double share = 0;
        int dead = 0;                           // bit i: families of kind i do not even cover B
        int wleft = 0;                          // points that the best cover left before the children were chosen
        int est = -1;                           // points that the best cover known to the parent leaves
    };
    struct Record {
        char kind;
        std::string data;       // centres / vertex
        std::vector<int> reps;  // representatives, in the order of the children
    };
    struct Entry {
        Bits cov;
        std::vector<gls::Centre> c;
    };

    int balls(const Node& nd, int np) const {
        return np > 4 && !all_balls() && (int)(nd.S.size() - R_.S0.size()) < p_.tdepth ? std::max(1, C_ - p_.tless) : C_;
    }
    static bool& all_balls() {  // set while a node is searched again because `tless` balls fewer do not even cover B
        static thread_local bool f = false;
        return f;
    }
    std::shared_ptr<const Dict> dic_;
    std::shared_ptr<const Columns> cols_;
    static std::shared_ptr<const Columns> columns(const std::shared_ptr<const Dict>& d) {  // one copy for all solvers of the program
        static std::map<const Dict*, std::shared_ptr<const Columns>> all;
        static std::mutex mu;
        std::lock_guard<std::mutex> l(mu);
        auto& c = all[d.get()];
        if (!c) {
            auto x = std::make_shared<Columns>();
            x->reserve(MAXV, (int)d->size());
            for (size_t i = 0; i < d->size(); i++) x->put((int)i, d->cov[i]);
            c = x;
        }
        return c;
    }
    std::vector<int> use_;  // the balls of the dictionary with at least 8 points of the root
    void load_dict(bool verbose) {
        if (p_.dict.empty() || dic_) return;
        std::string file = p_.dict;  // %k stands for the squared diameter
        if (const size_t q = file.find("%k"); q != std::string::npos) file.replace(q, 2, std::to_string(R_.k));
        dic_ = Dict::get(U_, file, p_.maxorb, R_.k, open_, D_);
        if (!dic_) std::fprintf(stderr, "cannot read the dictionary %s\n", file.c_str()), std::exit(2);
        for (size_t i = 0; i < dic_->size(); i++) if (dic_->cov[i].count_and(R_.A0) >= p_.dmin) use_.push_back((int)i);
        if (verbose) std::printf("  dictionary: %zu of %zu balls, %d types (%d more need a finer grid)\n", use_.size(), dic_->size(), dic_->types, dic_->coarse);
        if (use_.empty()) dic_ = nullptr;
        if (dic_ && p_.slice > 0) cols_ = columns(dic_);
        if (p_.images > 0 && !lib_) {
            lib_ = std::make_unique<CoverLibrary>(U_, R_.S0, R_.A0, D_, (size_t)p_.icap);
            for (const std::string& f : {p_.ilib, library_file()}) if (!f.empty()) for (auto& c : CoverLibrary::load(f, U_.n)) {
                if ((int)c.size() != C_) continue;
                Bits cov;
                uncovered_all(c, cov);
                lib_->add(c, R_.A0.minus(cov));
            }
            if (verbose && lib_->size()) std::printf("  library: %zu covers\n", lib_->size());
        }
    }
    std::string library_file() const { return dir_ + "/" + R_.name + ".lib"; }
    // Balls found by annealing, kept by every worker: neighbouring nodes need almost the same balls. The numbers of these balls
    // follow those of the dictionary. A ring: the oldest ball is replaced.
    struct Learned {
        long serial = -1;
        std::vector<Bits> cov;
        std::vector<gls::Centre> cen;
        std::vector<uint64_t> key;
        std::unordered_map<uint64_t, int> known;
        size_t next = 0;
        Columns col;
    };
    struct Ring {
        long serial = -1;
        std::vector<Entry> e;
        size_t next = 0;
    };
    Ring& ring() const {
        static thread_local Ring l;
        if (l.serial != serial_) l = Ring(), l.serial = serial_;
        return l;
    }
    void ring_put(const std::vector<gls::Centre>& c, const Bits& cov) const {
        if (p_.ksub > 0 && lib_) found_here()->add(cov, plain(*lib_, c), true);
        if (p_.ring <= 0) return;
        Ring& l = ring();
        if ((int)l.e.size() < p_.ring) return l.e.push_back({cov, c});
        l.e[l.next] = {cov, c};
        l.next = (l.next + 1) % l.e.size();
    }
    static long new_serial() {
        static std::atomic<long> n{0};
        return n++;
    }
    const long serial_ = new_serial();
    Learned& learned() const {
        static thread_local Learned l;
        if (l.serial != serial_) l = Learned(), l.serial = serial_;
        return l;
    }
    void learn(const std::vector<gls::Centre>& c) const {
        if (p_.learn <= 0) return;
        for (auto& a : c) if (a[0] >= 0) learn_ball(a, {});
    }
    // The place of the ball among the learned ones; the places in `keep` are not given to new balls.
    int learn_ball(const gls::Centre& a, const std::vector<int>& keep) const {
        Learned& l = learned();
        const long T = gls::threshold(R_.k, D_, open_);
        Bits b;
        if (splits()) b = ball_points(a);
        else for (int x = 0; x < U_.V; x++) {
            long s = 0;
            for (int i = 0; i < U_.n; i++) s += ((long)D_ * U_.pt[x][i] - a[i]) * ((long)D_ * U_.pt[x][i] - a[i]);
            if (s <= T) b.set(x);
        }
        const uint64_t h = hash_bits(b);
        if (auto it = l.known.find(h); it != l.known.end()) return it->second;
        if (p_.slice > 0 && !l.col.N) l.col.reserve(U_.V, p_.learn);
        size_t at = l.cov.size();
        if ((int)at < p_.learn) {
            l.cov.push_back(b), l.cen.push_back(a), l.key.push_back(h);
        } else {
            while (std::find(keep.begin(), keep.end(), (int)l.next) != keep.end()) l.next = (l.next + 1) % l.cov.size();
            at = l.next, l.next = (l.next + 1) % l.cov.size();
            if (p_.slice > 0) l.col.take((int)at, l.cov[at]);
            l.known.erase(l.key[at]);
            l.cov[at] = b, l.cen[at] = a, l.key[at] = h;
        }
        l.known[h] = (int)at;
        if (p_.slice > 0) l.col.put((int)at, b);
        return (int)at;
    }
    gls::Centre ball_centre(int i) const {
        const int N = (int)dic_->size();
        return i < N ? dic_->centre(i) : learned().cen[i - N];
    }
    static double cpu() { return 1e-9 * (double)clock_gettime_nsec_np(CLOCK_THREAD_CPUTIME_ID); }
    // again() is called after every part of the search that found no cover: false to stop, true to go on with twice the rounds
    template <class F, class G>
    long dict_search(const Bits& A, const Bits& B, int balls, long rounds, gls::Rng& rng, F offer, G again, bool whole = false) {
        const int bits = whole ? A.count() : A.count() + 2 * B.count();
        return bits <= 192    ? disc_search<3>(A, B, balls, rounds, rng, offer, again, whole)
               : bits <= 256  ? disc_search<4>(A, B, balls, rounds, rng, offer, again, whole)
               : bits <= 512  ? disc_search<8>(A, B, balls, rounds, rng, offer, again, whole)
               : bits <= 1024 ? disc_search<16>(A, B, balls, rounds, rng, offer, again, whole)
               : bits <= 2304 ? disc_search<36>(A, B, balls, rounds, rng, offer, again, whole)
               : bits <= 4608 ? disc_search<72>(A, B, balls, rounds, rng, offer, again, whole)
               : bits <= 7168 ? disc_search<112>(A, B, balls, rounds, rng, offer, again, whole)
                              : disc_search<(3 * MAXV + 63)/64>(A, B, balls, rounds, rng, offer, again, whole);
    }
    // Search over the dictionary; see Disc. offer(balls, uncovered points) returns true to stop. Returns the rounds used.
    template <int NW, class F, class G>
    long disc_search(const Bits& A, const Bits& B, int balls, long rounds, gls::Rng& rng, F offer, G again, bool whole) {
        Disc<NW> d(*dic_, use_, learned().cov, A, B, whole ? 1 : 3, balls, whole ? 1 << 30 : NW <= 4 ? p_.dcap : std::max(500, p_.dcap * 4/NW));
        uint64_t last = 0;
        bool found = false;
        long used = 0;
        do used += d.search(rounds * p_.dmoves, rng, [&](const std::vector<int>& ball, const typename Disc<NW>::W& un, int) {
            uint64_t h = 1;
            for (int z = 0; z < NW; z++) h = (h ^ un[z]) * 0x9E3779B97F4A7C15ull, h ^= h >> 29;
            if (h == last) return false;
            last = h;
            Bits u;
            for (int z = 0; z < NW; z++)
                for (uint64_t x = un[z] & d.first[z]; x; x &= x - 1) u.set(d.point[z * 64 + __builtin_ctzll(x)]);
            return found = offer(ball, u);
        });
        while (!found && again() && (rounds *= 2));
        return (used + p_.dmoves - 1)/p_.dmoves + 1;
    }

    const Universe& U_;
    Root R_;
    int C_, D_;
    bool open_;
    Params p_;
    std::string dir_;
    std::vector<Bits> far_k_, far_m_;
    std::deque<Node> q_;
    std::mutex mu_, omu_, pmu_, fmu_;
    std::condition_variable cv_;
    long pending_ = 0;
    const uint64_t born_ = clock_gettime_nsec_np(CLOCK_UPTIME_RAW);
    std::atomic<int> waiting_{0}, helpers_{0};
    std::atomic<bool> stop_{false}, done_{false};
    std::FILE *out_ = nullptr, *log_ = nullptr;
    std::unordered_map<std::string, Record> records_;
    std::vector<std::unique_ptr<Entry>> pool_;
    std::atomic<long> pool_n_{0};
    double t0_ = 0, frac_ = 0, lst_ = 0, end_s_ = 0;
    std::atomic<double> root_s_{0};

    static std::string join(const std::vector<int>& v) {
        std::string s;
        for (size_t i = 0; i < v.size(); i++) s += (i ? "," : "") + std::to_string(v[i]);
        return s;
    }
    static const char* digits() { return "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"; }
    static int undigit(char c) { return c <= '9' ? c - '0' : c >= 'a' ? c - 'a' + 10 : c - 'A' + 36; }
    std::string enc(const std::vector<gls::Centre>& c) const {
        std::string s;
        for (auto& a : c)
            for (int v : a) {
                if (a[0] < 0) {
                    s += a[0] == -1 ? '+' : '-';
                    continue;
                }
                if (U_.amax * D_ > 61) s += digits()[v / 62];
                s += digits()[v % 62];
            }
        return s;
    }
    std::vector<gls::Centre> dec(const std::string& s) const {
        const int w = U_.amax * D_ > 61 ? 2 : 1;
        std::vector<gls::Centre> c(s.size() / (w * U_.n), gls::Centre(U_.n));
        for (size_t j = 0; j < c.size(); j++)
            for (int i = 0; i < U_.n; i++) {
                const char* p = &s[(j * U_.n + i) * w];
                if (*p == '+' || *p == '-') {
                    c[j][i] = *p == '+' ? -1 : -2;
                    continue;
                }
                c[j][i] = (int16_t)(w == 2 ? undigit(p[0]) * 62 + undigit(p[1]) : undigit(p[0]));
            }
        return c;
    }

    void load() {
        std::string path = dir_ + "/" + R_.name + ".cert";
        std::FILE* f = std::fopen(path.c_str(), "r");
        if (!f) return;
        std::string buf;
        long good = 0;
        int ch;
        while ((ch = std::fgetc(f)) != EOF) {
            if (ch != '\n') {
                buf += (char)ch;
                continue;
            }
            good = std::ftell(f);
            if (!buf.empty() && buf[0] == '#') {  // the tree must be continued with the rules it was begun with
                const size_t i = buf.find(" iso=");
                p_.iso = i == std::string::npos ? 0 : std::atoi(&buf[i + 5]);
                p_.full = buf.find(" full=1") != std::string::npos;
                p_.units = buf.find(" units=1") != std::string::npos;
            } else if (!buf.empty()) {
                // path kind data reps
                size_t a = buf.find(' '), b = buf.find(' ', a + 1), c = buf.find(' ', b + 1);
                if (a == std::string::npos || b == std::string::npos || c == std::string::npos) {
                    std::fprintf(stderr, "bad line in %s: %s\n", path.c_str(), buf.c_str());
                    std::exit(2);
                }
                Record r;
                r.kind = buf[a + 1];
                if (r.kind != 's') r.data = buf.substr(b + 1, c - b - 1);
                std::string s = buf.substr(c + 1);
                for (size_t p = 0; p < s.size() && s != "-";) {
                    r.reps.push_back(std::atoi(&s[p]));
                    p = s.find(',', p);
                    if (p == std::string::npos) break;
                    p++;
                }
                records_[buf.substr(0, a)] = std::move(r);
            }
            buf.clear();
        }
        std::fclose(f);
        if (!buf.empty()) {  // the last line was cut by a crash: drop it
            if (truncate(path.c_str(), good)) std::perror("truncate");
        }
    }

    void write(const std::string& path, char kind, const std::string& data, const std::vector<int>& reps) {
        std::string line = (path.empty() ? std::string("/") : path) + " " + kind + " " + (data.empty() ? "-" : data) + " " +
                           (reps.empty() ? "-" : join(reps)) + "\n";
        std::lock_guard<std::mutex> l(omu_);
        std::fwrite(line.data(), 1, line.size(), out_);
    }

    // Codes of ordered configurations (x_1, ..., x_e). The orbit of (S0, x_1, ..., x_e) under coordinate permutations (and
    // sign changes) is the multiset of its columns (up to sign); the code is the sum of random numbers assigned to them.
    // An accidental collision could only make the certificate invalid, and the verifier would notice it.
    static constexpr int MAXISO = 7;
    std::vector<uint64_t> colhash_[MAXISO + 1];

    // Invariant of a set of points: the sum of dw_[squared distance] over its pairs and of pw_ over its points (pw_ depends on the
    // distances to the fixed points of S0 and, in the ternary cube, on the number of nonzero coordinates).
    uint32_t dw_[256];
    std::vector<uint32_t> pw_;

    std::vector<int> fixed_;  // points that every element of the group fixes
    std::vector<Bits> near_;
    int free_ = 0;        // the last free_ points of S0 are ordinary points of a configuration (0 without full)
    bool compl_ = false;  // full and m = k: the group contains the translations, a column is the same as its complement

    void make_hash() {
        const int tables = U_.amax == 1 ? std::min(p_.iso, p_.deep - 1) : p_.iso;  // levels with a table of all orders
        if (tables > MAXISO || p_.iso > 20) std::fprintf(stderr, "iso is too large\n"), std::exit(2);
        if (p_.full && (U_.amax != 1 || !p_.iso)) std::fprintf(stderr, "full=1 needs the Boolean cube and iso >= 1\n"), std::exit(2);
        free_ = p_.full ? ((R_.m == R_.k || R_.half) && !R_.rooted ? 2 : (int)R_.S0.size() - 1) : 0;
        if (!R_.ref.empty()) fixed_ = R_.ref, free_ = R_.free;
        else fixed_.assign(R_.S0.begin(), R_.S0.end() - free_);
        near_.assign(U_.V, Bits());
        if (R_.near >= 0) for (int v = 0; v < U_.V; v++) for (int i = 0; i < U_.n; i++) near_[v].set(v ^ (1 << i));
        if (R_.all_free) fixed_.clear(), free_ = (int)R_.S0.size();
        compl_ = p_.full && fixed_.empty();
        if (p_.iso) R_.extra += " iso=" + std::to_string(p_.iso);
        if (p_.full) R_.extra += " full=1";
        if (p_.units) R_.extra += " units=1";
        gls::Rng r(20261223);
        const int rows0 = (int)fixed_.size() + free_;
        {
            gls::Rng q(77);
            for (auto& w : dw_) w = (uint32_t)(q.next() >> 13);
            std::vector<std::vector<uint32_t>> u(rows0 + 1, std::vector<uint32_t>(256));
            for (auto& a : u) for (auto& w : a) w = (uint32_t)(q.next() >> 13);
            pw_.assign(U_.V, 0);
            for (int x = 0; x < U_.V; x++) {
                for (int j = 0; j < rows0 - free_; j++) pw_[x] += u[j][U_.d2(x, fixed_[j])];
                if (U_.amax == 2) {
                    int h = 0;
                    for (int c : U_.pt[x]) h += c != 1;
                    pw_[x] += u[rows0][h];
                }
            }
        }
        for (int e = 1; e <= tables; e++) {
            const int rows = rows0 + e;
            int N = 1;
            for (int i = 0; i < rows; i++) N *= 3;
            colhash_[e].resize(N);
            for (int c = 0; c < N; c++) {
                int f = c;
                if (U_.amax == 2 || compl_) {  // the column with the opposite sign (or the complement): digits v -> amax - v
                    f = 0;
                    for (int i = 0, x = c, q = 1; i < rows; i++, x /= 3, q *= 3) f += std::max(0, U_.amax - x % 3) * q;
                }
                colhash_[e][c] = f < c ? colhash_[e][f] : r.next();
            }
        }
    }
    // The points of S that are ordinary points of configurations, in order: those of S0, then the chosen ones.
    std::vector<int> free_points(const std::vector<int>& S) const { return {S.begin() + ((long)R_.S0.size() - free_), S.end()}; }

    // code(x) = lo[x mod split] + hi[x / split] for the ordered configuration (T, x) with x at position `pos`.
    struct Coder {
        int split = 1;
        std::vector<uint64_t> lo, hi;
        uint64_t operator()(int x) const { return lo[x % split] + hi[x / split]; }
    };
    void coder(const int* T, int e, int pos, Coder& c) const {  // T: the other e + free_ - 1 points in order
        const int n = U_.n, q = U_.amax + 1, fixed = (int)fixed_.size(), m = e + free_, h = n / 2;
        uint64_t inc[gls::Search::MAXN][3];
        for (int i = 0; i < n; i++) {
            int col = 0, w = 1, at = 0;
            for (int j = 0; j < fixed; j++, w *= 3) col += U_.pt[fixed_[j]][i] * w;
            for (int j = 0, t = 0; j < m; j++, w *= 3) {
                if (j == pos) at = w;
                else col += U_.pt[T[t++]][i] * w;
            }
            for (int v = 0; v < q; v++) inc[i][v] = colhash_[e][col + v * at];
        }
        auto fill = [&](std::vector<uint64_t>& a, int from, int to) {
            a.assign(1, 0);
            for (int i = from; i < to; i++) {
                const size_t m = a.size();
                a.resize(m * q);
                for (int v = q - 1; v >= 0; v--)
                    for (size_t j = 0; j < m; j++) a[v * m + j] = a[j] + inc[i][v];
            }
        };
        fill(c.lo, 0, h);
        fill(c.hi, h, n);
        c.split = (int)c.lo.size();
    }

    // Deep configurations, Boolean cube only: q points in a given order; the fixed points of S0 come first (they are 0 or absent).
    static uint64_t mix(uint64_t x) {
        x += 0x9E3779B97F4A7C15ull;
        x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
        x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
        return x ^ (x >> 31);
    }
    // The multiset of the columns (up to the complement if the translations belong to the group) as a sum of hashes.
    uint64_t code_bits(const int* T, int q) const {
        uint64_t h = 0;
        const uint32_t all = (1u << q) - 1;
        for (int i = 0; i < U_.n; i++) {
            uint32_t c = 0;
            for (int j = 0; j < q; j++) c |= (uint32_t)(T[j] >> i & 1) << j;
            if (compl_ && (c & 1)) c ^= all;
            uint64_t a = c;
            for (size_t j = 0; j < fixed_.size(); j++) a |= (uint64_t)(fixed_[j] >> i & 1) << (32 + j);
            h += mix(a);
        }
        return h;
    }
    uint64_t degrees(const int* T, int q) const {
        uint32_t a[32];
        for (int i = 0; i < q; i++) a[i] = pw_[T[i]];
        for (int i = 0; i < q; i++) for (int j = 0; j < i; j++) {
            const uint32_t w = dw_[__builtin_popcount(T[i] ^ T[j])];
            a[i] += w, a[j] += w;
        }
        uint64_t h = 0;
        for (int i = 0; i < q; i++) h += mix(a[i]);
        return h;
    }
    // Does some order of the points Y have the code of X (X in its order)? Orders that keep all distances are tried.
    bool same_config(const int* X, uint64_t codeX, const int* Y, int q) const {
        int at[32], Z[32];
        uint32_t used = 0;
        int l = 0;
        at[0] = -1;
        while (l >= 0) {
            if (at[l] >= 0) used &= ~(1u << at[l]);
            int j = at[l] + 1;
            for (; j < q; j++) {
                if (used >> j & 1 || pw_[Y[j]] != pw_[X[l]]) continue;
                bool ok = true;
                for (int i = 0; i < l && ok; i++) ok = __builtin_popcount(Y[j] ^ Z[i]) == __builtin_popcount(X[l] ^ X[i]);
                if (ok) break;
            }
            if (j == q) {
                l--;
                continue;
            }
            at[l] = j, Z[l] = Y[j], used |= 1u << j;
            if (l + 1 < q) {
                at[++l] = -1;
                continue;
            }
            if (code_bits(Z, q) == codeX) return true;
        }
        return false;
    }
    bool deep_level(int e) const { return U_.amax == 1 && e >= p_.deep; }

    std::vector<int> classes_deep(const std::vector<int>& S, const Bits& P) const {
        std::vector<int> T = free_points(S);
        const int q = (int)T.size() + 1;
        T.push_back(0);
        std::unordered_map<uint64_t, std::vector<std::pair<int, uint64_t>>> found;  // invariant -> representatives and their codes
        std::vector<int> rep(U_.V), X = T;
        std::iota(rep.begin(), rep.end(), 0);
        P.each([&](int x) {
            T[q - 1] = x;
            auto& v = found[degrees(T.data(), q)];
            for (auto& [y, code] : v) {
                X[q - 1] = y;
                if (same_config(X.data(), code, T.data(), q)) return void(rep[x] = y);
            }
            v.push_back({x, code_bits(T.data(), q)});
        });
        return rep;
    }

    // rep[x] = least point y such that S + x and S + y are isomorphic configurations.
    std::vector<int> classes(const std::vector<int>& S, const Bits& P) const {
        std::vector<int> T = free_points(S);
        const int e = (int)(S.size() - R_.S0.size()) + 1;
        if (deep_level(e)) return classes_deep(S, P);
        std::vector<uint64_t> best(U_.V, ~0ull);
        std::sort(T.begin(), T.end());
        Coder c;
        do {
            for (int pos = 0; pos < e + free_; pos++) {
                coder(T.data(), e, pos, c);
                P.each([&](int x) { best[x] = std::min(best[x], c(x)); });
            }
        } while (std::next_permutation(T.begin(), T.end()));
        std::unordered_map<uint64_t, int> id;
        std::vector<int> rep(U_.V);
        for (int x = 0; x < U_.V; x++) rep[x] = P[x] ? id.emplace(best[x], x).first->second : x;
        return rep;
    }

    std::vector<int> orbits(const Node& nd, const Bits& P) const {
        const int d = depth_of(nd), sw = d == 0 && !p_.full ? R_.sw : 0;
        std::vector<int> T = fixed_;
        for (int x : free_points(nd.S)) T.push_back(x);
        if (d + 1 > p_.iso && !sw && U_.amax == 1) return stabilizer_orbits(T, P);
        if (d + 1 > p_.iso && !sw && U_.amax == 2 && U_.n <= 8) return signed_orbits(T, P);
        if (d + 1 > p_.iso || sw) return U_.orbits(T, sw);
        return classes(nd.S, P);
    }
    // The same as U_.orbits(S) for the points of P (a union of orbits): x and y are in one orbit if they have as many ones in every
    // class of coordinates that no point of S tells apart.
    std::vector<int> stabilizer_orbits(const std::vector<int>& S, const Bits& P) const {
        int cls[16], nc = 0;
        for (int i = 0; i < U_.n; i++) {
            uint64_t c = 0;
            for (int s : S) c = c << 1 | (uint64_t)U_.pt[s][i];
            int j = 0;
            while (j < nc && colv_()[j] != c) j++;
            if (j == nc) colv_()[nc] = c, cls[nc++] = 0;
            cls[j] |= 1 << i;
        }
        std::vector<int> rep(U_.V);
        std::iota(rep.begin(), rep.end(), 0);
        static thread_local std::vector<std::pair<uint64_t, int>> t;
        t.assign(4096, {0, -1});
        P.each([&](int x) {
            uint64_t k = 0;
            for (int j = 0; j < nc; j++) k = k << 4 | (uint64_t)__builtin_popcount(x & cls[j]);
            uint64_t h = (k * 0x9E3779B97F4A7C15ull) >> 52;
            while (t[h].second >= 0 && t[h].first != k) h = (h + 1) & 4095;
            if (t[h].second < 0) t[h] = {k, x};
            rep[x] = t[h].second;
        });
        return rep;
    }
    // The same for the ternary cube: signed permutations of the coordinates that fix every point of S.
    std::vector<int> signed_orbits(const std::vector<int>& S, const Bits& P) const {
        if (plus_.empty()) {
            static std::mutex mu;
            std::lock_guard<std::mutex> l(mu);
            if (plus_.empty()) {
                std::vector<uint8_t> a(U_.V, 0), b(U_.V, 0);
                for (int x = 0; x < U_.V; x++)
                    for (int i = 0; i < U_.n; i++) a[x] |= (U_.pt[x][i] == 2) << i, b[x] |= (U_.pt[x][i] == 0) << i;
                minus_ = b, plus_ = a;
            }
        }
        // classes of the coordinates: equal columns of S up to sign; F: columns to be turned, Z: columns of zeros
        int cls[16], nc = 0, F = 0, Z = 0;
        for (int i = 0; i < U_.n; i++) {
            uint64_t c = 1;
            int first = 0;
            for (int s : S) {
                int v = U_.pt[s][i] - 1;
                if (!first) first = v;
                c = c * 3 + (uint64_t)(v * first + 1);
            }
            if (first < 0) F |= 1 << i;
            if (!first) Z |= 1 << i;
            int j = 0;
            while (j < nc && colv_()[j] != c) j++;
            if (j == nc) colv_()[nc] = c, cls[nc++] = 0;
            cls[j] |= 1 << i;
        }
        std::vector<int> rep(U_.V);
        std::iota(rep.begin(), rep.end(), 0);
        static thread_local std::vector<std::pair<uint64_t, int>> t;
        t.assign(16384, {0, -1});
        P.each([&](int x) {
            int a = (plus_[x] & ~F) | (minus_[x] & F), b = (minus_[x] & ~F) | (plus_[x] & F);
            a |= b & Z, b &= ~Z;
            uint64_t k = 0;
            for (int j = 0; j < nc; j++) k = k << 8 | (uint64_t)(__builtin_popcount(a & cls[j]) << 4 | __builtin_popcount(b & cls[j]));
            uint64_t h = (k * 0x9E3779B97F4A7C15ull) >> 50;
            while (t[h].second >= 0 && t[h].first != k) h = (h + 1) & 16383;
            if (t[h].second < 0) t[h] = {k, x};
            rep[x] = t[h].second;
        });
        return rep;
    }
    mutable std::vector<uint8_t> plus_, minus_;  // the coordinates 1 and -1 of the points of the ternary cube
    static uint64_t* colv_() {
        static thread_local uint64_t c[16];
        return c;
    }

    // The table for the children S + reps[i]; null above the size limit.
    std::shared_ptr<const Forbidden> forbidden(const Node& nd, const std::vector<int>& reps) const {
        const int e = depth_of(nd) + 1;
        if (e > p_.iso) return nd.forb;
        auto f = std::make_shared<Forbidden>();
        f->up = nd.forb;
        f->size = e;
        f->rep = reps, f->base = free_points(nd.S);
        if (deep_level(e)) {
            f->deep = true;
            std::vector<int> T = f->base;
            const int q = (int)T.size() + 1;
            f->bits.assign((size_t)1 << (Forbidden::LOG - 6), 0);
            T.push_back(0);
            std::vector<uint32_t> inv((size_t)1 << q, 0);
            for (size_t i = 0; i < reps.size(); i++) {
                T[q - 1] = reps[i];
                for (uint32_t z = i ? 1u << (q - 1) : 1; z < (1u << q); z++) {  // the parts without the new point: only once
                    const int a = 31 - __builtin_clz(z);
                    uint32_t v = inv[z ^ (1u << a)] + pw_[T[a]];
                    for (uint32_t b = z ^ (1u << a); b; b &= b - 1) v += dw_[__builtin_popcount(T[a] ^ T[__builtin_ctz(b)])];
                    inv[z] = v;
                    const uint32_t k = (v * 2654435761u) >> (32 - Forbidden::LOG);
                    f->bits[k >> 6] |= 1ull << (k & 63);
                }
                f->tot.push_back(inv.back());
                f->code.push_back(code_bits(T.data(), q));
                f->deg.push_back(degrees(T.data(), q));
            }
            return f;
        }
        size_t need = reps.size();
        for (int i = 2; i <= e + free_; i++) need *= i;
        size_t cap = 16;
        while (cap < need + need / 2) cap *= 2;
        f->mask = cap - 1;
        f->key.assign(cap, 0);
        f->val.assign(cap, -1);
        std::vector<int> T = free_points(nd.S);
        std::sort(T.begin(), T.end());
        f->base = T;  // in the order of rest
        Coder c;
        do {
            for (int pos = 0; pos < e + free_; pos++) {
                coder(T.data(), e, pos, c);
                for (size_t i = 0; i < reps.size(); i++) f->add(c(reps[i]), (int)i);
            }
        } while (std::next_permutation(T.begin(), T.end()));
        const int q = (int)T.size() + 1;
        size_t pcap = 16;
        while (pcap < (reps.size() << q) * 2) pcap *= 2;
        f->pmask = (uint32_t)pcap - 1;
        f->pkey.assign(pcap, 0);
        f->pval.assign(pcap, 0);
        T.push_back(0);
        std::vector<uint32_t> inv((size_t)1 << q, 0);
        for (size_t i = 0; i < reps.size(); i++) {
            T[q - 1] = reps[i];
            for (uint32_t z = 1; z < (1u << q); z++) {
                const int a = 31 - __builtin_clz(z);
                uint32_t v = inv[z ^ (1u << a)] + pw_[T[a]];
                for (uint32_t b = z ^ (1u << a); b; b &= b - 1) v += dw_[U_.d2(T[a], T[__builtin_ctz(b)])];
                inv[z] = v;
                f->padd(v, (int)i);
            }
            f->tot.push_back(inv.back());
            const uint32_t full = (1u << q) - 1;
            for (int b = 1; b < q; b++) for (int a = 0; a < b; a++) f->rest.push_back(inv[full ^ (1u << a) ^ (1u << b)]);
        }
        return f;
    }

    // Code of the ordered configuration T[0..q-1] (q = e + free_), as in Coder.
    uint64_t code_of(const int* T, int e) const {
        const int fixed = (int)fixed_.size(), q = e + free_;
        uint64_t h = 0;
        for (int i = 0; i < U_.n; i++) {
            int col = 0, w = 1;
            for (int j = 0; j < fixed; j++, w *= 3) col += U_.pt[fixed_[j]][i] * w;
            for (int j = 0; j < q; j++, w *= 3) col += U_.pt[T[j]][i] * w;
            h += colhash_[e][col];
        }
        return h;
    }

    // The pairs a, x of free points of a node for which some chosen points, a and x are isomorphic to a configuration of an earlier child (R6).
    Apart excluded_pairs(const Node& nd, const Bits& A) const {
        Apart r;
        Node c;
        c.S = nd.S, c.S.push_back(0), c.path = nd.path + "00", c.forb = nd.forb;
        Bits P = A;
        for (int s : nd.S) P.reset(s);
        P.each([&](int a) {
            c.S.back() = a;
            Bits Q = P.minus(far_k_[a]);
            Q.reset(a);
            const Bits all = Q;
            remove_forbidden(c, Q);
            const Bits ex = all.minus(Q);
            if (!ex.none()) r.push_back({a, ex});
        });
        return r;
    }
    // The same, but every pair is listed only once (a < x). For levels that are not deep, where the configurations consist of chosen points only, a set
    // T of chosen points with a and x is compared with the earlier configurations by the invariant first, and the part of T in it is computed once
    // for all pairs.
#ifdef CHECKSCAN
    Apart excluded_pairs_old(const Node& nd, const Bits& A) const {
        bool deep = free_ > 0;
        for (const Forbidden* f = nd.forb.get(); f; f = f->up.get()) deep = deep || f->deep;
        if (deep) return excluded_pairs(nd, A);
        Apart r;
        const std::vector<int> F = free_points(nd.S);
        const int d = (int)F.size();
        Bits P = A;
        for (int s : nd.S) P.reset(s);
        std::vector<int> x;
        P.each([&](int v) { x.push_back(v); });
        const int N = (int)x.size(), M = (N + 15) / 16 * 16;
        struct Part { const Forbidden* f; int idx; uint32_t inv; uint64_t in; std::vector<int> T; std::vector<uint32_t> row; };
        std::vector<Part> parts;
        for (const Forbidden* f = nd.forb.get(); f; f = f->up.get()) {
            const int e = f->size, g = e - 2, idx = child_index(nd.path, e);
            if (g < 0 || g > d || idx == 0) continue;
            const uint64_t first = idx > 63 ? ~0ull : (1ull << idx) - 1;
            std::vector<int> T;
            auto go = [&](auto& self, int from, uint32_t inv, uint64_t in) -> void {
                if ((int)T.size() == g) {
                    Part p{f, idx, inv, in, T, std::vector<uint32_t>((size_t)M, 0)};
                    for (int i = 0; i < N; i++) p.row[(size_t)i] = pw_[x[(size_t)i]];
                    for (int t : T) for (int i = 0; i < N; i++) p.row[(size_t)i] += dw_[U_.d2(t, x[(size_t)i])];
                    parts.push_back(std::move(p));
                    return;
                }
                for (int j = from; j < d; j++) {
                    uint32_t v = inv + pw_[F[(size_t)j]];
                    for (int t : T) v += dw_[U_.d2(t, F[(size_t)j])];
                    const uint64_t b = in & f->part_of(v);
                    if (!b) continue;
                    T.push_back(F[(size_t)j]);
                    self(self, j + 1, v, b);
                    T.pop_back();
                }
            };
            go(go, 0, 0, first);
        }
        std::vector<uint32_t> da((size_t)M, 0);
        int conf[MAXISO + 3];
        for (int a = 0; a < N; a++) {
            Bits ex;
            bool any = false, ready = false;
            for (const Part& p : parts) {
                const uint32_t v = p.inv + p.row[(size_t)a];
                const uint64_t in = p.in & p.f->part_of(v);
                if (!in) continue;
                if (!ready) {
                    ready = true;
                    const uint8_t* dist = &U_.dist[(size_t)x[(size_t)a] * U_.V];
                    for (int i = a + 1; i < N; i++) da[(size_t)i] = dw_[dist[x[(size_t)i]]];
                }
                uint32_t want[64];
                int nw = 0;
                auto target = [&](int t) {
                    const uint32_t w = p.f->tot[(size_t)t] - v;
                    for (int i = 0; i < nw; i++) if (want[i] == w) return;
                    want[nw++] = w;
                };
                for (uint64_t b = in & ~(1ull << 63); b; b &= b - 1) target(__builtin_ctzll(b));
                if (in >> 63) for (int t = 63; t < p.idx && nw < 64; t++) target(t);
                const uint32_t *row = p.row.data(), *add = da.data();
                const int q = (int)p.T.size();
                for (int j = 0; j < q; j++) conf[j] = p.T[(size_t)j];
                conf[q] = x[(size_t)a];
                for (int b = (a + 1) / 16 * 16; b < M; b += 16) {
                    uint32_t hit = 0;
                    for (int z = 0; z < nw; z++) for (int i = 0; i < 16; i++) hit |= row[b + i] + add[b + i] == want[z];
                    if (!hit) continue;
                    for (int i = std::max(b, a + 1); i < std::min(b + 16, N); i++) {
                        const int y = x[(size_t)i];
                        bool same = false;
                        for (int z = 0; z < nw; z++) same = same || row[i] + add[i] == want[z];
                        if (!same || ex[y] || far_k_[x[(size_t)a]][y]) continue;
                        conf[q + 1] = y;
                        const int t = p.f->find(code_of(conf, p.f->size));
                        if (t >= 0 && t < p.idx) ex.set(y), any = true;
                    }
                }
            }
            if (any) r.push_back({x[(size_t)a], ex});
        }
        return r;
    }
#endif
    Apart excluded_pairs_once(const Node& nd, const Bits& A) const {
        bool deep = free_ > 0;
        for (const Forbidden* f = nd.forb.get(); f; f = f->up.get()) deep = deep || f->deep;
        if (deep) return excluded_pairs(nd, A);
        const std::vector<int> F = free_points(nd.S);
        const int d = (int)F.size();
        Bits P = A;
        for (int s : nd.S) P.reset(s);
        std::vector<int> x;
        P.each([&](int v) { x.push_back(v); });
        const size_t N = x.size();
        std::vector<int> slot(N, -1);
        std::deque<Bits> ex;
        // row[q]: the part of the invariant that a point adds to the first q points of T
        std::vector<std::vector<uint32_t>> row((size_t)d + 1, std::vector<uint32_t>(N)), add((size_t)d, std::vector<uint32_t>(N));
        for (size_t i = 0; i < N; i++) row[0][i] = pw_[x[i]];
        for (int j = 0; j < d; j++) {
            const uint8_t* dist = &U_.dist[(size_t)F[(size_t)j] * U_.V];
            for (size_t i = 0; i < N; i++) add[(size_t)j][i] = dw_[dist[x[i]]];
        }
        struct Cand { int i; uint32_t v; uint64_t in; };  // a point a for which T + a is a part of an earlier configuration; both points of a pair are such
        std::vector<Cand> L;
        int conf[MAXISO + 3];
        for (const Forbidden* f = nd.forb.get(); f; f = f->up.get()) {
            const int e = f->size, g = e - 2, idx = child_index(nd.path, e);
            if (g < 0 || g > d || idx == 0) continue;
            const uint64_t first = idx > 63 ? ~0ull : (1ull << idx) - 1;
            std::vector<int> T;
            auto pairs = [&](uint32_t inv, uint64_t in) {
                const uint32_t* r = row[(size_t)g].data();
                L.clear();
                for (size_t i = 0; i < N; i++) {
                    const uint32_t v = inv + r[i];
                    if (!f->sieved(v)) continue;
                    if (const uint64_t b = in & f->part_of(v)) L.push_back({(int)i, v, b});
                }
                for (int j = 0; j < g; j++) conf[j] = T[(size_t)j];
                for (size_t a = 0; a < L.size(); a++) {
                    const int u = x[(size_t)L[a].i];
                    const uint8_t* dist = &U_.dist[(size_t)u * U_.V];
                    const uint32_t base = L[a].v - inv;
                    for (size_t b = a + 1; b < L.size(); b++) {
                        const uint64_t both = L[a].in & L[b].in;
                        if (!both) continue;
                        const int y = x[(size_t)L[b].i];
                        const uint32_t all = base + L[b].v + dw_[dist[y]];
                        bool same = false;
                        for (uint64_t m = both & ~(1ull << 63); m && !same; m &= m - 1) same = f->tot[(size_t)__builtin_ctzll(m)] == all;
                        if (both >> 63) for (int t = 63; t < idx && !same; t++) same = f->tot[(size_t)t] == all;
                        if (!same || far_k_[u][y]) continue;
                        int& at = slot[(size_t)L[a].i];
                        if (at >= 0 && ex[(size_t)at][y]) continue;
                        conf[g] = u, conf[g + 1] = y;
                        const int t = f->find(code_of(conf, e));
                        if (t < 0 || t >= idx) continue;
                        if (at < 0) at = (int)ex.size(), ex.emplace_back();
                        ex[(size_t)at].set(y);
                    }
                }
            };
            auto go = [&](auto& self, int from, uint32_t inv, uint64_t in) -> void {
                const size_t q = T.size();
                if ((int)q == g) return pairs(inv, in);
                for (int j = from; j < d; j++) {
                    uint32_t v = inv + pw_[F[(size_t)j]];
                    for (int t : T) v += dw_[U_.d2(t, F[(size_t)j])];
                    const uint64_t b = in & f->part_of(v);
                    if (!b) continue;
                    T.push_back(F[(size_t)j]);
                    const uint32_t *up = row[q].data(), *more = add[(size_t)j].data();
                    uint32_t* to = row[q + 1].data();
                    for (size_t i = 0; i < N; i++) to[i] = up[i] + more[i];
                    self(self, j + 1, v, b);
                    T.pop_back();
                }
            };
            go(go, 0, 0, first);
        }
        Apart r;
        for (size_t i = 0; i < N; i++) if (slot[i] >= 0) r.push_back({x[i], ex[(size_t)slot[i]]});
#ifdef CHECKSCAN
        const Apart o = excluded_pairs_old(nd, A);
        bool same = o.size() == r.size();
        long n = 0;
        for (size_t i = 0; same && i < r.size(); i++) same = o[i].first == r[i].first && o[i].second.count_minus(r[i].second) == 0 && r[i].second.count_minus(o[i].second) == 0, n += r[i].second.count();
        if (!same) std::printf("PAIRS DIFFER %zu %zu\n", o.size(), r.size()), std::exit(3);
        static std::atomic<long> calls{0}, sum{0};
        sum += n;
        if (++calls % 500 == 0) std::printf("pairs ok %ld calls, %ld pairs\n", calls.load(), sum.load());
#endif
        return r;
    }
    // As excluded_pairs_once(), but the images of the earlier configurations are made directly: if T, chosen points, is an image of a part of such a configuration, then the
    // two points u, w that are left go to all pairs a, b whose columns (over T) are those of u, w in another order. row[a]: the points b of P, for both orders of a pair.
    void excluded_rows(const Node& nd, const Bits& P, std::vector<Bits*>& row, std::deque<Bits>& store) const {
        auto at = [&](int v) -> Bits& { return *(row[(size_t)v] ? row[(size_t)v] : (store.emplace_back(), row[(size_t)v] = &store.back())); };
        bool deep = free_ > 0 || U_.amax != 2;
        for (const Forbidden* f = nd.forb.get(); f; f = f->up.get()) deep = deep || f->deep;
        if (deep) {
            for (auto& [a, ex] : excluded_pairs_once(nd, P)) if (P[a]) {
                const Bits q = ex & P;
                if (q.none()) continue;
                at(a) = at(a) | q;
                q.each([&, a = a](int v) { at(v).set(a); });
            }
            return;
        }
        static const std::vector<uint64_t> mix = [] {
            gls::Rng r(77);
            std::vector<uint64_t> m(177147);
            for (auto& v : m) v = r.next();
            return m;
        }();
        const std::vector<int> F = free_points(nd.S);
        const int d = (int)F.size(), n = U_.n, V = U_.V;
        int unit[16];
        for (int i = 0, w = 1; i < n; i++, w *= 3) unit[i] = w;
        std::vector<uint64_t> seen;
        // the columns of an ordered configuration up to a sign; sg: this sign, 0 for a column of zeros
        auto columns = [&](const int* T, int g, int* c, int* sg) {
            uint64_t s = 0;
            for (int i = 0; i < n; i++) {
                int v = 0, first = 0;
                for (int x : fixed_) {
                    const int t = U_.pt[(size_t)x][(size_t)i] - 1;
                    if (!first) first = t;
                    v = 3 * v + t * first + 1;
                }
                for (int j = 0; j < g; j++) {
                    const int t = U_.pt[(size_t)T[j]][(size_t)i] - 1;
                    if (!first) first = t;
                    v = 3 * v + t * first + 1;
                }
                c[i] = v, sg[i] = first, s += mix[(size_t)v];
            }
            return s;
        };
        struct Type { int u, w, n; };
        for (const Forbidden* f = nd.forb.get(); f; f = f->up.get()) {
            const int e = f->size, g = e - 2, idx = child_index(nd.path, e), np = e * (e - 1) / 2;
            if (g < 0 || g > d || idx == 0) continue;
            const uint64_t first = idx > 63 ? ~0ull : (1ull << idx) - 1;
            int T[MAXISO + 3], ct[16], st[16], cw[16], sw[16], W[MAXISO + 3], to[MAXISO + 3];
            auto images = [&](uint32_t inv, uint64_t in) {
                const uint64_t ht = columns(T, g, ct, st);
                seen.clear();
                int order[16], group[16], ng = 0, gc[16];
                {
                    int k = 0;
                    for (int i = 0; i < n; i++) {
                        int j = 0;
                        while (j < ng && gc[j] != ct[i]) j++;
                        if (j == ng) gc[ng++] = ct[i];
                    }
                    for (int j = 0; j < ng; j++) for (int i = 0; i < n; i++) if (ct[i] == gc[j]) order[k] = i, group[k++] = j;
                }
                auto child = [&](int t) {
                    const uint32_t* rest = &f->rest[(size_t)t * (size_t)np];
                    int conf[MAXISO + 3];
                    for (int j = 0; j + 1 < e; j++) conf[j] = f->base[(size_t)j];
                    conf[e - 1] = f->rep[(size_t)t];
                    for (int b = 1, q = 0; b < e; b++) for (int a = 0; a < b; a++, q++) {
                        if (rest[q] != inv) continue;
                        const int u = conf[a], w = conf[b];
                        int k = 0;
                        for (int j = 0; j < e; j++) if (j != a && j != b) W[k++] = conf[j];
                        unsigned used = 0;
                        auto match = [&](auto& self, int k) -> void {
                            if (k < g) {
                                for (int j = 0; j < g; j++) {
                                    if (used >> j & 1 || pw_[(size_t)T[k]] != pw_[(size_t)W[j]]) continue;
                                    bool ok = true;
                                    for (int l = 0; l < k && ok; l++) ok = U_.d2(T[k], T[l]) == U_.d2(W[j], to[l]);
                                    if (!ok) continue;
                                    used |= 1u << j, to[k] = W[j];
                                    self(self, k + 1);
                                    used &= ~(1u << j);
                                }
                                return;
                            }
                            if (columns(to, g, cw, sw) != ht) return;
                            Type types[16][9];
                            int nt[16] = {}, zero[16];
                            uint64_t j1 = 0, j2 = 0;
                            for (int i = 0; i < n; i++) {
                                int x = U_.pt[(size_t)u][(size_t)i] - 1, y = U_.pt[(size_t)w][(size_t)i] - 1;
                                const int s = sw[i] ? sw[i] : x ? x : y;
                                if (s < 0) x = -x, y = -y;
                                int y2 = y, x2 = x;  // the same for the pair w, u
                                if (!sw[i] && y2 < 0) x2 = -x2, y2 = -y2;
                                j1 += mix[(size_t)(9 * cw[i] + 3 * x + y + 4)], j2 += mix[(size_t)(9 * cw[i] + 3 * y2 + x2 + 4)];
                                int j = 0;
                                while (gc[j] != cw[i]) j++;
                                zero[j] = !sw[i];
                                int z = 0;
                                while (z < nt[j] && (types[j][z].u != x || types[j][z].w != y)) z++;
                                if (z == nt[j]) types[j][nt[j]++] = {x, y, 0};
                                types[j][z].n++;
                            }
                            const uint64_t key = std::min(j1, j2) * 0x9E3779B97F4A7C15ull + std::max(j1, j2);  // the pair has no order
                            if (std::find(seen.begin(), seen.end(), key) != seen.end()) return;
                            seen.push_back(key);
                            auto make = [&](auto& self, int k, int a, int b) -> void {
                                if (k == n) {
                                    if (P[a] && P[b]) at(a).set(b), at(b).set(a);
                                    return;
                                }
                                const int i = order[k], j = group[k], un = unit[i];
                                for (int z = 0; z < nt[j]; z++) {
                                    Type& y = types[j][z];
                                    if (!y.n) continue;
                                    y.n--;
                                    const int s = zero[j] ? 1 : st[i];
                                    self(self, k + 1, a + s * y.u * un, b + s * y.w * un);
                                    if (zero[j] && (y.u || y.w)) self(self, k + 1, a - y.u * un, b - y.w * un);
                                    y.n++;
                                }
                            };
                            make(make, 0, (V - 1) >> 1, (V - 1) >> 1);
                        };
                        match(match, 0);
                    }
                };
                for (uint64_t m = in & ~(1ull << 63); m; m &= m - 1) child(__builtin_ctzll(m));
                if (in >> 63) for (int t = 63; t < idx; t++) child(t);
            };
            auto go = [&](auto& self, int q, int from, uint32_t inv, uint64_t in) -> void {
                if (q == g) return images(inv, in);
                for (int j = from; j < d; j++) {
                    uint32_t v = inv + pw_[(size_t)F[(size_t)j]];
                    for (int i = 0; i < q; i++) v += dw_[(size_t)U_.d2(T[i], F[(size_t)j])];
                    const uint64_t b = in & f->part_of(v);
                    if (!b) continue;
                    T[q] = F[(size_t)j];
                    self(self, q + 1, j + 1, v, b);
                }
            };
            go(go, 0, 0, 0, first);
        }
#ifdef CHECKSCAN
        std::vector<Bits> old((size_t)V);
        for (auto& [a, ex] : excluded_pairs_once(nd, P)) ex.each([&, a = a](int v) { old[(size_t)a].set(v), old[(size_t)v].set(a); });
        static std::atomic<long> calls{0}, sum{0};
        long c = 0;
        P.each([&](int v) {
            const Bits x = (row[(size_t)v] ? *row[(size_t)v] : Bits()).minus(far_k_[(size_t)v]), y = (old[(size_t)v] & P).minus(far_k_[(size_t)v]);
            if (x.count_minus(y) || y.count_minus(x)) std::printf("ROWS DIFFER %s %d: %d %d\n", nd.path.c_str(), v, x.count(), y.count()), std::exit(3);
            c += x.count();
        });
        sum += c;
        if (++calls % 300 == 0) std::printf("rows ok %ld calls, %ld entries\n", calls.load(), sum.load());
#endif
    }
    // The configurations of the earlier children on the path of a node, from the top, in the order of the children.
    std::vector<std::vector<int>> earlier(const Node& nd) const {
        std::vector<const Forbidden*> l;
        for (const Forbidden* f = nd.forb.get(); f; f = f->up.get()) l.push_back(f);
        std::vector<std::vector<int>> r;
        for (size_t q = l.size(); q-- > 0;)
            for (int i = 0; i < child_index(nd.path, l[q]->size); i++) r.push_back(l[q]->base), r.back().push_back(l[q]->rep[i]);
        return r;
    }
    // The same for triples of free points that are pairwise possible.
    Triples excluded_triples(const Node& nd, const Bits& A, const Apart& ap) const {
        Triples r;
        Bits P = A;
        for (int s : nd.S) P.reset(s);
        std::vector<Bits> no(U_.V);
        P.each([&](int a) { no[a] = far_k_[a]; });
        for (auto& [a, ex] : ap) no[a] = no[a] | ex, ex.each([&, a = a](int x) { no[x].set(a); });
        Node c;
        c.S = nd.S, c.S.push_back(0), c.S.push_back(0), c.path = nd.path + "0000", c.forb = nd.forb;
        Bits Q = P;
        P.each([&](int a) {
            Q.reset(a);
            c.S[c.S.size() - 2] = a;
            Bits R = Q.minus(no[a]);
            const Bits all = R;
            all.each([&](int b) {
                R.reset(b);
                c.S.back() = b;
                const Bits from = R.minus(no[b]);
                Bits left = from;
                if (left.none()) return;
                remove_forbidden(c, left, 2);
                const Bits ex = from.minus(left);
                if (!ex.none()) r.push_back({{a, b}, ex});
            });
        });
        return r;
    }
    // Rule R6 for the configurations that contain the last chosen point (the others were treated in the parent): x leaves A if
    // some chosen points T, the last one among them, and x form a configuration isomorphic to that of an earlier child.
    // last = 2: the same for T that contain the last two points.
    void remove_forbidden(const Node& nd, Bits& A, int last = 1) const {
        const int d = depth_of(nd);
        if (d < last || !nd.forb) return;
        const std::vector<int> F = free_points(nd.S);
        const int L = (int)F.size(), m = L - last;  // F[m], ..., F[L - 1]: the last chosen points
        struct Scratch {
            std::vector<int> x;
            std::vector<uint32_t> w, acc;
            std::vector<char> gone;
        };
        static thread_local Scratch q;
        q.x.clear();
        Bits P = A;
        for (int s : nd.S) P.reset(s);
        P.each([&](int x) { q.x.push_back(x); });
        const int N = (int)q.x.size(), M = (N + 7) / 8 * 8;
        if (!N) return;
        q.w.assign((size_t)(m + 1) * M, 0);  // row m: the sum over the last points
        for (int j = 0; j < L; j++) for (int i = 0; i < N; i++) q.w[(size_t)std::min(j, m) * M + i] += dw_[U_.d2(F[j], q.x[i])];
        q.acc.assign((size_t)(MAXISO + 2) * M, 0);
        q.gone.assign(N, 0);
        uint32_t D[64][64];
        const int most = std::min(m, 63);
        for (int i = 0; i <= most; i++) for (int j = 0; j < most; j++) D[i][j] = dw_[U_.d2(F[i], F[j])];
        for (int i = 0; i <= most; i++) {
            D[i][most] = 0;
            for (int j = m; j < L; j++) if (i < m) D[i][most] += dw_[U_.d2(F[i], F[j])];
        }
        uint32_t i0 = 0;
        for (int i = m; i < L; i++) {
            i0 += pw_[F[i]];
            for (int j = m; j < i; j++) i0 += dw_[U_.d2(F[i], F[j])];
        }
        for (const Forbidden* f = nd.forb.get(); f && f->size + free_ >= 2; f = f->up.get()) {
            const int e = f->size, g = e + free_ - 1 - last, idx = child_index(nd.path, e);  // T: g of the first m points, and the last ones
            if (idx == 0 || g > m || g < 0) continue;
            if (f->deep) {
                remove_deep(*f, idx, F, m, g, i0, D, q.x, q.w, q.gone, M, A);
                continue;
            }
            uint64_t in[MAXISO + 2];  // the earlier children whose configurations may contain the points chosen so far
            in[0] = f->part_of(i0) & (idx > 63 ? ~0ull : (1ull << idx) - 1);
            if (!in[0]) continue;
            uint32_t* a0 = q.acc.data();
            for (int i = 0; i < N; i++) a0[i] = pw_[q.x[i]] + q.w[(size_t)m * M + i];
            int pick[MAXISO + 2], T[MAXISO + 3];
            uint32_t inv[MAXISO + 2];
            inv[0] = i0;
            // depth-first over the subsets; level l: l points besides the last one
            auto test = [&](int l) {  // all points of T are there
                const uint32_t* acc = q.acc.data() + (size_t)l * M;
                uint32_t want[64];  // what x must add to the invariant of T
                int nw = 0;
                auto target = [&](int t) {
                    const uint32_t w = f->tot[t] - inv[l];
                    for (int i = 0; i < nw; i++) if (want[i] == w) return;
                    want[nw++] = w;
                };
                for (uint64_t b = in[l] & ~(1ull << 63); b; b &= b - 1) target(__builtin_ctzll(b));
                if (in[l] >> 63) for (int t = 63; t < idx && nw < 64; t++) target(t);
                for (int z = 0; z < nw; z++) {
                    const uint32_t w = want[z];
                    uint32_t any = 0;
                    for (int i = 0; i < M; i++) any |= acc[i] == w;
                    if (!any) continue;
                    for (int i = 0; i < N; i++) {
                        if (acc[i] != w || q.gone[i]) continue;
                        for (int j = 1; j <= l; j++) T[j - 1] = F[pick[j]];
                        for (int j = m; j < L; j++) T[l + j - m] = F[j];
                        T[l + L - m] = q.x[i];
                        const int v = f->find(code_of(T, e));
                        if (v >= 0 && v < idx) q.gone[i] = 1, A.reset(q.x[i]);
                    }
                }
            };
            if (g == 0) {
                test(0);
                continue;
            }
            int l = 1;
            pick[1] = -1;
            while (l > 0) {
                if (++pick[l] > m - 1 - (g - l)) {
                    l--;
                    continue;
                }
                const int p = pick[l];
                uint32_t v = inv[l - 1] + pw_[F[p]] + D[p][m];
                for (int j = 1; j < l; j++) v += D[p][pick[j]];
                in[l] = in[l - 1] & f->part_of(v);
                if (!in[l]) continue;
                inv[l] = v;
                const uint32_t *from = q.acc.data() + (size_t)(l - 1) * M, *w = &q.w[(size_t)p * M];
                uint32_t* to = q.acc.data() + (size_t)l * M;
                for (int i = 0; i < M; i++) to[i] = from[i] + w[i];
                if (l == g) test(l);
                else l++, pick[l] = p;
            }
        }
    }
    // The same for a deep level: T = g of the points F[0..m-1] and the last ones, F[m], ... (i0: their invariant).
    void remove_deep(const Forbidden& f, int idx, const std::vector<int>& F, int m, int g, uint32_t i0, const uint32_t (&D)[64][64], const std::vector<int>& x,
                     const std::vector<uint32_t>& w, std::vector<char>& gone, int M, Bits& A) const {
        const int N = (int)x.size(), L = (int)F.size(), q = g + L - m + 1;
        static thread_local std::vector<uint32_t> acc;
        acc.resize((size_t)(g + 1) * M);
        uint64_t bf[128] = {};  // the invariants of the earlier children
        for (int t = 0; t < idx; t++) bf[f.tot[t] >> 6 & 127] |= 1ull << (f.tot[t] & 63);
        for (int i = 0; i < N; i++) acc[i] = pw_[x[i]] + w[(size_t)m * M + i];
        for (int i = N; i < M; i++) acc[i] = 0;
        std::vector<int> X = f.base;
        X.push_back(0);
        int pick[32], T[32];
        uint32_t inv[32];
        inv[0] = i0;
        if (!f.may_be_part(inv[0])) return;
        auto test = [&](int l) {
            const uint32_t* a = acc.data() + (size_t)l * M;
            const uint32_t c = inv[l];
            for (int i = 0; i < N; i++) {
                const uint32_t v = a[i] + c;
                if (!(bf[v >> 6 & 127] >> (v & 63) & 1) || gone[i]) continue;
                uint64_t deg = 0;
                for (int t = 0; t < idx; t++) {
                    if (f.tot[t] != v) continue;
                    if (!deg) {
                        for (int j = 1; j <= l; j++) T[j - 1] = F[pick[j]];
                        for (int j = m; j < L; j++) T[l + j - m] = F[j];
                        T[l + L - m] = x[i];
                        deg = degrees(T, q);
                    }
                    if (f.deg[t] != deg) continue;
                    X[q - 1] = f.rep[t];
                    if (same_config(X.data(), f.code[t], T, q)) {
                        gone[i] = 1, A.reset(x[i]);
                        break;
                    }
                }
            }
        };
        if (g == 0) return test(0);
        int l = 1;
        pick[1] = -1;
        while (l > 0) {
            if (++pick[l] > m - 1 - (g - l)) {
                l--;
                continue;
            }
            const int p = pick[l];
            uint32_t v = inv[l - 1] + pw_[F[p]] + D[p][m];
            for (int j = 1; j < l; j++) v += D[p][pick[j]];
            if (!f.may_be_part(v)) continue;
            inv[l] = v;
            const uint32_t *from = acc.data() + (size_t)(l - 1) * M, *add = &w[(size_t)p * M];
            uint32_t* to = acc.data() + (size_t)l * M;
            for (int i = 0; i < M; i++) to[i] = from[i] + add[i];
            if (l == g) test(l);
            else l++, pick[l] = p;
        }
    }
    static int child_index(const std::string& path, int level) {
        return undigit(path[2 * level - 2]) * 62 + undigit(path[2 * level - 1]);
    }

    bool has_clique(const Bits& C, int w) const {
        if (w <= 0) return true;
        if (C.count() < w) return false;
        bool found = false;
        Bits Q = C;
        C.each([&](int v) {
            if (found) return;
            Q.reset(v);
            found = has_clique(Q & far_m_[v], w - 1);
        });
        return found;
    }
    // Rules R1-R4. Returns false if the node is closed. On return A = B + P.
    bool rules(const std::vector<int>& S, Bits& A, Bits& B, Bits& compat) const { return rules(S, Bits(), A, B, compat); }
    bool rules(const std::vector<int>& S, const Bits& F, Bits& A, Bits& B, Bits& compat) const {
        B = F;
        for (int s : S) B.set(s);
        compat = Bits();
        if (R_.world.none()) for (int v = 0; v < U_.V; v++) compat.set(v);
        else compat = R_.world;
        B.each([&](int b) { compat = compat.minus(far_k_[b]); });
        A = A & compat;
        if (B.count_minus(A)) return false;
        if (R_.clq > 0) {
            const int s = S.back();
            const Bits N = B & far_m_[s];
            (A & far_m_[s]).minus(B).each([&](int v) { if (has_clique(N & far_m_[v], R_.clq - 1)) A.reset(v); });
        }
        for (bool ch = true; ch;) {
            ch = false;
            bool closed = false;
            if (R_.deg > 1 && !R_.own)
                for (int c = 0; c < U_.V; c++) if (far_m_[c].count_and(A) < R_.deg) return false;
            A.each([&](int v) {
                if (R_.own ? far_m_[v].count_and(A) < R_.deg : !far_m_[v].meets(A)) {
                    if (B[v]) closed = true;
                    A.reset(v);
                    ch = true;
                }
            });
            if (closed) return false;
            Bits cand = R_.nomax ? Bits() : compat.minus(B);
            cand.each([&](int x) {
                if (closed || far_k_[x].meets(A)) return;
                if (!A[x]) {
                    closed = true;
                    return;
                }
                B.set(x);
                compat = compat.minus(far_k_[x]);
                ch = true;
            });
            if (closed) return false;
            if (R_.near >= 0) {
                A.each([&](int v) {
                    const int c = near_[v].count_and(B);
                    if (c > R_.near) {
                        if (B[v]) closed = true;
                        A.reset(v), ch = true;
                    } else if (c == R_.near && B[v]) {
                        const Bits e = (near_[v] & A).minus(B);
                        if (!e.none()) A = A.minus(e), ch = true;
                    }
                });
                if (closed) return false;
            }
        }
        return true;
    }

    Bits ball_points(const gls::Centre& a) const { return points_of(U_, a, gls::threshold(R_.k, D_, open_), D_); }
    bool splits() const { return U_.n >> 1 <= (U_.amax == 1 ? 8 : 5) && U_.n - (U_.n >> 1) <= (U_.amax == 1 ? 10 : 6); }
    std::vector<int> uncovered_all(const std::vector<gls::Centre>& c, Bits& cov) const {
        const long T = gls::threshold(R_.k, D_, open_);
        cov = Bits();
        if (splits() && std::all_of(c.begin(), c.end(), [](const gls::Centre& a) { return a[0] >= 0; })) {
            for (auto& a : c) cov = cov | ball_points(a);
            return {};
        }
        for (int x = 0; x < U_.V; x++)
            for (auto& a : c) {
                if (a[0] < 0) {
                    if ((__builtin_popcount(x) & 1) != (a[0] == -2)) continue;
                    cov.set(x);
                    break;
                }
                long s = 0;
                for (int i = 0; i < U_.n; i++) {
                    long t = (long)D_ * U_.pt[x][i] - a[i];
                    s += t * t;
                }
                if (s <= T) {
                    cov.set(x);
                    break;
                }
            }
        return {};
    }

    void pool_add(std::unique_ptr<Entry> e) {
        std::lock_guard<std::mutex> l(pmu_);
        long i = pool_n_;
        if (i >= p_.pool_cap) return;
        pool_[i] = std::move(e);
        pool_n_.store(i + 1, std::memory_order_release);
    }

    // The cover and a few random images of it under the group of the root.
    void pool_put(const std::vector<gls::Centre>& c, gls::Rng& r) {
        for (int q = 0; q <= p_.pool_images; q++) {
            auto e = std::make_unique<Entry>();
            e->c = q ? image(c, r) : c;
            uncovered_all(e->c, e->cov);
            pool_add(std::move(e));
        }
    }

    std::vector<gls::Centre> image(const std::vector<gls::Centre>& c, gls::Rng& r) const {
        const int n = U_.n;
        std::vector<int> perm(n), sg(n, 0);
        std::iota(perm.begin(), perm.end(), 0);
        // random permutation inside the classes of equal columns of S0
        for (int i = n - 1; i > 0; i--) {
            int j = r.below(i + 1);
            bool same = true;
            for (int s : R_.S0) same &= U_.pt[s][perm[i]] == U_.pt[s][perm[j]];
            if (same) std::swap(perm[i], perm[j]);
        }
        if (U_.amax == 2)
            for (int i = 0; i < n; i++) {
                bool z = true;
                for (int s : R_.S0) z &= U_.pt[s][i] == 1;
                if (z) sg[i] = r.below(2);
            }
        const bool sw = R_.sw && r.below(2);
        std::vector<gls::Centre> o = c;
        for (size_t j = 0; j < c.size(); j++)
            for (int i = 0; i < n; i++) {
                int v = c[j][perm[i]];
                if (sg[i] || (sw && (R_.sw >> i & 1))) v = U_.amax * D_ - v;
                o[j][i] = (int16_t)v;
            }
        return o;
    }

    // Statistics of the finished subtrees: mean cost (rounds of local search) of an expanded node by |P|, and the slope of
    // log(cost) as a function of |P| (weighted least squares over the bins).
    static constexpr int BIN = 8;
    double ssum_[MAXV / BIN + 1] = {}, ksum_[MAXV / BIN + 1] = {}, scnt_[MAXV / BIN + 1] = {};
    long sn_ = 0;
    std::atomic<double> slope_{0};
    std::atomic<double> kslope_{0};
    std::mutex smu_;

    double slope() const {
        const double f = p_.celim > 0 ? p_.celim : slope_.load();
        return f > 0 ? f : U_.amax == 1 ? 0.045 : 0.01;
    }

    void add_cost(int np, double cost, double kw = 1) {
        std::lock_guard<std::mutex> l(smu_);
        const int b = np / BIN;
        if (scnt_[b] > 400) ssum_[b] *= 0.5, ksum_[b] *= 0.5, scnt_[b] *= 0.5;
        ssum_[b] += cost, ksum_[b] += cost / kw, scnt_[b] += 1;
        if (++sn_ % 32) return;
        for (int per = 0; per < 2; per++) {  // 1: the cost divided by kids^kpow
            const double* sum = per ? ksum_ : ssum_;
            double w = 0, x = 0, y = 0, xx = 0, xy = 0;
            int lo = 1 << 30, hi = 0;
            for (int i = 0; i <= MAXV / BIN; i++) {
                if (scnt_[i] < 3) continue;
                const double q = std::min(scnt_[i], 50.0), u = (i + 0.5) * BIN, v = std::log(sum[i] / scnt_[i] + 1);
                w += q, x += q * u, y += q * v, xx += q * u * u, xy += q * u * v;
                lo = std::min(lo, i), hi = std::max(hi, i);
            }
            if (hi - lo < 5) return;
            const double f = (w * xy - x * y) / (w * xx - x * x);
            (per ? kslope_ : slope_) = std::min(std::max(f, per ? 0.0002 : 0.001), 0.08);
        }
    }

    // Mean cost (seconds) of the finished subtrees by the depth and the number of children of the top node; < 0: not known yet.
    static constexpr int KD = 48, KB = 16;
    double kcs_[KD][KB] = {}, kcn_[KD][KB] = {};
    std::mutex kcmu_;
    long kdep_[KD] = {}, kfail_[KD] = {};       // nodes closed by learn_close, and attempts without success, by depth
    double ktry_[KD][KB] = {}, kwon_[KD][KB] = {};  // attempts and successes by depth and points left
    double ncs_[KD] = {}, ncn_[KD] = {};         // cost of all finished nodes, by depth
    void add_node_cost(int depth, double secs) {
        std::lock_guard<std::mutex> l(kcmu_);
        const int d = std::min(depth, KD - 1);
        if (ncn_[d] > 300) ncs_[d] *= 0.5, ncn_[d] *= 0.5;
        ncs_[d] += secs, ncn_[d] += 1;
    }
    double node_cost(int depth) {
        std::lock_guard<std::mutex> l(kcmu_);
        const int d = std::min(depth, KD - 1);
        return ncn_[d] < 5 ? -1 : ncs_[d] / ncn_[d];
    }
    struct LearnStats {
        int status = -1, vars = 0, least = -1;  // 1: closed, 0: a set without a cover was found, -1: stopped
        long bin = 0, expairs = 0, models = 0, covers = 0, start = 0, stocked = 0, seen = 0, conflicts = 0, polished = 0, paths = 0, needed = 0;
        double opened = 0, obefore = 0, oafter = 0;
        double tlend = 0;
        long lent = 0;
        double tpairs = 0, tex = 0, tstock = 0, tpre = 0, tsat = 0, timg = 0, tpol = 0, secs = 0, sumq = 0, sumh = 0;
        std::string record;
        void add(const LearnStats& q) {
            covers += q.covers, stocked += q.stocked, start += q.start, needed += q.needed, models += q.models, conflicts += q.conflicts;
            tpairs += q.tpairs, tstock += q.tstock, tpre += q.tpre, tsat += q.tsat, timg += q.timg, tpol += q.tpol, tlend += q.tlend, lent += q.lent;
        }
    };
    long ktried_ = 0, kdone_ = 0;
    LearnStats kall_;  // sums over the calls of learn_close
    double ktime_ = 0, kdtime_ = 0;
    // The same by the number of points that the best cover leaves; nodes a few levels deeper are finished first, so they serve as well.
    double lfs_[KD][KB] = {}, lfn_[KD][KB] = {};
    void add_left_cost(int depth, int left, double secs) {
        std::lock_guard<std::mutex> l(kcmu_);
        const int d = std::min(depth, KD - 1), b = kid_bin(1.0 + left);
        if (lfn_[d][b] > 200) lfs_[d][b] *= 0.5, lfn_[d][b] *= 0.5;
        lfs_[d][b] += secs, lfn_[d][b] += 1;
    }
    double left_cost(int depth, int left) {
        std::lock_guard<std::mutex> l(kcmu_);
        const int b = kid_bin(1.0 + left);
        for (int e : {0, 1, 2, 3, 4, -1})
            for (int q = 0, d = std::clamp(depth + e, 0, KD - 1); q < 5; q++)
                for (int i : {b - q, b + q})
                    if (i >= 0 && i < KB && lfn_[d][i] >= 3) return lfs_[d][i] / lfn_[d][i] * std::exp2(0.5 * 2.3 * (b - i));
        return 0.02 * std::pow(1.0 + left, 2.3);
    }
    static int kid_bin(double kids) { return std::min(KB - 1, (int)std::lround(2 * std::log2(std::max(1.0, kids)))); }
    void add_kid_cost(int depth, double kids, double secs) {
        std::lock_guard<std::mutex> l(kcmu_);
        const int d = std::min(depth, KD - 1), b = kid_bin(kids);
        if (kcn_[d][b] > 200) kcs_[d][b] *= 0.5, kcn_[d][b] *= 0.5;
        kcs_[d][b] += secs, kcn_[d][b] += 1;
    }
    double kid_cost(int depth, double kids) {
        std::lock_guard<std::mutex> l(kcmu_);
        const int d = std::min(depth, KD - 1), b = kid_bin(kids);
        for (int q = 0; q < KB; q++)
            for (int i : {b - q, b + q})
                if (i >= 0 && i < KB && kcn_[d][i] >= 3) return kcs_[d][i] / kcn_[d][i] * std::exp2(0.5 * 2.3 * (b - i));
        return -1;
    }

    void done_cost(std::shared_ptr<Sub> s, long cost, bool replayed = false) {
        while (s) {
            s->cost += cost;
            if (replayed) s->replayed = true;
            if (--s->left) return;
            if (s->depth <= LEVELS) over_[s->depth]++;
            cost = s->cost;
            replayed = s->replayed;
            if (!replayed) add_cost(s->np, cost, s->kw), add_kid_cost(s->depth, s->kids, 1e-5 * cost), add_left_cost(s->depth, s->wleft, 1e-5 * cost), add_node_cost(s->depth, 1e-5 * cost), add_est_cost(s->depth, s->est, 1e-5 * cost);
            s = s->up;
        }
    }

    // Statistics of the parts of the search for a cover: by |P| and by the number of the part.
    static constexpr int PARTS = 12;
    struct Part { double tried = 0, found = 0, cost = 0; };
    Part part_[MAXV / BIN + 1][PARTS];
    std::mutex partmu_;
    bool worth(int np, int k, gls::Rng& rng) {
        if (k >= PARTS) return false;
        const double e = expected_cost(np);
        std::lock_guard<std::mutex> l(partmu_);
        const Part& q = part_[np / BIN][k];
        if (q.tried < 8) return k < 3 || rng.below(4) == 0;
        return (q.found + 0.25) * e > p_.adapt * q.cost || rng.below(40) == 0;
    }
    void part_done(int np, int k, bool found, double cost) {
        std::lock_guard<std::mutex> l(partmu_);
        Part& q = part_[np / BIN][k];
        if (q.tried > 300) q.tried *= 0.5, q.found *= 0.5, q.cost *= 0.5;
        q.tried += 1, q.found += found, q.cost += cost;
    }

    // Mean cost of an expanded node with |P| = np; extrapolated from the nearest bin below (or above) with the slope.
    // With `perkid`: divided by the number of children to the power kpow.
    double expected_cost(int np, bool perkid = false) {
        std::lock_guard<std::mutex> l(smu_);
        const int c = np / BIN;
        const double* sum = perkid ? ksum_ : ssum_;
        const double f = !perkid || p_.prior <= 0 ? slope() : kslope_ > 0 ? kslope_.load() : 0.002;
        for (int b = c; b >= 0; b--)
            if (scnt_[b] >= 3) return sum[b] / scnt_[b] * std::exp(std::min(20.0, f * (c - b) * BIN));
        for (int b = c + 1; b <= MAXV / BIN; b++)
            if (scnt_[b] >= 3) return sum[b] / scnt_[b] * std::exp(f * (c - b) * BIN);
        if (p_.prior > 0) return 100 * p_.prior * std::exp(0.002 * np - 2) * (perkid ? 1 : 25);
        return p_.effort > 0 || p_.adapt > 0 ? 1e4 : 200;
    }

    // Child i: S + reps[i], without the classes of reps[0..i-1] and without the points forbidden by R6.
    std::vector<Node> children(const Node& nd, const std::vector<int>& reps, const Bits& A, const std::vector<int>& orb,
                               const std::shared_ptr<std::vector<gls::Centre>>& warm, const Bits& F = Bits(),
                               const std::shared_ptr<const Covers>& cl = nullptr,
                               const std::vector<std::shared_ptr<std::vector<gls::Centre>>>& kid = {}) const {
        Bits P = A;
        std::vector<Node> ch;
        const auto forb = p_.iso ? forbidden(nd, reps) : nullptr;
        for (size_t i = 0; i < reps.size(); i++) {
            Node c;
            c.S = nd.S;
            c.S.push_back(reps[i]);
            c.A = P;
            c.F = F;
            c.cl = cl;
            c.path = nd.path + digits()[i / 62] + digits()[i % 62];
            c.warm = i < kid.size() && kid[i] ? kid[i] : warm;
            c.forb = forb;
            c.share = nd.share / reps.size();
            if (p_.iso) {
                Bits a = c.A, b, q;
                if (rules(c.S, F, a, b, q)) c.A = a, remove_forbidden(c, c.A);
            }
            ch.push_back(std::move(c));
            P.each([&](int v) {
                if (orb[v] == reps[i]) P.reset(v);
            });
        }
        return ch;
    }

    void push_children(Node& nd, const std::vector<int>& reps, const Bits& A, const std::vector<int>& orb,
                       const std::shared_ptr<std::vector<gls::Centre>>& warm, std::vector<Node>& local, int np, long own,
                       const Bits& F = Bits(), const std::shared_ptr<const Covers>& cl = nullptr,
                       const std::vector<std::shared_ptr<std::vector<gls::Centre>>>& kid = {}, const std::shared_ptr<const Covers>& fam = nullptr, int dead = 0,
                       const std::shared_ptr<const std::vector<ImageRef>>& imgs = nullptr, const std::vector<int>& kest = {},
                       const std::shared_ptr<const void>& found = nullptr) {
        std::vector<Node> ch = children(nd, reps, A, orb, warm, F, cl, kid);
        auto sub = std::make_shared<Sub>();
        sub->up = nd.sub, sub->found = found;
        sub->left = (int)reps.size();
        sub->cost = own;
        sub->np = np;
        sub->depth = depth_of(nd);
        sub->kw = std::pow((double)std::max<size_t>(1, reps.size()), p_.kpow);
        sub->kids = (int)reps.size(), sub->wleft = nd.wleft, sub->est = nd.est;
        if (sub->depth < LEVELS) made_[sub->depth + 1] += (long)ch.size();
        for (auto& c : ch) c.sub = sub, c.fam = fam, c.dead = dead, c.imgs = imgs;
        for (size_t i = 0; i < ch.size() && i < kest.size(); i++) ch[i].est = kest[i];
        std::lock_guard<std::mutex> l(mu_);
        pending_ += ch.size();
        for (auto it = ch.rbegin(); it != ch.rend(); ++it) local.push_back(std::move(*it));
    }

    void finish(const Node& nd, long cost, bool replayed = false) {
        closed_++;
        if (depth_of(nd) <= LEVELS) over_[depth_of(nd)]++;
        if (!replayed) add_node_cost(depth_of(nd), 1e-5 * cost), add_est_cost(depth_of(nd), nd.est, 1e-5 * cost);
        done_cost(nd.sub, cost, replayed);
        std::lock_guard<std::mutex> l(fmu_);
        frac_ += nd.share;
    }

    void worker(int id) {
        gls::Rng rng(p_.seed * 1000003 + id * 7919 + (uint64_t)records_.size());
        std::vector<Node> local;
        std::deque<CoverP> recent;  // the last covers found by this worker
        while (true) {
            Node nd;
            if (!local.empty()) {
                // feed idle workers with the shallowest node
                {
                    std::lock_guard<std::mutex> l(mu_);
                    if (waiting_ > (int)q_.size() && local.size() > 1) {
                        q_.push_back(std::move(local.front()));
                        local.erase(local.begin());
                        cv_.notify_one();
                    }
                }
                nd = std::move(local.back());
                local.pop_back();
            } else {
                std::unique_lock<std::mutex> l(mu_);
                waiting_++;
                cv_.wait(l, [&] { return stop_ || pending_ == 0 || !q_.empty(); });
                waiting_--;
                if (stop_ || (pending_ == 0 && q_.empty())) {
                    cv_.notify_all();
                    return;
                }
                nd = std::move(q_.front());
                q_.pop_front();
            }
            if (stop_) {
                if (p_.dump == 4) {
                    std::lock_guard<std::mutex> l(mu_);
                    std::printf("LEFT %s\n", nd.path.empty() ? "/" : nd.path.c_str());
                    for (auto& q : local) std::printf("LEFT %s\n", q.path.c_str());
                }
                cv_.notify_all();
                return;
            }
            const bool root = nd.path.empty();
            process(nd, rng, local, recent);
            if (root) root_s_ = seconds();
            std::lock_guard<std::mutex> l(mu_);
            if ((p_.subat > 0 || p_.ksub > 0) && !local.empty()) {  // a node may take seconds: nothing is kept back from the other threads
                for (auto& q : local) q_.push_front(std::move(q));
                local.clear();
                cv_.notify_all();
            }
            if (--pending_ == 0) cv_.notify_all();
        }
    }

    void process(Node& nd, gls::Rng& rng, std::vector<Node>& local, std::deque<CoverP>& recent) {
        nodes_++;
        const int depth = (int)(nd.S.size() - R_.S0.size());
        for (int d = maxdepth_; depth > d && !maxdepth_.compare_exchange_weak(d, depth);) {
        }
        Bits A = nd.A, B, compat;
        if (!p_.only.empty() && nd.path.compare(0, std::min(nd.path.size(), p_.only.size()), p_.only, 0, std::min(nd.path.size(), p_.only.size()))) {
            finish(nd, 0, true);  // another branch: not searched, the certificate is not complete
            return;
        }
        if (!rules(nd.S, nd.F, A, B, compat)) {
            byrule_++;
            finish(nd, 0);
            return;
        }
        Bits P = A.minus(B);
        if (!records_.empty()) {
            auto it = records_.find(nd.path.empty() ? "/" : nd.path);
            if (it != records_.end()) {
                replayed_++;
                Record r = it->second;
                for (size_t q; (q = r.data.find('+')) != std::string::npos; r.data.erase(0, q + 1)) {  // units
                    Bits cov, F;
                    uncovered_all(dec(r.data.substr(0, q)), cov);
                    const Bits H = A.minus(cov);
                    F = B | H;
                    if (H.count() > 1) std::fprintf(stderr, "damaged record %s\n", nd.path.c_str()), std::exit(2);
                    if (H.none() || !rules(nd.S, F, A, B, compat)) {
                        byrule_++;
                        finish(nd, 1, true);
                        return;
                    }
                }
                P = A.minus(B);
                if (p_.dump >= 1 && p_.dump <= 3) {
                    int w = 0;
                    if (r.kind == 'c' && !r.reps.empty()) {
                        Bits cov;
                        uncovered_all(dec(r.data), cov);
                        w = A.count_minus(cov);
                    }
                    std::lock_guard<std::mutex> l(fmu_);
                    std::printf("NODE %s %c depth=%d A=%d P=%d W=%d kids=%zu", nd.path.empty() ? "/" : nd.path.c_str(), r.kind, depth,
                                A.count(), P.count(), w, r.reps.size());
                    if (p_.dump == 2) {
                        std::printf(" SETS ");
                        for (int i = 0; i < Bits::NW; i++) std::printf("%016llx", (unsigned long long)A.w[i]);
                        std::printf(" ");
                        for (int i = 0; i < Bits::NW; i++) std::printf("%016llx", (unsigned long long)B.w[i]);
                    }
                    std::printf("\n");
                }
                std::shared_ptr<std::vector<gls::Centre>> warm = nd.warm;
                if (r.kind == 'c') warm = std::make_shared<std::vector<gls::Centre>>(dec(r.data));
                if (bench_.count(nd.path)) {
                    const LearnStats q = learn_close(nd, A, B, nullptr, p_.ksub, rng);
                    std::lock_guard<std::mutex> l(kcmu_);
                    int own = -1;
                    if (r.kind == 'c') {
                        Bits cov;
                        uncovered_all(dec(r.data), cov);
                        own = A.count_minus(cov);
                    }
                    std::printf("BENCH %s %d %.4f %ld %d stock %d own %d kids %zu\n", nd.path.c_str(), q.status, q.secs, q.conflicts, q.vars, q.least, own, r.reps.size());
                    ktried_++, kdone_ += q.status == 1, ktime_ += q.secs, kdtime_ += q.status == 1 ? q.secs : 0;
                    kall_.add(q);
                }
                if (r.reps.empty()) {
                    if (r.kind == 'u')
                        unresolved_++;
                    else
                        bycover_++;
                    finish(nd, 1, true);
                    if (warm && rng.below(4) == 0) pool_put(*warm, rng);
                    return;
                }
                kinds_[r.kind == 'c' ? 0 : r.kind == 'e' ? 1 : r.kind == 'm' ? 2 : 3]++;
                push_children(nd, r.reps, A, orbits(nd, P), warm, local, P.count(), 1, p_.units ? B : Bits());
                return;
            }
        }
        if (p_.dump == 3) {
            {
                std::lock_guard<std::mutex> l(fmu_);
                std::printf("OPEN %s %d\n", nd.path.empty() ? "/" : nd.path.c_str(), P.count());
            }
            return finish(nd, 0, true);
        }
        expand_and_write(nd, A, B, compat, rng, local, recent);
    }

    int depth_of(const Node& nd) const { return (int)(nd.S.size() - R_.S0.size()); }

    // What to do with a node that the rules leave open.
    struct Step {
        double t0 = 0, t1 = 0, t2 = 0;  // for tuning: when the search began, its time, the time with the choice of the set
        char kind = 0;                // record: 'c', 'e', 'm'; 'u': B itself was not covered and no rule gives a hitting set
        std::string data;             // centres or vertex
        std::vector<int> reps, orb;   // no reps: the node is closed by the cover
        std::shared_ptr<std::vector<gls::Centre>> warm;  // start of the local search in the children
        std::vector<std::shared_ptr<std::vector<gls::Centre>>> kid;  // the same for single children (strong branching)
        std::shared_ptr<const Covers> fam;
        std::shared_ptr<const std::vector<ImageRef>> imgs;
        int dead = 0;
        long used = 0;                // rounds of local search
        int units = 0;                // forced points
        std::shared_ptr<const Covers> cl;
        bool pool = false;
        int first = -1, left = -1;    // uncovered points of the start (pool or parent) and of the best cover
        std::vector<int> kest;        // for every child the points that the best known cover leaves
        std::shared_ptr<const void> found;  // the covers found at the node, for those below it
    };

    // Applies the covers of the list to A and B. Returns 0: the node stays open, 1: closed by the cover `last`, 2: closed by the
    // rules after the last unit. used: the units, in order. The list keeps the covers whose uncovered points avoid B.
    int propagate(const std::vector<int>& S, Bits& A, Bits& B, Bits& compat, Covers& cl, Covers& used, CoverP& last) const {
        for (bool ch = true; ch;) {
            ch = false;
            size_t w = 0;
            for (size_t i = 0; i < cl.size(); i++) {
                const Bits H = A.minus(cl[i]->cov);
                const int h = H.count();
                if (!h) return last = cl[i], 1;
                if (H.meets(B)) continue;
                if (h > 1) {
                    cl[w++] = cl[i];
                    continue;
                }
                used.push_back(cl[i]);
                const Bits F = B | H;
                if (!rules(S, F, A, B, compat)) return 2;
                ch = true;
            }
            cl.resize(w);
        }
        return 0;
    }

    // Costs of children and the orbits, for the current set P of free points.
    struct Price {
        double alpha = 0;
        int np = 0;
        Bits P;
        const std::vector<Bits>* far = nullptr;
        std::vector<double> cost;
        std::vector<int> orb, head, nxt;
        mutable std::vector<char> seen;
        void set(const Bits& P_, const std::vector<Bits>& far_, double alpha_, const std::vector<int>& orbit) {
            P = P_, far = &far_, alpha = alpha_, np = P.count();
            const size_t V = orbit.size();
            cost.assign(V, 0), head.assign(V, -1), nxt.assign(V, -1), seen.assign(V, 0), orb = orbit;
            std::vector<int> first(V, -1);  // the representative must be a free point
            P.each([&](int v) {
                cost[v] = std::exp(-alpha * far_[v].count_and(P));
                int& f = first[orbit[v]];
                if (f < 0) f = v;
                orb[v] = f;
                nxt[v] = head[f], head[f] = v;
            });
        }
        double eval(const Bits& H, std::vector<int>& r) const {
            r.clear();
            H.each([&](int v) {
                if (!seen[orb[v]]) seen[orb[v]] = 1, r.push_back(orb[v]);
            });
            for (int v : r) seen[v] = 0;
            std::sort(r.begin(), r.end(), [&](int a, int b) { return cost[a] != cost[b] ? cost[a] < cost[b] : a < b; });
            Bits Q = P;
            double c = 0;
            for (int v : r) {
                c += std::exp(-alpha * (np - Q.count_minus((*far)[v])));
                for (int x = head[v]; x >= 0; x = nxt[x]) Q.reset(x);
            }
            return c;
        }
    };

    // The version of expand() with units; A, B and compat are changed by the forced points.
    Step expand_units(const Node& nd, Bits& A, Bits& B, Bits& compat, gls::Rng& rng, std::deque<CoverP>& recent) {
        Step st;
        Covers cl, used;
        CoverP last;
        std::vector<int> r2;
        if (nd.cl) cl = *nd.cl;
        for (auto& c : recent)
            if (A.count_minus(c->cov) <= p_.hmax) cl.push_back(c);
        auto closed = [&](int how) {
            for (auto& c : used) st.data += enc(c->c) + (c == used.back() && how == 2 ? "" : "+");
            if (how == 1) st.data += enc(last->c);
            if (how == 2) st.data += "+0";
            st.kind = how == 1 ? 'c' : 'r';
            st.units = (int)used.size();
            return st;
        };
        if (int how = propagate(nd.S, A, B, compat, cl, used, last)) {
            st.pool = true, st.used = 1;
            return closed(how);
        }
        const std::vector<int> orb0 = orbits(nd, A.minus(B));
        Price pr;
        pr.set(A.minus(B), far_k_, slope(), orb0);
        const int budget = (int)std::min<double>(p_.rmax, std::max<double>(p_.rmin, p_.beta * expected_cost(pr.np)));
        const int nb = balls(nd, pr.np);
        std::vector<gls::Centre> best;  // the cheapest cover for branching, whatever its number of uncovered points
        Bits W;
        double bestcost = 1e300;
        long spent = 0;
        bool full = false;
        std::unordered_map<uint64_t, char> seen;
        for (auto& c : cl) seen[hash_bits(A.minus(c->cov))] = 1;
        while (spent < budget) {
            int news = 0;       // new units in this session
            long at = 0;        // offers since the first of them
            auto add = [&](std::vector<gls::Centre>&& c) {
                auto q = std::make_shared<Cover>();
                q->c = std::move(c);
                uncovered_all(q->c, q->cov);
                recent.push_front(q);
                if ((int)recent.size() > p_.recent) recent.pop_back();
                cl.push_back(q);
            };
            // state: function that returns the centres; u: uncovered points of A
            auto offer = [&](auto&& state, const Bits& u) {
                const int h = u.count();
                if (h && u.meets(B)) return false;
                if (h > p_.hmax || (h > 1 && (int)cl.size() >= p_.clcap)) {
                    const double q = pr.eval(u, r2);
                    if (best.empty() || q < bestcost) bestcost = q, W = u, best = state();
                    return false;
                }
                if (h && !seen.emplace(hash_bits(u), 1).second) return news && ++at > p_.late;
                add(state());
                if (h == 1) news++;
                return h == 0 || (news && ++at > p_.late);
            };
            long now_used = 0;
            if (dic_) {
                auto from_dict = [&](const std::vector<int>& ball, const Bits& u) {
                    return offer([&] {
                        std::vector<gls::Centre> c;
                        for (int i : ball) c.push_back(ball_centre(i));
                        return c;
                    }, u);
                };
                now_used += dict_search(A, B, nb, budget - spent, rng, from_dict, [] { return false; });
            }
            const bool closing = !cl.empty() && A.minus(cl.back()->cov).none();
            if (!closing && (!dic_ || (p_.rpolish > 0 && !news))) {  // annealing
                std::vector<int> ids;
                std::vector<std::vector<int>> pts;
                A.each([&](int v) { ids.push_back(v), pts.push_back(U_.pt[v]); });
                gls::Search s(U_.n, pts, nb, R_.k, open_, D_, U_.amax);
                s.maxstep = std::max(1, D_/10);
                for (size_t i = 0; i < ids.size(); i++) s.set_weight((int)i, B[ids[i]] ? 4 : 1);
                auto look = [&](const std::vector<gls::Centre>& c) {
                    Bits cov;
                    uncovered_all(c, cov);
                    return offer([&] { return c; }, A.minus(cov));
                };
                auto chain = [&](long rounds) {
                    std::vector<gls::Centre> cur = s.centres();
                    long cu = s.uncovered_weight();
                    for (long q = 0; q < rounds && cu > 0; q++) {
                        s.set_centres(cur);
                        s.swap_move(rng);
                        s.anneal(rng, p_.rsteps, 0.1f, 0.01f);
                        now_used++;
                        const long u = s.best_uncovered();
                        if (u > cu + 1) continue;
                        if (look(s.best_centres())) return true;
                        if (u <= cu) cu = u, cur = s.best_centres();
                    }
                    return cu == 0;
                };
                // the known cover with the fewest uncovered points
                const std::vector<gls::Centre>* start = best.empty() ? nullptr : &best;
                int least = best.empty() ? 1 << 30 : A.count_and(W);
                for (auto& c : cl)
                    if (const int h = A.count_minus(c->cov); h < least) least = h, start = &c->c;
                if (!start && nd.warm) start = nd.warm.get();
                bool stop = false;
                if (start) {
                    const std::vector<gls::Centre> c = *start;
                    s.set_centres(c);
                    stop = look(c) || chain(!dic_ ? std::min<long>(p_.rwarm, budget - spent) : p_.rpolish);
                }
                while (!dic_ && !stop && spent + now_used < budget) {
                    s.seeded_start(rng);
                    s.anneal(rng, 50000, 0.25f, 0.02f);
                    now_used += 2;
                    const std::vector<gls::Centre> c = s.best_centres();
                    s.set_centres(c);
                    stop = look(c) || chain(std::min<long>(p_.rlen, budget - spent - now_used));
                }
            }
            spent += now_used;
            const size_t before = used.size();
            if (int how = propagate(nd.S, A, B, compat, cl, used, last)) {
                st.used = spent;
                lsruns_ += spent;
                return closed(how);
            }
            if (used.size() == before) {
                if (full || dic_ || spent >= budget) break;
                full = true;
                continue;
            }
            // the points have changed
            pr.set(A.minus(B), far_k_, slope(), orb0);
            seen.clear();
            for (auto& c : cl) seen[hash_bits(A.minus(c->cov))] = 1;
            if (!best.empty()) {
                Bits cov;
                uncovered_all(best, cov);
                W = A.minus(cov);
                if (W.meets(B)) best.clear(), bestcost = 1e300;
                else bestcost = pr.eval(W, r2);
            }
        }
        lsruns_ += spent;
        st.used = spent;
        // the cheapest hitting set
        char kind = 0;
        std::string data;
        std::vector<int> reps;
        double bc = 1e300;
        if (!best.empty()) bc = pr.eval(W, reps), kind = 'c', data = enc(best), st.left = W.count();
        for (auto& c : cl) {
            const Bits H = A.minus(c->cov);
            const double q = pr.eval(H, r2);
            if (q < bc) bc = q, reps = r2, kind = 'c', data = enc(c->c), st.left = H.count();
        }
        const Bits P = A.minus(B);
        B.each([&](int v) {
            if (far_m_[v].meets(B)) return;
            const double c = pr.eval(far_m_[v] & P, r2);
            if (c < bc) bc = c, reps = r2, kind = 'e', data = std::to_string(v);
        });
        compat.minus(A).each([&](int x) {
            const double c = pr.eval(far_k_[x] & P, r2);
            if (c < bc) bc = c, reps = r2, kind = 'm', data = std::to_string(x);
        });
        if (!kind) {
            st.kind = 'u', st.data = "-";
            return st;
        }
        st.kind = kind, st.reps = reps, st.orb = pr.orb, st.units = (int)used.size();
        for (auto& c : used) st.data += enc(c->c) + "+";
        st.data += data;
        st.cl = std::make_shared<const Covers>(std::move(cl));
        if (!best.empty()) st.warm = std::make_shared<std::vector<gls::Centre>>(best);
        else st.warm = nd.warm;
        return st;
    }
    static uint64_t hash_bits(const Bits& b) {
        uint64_t h = 1;
        for (int i = 0; i < Bits::NW; i++) h = (h ^ b.w[i]) * 0x9E3779B97F4A7C15ull, h ^= h >> 29;
        return h;
    }

    // A short repair of the cover `from` for the points of A (those of B are needed most). out: the best cover found.
    bool quick(const Bits& A, const Bits& B, int nb, const std::vector<gls::Centre>& from, gls::Rng& rng, std::shared_ptr<std::vector<gls::Centre>>& out) {
        std::vector<int> ids, weight;
        A.each([&](int v) { ids.push_back(v), weight.push_back(B[v] ? 4 : 1); });
        Polish m(U_.n, U_.V, U_.pt, U_.dist, ids, weight, nb, R_.k, open_, D_, U_.amax);
        m.set_centres(from);
        long left = -1;
        m.run(p_.smoves, rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
            long u = 0;
            for (int p : un) u += weight[p];
            if (left < 0 || u < left) left = u, out = std::make_shared<std::vector<gls::Centre>>(c);
            return u == 0;
        });
        if (!left) learn(*out);
        return !left;
    }

    // The families of a node with modes = true. Kind 0: C balls for A. Kinds 1 and 2: he (ho) balls for the even (the odd) points of A; the
    // family ends with a "ball" that stands for all points of the other parity, with the first coordinate -2 (odd points) or -1 (even
    // points). A V of the node that a family of the kind 1 covers has a half E that he balls cover, so it is not in question.
    static int kind_of(const std::vector<gls::Centre>& c) { return c.empty() || c.back()[0] >= 0 ? 0 : c.back()[0] == -2 ? 1 : 2; }
    Step expand_modes(const Node& nd, const Bits& A, const Bits& B, const Bits& compat, gls::Rng& rng) {
        Step st;
        const double cpu0 = cpu();
        const Bits P = A.minus(B);
        const double alpha = slope();
        const int np = P.count();
        std::vector<double> cost(U_.V, 0);
        P.each([&](int v) { cost[v] = std::exp(-alpha * far_k_[v].count_and(P)); });
        const std::vector<int> orb = orbits(nd, P);
        std::vector<int> head(U_.V, -1), nxt(U_.V, -1);
        P.each([&](int v) { nxt[v] = head[orb[v]], head[orb[v]] = v; });
        std::vector<char> seen(U_.V, 0);
        auto cheaper = [&](int a, int b) { return cost[a] != cost[b] ? cost[a] < cost[b] : a < b; };
        auto eval = [&](const Bits& H, std::vector<int>& r, double bound = 1e300) {
            r.clear();
            H.each([&](int v) { if (!seen[orb[v]]) seen[orb[v]] = 1, r.push_back(orb[v]); });
            for (int v : r) seen[v] = 0;
            std::sort(r.begin(), r.end(), cheaper);
            Bits Q = P;
            double c = 0;
            for (int v : r) {
                c += std::exp(-alpha * (np - Q.count_minus(far_k_[v])));
                if (c >= bound) break;
                for (int x = head[v]; x >= 0; x = nxt[x]) Q.reset(x);
            }
            return c;
        };
        std::vector<int> r2;
        st.orb = orb, st.warm = nd.warm, st.fam = nd.fam, st.dead = nd.dead;
        {  // hitting sets given by the rules, the smallest first
            std::vector<std::pair<int, std::pair<char, int>>> h;
            B.each([&](int v) { if (!far_m_[v].meets(B)) h.push_back({far_m_[v].count_and(P), {'e', v}}); });
            if (!R_.nomax) compat.minus(A).each([&](int x) { h.push_back({far_k_[x].count_and(P), {'m', x}}); });
            std::sort(h.begin(), h.end());
            int found = 2, tries = 0;
            for (auto& [size, what] : h) {
                if (size > 4 * p_.look || found == 0 || ++tries > 40) break;
                eval((what.first == 'e' ? far_m_ : far_k_)[what.second] & P, r2);
                if ((int)r2.size() > p_.look) continue;
                int alive = 0;
                Bits Q = A;
                std::vector<int> T = nd.S;
                T.push_back(0);
                for (int r : r2) {
                    Bits a = Q, b, c;
                    T.back() = r;
                    if (rules(T, Bits(), a, b, c) && ++alive >= found) break;
                    for (int x = head[r]; x >= 0; x = nxt[x]) Q.reset(x);
                }
                if (alive < found) found = alive, st.kind = what.first, st.data = std::to_string(what.second), st.reps = r2;
            }
            if (found < 2) {
                st.used = 1, looked_++;
                return st;
            }
            st.kind = 0, st.data.clear(), st.reps.clear();
        }
        Bits par[2];
        A.each([&](int v) { par[__builtin_popcount(v) & 1].set(v); });
        struct Mode {
            Bits A, B, W;
            std::vector<gls::Centre> best;
            double cost = 1e300;
            size_t kids = 1000;
        };
        Mode md[3];
        const Ring& near = ring();
        std::vector<std::pair<int, long>> top[3];
        for (int t = 0; t < 3; t++) md[t].A = (t ? A & par[t - 1] : A).minus(R_.gratis), md[t].B = (t ? B & par[t - 1] : B).minus(R_.gratis);
        const int num[3] = {p_.whole ? C_ : 0, p_.he, p_.ho};
        for (long i = 0; i < (long)near.e.size(); i++) {
            const int t = kind_of(near.e[i].c);
            const Bits& cov = near.e[i].cov;
            const int u = md[t].A.count_minus(cov) + 3 * md[t].B.count_minus(cov);
            auto& q = top[t];
            if ((int)q.size() < 8 || u < q.back().first) {
                q.emplace_back(u, i);
                std::sort(q.begin(), q.end());
                if (q.size() > 8) q.pop_back();
            }
        }
        const double unit = p_.effort * 1e-5 * expected_cost(np, p_.kpow > 0);
        std::vector<std::vector<gls::Centre>> later;
        for (int t : {1, 2, 0}) {
            const int nb = num[t];
            if (nd.dead >> t & 1 || !nb) continue;
            Mode& M = md[t];
            const gls::Centre rest(U_.n, t == 1 ? -2 : -1);
            const double c0 = cpu();
            auto take = [&](double q, const Bits& u, auto&& centres) {
                if (q < M.cost || M.best.empty()) {
                    M.cost = q, M.W = u, M.kids = r2.size(), M.best = centres();
                    if (t) M.best.push_back(rest);
                }
                return M.W.none();
            };
            auto shut = [&] { return !M.best.empty() && M.W.none(); };
            if (M.A.none()) {  // nothing to cover
                M.cost = 0, M.best.assign(nb, gls::Centre(U_.n, D_/2));
                if (t) M.best.push_back(rest);
            }
            std::vector<int> ids, weight;
            M.A.each([&](int v) { ids.push_back(v), weight.push_back(B[v] ? p_.wb : 1); });
            std::vector<std::pair<int, const std::vector<gls::Centre>*>> from;
            auto start = [&](const std::vector<gls::Centre>& c, const Bits& cov) { from.push_back({M.A.count_minus(cov) + 3 * M.B.count_minus(cov), &c}); };
            if (nd.fam) for (auto& f : *nd.fam) if (kind_of(f->c) == t) start(f->c, f->cov);
            for (auto& q : top[t]) start(near.e[q.second].c, near.e[q.second].cov);
            std::sort(from.begin(), from.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            if ((int)from.size() > p_.prepool + 1) from.resize(p_.prepool + 1);
            for (auto& q : from) {
                Bits cov;
                uncovered_all(*q.second, cov);
                const Bits u = M.A.minus(cov);
                if (u.meets(M.B)) continue;
                const double c = eval(u, r2);
                if (c < M.cost || M.best.empty()) M.cost = c, M.W = u, M.kids = r2.size(), M.best = *q.second;
            }
            if (!shut()) {
                Polish m(U_.n, U_.V, U_.pt, U_.dist, ids, weight, nb, R_.k, open_, D_, U_.amax);
                m.ext = p_.ext;
                auto repair = [&](const std::vector<gls::Centre>& c, int moves) {
                    const double before = M.cost;
                    m.set_centres(c);
                    m.run(moves, rng, [&](const std::vector<gls::Centre>& c2, const std::vector<int>& un) {
                        Bits u;
                        for (int q : un) u.set(ids[q]);
                        if (!u.meets(B)) take(eval(u, r2), u, [&] { return c2; });
                        return shut();
                    });
                    if (M.cost < before) later.push_back(M.best);
                    return shut();
                };
                bool done = false;
                int moves = p_.pre, part = 0;
                auto limit = [&] { return std::min(p_.tmax, std::max(p_.tmin, unit * std::pow(M.best.empty() ? 10.0 : (double)M.kids, p_.kpow))) * (t ? p_.hshare : 1); };
                auto more = [&] {
                    if (part && !M.best.empty()) done = repair(std::vector<gls::Centre>(M.best), 3 * moves);
                    for (size_t i = 0; i < from.size() && !done && cpu() - c0 < limit(); i++) done = repair(*from[i].second, moves);
                    moves *= 2, part++;
                    return !done && cpu() - c0 < limit();
                };
                auto offer = [&](const std::vector<int>& ball, const Bits& u) {
                    if (u.meets(B)) return false;
                    return take(eval(u, r2), u, [&] {
                        std::vector<gls::Centre> c;
                        for (int i : ball) c.push_back(ball_centre(i));
                        return c;
                    });
                };
                if (more()) dict_search(M.A, M.B, nb, p_.rmin, rng, offer, more);
                if (M.best.empty() && !from.empty()) {  // no cover of B so far: the same repairs with heavy weights for B
                    for (size_t i = 0; i < ids.size(); i++) weight[i] = B[ids[i]] ? 50 : 1;
                    Polish h(U_.n, U_.V, U_.pt, U_.dist, ids, weight, nb, R_.k, open_, D_, U_.amax);
                    h.ext = p_.ext;
                    for (int q = 500; q < 40000 && M.best.empty(); q *= 3)
                        for (size_t i = 0; i < from.size() && M.best.empty(); i++) {
                            h.set_centres(*from[i].second);
                            h.run(q, rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                                Bits u;
                                for (int q2 : un) u.set(ids[q2]);
                                if (!u.meets(B)) take(eval(u, r2), u, [&] { return c; });
                                return !M.best.empty();
                            });
                        }
                    if (!M.best.empty()) heavy_++;
                }
                if (t && M.best.empty()) st.dead |= 1 << t;
            }
            if (shut()) break;
        }
        for (auto& c : later) learn(c);
        lsruns_ += 1;
        st.used = 1 + (long)(1e5 * (cpu() - cpu0));
        {
            std::lock_guard<std::mutex> l(fmu_);
            lst_ += cpu() - cpu0;
        }
        Covers fam;
        int bm = -1;
        for (int t = 0; t < 3; t++) if (!md[t].best.empty()) {
            Bits cov;
            uncovered_all(md[t].best, cov);
            ring_put(md[t].best, cov);
            fam.push_back(std::make_shared<Cover>(Cover{cov, md[t].best}));
            if (bm < 0 || md[t].cost < md[bm].cost) bm = t;
        }
        if (p_.core && !p_.whole && bm < 0) {
            st.kind = 'u', st.data = "-", st.reps.clear(), cores_++;
            return st;
        }
        for (int t = 0; t < 3; t++) if (!md[t].best.empty() && md[t].W.none()) {
            st.kind = 'c', st.data = enc(md[t].best), st.reps.clear();
            shut_[t]++;
            return st;
        }
        double bc = 1e300;
        if (bm >= 0) bc = eval(md[bm].W, st.reps), st.kind = 'c', st.data = enc(md[bm].best), st.left = md[bm].W.count(), split_[bm]++;
        B.each([&](int v) {
            if (far_m_[v].meets(B)) return;
            const double c = eval(far_m_[v] & P, r2);
            if (c < bc) bc = c, st.reps = r2, st.kind = 'e', st.data = std::to_string(v);
        });
        if (!R_.nomax) compat.minus(A).each([&](int x) {
            const double c = eval(far_k_[x] & P, r2);
            if (c < bc) bc = c, st.reps = r2, st.kind = 'm', st.data = std::to_string(x);
        });
        if (!st.kind || (st.kind != 'c' && bm < 0 && P.none())) {
            st.kind = 'u', st.data = "-", st.reps.clear();
            return st;
        }
        if (bm >= 0) st.warm = std::make_shared<std::vector<gls::Centre>>(md[bm].best);
        st.fam = std::make_shared<const Covers>(fam);
        return st;
    }
    std::atomic<long> cores_{0}, shut_[3] = {}, split_[3] = {};  // nodes closed by families of each kind; branchings on them

    // The node (S, A) by clauses: see cegar.h. For V that need not be maximal.
    CegarResult close_by_clauses(const std::vector<int>& S, const Bits& A0, double maxsec, gls::Rng& rng, std::vector<std::vector<gls::Centre>>* fam = nullptr) {
        Bits A = A0, B, compat;
        CegarResult r;
        if (!rules(S, A, B, compat)) return r.status = 1, r;
        const int N = A.count();
        return N <= 64 ? cegar<1>(S, A, maxsec, rng, fam) : N <= 128 ? cegar<2>(S, A, maxsec, rng, fam) : N <= 192 ? cegar<3>(S, A, maxsec, rng, fam)
             : N <= 256 ? cegar<4>(S, A, maxsec, rng, fam) : N <= 512 ? cegar<8>(S, A, maxsec, rng, fam) : cegar<16>(S, A, maxsec, rng, fam);
    }
    static std::unique_ptr<FamilyStore>& family_store() {
        static thread_local std::unique_ptr<FamilyStore> store;
        return store;
    }
    template <int NW>
    CegarResult cegar(const std::vector<int>& S, const Bits& A, double maxsec, gls::Rng& rng, std::vector<std::vector<gls::Centre>>* fam) {
        std::unique_ptr<FamilyStore>& store = family_store();
        if (p_.store > 0 && !store) store = std::make_unique<FamilyStore>((size_t)p_.store);
        Cegar<NW> c(U_, *dic_, use_, far_k_, C_, R_.k, open_, D_, p_.cg, S, A, store.get());
        return c.run(maxsec, rng, fam);
    }

    // Three points (squared distances x, y, z) that no open ball of squared radius k/4 (closed: <= k/4) contains.
    bool wide(int a, int b, int c) const {
        if (p_.sigma) {  // two at distance k - 1, and the third one not on a shortest path between them
            int x = U_.d2(a, b), y = U_.d2(a, c), z = U_.d2(b, c);
            if (y > x) std::swap(x, y);
            if (z > x) std::swap(x, z);
            return x == R_.k - 1 && y + z > x;
        }
        double x = U_.d2(a, b), y = U_.d2(a, c), z = U_.d2(b, c);
        if (x < y) std::swap(x, y);
        if (x < z) std::swap(x, z);
        const double r2 = x >= y + z ? x/4 : x * y * z/(2 * (x * y + y * z + z * x) - x * x - y * y - z * z), lim = 0.25 * R_.k;
        return open_ ? r2 > lim - 1e-9 : r2 > lim + 1e-9;
    }
    // Completion of a leaf of the half problem (slack = 1, C balls). Good set: a set V of points of one parity such that
    //   C balls cover V, or: there are families of C balls, F_i leaves one point e_i of V, two of the e_i are at the distance l, and any two points
    //   of the other parity at a distance >= l contain a point o such that C + 1 balls cover V + o.
    // Two good halves of different parity are covered by 2C + 1 balls: let l(E) >= l(O); O leaves o_1 or o_2 at the distance l(O)...
    // a cheap way to C + 1 balls. A family F of C balls shows that C + 1 balls cover V + o if the points of V + o that F leaves fit into one ball.
    // work: families that are known; out: those that prove it.
    struct Proof {
        std::vector<std::vector<gls::Centre>> f;
        int pairs = 0, searches = 0, ell = -1;
        double secs = 0;
        std::string why;
    };
    bool small(const Bits& u) const {  // every subset of u without two points at a distance > k fits into one ball: at most two points, or all triples fit (three points)
        std::vector<int> x;
        u.each([&](int v) { x.push_back(v); });
        for (size_t i = 0; i < x.size(); i++) for (size_t j = 0; j < i; j++) {
            if (U_.d2(x[i], x[j]) == R_.k) return false;
            if (far_k_[x[i]][x[j]]) continue;
            for (size_t l = 0; l < j; l++) {
                if (far_k_[x[i]][x[l]] || far_k_[x[j]][x[l]]) continue;
                return false;  // three points: not looked at more closely
            }
        }
        return true;
    }
    bool complete(const std::vector<int>& S, const Bits& A, const Bits& B, const std::vector<std::vector<gls::Centre>>& start, gls::Rng& rng, double maxsec, Proof& pr) const {
        const double c0 = cpu();
        struct Fam { Bits u, cov; std::vector<gls::Centre> c; int e = -1; };  // e: the only point that V can have in u (one of S), or -1
        std::vector<Fam> L;
        const int par = __builtin_popcount(S[0]) & 1;
        Bits other;  // points of the other half that go with S
        for (int x = 0; x < U_.V; x++) if ((__builtin_popcount(x) & 1) != par) other.set(x);
        for (int s : S) other = other.minus(far_k_[s]);
        Bits bad = other;     // o: no family shows that C + 1 balls cover V + o
        std::vector<Fam> single;
        bool shut = false;
        auto clique_free = [&](const Bits& u) {
            bool ok = true;
            u.each([&](int v) { if (u.count_minus(far_k_[v]) > 1) ok = false; });
            return ok;
        };
        auto take = [&](const std::vector<gls::Centre>& c) {
            Fam f;
            f.c = c;
            uncovered_all(c, f.cov);
            f.u = A.minus(f.cov);
            const int n = f.u.count();
            if (!n) shut = true;
            bool use = false;
            if (n <= 12 && clique_free(f.u)) {
                bool dup = false;
                for (auto& g : single) if (!g.u.count_minus(f.u) && !f.u.count_minus(g.u)) dup = true;
                if (!dup) single.push_back(f), use = true;
            }
            if (n <= 4) {
                Bits gone;
                bad.each([&](int o) {
                    Bits t = f.u;
                    if (!f.cov[o]) t.set(o);
                    if (small(t)) gone.set(o);
                });
                if (!gone.none()) bad = bad.minus(gone), use = true;
            }
            if (use) L.push_back(f);
            return use;
        };
        // l: the largest distance d such that two families leave points at a distance >= d in any case
        auto ell = [&] {
            int best = -1;
            for (size_t i = 0; i < single.size(); i++) {
                best = std::max(best, 0);
                for (size_t j = 0; j < i; j++) {
                    int least = 99;
                    single[i].u.each([&](int a) { single[j].u.each([&](int b) { if (!far_k_[a][b]) least = std::min(least, U_.d2(a, b)); }); });
                    if (least < 99) best = std::max(best, least);
                }
            }
            return best;
        };
        auto worst = [&](int l, int& at) {  // pairs of bad points at a distance >= l (not > k - 1); at: the point in most of them
            int n = 0, most = 0;
            if (l <= 0) return n = bad.count(), at = -1, bad.each([&](int o) { if (at < 0) at = o; }), n;
            bad.each([&](int a) {
                int m = 0;
                bad.each([&](int b) { const int d = U_.d2(a, b); m += d >= l && d < R_.k; });
                n += m;
                if (m > most) most = m, at = a;
            });
            return n/2;
        };
        for (auto& c : start) take(c);
        int l = ell(), at = -1, n = worst(l, at);
        if (p_.dump == 10) {
            Bits cov;
            uncovered_all(start[0], cov);
            const Bits u = A.minus(cov);
            std::vector<int> x;
            u.each([&](int v) { x.push_back(v); });
            std::printf("start: %d uncovered, %d of B:", u.count(), u.count_and(B));
            for (int v : x) std::printf(" %d", v);
            std::printf("; distances");
            for (size_t i = 0; i < x.size() && i < 6; i++) for (size_t j = 0; j < i; j++) std::printf(" %d", U_.d2(x[i], x[j]));
            std::printf("\n");
        }
        auto done = [&] { return shut || (l >= 0 && n == 0); };
        if (!done()) {
            std::vector<int> ids, w;
            A.each([&](int v) { ids.push_back(v); });
            const int N = (int)ids.size();
            other.each([&](int v) { ids.push_back(v); });
            w.assign(ids.size(), 0);
            for (int i = 0; i < N; i++) w[i] = B[ids[i]] ? p_.wb : 1;
            Polish m(U_.n, U_.V, U_.pt, U_.dist, ids, w, C_, R_.k, open_, D_, U_.amax);
            m.ext = p_.ext;
            for (int round = 0; !done() && cpu() - c0 < maxsec; round++) {
                // first: other single points, as far as possible from the known ones
                std::vector<std::pair<int, int>> o;
                for (int s : S) {
                    bool have = false;
                    int far = 0;
                    for (auto& f : single) have |= f.u.count() == 1 && f.u[s], f.u.each([&](int e) { far = std::max(far, U_.d2(e, s)); });
                    if (!have) o.push_back({-far * 16 - (int)rng.below(16), s});
                }
                std::sort(o.begin(), o.end());
                for (size_t q = 0; q < o.size() && !done() && (round || q < 4); q++) {
                    const int s = o[q].second;
                    for (int i = 0; i < N; i++) w[i] = ids[i] == s ? 0 : B[ids[i]] ? p_.wb : 1;
                    m.set_weights(w);
                    m.set_centres(L.empty() ? start[rng.below((int)start.size())] : L[rng.below((int)L.size())].c);
                    std::vector<gls::Centre> got;
                    m.run(p_.tmoves * (round + 1), rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                        int v = 0;
                        for (int x : un) v += w[x];
                        if (!v) got = c;
                        return !v;
                    });
                    pr.searches++;
                    if (!got.empty()) take(got), l = ell(), n = worst(l, at);
                    if (l >= 6) break;
                }
                // then: points o of the bad pairs, with up to two points of A left
                for (int q = 0; q < 10 && !done() && cpu() - c0 < maxsec; q++) {
                    if (at < 0) break;
                    for (int i = 0; i < N; i++) w[i] = B[ids[i]] ? 3 : 2;
                    for (size_t i = (size_t)N; i < ids.size(); i++) w[i] = ids[i] == at ? 40 : 0;
                    m.set_weights(w);
                    m.set_centres(L.empty() ? start[rng.below((int)start.size())] : L[rng.below((int)L.size())].c);
                    std::vector<gls::Centre> got;
                    const int o1 = at;
                    m.run(p_.tmoves * (round + 1), rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                        int k = 0;
                        for (int x : un) k += x < N || ids[x] == o1 ? 1 + 9 * (ids[x] == o1) : 0;
                        if (k <= 2) got = c;
                        return k <= 2;
                    });
                    pr.searches++;
                    if (!got.empty()) take(got);
                    l = ell(), n = worst(l, at);
                    if (got.empty() && n) {  // another point next time
                        std::vector<int> x;
                        bad.each([&](int v) { bool in = false; bad.each([&](int b) { const int d = U_.d2(v, b); in |= d >= std::max(l, 1) && d < R_.k; }); if (in) x.push_back(v); });
                        if (!x.empty()) at = x[rng.below((int)x.size())];
                    }
                }
            }
        }
        pr.f.clear();
        for (auto& f : L) pr.f.push_back(f.c);
        pr.ell = l, pr.pairs = shut ? 0 : n, pr.secs = cpu() - c0;
        return done();
    }

    // A node of the tree with the rule tri. H is a set of points of P such that every V of the node without a point of H is good: one family
    // covers A - H, or three families leave one point e_i of A - H each and no ball contains e_1, e_2 and e_3 (if e_i is not in V, that family
    // covers V). The children are the orbits of H.
    Step expand_tri(const Node& nd, const Bits& A, const Bits& B, gls::Rng& rng) {
        const double cpu0 = cpu();
        Step st;
        const Bits P = A.minus(B);
        const double alpha = slope();
        const int np = P.count();
        std::vector<double> cost(U_.V, 0);
        P.each([&](int v) { cost[v] = std::exp(-alpha * far_k_[v].count_and(P)); });
        const std::vector<int> orb = orbits(nd, P);
        std::vector<int> head(U_.V, -1), nxt(U_.V, -1);
        P.each([&](int v) { nxt[v] = head[orb[v]], head[orb[v]] = v; });
        std::vector<char> seen(U_.V, 0);
        auto cheaper = [&](int a, int b) { return cost[a] != cost[b] ? cost[a] < cost[b] : a < b; };
        auto eval = [&](const Bits& H, std::vector<int>& r) {
            r.clear();
            H.each([&](int v) { if (!seen[orb[v]]) seen[orb[v]] = 1, r.push_back(orb[v]); });
            for (int v : r) seen[v] = 0;
            std::sort(r.begin(), r.end(), cheaper);
            Bits Q = P;
            double c = 0;
            for (int v : r) {
                c += std::exp(-alpha * (np - Q.count_minus(far_k_[v])));
                for (int x = head[v]; x >= 0; x = nxt[x]) Q.reset(x);
            }
            return c;
        };
        struct Fam {
            Bits u;          // the points of A that the family leaves
            int b = 0, n = 0;  // of B; all
            std::vector<gls::Centre> c;
        };
        std::vector<Fam> L;
        bool shut = false;  // a family covers A
        auto add = [&](const std::vector<gls::Centre>& c, const Bits& u) {  // false: of no use
            const int b = u.count_and(B), n = u.count();
            if (b > 1) return false;
            if (!n) shut = true;
            for (auto& f : L) if (f.n <= n && !f.u.count_minus(u)) return false;  // another one leaves less
            for (size_t i = 0; i < L.size();) if (!u.count_minus(L[i].u)) L[i] = std::move(L.back()), L.pop_back(); else i++;
            if (L.size() >= 80) {
                size_t w = 0;
                for (size_t i = 1; i < L.size(); i++) if (L[i].n > L[w].n) w = i;
                if (L[w].n <= n) return false;
                L[w] = std::move(L.back()), L.pop_back();
            }
            L.push_back({u, b, n, c});
            return true;
        };
        auto one = [&](const Fam& f) {  // the record of a cover of A
            st.kind = 'c', st.data = enc(f.c), st.used = 1 + (long)(1e5 * (cpu() - cpu0));
        };
        auto whole = [&]() -> const Fam& { for (auto& f : L) if (!f.n) return f; return L[0]; };
        const Ring& near = ring();
        std::vector<std::pair<int, const std::vector<gls::Centre>*>> from;
        {
            auto take = [&](const std::vector<gls::Centre>& c, const Bits& cov) {
                const Bits u = A.minus(cov);
                from.push_back({u.count() + 3 * u.count_and(B), &c});
                add(c, u);
            };
            if (nd.warm) {
                Bits cov;
                uncovered_all(*nd.warm, cov), take(*nd.warm, cov);
            }
            if (nd.fam) for (auto& f : *nd.fam) take(f->c, f->cov);
            std::vector<std::pair<int, size_t>> top;
            for (size_t i = 0; i < near.e.size(); i++) {
                const int v = A.count_minus(near.e[i].cov) + 3 * B.count_minus(near.e[i].cov);
                if (top.size() < 16 || v < top.back().first) {
                    top.push_back({v, i}), std::sort(top.begin(), top.end());
                    if (top.size() > 16) top.pop_back();
                }
            }
            for (auto& t : top) take(near.e[t.second].c, near.e[t.second].cov);
            std::sort(from.begin(), from.end(), [](auto& a, auto& b) { return a.first < b.first; });
            if ((int)from.size() > p_.prepool + 1) from.resize(p_.prepool + 1);
        }
        if (shut) return one(whole()), st;
        // the best triple: the least union of the sets that three families leave besides e_1, e_2, e_3
        struct Triple { double c = 1e300; Bits H; int f[3], e[3]; } tr;
        std::vector<gls::Centre> tr3_[3];
        std::vector<int> r2;
        auto triples = [&] {
            struct Opt { int n, f, e; };
            std::vector<Opt> o;
            for (size_t i = 0; i < L.size(); i++) {
                const Fam& f = L[i];
                (f.b ? f.u & B : f.u).each([&](int e) { o.push_back({f.n - 1, (int)i, e}); });
            }
            std::sort(o.begin(), o.end(), [](const Opt& a, const Opt& b) { return a.n != b.n ? a.n < b.n : a.f != b.f ? a.f < b.f : a.e < b.e; });
            std::vector<Opt> q;
            std::map<int, int> of;
            for (auto& x : o) if (of[x.e]++ < 4) if (q.push_back(x), q.size() >= 60) break;
            struct Best { int n; int i, j, k; };
            std::vector<Best> top;
            const int M = (int)q.size();
            std::vector<Bits> H(M);
            for (int i = 0; i < M; i++) H[i] = L[q[i].f].u, H[i].reset(q[i].e);
            int bound = 1 << 30;
            for (int i = 0; i < M; i++) {
                if (q[i].n >= bound) break;
                for (int j = i + 1; j < M; j++) {
                    if (q[j].n >= bound) break;
                    if (q[i].e == q[j].e) continue;
                    if (H[i][q[j].e] && B[q[j].e]) continue;
                    if (H[j][q[i].e] && B[q[i].e]) continue;
                    const Bits u = H[i] | H[j];
                    const int n2 = u.count();
                    if (n2 >= bound) continue;
                    if (p_.two) {  // two points at distance k - 1 are enough
                        if (U_.d2(q[i].e, q[j].e) != R_.k - 1 || u.meets(B)) continue;
                        top.push_back({n2, i, j, j});
                        std::sort(top.begin(), top.end(), [](const Best& a, const Best& b) { return a.n < b.n; });
                        if (top.size() > 4) top.pop_back(), bound = top.back().n;
                        if (!n2) goto end;
                        continue;
                    }
                    for (int k = j + 1; k < M; k++) {
                        if (q[k].n >= bound) break;
                        if (q[k].e == q[i].e || q[k].e == q[j].e || !wide(q[i].e, q[j].e, q[k].e)) continue;
                        const int n3 = n2 + H[k].count_minus(u);
                        if (n3 >= bound) continue;
                        const Bits w = u | H[k];
                        if (w.meets(B)) continue;
                        top.push_back({n3, i, j, k});
                        std::sort(top.begin(), top.end(), [](const Best& a, const Best& b) { return a.n < b.n; });
                        if (top.size() > 4) top.pop_back(), bound = top.back().n;
                        if (!n3) goto end;
                    }
                }
            }
        end:
            for (auto& t : top) {
                const Bits w = H[t.i] | H[t.j] | H[t.k];
                const double c = w.none() ? 0 : eval(w, r2);
                if (c < tr.c) tr.c = c, tr.H = w, tr.f[0] = q[t.i].f, tr.f[1] = q[t.j].f, tr.f[2] = q[t.k].f, tr.e[0] = q[t.i].e, tr.e[1] = q[t.j].e, tr.e[2] = q[t.k].e, tr3_[0] = L[tr.f[0]].c, tr3_[1] = L[tr.f[1]].c, tr3_[2] = L[tr.f[2]].c;
            }
        };
        auto good = [&] { return shut || tr.H.none(); };
        tr.H = P;
        triples();
        std::vector<int> ids;
        A.each([&](int v) { ids.push_back(v); });
        std::vector<int> weight;
        for (int v : ids) weight.push_back(B[v] ? p_.wb : 1);
        Polish m(U_.n, U_.V, U_.pt, U_.dist, ids, weight, C_, R_.k, open_, D_, U_.amax);
        m.ext = p_.ext;
        auto repair = [&](const std::vector<gls::Centre>& c0, int moves, bool target) {
            m.set_centres(c0);
            m.run(moves, rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                Bits u;
                for (int p : un) u.set(ids[p]);
                add(c, u);
                return shut || (target && un.size() <= 1);
            });
        };
        const double unit = p_.effort * 1e-5 * expected_cost(np, p_.kpow > 0);
        auto best_one = [&](std::vector<int>& r) {  // the cheapest set that one family leaves
            double c = 1e300;
            int at = -1;
            std::vector<std::pair<int, int>> o;
            for (size_t i = 0; i < L.size(); i++) if (!L[i].b) o.push_back({L[i].n, (int)i});
            std::sort(o.begin(), o.end());
            for (size_t i = 0; i < o.size() && i < 12; i++) if (const double v = eval(L[o[i].second].u, r2); v < c) c = v, at = o[i].second, r = r2;
            return std::make_pair(c, at);
        };
        auto limit = [&] {
            size_t kids = 10;
            if (tr.c < 1e299) eval(tr.H, r2), kids = r2.size();
            return std::min(p_.tmax, std::max(p_.tmin, unit * std::pow((double)std::max<size_t>(1, kids), p_.kpow > 0 ? p_.kpow : 1)));
        };
        int moves = p_.pre;
        for (int part = 0; !good(); part++, moves *= 2) {
            for (size_t i = 0; i < from.size() && !shut && (i < 2 || cpu() - cpu0 < limit()); i++) repair(*from[i].second, moves, false);
            if (shut) break;
            triples();
            if (good()) break;
            // one point of S at a time may stay uncovered
            std::vector<int> pts = nd.S;
            for (size_t i = pts.size(); i > 1; i--) std::swap(pts[i - 1], pts[rng.below((int)i)]);
            for (int s : pts) {
                bool have = false;
                int bi = -1, bv = 1 << 30;
                for (size_t i = 0; i < L.size(); i++) {
                    const Fam& f = L[i];
                    if (f.n == 1 && f.u[s]) have = true;
                    int v = 0;
                    f.u.each([&](int x) { if (x != s) v += B[x] ? p_.wb : 1; });
                    if (v < bv) bv = v, bi = (int)i;
                }
                if (have || bi < 0) continue;
                for (size_t i = 0; i < ids.size(); i++) weight[i] = ids[i] == s ? 0 : B[ids[i]] ? p_.wb : 1;
                m.set_weights(weight);
                repair(std::vector<gls::Centre>(L[bi].c), (part + 1) * p_.tmoves, true);
                triples();
                if (good() || (cpu() - cpu0 > limit() && part)) break;
            }
            for (size_t i = 0; i < ids.size(); i++) weight[i] = B[ids[i]] ? p_.wb : 1;
            m.set_weights(weight);
            if (good() || cpu() - cpu0 > limit()) break;
            if (p_.tdict > 0 && np <= 400) {
                dict_search(A, B, C_, p_.rmin, rng, [&](const std::vector<int>& ball, const Bits& u) {
                    std::vector<gls::Centre> c;
                    for (int i : ball) c.push_back(ball_centre(i));
                    add(c, u);
                    return shut;
                }, [] { return false; });
                triples();
            }
        }
        lsruns_++;
        st.used = 1 + (long)(1e5 * (cpu() - cpu0));
        if (shut) {
            one(whole());
            Bits cov;
            uncovered_all(whole().c, cov), ring_put(whole().c, cov);
            return st;
        }
        for (int i = 0; i < 3 && tr.c < 1e299; i++) {
            Bits cov;
            uncovered_all(tr3_[i], cov), ring_put(tr3_[i], cov);
        }
        auto data3 = [&] { return enc(tr3_[0]) + "+" + enc(tr3_[1]) + "+" + enc(tr3_[2]); };
        if (tr.H.none()) {
            st.kind = 't', st.data = data3();
            return st;
        }
        std::vector<int> r1;
        const auto [c1, at] = best_one(r1);
        if (c1 >= 1e299 && tr.c >= 1e299) {
            st.kind = 'u', st.data = "-", cores_++;
            return st;
        }
        st.orb = orb;
        if (tr.c <= c1) eval(tr.H, st.reps), st.kind = 't', st.data = data3(), st.warm = std::make_shared<std::vector<gls::Centre>>(tr3_[0]);
        else st.reps = r1, st.kind = 'c', st.data = enc(L[at].c), st.warm = std::make_shared<std::vector<gls::Centre>>(L[at].c);
        std::sort(L.begin(), L.end(), [](const Fam& a, const Fam& b) { return a.n < b.n; });
        Covers fam;
        for (size_t i = 0; i < L.size() && (int)i < p_.tfam; i++) {
            Bits cov;
            uncovered_all(L[i].c, cov);
            fam.push_back(std::make_shared<Cover>(Cover{cov, L[i].c}));
        }
        st.fam = std::make_shared<const Covers>(fam);
        return st;
    }

    // Random dives from the root: at every node images, then the iterated search from the best of them; the best cover joins the library. The next point is
    // a random free one, or one of those that the best cover leaves.
    void train(double secs, bool verbose) {
        const double t0 = now();
        std::atomic<long> dives{0}, nodes{0}, news{0};
        std::mutex mu;
        std::vector<double> sum(20, 0), num(20, 0), late_sum(20, 0), late_num(20, 0);
        auto work = [&](int id) {
            gls::Rng rng(p_.seed * 77777 + id * 131 + 5);
            while (now() - t0 < secs) {
                Node nd;
                nd.S = R_.S0, nd.A = R_.A0;
                std::vector<ImageRef> refs;
                dives++;
                for (int depth = 0; depth <= p_.tdeep && now() - t0 < secs; depth++) {
                    Bits A = nd.A, B, compat;
                    if (!rules(nd.S, A, B, compat)) break;
                    std::vector<uint8_t> weight(U_.V, 0);
                    std::vector<int> ids, w;
                    A.each([&](int v) { weight[v] = B[v] ? 12 : 1, ids.push_back(v), w.push_back(weight[v]); });
                    std::vector<ImageRef> r;
                    int low = 1 << 20;
                    std::vector<gls::Centre> best;
                    Bits left;
                    if (lib_->size()) {
                        low = picture(weight, &refs, p_.tnode / 4, rng, r, 48);
                        best = picture_cover(r[0], A, left);
                    }
                    const int seen = low;
                    if (low) {
                        const double c0 = cpu();
                        Polish m(U_.n, U_.V, U_.pt, U_.dist, ids, w, C_, R_.k, open_, D_, U_.amax);
                        m.ext = p_.ext;
                        auto take = [&](const std::vector<gls::Centre>& c, const Bits& u) {
                            const int v = u.count() + 11 * u.count_and(B);
                            if (v < low) low = v, best = c, left = u;
                        };
                        auto offer = [&](const std::vector<int>& ball, const Bits& u) {
                            if (u.count() + 11 * u.count_and(B) < low) {
                                std::vector<gls::Centre> c;
                                for (int i : ball) c.push_back(ball_centre(i));
                                take(c, u);
                            }
                            return low == 0;
                        };
                        const double t = depth ? p_.tnode : 2 * p_.tnode;
                        // half of the nodes are searched from an empty cover: new shapes
                        const std::vector<gls::Centre> from = rng.below(2) || best.empty() ? std::vector<gls::Centre>() : best;
                        const int before = low;
                        if (from.empty()) low = 1 << 20;
                        const std::vector<gls::Centre> b0 = best;
                        const Bits l0 = left;
                        iterate(m, ids, w, from, rng, [&] { return cpu() - c0 > t; }, offer, take, [&] { return low == 0; });
                        if (!best.empty()) {
                            Bits cov;
                            uncovered_all(best, cov);
                            if (lib_->add(best, R_.A0.minus(cov))) news++;
                        }
                        if (from.empty() && before < low) low = before, best = b0, left = l0;
                    }
                    nodes++;
                    {
                        std::lock_guard<std::mutex> l(mu);
                        auto& s = now() - t0 > secs / 2 ? late_sum : sum;
                        auto& n = now() - t0 > secs / 2 ? late_num : num;
                        s[depth] += std::log1p(std::min(seen, 5000)), n[depth]++;
                    }
                    if (!low || best.empty()) break;
                    refs = r;
                    std::vector<int> next;
                    const Bits P = A.minus(B);
                    (rng.below(2) && !left.minus(B).none() ? left.minus(B) : P).each([&](int v) { next.push_back(v); });
                    if (next.empty()) break;
                    const int x = next[rng.below((int)next.size())];
                    nd.S.push_back(x), nd.A = A;
                }
            }
        };
        std::vector<std::thread> th;
        for (int t = 0; t < p_.threads; t++) th.emplace_back(work, t);
        for (auto& t : th) t.join();
        if (verbose) {
            std::printf("  training: %.0f s, %ld dives, %ld nodes, %ld new covers, library %zu; points left by images at depth 0, 1, ... in the first half:", now() - t0, dives.load(), nodes.load(), news.load(), lib_->size());
            for (int d = 0; d < 20; d++) if (num[d]) std::printf(" %.1f", std::expm1(sum[d] / num[d]));
            std::printf("; in the second:");
            for (int d = 0; d < 20; d++) if (late_num[d]) std::printf(" %.1f", std::expm1(late_sum[d] / late_num[d]));
            std::printf("\n");
        }
    }
    // The best images at a node (a, b) are repaired for `secs`; a better cover joins the library and becomes the first image.
    void child_repair(std::vector<ImageRef>& refs, int& low, const Bits& a, const Bits& b, double secs, gls::Rng& rng) {
        const double t0 = cpu();
        std::vector<int> ids, w;
        a.each([&](int v) { ids.push_back(v), w.push_back(b[v] ? 12 : 1); });
        Polish m(U_.n, U_.V, U_.pt, U_.dist, ids, w, C_, R_.k, open_, D_, U_.amax);
        m.ext = p_.ext;
        std::vector<gls::Centre> best;
        int moves = 100;
        while (low && cpu() - t0 < secs) {
            for (size_t i = 0; i < refs.size() && low && cpu() - t0 < secs; i++) {
                Bits l;
                m.set_centres(picture_cover(refs[i], a, l));
                m.run(moves, rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                    int u = 0;
                    for (int p : un) u += w[p];
                    if (u < low) low = u, best = c;
                    return !low || cpu() - t0 >= secs;
                });
            }
            moves *= 2;
        }
        if (best.empty()) return;
        Bits cov;
        uncovered_all(best, cov);
        lib_->add(best, R_.A0.minus(cov));
        if (const auto k = lib_->single(best, R_.A0.minus(cov))) refs.insert(refs.begin(), ImageRef{k, lib_->identity(), low});
    }
    // The subtree of a node with one common store of conditions. Variables: the free points. Conditions: two points at a squared distance > k or an
    // excluded pair are not both in V; a cover that contains B leaves H: V has a point of H. The solver proposes a set Q that satisfies all of them; a
    // cover of B and Q gives a new condition. The node is closed when the conditions contradict each other.
    // Covers found anywhere in the search, common to all threads: the points of a cover, the library cover and the element of the group that give it.
    // They come in parts, one for every call that found some; the oldest parts go.
    // When enough small parts have come they are joined to parts of 512 covers with one more table: which of the 512 contain a point. So all covers of a set are found fast.
    struct Stock {
        static constexpr int TH = 512;
        struct Part {
            std::vector<Bits> cov;
            std::vector<ImageRef> ref;
            std::string path;                                 // the node
            std::vector<uint64_t> rows;                       // 8 words for each point, or empty
            mutable std::vector<std::atomic<uint32_t>> use;   // of every cover: how many proofs were given it, and (in the upper half) how many needed it
            std::vector<uint32_t> begin;                      // the first values of use
            std::vector<char> good;                           // 1: it goes to the common stock, 0: only the nodes below this one see it
            std::vector<uint64_t> id;                         // a hash of the set of points
            size_t add(const Bits& c, const ImageRef& r, bool fine, uint32_t u = 0) {
                cov.push_back(c), ref.push_back(r), good.push_back(fine), begin.push_back(u), id.push_back(mark_of(c));
                return cov.size() - 1;
            }
            void count_use() const {
                if (!use.empty()) return;
                use = std::vector<std::atomic<uint32_t>>(cov.size());
                for (size_t i = 0; i < cov.size(); i++) use[i] = begin[i];
            }
        };
        static uint64_t mark_of(const Bits& b) {
            uint64_t h = 0x9E3779B97F4A7C15ull;
            for (int i = 0; i < Bits::NW; i++) h = (h ^ b.w[i]) * 0xBF58476D1CE4E5B9ull, h ^= h >> 29;
            return h;
        }
        void put(std::shared_ptr<const Part> p, size_t cap) {
            if (p->cov.empty()) return;
            p->count_use();
            std::vector<std::shared_ptr<const Part>> take;
            {
                std::unique_lock<std::shared_mutex> l(mu);
                size += p->cov.size(), fresh += p->cov.size(), small.push_back(std::move(p));
                auto stay = std::make_shared<Part>();  // the oldest parts go, but the covers that some proof needed stay for one more round
                for (size_t round = parts.size() + small.size(); size > cap && round > 1; round--) {
                    auto& from = parts.empty() ? small : parts;
                    const auto q = from.front();
                    if (parts.empty()) fresh -= q->cov.size();
                    size -= q->cov.size(), from.pop_front();
                    for (size_t i = 0; i < q->cov.size(); i++) if (const uint32_t u = q->use[i].load(std::memory_order_relaxed); u >> 16) {
                        stay->add(q->cov[i], q->ref[i], true, (u >> 1) & 0x7fff7fffu);
                        size++;
                    }
                }
                if (const size_t m = stay->cov.size()) stay->count_use(), fresh += m, stayed += (long)m, small.push_back(std::move(stay));
                if (join && !busy && fresh >= 2 * TH) busy = true, take.assign(small.begin(), small.end());
            }
            if (take.empty()) return;
            std::vector<std::shared_ptr<Part>> made;
            for (auto& q : take) for (size_t i = 0; i < q->cov.size(); i++) {
                if (made.empty() || made.back()->cov.size() == TH) made.push_back(std::make_shared<Part>());
                made.back()->add(q->cov[i], q->ref[i], true, q->use[i].load(std::memory_order_relaxed));
            }
            for (auto& q : made) q->count_use();
            for (auto& q : made) if (q->cov.size() == TH) table(*q);
            std::unique_lock<std::shared_mutex> l(mu);
            busy = false;
            size_t gone = 0;  // the first of them may have been dropped in the meantime
            while (gone < take.size() && (small.empty() || take[gone] != small.front())) gone++;
            if (gone) return;
            for (size_t i = 0; i < take.size(); i++) fresh -= small.front()->cov.size(), small.pop_front();
            for (auto& q : made) if (q->rows.size()) parts.push_back(q);
            else small.push_front(q), fresh += q->cov.size();
        }
        std::vector<std::shared_ptr<const Part>> all() const {
            std::shared_lock<std::shared_mutex> l(mu);
            std::vector<std::shared_ptr<const Part>> r(parts.begin(), parts.end());
            r.insert(r.end(), small.begin(), small.end());
            return r;
        }
        static void table(Part& p) {
            p.rows.assign((size_t)Bits::NW * 64 * 8, 0);
            for (int g = 0; g < 8; g++) for (int w = 0; w < Bits::NW; w++) {
                uint64_t m[64];
                for (int i = 0; i < 64; i++) m[i] = p.cov[(size_t)(g * 64 + i)].w[w];
                uint64_t mask = 0x00000000FFFFFFFFull;  // transposition: bit b of m[i] <-> bit i of m[b]
                for (int s = 32; s; s >>= 1, mask ^= mask << s) for (int i = 0; i < 64; i = ((i | s) + 1) & ~s) {
                    const uint64_t t = ((m[i] >> s) ^ m[i | s]) & mask;
                    m[i] ^= t << s, m[i | s] ^= t;
                }
                for (int b = 0; b < 64; b++) p.rows[((size_t)w * 64 + b) * 8 + g] = m[b];
            }
        }
        // the covers of a part with a table that contain all these points: bits of 8 words
        static bool contain(const Part& p, const std::vector<int>& pts, uint64_t out[8]) {
            uint64x2_t a = vdupq_n_u64(~0ull), b = a, c = a, d = a;
            int q = 0;
            for (int v : pts) {
                const uint64_t* y = &p.rows[(size_t)v * 8];
                a = vandq_u64(a, vld1q_u64(y)), b = vandq_u64(b, vld1q_u64(y + 2)), c = vandq_u64(c, vld1q_u64(y + 4)), d = vandq_u64(d, vld1q_u64(y + 6));
                if ((++q & 63) == 0 && vmaxvq_u32(vreinterpretq_u32_u64(vorrq_u64(vorrq_u64(a, b), vorrq_u64(c, d)))) == 0) return false;
            }
            vst1q_u64(out, a), vst1q_u64(out + 2, b), vst1q_u64(out + 4, c), vst1q_u64(out + 6, d);
            return true;
        }
        mutable std::shared_mutex mu;
        std::deque<std::shared_ptr<const Part>> parts, small;
        size_t size = 0, fresh = 0;
        long stayed = 0;
        bool join = true, busy = false;
    };
    Stock stock_;
    // NAME.stock (stockfile=1): the stock at the end of a run, lines "path centres". For a continued run, and for measurements (bench=).
    void save_stock() const {
        const std::string file = dir_ + "/" + R_.name + ".stock";
        {
            std::ofstream f(file + ".tmp");
            for (auto& p : stock_.all()) for (auto& g : p->ref) f << (p->path.empty() ? "/" : p->path) << ' ' << enc(lib_->image(g.k->c, g.g)) << '\n';
        }
        std::rename((file + ".tmp").c_str(), file.c_str());
    }
    void load_stock() {
        std::ifstream f(dir_ + "/" + R_.name + ".stock");
        std::vector<std::pair<std::string, std::vector<std::vector<gls::Centre>>>> parts;
        for (std::string p, c; f >> p >> c;) {
            if (parts.empty() || parts.back().first != p) parts.push_back({p, {}});
            parts.back().second.push_back(dec(c));
        }
        std::vector<std::shared_ptr<Stock::Part>> made(parts.size());
        std::atomic<size_t> next{0};
        std::vector<std::thread> th;
        for (int t = 0; t < p_.threads; t++) th.emplace_back([&] {
            for (size_t i; (i = next++) < parts.size();) {
                made[i] = std::make_shared<Stock::Part>();
                made[i]->path = parts[i].first;
                for (auto& c : parts[i].second) {
                    Bits cov;
                    uncovered_all(c, cov);
                    made[i]->add(cov, plain(*lib_, c), true);
                }
            }
        });
        for (auto& t : th) t.join();
        for (auto& p : made) stock_.put(p, (size_t)p_.stock);
    }
    std::set<std::string> bench_;  // nodes of kind 's' that are closed again, only to measure the time
    std::shared_ptr<Stock::Part>& found_here() const {  // covers of this thread that are not in the stock yet
        static thread_local std::pair<long, std::shared_ptr<Stock::Part>> l{-1, nullptr};
        if (l.first != serial_ || !l.second) l = {serial_, std::make_shared<Stock::Part>()};
        return l.second;
    }
    static ImageRef plain(const CoverLibrary& lib, const std::vector<gls::Centre>& c) {  // a cover by itself
        auto k = std::make_shared<LibCover>();
        k->c = c;
        return {k, lib.identity(), 0};
    }
    // The covers of the records of kind 's' are written to NAME.cov, one in a line, and are named by the number of the line.
    std::map<std::pair<uint64_t, uint64_t>, long> covid_;
    std::FILE* covs_ = nullptr;
    std::mutex covmu_;
    static std::pair<uint64_t, uint64_t> mark(const std::string& s) {
        uint64_t a = 0x9E3779B97F4A7C15ull, b = 0xC2B2AE3D27D4EB4Full;
        for (char c : s) a = (a ^ (uint8_t)c) * 0x100000001B3ull, a ^= a >> 29, b = (b + (uint8_t)c) * 0x9FB21C651E98DF25ull, b ^= b >> 31;
        return {a, b};
    }
    std::string record_of(const std::vector<ImageRef>& use) {
        std::string r;
        std::lock_guard<std::mutex> l(covmu_);
        if (!covs_) {
            const std::string file = dir_ + "/" + R_.name + ".cov";
            std::ifstream f(file);
            for (std::string line; std::getline(f, line);) covid_.emplace(mark(line), (long)covid_.size());
            covs_ = std::fopen(file.c_str(), "a");
            if (!covs_) std::perror(file.c_str()), std::exit(2);
        }
        bool more = false;
        for (auto& u : use) {
            const std::string s = enc(u.k->c);
            const auto [it, fresh] = covid_.emplace(mark(s), (long)covid_.size());
            if (fresh) std::fprintf(covs_, "%s\n", s.c_str()), more = true;
            char id[24];
            std::snprintf(id, sizeof id, "%s%lx:", r.empty() ? "" : ",", it->second);
            r += id;
            for (int i = 0; i < U_.n; i++) r += digits()[2 * u.g.from[i] + (u.g.sign[i] < 0)];
        }
        if (more) std::fflush(covs_);
        return r;
    }

    // The covers of B in the stock that leave at most `limit` of the points P, the best `most` of them in the order of the number of points left.
    struct Hit { int left; const typename Stock::Part* p; int i; };
    struct Hits {
        std::vector<std::shared_ptr<const typename Stock::Part>> parts;  // keeps them alive
        std::vector<Hit> h;
        long seen = 0;
    };
    Hits from_stock(const Node& nd, const Bits& P, const Bits& B, int limit, size_t most) const {
        Hits r;
        r.parts = stock_.all();
        if (!bench_.empty()) for (size_t i = 0; i < r.parts.size(); i++) if (r.parts[i]->path.compare(0, nd.path.size(), nd.path) == 0) r.parts.resize(i);  // as it was then
        std::vector<int> word, pts;  // the words of B, those with the most points first; the points
        for (int i = 0; i < Bits::NW; i++) if (B.w[i]) word.push_back(i);
        std::sort(word.begin(), word.end(), [&](int a, int b) { return __builtin_popcountll(B.w[a]) > __builtin_popcountll(B.w[b]); });
        B.each([&](int v) { pts.push_back(v); });
        std::vector<std::vector<Hit>> by((size_t)std::max(0, limit) + 1);  // by the number of points left
        auto look = [&](const typename Stock::Part* p) {
            if (!p->rows.empty()) {
                uint64_t in[8];
                if (Stock::contain(*p, pts, in)) for (int g = 0; g < 8; g++) for (uint64_t m = in[g]; m; m &= m - 1) {
                    const int i = g * 64 + __builtin_ctzll(m);
                    if (const int u = P.count_minus(p->cov[(size_t)i]); u <= limit) by[(size_t)u].push_back({u, p, i});
                }
            } else for (size_t i = 0; i < p->cov.size(); i++) {
                const Bits& c = p->cov[i];
                bool ok = true;
                for (int q : word) if (B.w[q] & ~c.w[q]) { ok = false; break; }
                if (!ok) continue;
                if (const int u = P.count_minus(c); u <= limit) by[(size_t)u].push_back({u, p, (int)i});
            }
            r.seen += (long)p->cov.size();
        };
        for (auto& p : r.parts) look(p.get());
        for (const Sub* u = nd.sub.get(); u; u = u->up.get()) if (u->found) {
            r.parts.push_back(std::static_pointer_cast<const typename Stock::Part>(u->found)), look(r.parts.back().get());
        }
        if (found_here()->cov.size()) r.parts.push_back(found_here()), look(found_here().get());
        static thread_local std::vector<uint64_t> table;
        size_t all = 0;
        for (auto& b : by) all += b.size();
        size_t cap = 1024;
        while (cap < 2 * std::min(all, most) + 16) cap *= 2;
        table.assign(cap, 0);
        for (auto& b : by) for (auto& q : b) if (r.h.size() < most) {
            const uint64_t id = q.p->id[(size_t)q.i] | 1;
            size_t at = (id >> 20) & (cap - 1);
            while (table[at] && table[at] != id) at = (at + 1) & (cap - 1);
            if (!table[at]) table[at] = id, r.h.push_back(q);
        }
#ifdef CHECKSCAN
        {
            size_t n = 0, m = 0;
            for (auto& p : r.parts) for (auto& c : p->cov) if (B.count_minus(c) == 0 && P.count_minus(c) <= limit) n++;
            for (auto& b : by) m += b.size();
            static std::atomic<long> calls{0}, tabled{0};
            for (auto& p : r.parts) tabled += !p->rows.empty();
            if (n != m) std::printf("SCAN DIFFERS %zu %zu\n", n, m), std::exit(3);
            if (++calls % 1000 == 0) std::printf("scan ok %ld calls, %ld blocks\n", calls.load(), tabled.load());
        }
#endif
        return r;
    }
    // Images of library covers that contain B go to the stock (of this thread), at most `most`, in at most `secs` seconds. The number of them.
    int stock_images(const Bits& A, const Bits& B, const std::vector<ImageRef>* imgs, double secs, size_t most, gls::Rng& rng, std::vector<ImageRef>& refs, std::vector<int>* place = nullptr) const {
        std::vector<uint8_t> weight(U_.V, 0);
        A.each([&](int v) { weight[v] = B[v] ? 60 : 1; });
        picture(weight, imgs, secs, rng, refs, most);
        int n = 0;
        auto& mine = *found_here();
        for (auto& g : refs) {
            Bits u, cov;
            picture_cover(g, A, u);
            if (u.meets(B) || u.count() > p_.clong) continue;
            uncovered_all(lib_->image(g.k->c, g.g), cov);
            const size_t q = mine.add(cov, g, false);
            if (place) place->push_back((int)q);
            n++;
        }
        return n;
    }
    // The good covers of this thread become common. All of them are returned, for the nodes below.
    std::shared_ptr<const typename Stock::Part> stock_mine(const std::string& path) {
        auto& mine = found_here();
        mine->path = path;
        const std::shared_ptr<const typename Stock::Part> all = std::move(mine);
        mine = nullptr;
        if (!bench_.empty()) return all;
        const size_t n = (size_t)std::count(all->good.begin(), all->good.end(), 1);
        if (n == all->cov.size()) {
            stock_.put(all, (size_t)p_.stock);
        } else if (n) {
            auto some = std::make_shared<typename Stock::Part>();
            some->path = path;
            for (size_t i = 0; i < all->cov.size(); i++) if (all->good[i]) some->add(all->cov[i], all->ref[i], true, all->begin[i]);
            stock_.put(some, (size_t)p_.stock);
        }
        return all;
    }

    // A whole subtree without branching. V is a counterexample at the node if B <= V <= A, the points of V are pairwise possible, V contains no
    // configuration of an earlier child, and every cover K leaves a point of V. For a cover K that contains B the last condition is the clause "V has
    // a point of A minus K". The solver looks for V under the clauses known so far; a set that it finds is covered, which gives a new clause, and so on until
    // there is no such V. The first clauses come from the stock, covers of B found at other nodes.
    // The chance that a proof needs a cover: from its own record, and for new ones from that of the covers which leave as many points.
    static constexpr int LB = 128;
    std::atomic<long> given_by_[LB] = {}, needed_by_[LB] = {};
    double chance(const Hit& q) const {
        const int b = std::min(q.left, LB - 1);
        const double prior = (needed_by_[b].load(std::memory_order_relaxed) + 0.5 / (1 + b)) / (given_by_[b].load(std::memory_order_relaxed) + 1.0);
        const uint32_t u = q.p->use.empty() ? 0 : q.p->use[(size_t)q.i].load(std::memory_order_relaxed);
        return ((u >> 16) + p_.cprior * prior) / ((u & 0xffff) + p_.cprior);
    }
    void used_cover(const Hit& q, bool needed) {
        const int b = std::min(q.left, LB - 1);
        (needed ? needed_by_ : given_by_)[b].fetch_add(1, std::memory_order_relaxed);
        if (q.p->use.empty()) return;
        auto& u = q.p->use[(size_t)q.i];
        if (needed) u.fetch_add(1u << 16, std::memory_order_relaxed);
        else if (u.fetch_add(1, std::memory_order_relaxed) % 65536 > 60000) u = (u >> 1) & 0x7fff7fffu;
    }

    struct Learner {
        Solver& s;
        const Bits &A, &B;
        const Bits P;
        gls::Rng& rng;
        LearnStats r;
        std::unique_ptr<cdcl::Solver> sat;  // the variables are the points
        std::deque<Bits> also;              // excluded pairs: the partners of a point, and for every point its place there or null
        std::vector<const uint64_t*> more;
        std::unordered_set<uint64_t> known;
        std::vector<ImageRef> origin, refs, out;  // origin: of the clauses
        std::vector<uint8_t> weight;
        std::vector<int> ids, w;
        double used = 0;                    // seconds

        Learner(Solver& s_, const Node& nd, const Bits& A_, const Bits& B_, const Hits& hits, const std::vector<ImageRef>* imgs, gls::Rng& rng_) : s(s_), A(A_), B(B_), P(A_.minus(B_)), rng(rng_) {
            const double t0 = now();
            const Params& p_ = s.p_;
            r.vars = P.count();
            cdcl::Options o;
            o.phase = p_.cphase, o.glue = p_.cglue, o.keep = p_.ckeep, o.more = 300, o.decay = p_.cdecay, o.restart = p_.crestart, o.deep = true, o.track = 1, o.lazy = true, o.sample = p_.csample;
            sat = std::make_unique<cdcl::Solver>(s.U_.V, o);
            more.assign(s.U_.V, nullptr);
            const double t1 = now();
            std::vector<Bits*> row(s.U_.V, nullptr);
            s.excluded_rows(nd, P, row, also);
            for (int v = 0; v < s.U_.V; v++) if (row[v]) more[v] = row[v]->w;
            sat->set_rows(s.far_k_[0].w, sizeof(Bits) / 8, more.data());
            r.tex = now() - t1;
            r.tpairs = now() - t0;
            if (!hits.h.empty()) r.least = hits.h[0].left;
            r.seen = hits.seen;
            take = hits.h;
            if (p_.cuse > 0 && (int)take.size() > p_.cuse) {  // those with the best chances to be needed
                std::vector<std::pair<float, int>> v(take.size());
                for (size_t i = 0; i < take.size(); i++) v[i] = {-(float)s.chance(take[i]), (int)i};
                std::nth_element(v.begin(), v.begin() + p_.cuse, v.end());
                v.resize((size_t)p_.cuse);
                std::vector<int> z;
                for (auto& q : v) z.push_back(q.second);
                std::sort(z.begin(), z.end());
                if (p_.cspare) {
                    std::vector<char> in(hits.h.size(), 0);
                    for (int i : z) in[(size_t)i] = 1;
                    for (size_t i = 0; i < in.size(); i++) if (!in[i]) spare.push_back(hits.h[i]);
                }
                for (size_t i = 0; i < z.size(); i++) take[i] = hits.h[(size_t)z[i]];
                take.resize(z.size());
            }
            size_t kept = 0;
            for (auto& q : take) if (sat->ok() && clause(P.minus(q.p->cov[q.i]), q.p->ref[q.i], false)) take[kept++] = q;
            take.resize(kept);  // take[i]: the clause i
            r.stocked = r.covers;
            weight.assign(s.U_.V, 0);
            const double share = std::max(0.0, 1 - (double)r.covers / p_.cstart);
            images = imgs;
            if (share > 0) first_images(share);
            r.start = r.covers;
            A.each([&](int v) { ids.push_back(v), w.push_back(1); });
            used = r.secs = now() - t0, r.tpre = used;
        }
        std::vector<Bits> left;      // csa: the points of the clauses
        std::vector<int> own, mine;  // own[i]: the place of the cover of clause i among those of this thread, or -1; mine: those that were made for this node
        std::vector<Hit> take;  // the covers of the stock that are used
        std::vector<Hit> spare;  // the others that were found there; those that a branch of the solver asks for are used later: see lend()
        std::vector<std::pair<int, Hit>> lent;  // the number of the clause, the cover
        // Covers of Q among the spare ones, those first that leave the fewest of the points compatible with Q. true: some were found
        bool lend(const Bits& Q, const Bits& near, bool must) {
            if (spare.empty()) return false;
            std::vector<std::pair<int, int>> v;
            for (size_t i = 0; i < spare.size(); i++) {
                const Bits& cov = spare[i].p->cov[(size_t)spare[i].i];
                bool ok = true;
                for (int j = 0; j < Bits::NW && ok; j++) ok = !(Q.w[j] & ~cov.w[j]);
                if (ok) v.push_back({8 * near.count_minus(cov) + spare[i].left, (int)i});
            }
            const size_t few = std::min<size_t>(v.size(), (size_t)(must ? s.p_.cspare : 1));
            std::partial_sort(v.begin(), v.begin() + (long)few, v.end());
            std::vector<int> gone;
            int news = 0;
            for (size_t j = 0; j < few; j++) {
                const Hit q = spare[(size_t)v[j].second];
                gone.push_back(v[j].second);
                if (!clause(P.minus(q.p->cov[(size_t)q.i]), q.p->ref[(size_t)q.i], false)) continue;
                lent.push_back({(int)origin.size() - 1, q}), news++;
            }
            std::sort(gone.rbegin(), gone.rend());
            for (int i : gone) spare[(size_t)i] = spare.back(), spare.pop_back();
            r.lent += news;
            return news > 0;
        }
        const std::vector<ImageRef>* images = nullptr;
        bool imaged = false;
        void first_images(double share) {
            const Params& p_ = s.p_;
            imaged = true;
            std::vector<int> place;
            s.stock_images(A, B, images, std::max(p_.cimg, share * p_.cpre), (size_t)(20 + share * p_.cstart), rng, refs, &place);
            size_t k = 0;
            for (auto& g : refs) {
                Bits u;
                s.picture_cover(g, A, u);
                if (u.meets(B) || u.count() > p_.clong) continue;
                const int at = place[k++];
                if (clause(u, g, false)) own.resize(origin.size(), -1), own.back() = at;
            }
        }
        bool clause(const Bits& H, const ImageRef& g, bool fresh) {
            if (!known.insert(s.hash_bits(H)).second) return false;
            std::vector<int> c;
            H.each([&](int v) { c.push_back(2 * v); });
            r.covers++, r.sumh += (double)c.size();
            origin.push_back(g);
            if (s.p_.csa > 0) left.push_back(H);
            sat->add(c);
            if (fresh) {
                Bits cov;
                s.uncovered_all(s.lib_->image(g.k->c, g.g), cov);
                own.resize(origin.size(), -1), own.back() = (int)s.found_here()->add(cov, g, false);
                mine.push_back(own.back());
            }
            return true;
        }
        // New conditions from covers of B and Q that leave few of the points compatible with Q. true: some were found; with must: Q itself is covered
        // Covers that leave few of the points that are open in the usual branches of the solver (cdcl::Solver::open), by annealing with csa moves.
        void improve_open() {
            const Params& p_ = s.p_;
            if (!sat->samples || !s.types_) return;
            const double t = now();
            const double f = 1.0 / (double)sat->samples;
            std::vector<uint16_t> w(s.U_.V, 0);
            P.each([&](int v) { w[v] = (uint16_t)(p_.cflat + 256 * std::min(1.0, f * sat->open[(size_t)v])); });
            std::vector<std::pair<long, int>> v;
            for (size_t i = 0; i < left.size(); i++) {
                long q = 0;
                left[i].each([&](int x) { q += w[x]; });
                v.push_back({q, (int)i});
            }
            const size_t few = std::min<size_t>(v.size(), 16);
            if (!few) return;
            std::partial_sort(v.begin(), v.begin() + (long)few, v.end());
            std::vector<int> pts;
            std::vector<uint16_t> wt;
            A.each([&](int x) { pts.push_back(x), wt.push_back(B[x] ? 60000 : w[x]); });
            Anneal a(s.U_, *s.types_, s.C_, pts, wt);
            const ImageRef& g = origin[(size_t)v[rng.below((uint32_t)few)].second];
            a.start(s.lib_->image(g.k->c, g.g));
            const double unit = std::max(8.0, (double)v[0].first / 12);
            std::vector<std::pair<long, std::vector<std::vector<int>>>> good;
            size_t at = 0;
            a.run(p_.csa, 3 * unit, 0.3 * unit, rng, [&](long c, const std::vector<std::vector<int>>& x, bool) {
                if (c >= 60000) return false;
                if (good.size() < 24) good.push_back({c, x});
                else good[at] = {c, x}, at = (at + 1) % good.size();
                return c == 0;
            });
            std::sort(good.begin(), good.end(), [](auto& p, auto& q) { return p.first < q.first; });
            int news = 0;
            for (auto& [c, x] : good) {
                if (news >= p_.cbatch) break;
                const auto e = a.centres(x);
                Bits cov;
                s.uncovered_all(e, cov);
                if (B.count_minus(cov)) continue;
                if (clause(P.minus(cov), plain(*s.lib_, e), true)) news++, r.polished++;
            }
            r.opened++, r.obefore += (double)v[0].first, r.oafter += good.empty() ? (double)v[0].first : (double)good[0].first;
            // older samples count less
            for (auto& q : sat->open) q >>= 1;
            sat->samples >>= 1;
            r.tpol += now() - t;
        }
        // The same by annealing (option csa: the number of moves): from the best covers among the clauses.
        bool improve_sa(const Bits& Q, bool must) {
            const Params& p_ = s.p_;
            const double t = now();
            Bits near = P.minus(Q);
            Q.each([&](int v) {
                near = near.minus(s.far_k_[v]);
                if (more[v]) for (int i = 0; i < Bits::NW; i++) near.w[i] &= ~more[v][i];
            });
            const Bits need = Q | B;
            // the start: a cover that leaves the fewest points of Q, then of `near`
            std::vector<std::pair<int, int>> v;
            for (size_t i = 0; i < left.size(); i++) v.push_back({1000 * left[i].count_and(Q) + 8 * left[i].count_and(near) + left[i].count(), (int)i});
            const size_t few = std::min<size_t>(v.size(), 4);
            if (!few) return improve_old(Q, must);
            std::partial_sort(v.begin(), v.begin() + (long)few, v.end());
            std::vector<int> pts;
            std::vector<uint16_t> wt;
            A.each([&](int x) { pts.push_back(x), wt.push_back(need[x] ? 60000 : near[x] ? 32 : 4); });
            Anneal a(s.U_, *s.types_, s.C_, pts, wt);
            int news = 0;
            for (int round = 0; round < (must ? 12 : 1) && !news; round++) {
                const ImageRef& g = origin[(size_t)v[(size_t)round % few].second];
                a.start(s.lib_->image(g.k->c, g.g));
                std::vector<std::pair<long, std::vector<std::vector<int>>>> good;
                if (a.cost() < 60000 && !must) good.push_back({a.cost(), a.now_at()});
                size_t at = 0;
                a.run((long)p_.csa << (round >> 1), 3 * 32, 0.3 * 32, rng, [&](long c, const std::vector<std::vector<int>>& x, bool) {
                    if (c >= 60000) return false;
                    if (good.size() < 24) good.push_back({c, x});
                    else good[at] = {c, x}, at = (at + 1) % good.size();
                    return c == 0;
                });
                std::sort(good.begin(), good.end(), [](auto& p, auto& q) { return p.first < q.first; });
                for (auto& [c, x] : good) {
                    if (news >= p_.cbatch) break;
                    const auto e = a.centres(x);
                    Bits cov;
                    s.uncovered_all(e, cov);
                    const Bits H = P.minus(cov);
                    if (B.count_minus(cov) || H.meets(Q)) continue;
                    if (clause(H, plain(*s.lib_, e), true)) {
                        if (!news) s.lib_->add(e, s.R_.A0.minus(cov));
                        news++, r.polished++;
                    }
                }
            }
            r.tpol += now() - t;
            return news > 0;
        }
        bool improve(const Bits& Q, bool must) {
            if (!spare.empty()) {
                const double t = now();
                Bits near = P.minus(Q);
                Q.each([&](int v) {
                    near = near.minus(s.far_k_[v]);
                    if (more[v]) for (int i = 0; i < Bits::NW; i++) near.w[i] &= ~more[v][i];
                });
                const bool ok = lend(Q, near, must);
                r.tlend += now() - t;
                if (ok) return true;
            }
            return search(Q, must);
        }
        bool search(const Bits& Q, bool must) { return s.p_.csa > 0 && s.types_ && !s.p_.csample ? improve_sa(Q, must) || (must && improve_old(Q, must)) : improve_old(Q, must); }
        bool improve_old(const Bits& Q, bool must) {
            const Params& p_ = s.p_;
            Bits near = P.minus(Q);
            Q.each([&](int v) {
                near = near.minus(s.far_k_[v]);
                if (more[v]) for (int i = 0; i < Bits::NW; i++) near.w[i] &= ~more[v][i];
            });
            double t = now();
            if (!imaged) first_images(0);
            std::fill(weight.begin(), weight.end(), 0);
            const Bits need = Q | B;
            A.each([&](int v) { weight[v] = need[v] ? 100 : near[v] ? 8 : 1; });
            s.picture(weight, &refs, p_.cimg, rng, out, 24);
            int news = 0;
            std::vector<gls::Centre> from;
            for (auto& g : out) {
                Bits u;
                const auto c = s.picture_cover(g, A, u);
                if (from.empty()) from = c;
                if (u.meets(need)) continue;
                if (news < p_.cbatch && clause(u, g, true)) news++;
                refs.push_back(g);
            }
            while (refs.size() > 400) refs[rng.below((int)refs.size())] = refs.back(), refs.pop_back();
            r.timg += now() - t, t = now();
            // repairs of the best image: they make the condition shorter or cover Q at last
            for (size_t i = 0; i < ids.size(); i++) w[i] = weight[ids[i]];
            Polish m(s.U_.n, s.U_.V, s.U_.pt, s.U_.dist, ids, w, s.C_, s.R_.k, s.open_, s.D_, s.U_.amax);
            m.ext = p_.ext;
            int low = 1 << 30;
            Bits lu;
            std::vector<gls::Centre> lc;
            for (double lim = p_.cpol; ; lim *= 4) {
                const double c0 = cpu();
                do {
                    if (from.empty()) break;
                    m.set_centres(lc.empty() ? from : lc);
                    m.run(60, rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                        int sum = 0;
                        for (int p : un) sum += w[p];
                        if (sum < low) {
                            low = sum, lc = c, lu = Bits();
                            for (int p : un) lu.set(ids[p]);
                        }
                        return low == 0;
                    });
                } while (cpu() - c0 < lim && low);
                if ((low < (1 << 30) && !lu.meets(need)) || news || !must || lim > 1) break;
            }
            if (low < (1 << 30) && !lu.meets(need)) {
                Bits cov;
                s.uncovered_all(lc, cov);
                s.lib_->add(lc, s.R_.A0.minus(cov));
                const ImageRef g{s.lib_->single(lc, s.R_.A0.minus(cov)), s.lib_->identity(), 0};
                refs.push_back(g);
                if (clause(lu, g, true)) news++, r.polished++;
            }
            r.tpol += now() - t;
            return news > 0;
        }
        // Goes on until the node is closed (r.status = 1), a set without a cover is found (0) or `until` seconds are used in all (-1), the preparation not counted.
        int run(double until) {
            const Params& p_ = s.p_;
            const double t0 = now() - used;
            until += r.tpre;
            while (r.status < 0 && now() - t0 < until) {
                const double t = now();
                const int a = sat->solve(p_.climit);
                r.tsat += now() - t;
                if (a == 0) { r.status = 1; break; }
                Bits Q;
                if (a < 0) {  // the solver works hard: better covers for the first points of its branch
                    r.paths++;
                    while (p_.csample && sat->samples > 100 && r.timg + r.tpol < p_.cbal * r.tsat) improve_open();
                    while (!p_.csample && !sat->path.empty() && r.timg + r.tpol < p_.cbal * r.tsat) {
                        Q = Bits();
                        const int j = 1 + rng.below((int)std::min<size_t>(sat->path.size(), 12));
                        for (int i = 0; i < j; i++) Q.set(sat->path[i]);
                        improve(Q, false);
                    }
                    continue;
                }
                for (int v = 0; v < s.U_.V; v++) if (sat->model[v]) Q.set(v);
                r.models++, r.sumq += Q.count();
                if (!improve(Q, true)) r.status = 0;  // no cover of Q
            }
            r.conflicts = sat->conflicts, r.secs = used = now() - t0;
            return r.status;
        }
        void record() {
            std::vector<ImageRef> use;
            for (auto& q : take) s.used_cover(q, false);
            for (auto& q : lent) s.used_cover(q.second, false);
            for (int i : sat->needed()) {
                use.push_back(origin[(size_t)i]);
                if (i < (int)take.size()) s.used_cover(take[(size_t)i], true);
                else if (const auto it = std::lower_bound(lent.begin(), lent.end(), i, [](auto& p, int x) { return p.first < x; }); it != lent.end() && it->first == i) s.used_cover(it->second, true);
                else if (i < (int)own.size() && own[(size_t)i] >= 0) s.found_here()->good[(size_t)own[(size_t)i]] = 1, s.found_here()->begin[(size_t)own[(size_t)i]] = 1u << 16 | 1;
            }
            r.needed = (long)use.size(), r.record = s.record_of(use);
        }
    };
    LearnStats learn_close(const Node& nd, double maxsec, gls::Rng& rng) {
        Bits A = nd.A, B, compat;
        LearnStats r;
        if (!rules(nd.S, A, B, compat)) return r.status = 1, r;
        return learn_close(nd, A, B, nd.imgs.get(), maxsec, rng);
    }
    LearnStats learn_close(const Node& nd, const Bits& A, const Bits& B, const std::vector<ImageRef>* imgs, double maxsec, gls::Rng& rng) {
        load_types();
        const double t0 = now();
        const Hits hits = from_stock(nd, A.minus(B), B, p_.clong, (size_t)p_.cstock);
        const double t1 = now();
        Learner l(*this, nd, A, B, hits, imgs, rng);
        if (l.run(maxsec) == 1) l.record();
        l.r.tstock = t1 - t0, l.r.secs = now() - t0;
        if (!p_.cnf.empty()) {  // experiments: the formula in a file, for bench_cdcl
            std::ofstream f(p_.cnf + "/" + nd.path + ".cnf");
            std::vector<int> id, at(U_.V, -1);
            l.P.each([&](int v) { at[v] = (int)id.size(), id.push_back(v); });
            f << id.size() << ' ' << l.origin.size() << '\n';
            for (int i = 0; i < (int)id.size(); i++) {
                Bits no = far_k_[id[i]] & l.P;
                if (const uint64_t* m = l.more[id[i]]) for (int q = 0; q < Bits::NW; q++) no.w[q] |= m[q];
                no.each([&](int v) { if (at[v] > i) f << at[v] << ' '; });
                f << "-1\n";
            }
            for (auto& g : l.origin) { Bits u; uncovered_all(lib_->image(g.k->c, g.g), u); A.minus(u).each([&](int v) { f << at[v] << ' '; }); f << "-1\n"; }
        }
        stock_mine(nd.path);
        return l.r;
    }

    // Costs (seconds) of the subtrees of children, by the depth and by the number of points that the best cover known to the parent left of the child:
    // bins 0, 1, ..., 8, then three for every doubling.
    static constexpr int EB = 40;
    static int ebin(int e) { return e <= 8 ? std::max(e, 0) : std::min(EB - 1, 9 + (int)(3 * std::log2(e * (1 / 9.0)))); }
    static double emid(int b) { return b <= 8 ? b : 9 * std::exp2((b - 8.5) * (1 / 3.0)); }
    double law(double e) const { return p_.ebase * std::pow(1 + e, p_.epow); }  // the first guess
    double ecs_[KD][EB] = {}, ecn_[KD][EB] = {};
    void add_est_cost(int depth, int est, double secs) {
        if (est < 0) return;
        std::lock_guard<std::mutex> l(kcmu_);
        const int d = std::min(depth, KD - 1), b = ebin(est);
        if (ecn_[d][b] > 200) ecs_[d][b] *= 0.5, ecn_[d][b] *= 0.5;
        ecs_[d][b] += secs, ecn_[d][b] += 1;
    }
    struct Prices {
        double c[EB], m[EB];
        double power;
        double operator()(int e) const {
            if (e < 0) return 1e-4;  // closed by the rules
            const int b = ebin(e);
            return b <= 8 ? c[b] : c[b] * std::pow((1.0 + e) / (1 + m[b]), power);
        }
    };
    Prices prices(int depth) {  // increasing in the number of points
        Prices r;
        r.power = p_.epow;
        const int d = std::min(depth, KD - 1);
        std::lock_guard<std::mutex> l(kcmu_);
        double seen = 3 * law(5), guess = seen;  // the law is scaled to what was observed at this depth and the next ones
        for (int e : {0, 1, -1}) if (const int q = d + e; q >= 0 && q < KD) for (int b = 0; b < EB; b++) {
            const double f = e ? 0.2 : 1;
            seen += f * ecs_[q][b], guess += f * ecn_[q][b] * law(emid(b));
        }
        const double scale = std::clamp(seen / guess, 0.01, 100.0);
        for (int b = 0; b < EB; b++) {
            double s = 3 * scale * law(emid(b)), n = 3;
            for (int e : {0, 1, -1}) if (const int q = d + e; q >= 0 && q < KD) {
                const double f = e ? 0.1 : 1;
                s += f * ecs_[q][b], n += f * ecn_[q][b];
            }
            r.c[b] = std::max(b ? r.c[b - 1] : 0.0, s / n), r.m[b] = emid(b);
        }
        return r;
    }

    // Annealing (anneal.h) on `hands` threads. weight: of the points of A; those of B must be covered. from: covers to begin with, one for each thread, empty: a random one. unit: the weight of a
    // usual point. The covers of B among the good states go to the stock of this thread; the numbers of the best ones there are returned.
    std::shared_ptr<const BallTypes> types_;
    void load_types() {
        if (types_ || p_.ashare <= 0) return;
        std::lock_guard<std::mutex> l(kcmu_);
        if (types_) return;
        std::string f[2] = {p_.dict2, p_.dict};
        for (auto& file : f) if (const size_t q = file.find("%k"); q != std::string::npos) file.replace(q, 2, std::to_string(R_.k));
        types_ = BallTypes::get(U_, f[0], f[1], R_.k, open_, D_);
    }
    struct Good { long cost; std::vector<gls::Centre> c; Bits cov; };
    std::vector<Good> anneal_run(const Bits& A, const Bits& B, const std::vector<uint16_t>& weight, const std::vector<gls::Centre>& from, long moves, double unit, uint64_t seed, int keep) {
        std::vector<int> ids;
        std::vector<uint16_t> w;
        A.each([&](int v) { ids.push_back(v), w.push_back(B[v] ? 60000 : weight[v]); });
        gls::Rng r(seed);
        Anneal a(U_, *types_, C_, ids, w);
        if (!from.empty()) a.start(from);
        else a.random_start(r);
        std::vector<std::pair<long, std::vector<std::vector<int>>>> s;
        size_t at = 0;
        a.run(moves, (from.empty() ? 8 : 3) * unit, 0.4 * unit, r, [&](long c, const std::vector<std::vector<int>>& x, bool best) {
            if (c >= 60000) return false;
            if (s.size() < 150) s.push_back({c, x});
            else if (best || c < s[at].first) s[at] = {c, x}, at = (at + 1) % s.size();
            else at = (at + 1) % s.size();
            return c == 0;
        });
        sa_moves_ += a.moves;
        std::sort(s.begin(), s.end(), [](auto& p, auto& q) { return p.first < q.first; });
        std::unordered_set<uint64_t> known;
        std::vector<Good> good;
        for (auto& [c, x] : s) {
            if ((int)good.size() >= keep) break;
            Good g{c, a.centres(x), Bits()};
            uncovered_all(g.c, g.cov);
            if (B.count_minus(g.cov) == 0 && known.insert(hash_bits(A.minus(g.cov))).second) good.push_back(std::move(g));
        }
        if (!good.empty()) lib_->add(good[0].c, R_.A0.minus(good[0].cov)), types_->used(s[0].second);
        return good;
    }
    std::vector<int> anneal(const Bits& A, const Bits& B, const std::vector<uint16_t>& weight, const std::vector<std::vector<gls::Centre>>& from, int hands, long moves, double unit, gls::Rng& rng) {
        std::vector<std::vector<Good>> good((size_t)hands);
        std::vector<uint64_t> seed;
        for (int i = 0; i < hands; i++) seed.push_back(rng.next());
        auto work = [&](int i) { good[(size_t)i] = anneal_run(A, B, weight, i < (int)from.size() ? from[(size_t)i] : std::vector<gls::Centre>(), moves, unit, seed[(size_t)i], p_.akeep); };
        std::vector<std::thread> th;
        for (int i = 1; i < hands; i++) th.emplace_back(work, i);
        work(0);
        for (auto& t : th) t.join();
        auto& mine = *found_here();
        std::vector<std::pair<long, int>> top;
        for (auto& v : good) for (auto& g : v) top.push_back({g.cost, (int)mine.add(g.cov, plain(*lib_, g.c), true)});
        std::sort(top.begin(), top.end());
        std::vector<int> r;
        for (auto& t : top) if (r.size() < 60) r.push_back(t.second);
        return r;
    }
    // Annealing for the children of a node: jobs[i] = the admissible set of a child, its known points, a cover to begin with (or empty). The best covers go to the stock of this thread; for every child the
    // images for greedy_children() are returned.
    struct Job { int x; Bits a, b; std::vector<gls::Centre> from; };
    typedef std::unordered_map<int, std::vector<ImageRef>> Given;
    Given anneal_children(const std::vector<Job>& jobs, int hands, long moves, gls::Rng& rng) {
        std::vector<std::vector<Good>> good(jobs.size());
        std::atomic<size_t> next{0};
        const uint64_t seed = rng.next();
        const std::vector<uint16_t> flat(U_.V, 16);
        auto work = [&] { for (size_t i; (i = next++) < jobs.size();) good[i] = anneal_run(jobs[i].a, jobs[i].b, flat, jobs[i].from, moves, 16, seed + 977 * i, 8); };
        std::vector<std::thread> th;
        for (int i = 1; i < hands; i++) th.emplace_back(work);
        work();
        for (auto& t : th) t.join();
        Given r;
        auto& mine = *found_here();
        for (size_t i = 0; i < jobs.size(); i++) for (size_t q = 0; q < good[i].size(); q++) {
            const Good& g = good[i][q];
            mine.add(g.cov, plain(*lib_, g.c), true);
            if (q < 4) r[jobs[i].x].push_back({lib_->single(g.c, R_.A0.minus(g.cov)), lib_->identity(), (int)(g.cost >> 4)});
        }
        return r;
    }

    // The next step at a node by the stock: a cover that leaves nothing, the solver, or children. As children serve the points that a cover leaves, or the
    // points of which V must have one by the rules (partners of a point of B, maximality), whatever is the cheapest. The price of a point x is the
    // expected cost of the child: it depends on the number of points that the best cover of the child leaves. If the children are expensive, better covers are
    // looked for by annealing, for a part of the price, with the prices as weights. Returns false if there is no cover of B.
    bool expand_stock(const Node& nd, const Bits& A, const Bits& B, const Bits& compat, gls::Rng& rng, Step& st) {
        const double c0 = now();
        const int d = depth_of(nd), kd = std::min(d, KD - 1);
        const Bits P = A.minus(B);
        const int np = P.count();
        load_types();
        std::vector<ImageRef> refs;
        std::vector<std::shared_ptr<const typename Stock::Part>> alive;  // the pool below refers to these
        auto collect = [&] {
            Hits h = from_stock(nd, P, B, p_.clong, (size_t)p_.cstock);
            if (h.h.size() < 20) h = from_stock(nd, P, B, np, (size_t)p_.cstock);
            alive.insert(alive.end(), h.parts.begin(), h.parts.end());
            return h;
        };
        if (nd.warm && !nd.warm->empty()) {
            Bits cov;
            uncovered_all(*nd.warm, cov);
            if (B.count_minus(cov) == 0) found_here()->add(cov, plain(*lib_, *nd.warm), false);
        }
        Hits hits = collect();
        const double tscan = now() - c0;
        if ((int)hits.h.size() < p_.shits && lib_->size() && d) {
            stock_images(A, B, nd.imgs.get(), p_.sfill * (1 - (double)hits.h.size() / p_.shits), 2000, rng, refs);
            hits = collect();
        }
        std::vector<uint16_t> weight(U_.V, 0);
        if (hits.h.empty() && types_) {
            P.each([&](int v) { weight[v] = 16; });
            for (int q = 0; q < 5 && hits.h.empty(); q++) anneal(A, B, weight, {}, 1 + std::min(p_.threads - 1, waiting_.load()), 100000l << q, 16, rng), hits = collect();
        }
        if (hits.h.empty()) return false;
        auto centres = [&](const Hit& q) { return lib_->image(q.p->ref[q.i].k->c, q.p->ref[q.i].g); };
        auto spent = [&] { return 1 + (long)(1e5 * (now() - c0)); };
        auto covered = [&] {
            if (hits.h[0].left) return false;
            st.kind = 'c', st.data = enc(centres(hits.h[0])), st.used = spent(), st.left = 0;
            sclosed_++;
            stock_mine(nd.path);
            return true;
        };
        if (covered()) return true;
        // the solver, at first for a short time
        std::unique_ptr<Learner> solver;
        auto closed = [&](double until) {
            if (!solver) solver = std::make_unique<Learner>(*this, nd, A, B, hits, nd.imgs.get(), rng), solver->r.tstock = tscan;
            if (solver->run(until) != 1) return false;
            solver->record();
            st.kind = 's', st.data = solver->r.record, st.used = spent();
            return true;
        };
        auto book = [&](int least, bool won) {
            std::lock_guard<std::mutex> l(kcmu_);
            const int kb = std::min(least, KB - 1);
            ktry_[kd][kb]++, kwon_[kd][kb] += won;
            if (ktry_[kd][kb] > 100) ktry_[kd][kb] *= 0.5, kwon_[kd][kb] *= 0.5;
            ktried_++, ktime_ += solver->r.secs, kall_.add(solver->r);
            if (won) kdone_++, kdtime_ += solver->r.secs;
            (won ? kdep_ : kfail_)[kd]++;
        };
        auto attempt = [&] {
            const int least = hits.h[0].left;
            if (least > p_.kleft) return false;
            std::lock_guard<std::mutex> l(kcmu_);
            const int kb = std::min(least, KB - 1);
            return kwon_[kd][kb] + 1 >= p_.khope * (ktry_[kd][kb] + 2) || rng.below(30) == 0;
        };
        const int least = st.left = hits.h[0].left;
        bool on = attempt();
        if (on && closed(p_.kfirst)) {
            book(least, true), stock_mine(nd.path);
            return true;
        }
        // the prices
        const double c1 = now();
        const Prices price = prices(d + 1);
        const std::vector<int> orb = orbits(nd, P);
        struct Class { int est = -2, who = -1; size_t upto = 0; bool exact = false, dead = false; Bits a, b; };  // est: points left by the best cover of the child; -2: not known, -1: closed by the rules
        std::deque<Class> made;
        std::vector<Class*> cls(U_.V, nullptr);
        struct Cover { const typename Stock::Part* p; int i; };
        std::vector<Cover> pool;  // the covers that are used for the prices, in the order of their arrival
        for (size_t i = 0; i < hits.h.size() && i < (size_t)p_.slook; i++) pool.push_back({hits.h[i].p, hits.h[i].i});
        bool exact = false;
        auto estimate = [&](int x) {
            if (!cls[x]) made.emplace_back(), cls[x] = &made.back();
            Class& c = *cls[x];
            if (c.est == -2 || c.exact != exact) {
                c.est = np, c.upto = 0, c.exact = exact, c.dead = false;
                if (exact) {
                    std::vector<int> T = nd.S;
                    T.push_back(x);
                    Bits q;
                    c.a = A;
                    c.dead = !rules(T, c.a, c.b, q);
                } else {
                    c.a = A.minus(far_k_[x]), c.b = B, c.b.set(x);
                }
            }
            if (c.dead) return -1;
            for (; c.upto < pool.size() && c.est; c.upto++) {
                const Bits& k = pool[c.upto].p->cov[pool[c.upto].i];
                if (k[x] && c.b.count_minus(k) == 0) if (const int u = c.a.count_minus(k); u < c.est) c.est = u, c.who = (int)c.upto;
            }
            return c.est;
        };
        struct Set { double c = 0; std::vector<int> reps, est; char kind = 'c'; int j = 0; Bits H; };  // j: number in the pool, or the point of the rule
        std::vector<Set> sets;
        std::vector<char> seen(U_.V, 0);
        auto offer = [&](const Bits& H, char kind, int j) {
            Set s;
            s.kind = kind, s.j = j;
            const double bound = sets.size() < 4 ? 1e300 : sets.back().c;
            H.each([&](int v) {
                const int x = orb[v];
                if (seen[x] || s.c >= bound) return;
                seen[x] = 1, s.reps.push_back(x), s.c += price(estimate(x));
            });
            for (int x : s.reps) seen[x] = 0;
            if (s.c >= bound) return;
            s.H = H;
            sets.push_back(std::move(s));
            std::sort(sets.begin(), sets.end(), [](const Set& a, const Set& b) { return a.c < b.c; });
            if (sets.size() > 4) sets.pop_back();
        };
        std::vector<std::pair<int, std::pair<char, int>>> rule;
        B.each([&](int v) { if (!far_m_[v].meets(B)) rule.push_back({far_m_[v].count_and(P), {'e', v}}); });
        if (!R_.nomax) compat.minus(A).each([&](int x) { rule.push_back({far_k_[x].count_and(P), {'m', x}}); });
        std::sort(rule.begin(), rule.end());
        while (!rule.empty() && (rule.size() > 40 || rule.back().first > std::max(16, 2 * least))) rule.pop_back();
        std::vector<int> cand;  // covers of the pool whose points may become the children
        for (int i = 0; i < p_.scand && i < (int)pool.size(); i++) cand.push_back(i);
        auto choose = [&] {
            sets.clear();
            for (auto& [size, what] : rule) offer((what.first == 'e' ? far_m_ : far_k_)[what.second] & P, what.first, what.second);
            for (int i : cand) offer(P.minus(pool[(size_t)i].p->cov[pool[(size_t)i].i]), 'c', i);
        };
        choose();
        // better covers by annealing
        double tsa = 0;
        if (types_ && p_.ashare > 0 && p_.ashare * sets[0].c >= p_.amin) {
            const double t0 = now();
            const int hands = std::min(p_.threads, 1 + waiting_.load());
            exact = sets[0].c > p_.aexact;
            if (exact) choose();
            double first = sets[0].c, before = sets[0].c;
            int idle = 0;
            size_t had = found_here()->cov.size();
            long used = 0;
            for (int round = 0; idle < 3; round++) {
                const double left = std::min(p_.amax, p_.ashare * sets[0].c * hands) - (now() - t0);
                if (left < 0.5 * p_.amin) break;
                const Set& s = sets[0];
                std::vector<int> cnt(U_.V, 0);
                s.H.each([&](int v) { cnt[orb[v]]++; });
                const double mean = s.c / std::max(1, s.H.count());
                const bool flat = round == 0 && exact, all = sets[0].c > 10 * p_.aexact;
                const double usual = s.c / std::max<size_t>(1, s.reps.size());  // for the points of which nothing is known
                P.each([&](int v) {
                    const int x = orb[v];
                    const double pr = flat ? 16 : 16 * (cls[x] || all ? price(estimate(x)) : usual) / (mean * std::max(1, cnt[x]));
                    weight[v] = (uint16_t)std::clamp(pr, 1.0, 1600.0);
                });
                std::vector<std::vector<gls::Centre>> from((size_t)hands);
                for (int i = 0; i < hands && !flat; i++) if ((i + round) % 2 == 0) {
                    const Set& q = sets[(size_t)(i >> 1) % sets.size()];
                    if (q.kind == 'c') from[(size_t)i] = lib_->image(pool[(size_t)q.j].p->ref[pool[(size_t)q.j].i].k->c, pool[(size_t)q.j].p->ref[pool[(size_t)q.j].i].g);
                }
                // a move takes about 0.4 ns for a point
                const long moves = std::clamp((long)(0.7 * left * 2.5e9 / A.count()), 10000l, exact ? 300000l : 100000l);
                const std::vector<int> good = anneal(A, B, weight, from, hands, moves, 16, rng);
                used += moves * hands;
                const auto* mine = found_here().get();
                const size_t base = pool.size();
                (void)base;
                std::vector<int> at(mine->cov.size() - had, -1);
                for (int i : good) at[(size_t)i - had] = (int)pool.size(), cand.push_back((int)pool.size()), pool.push_back({mine, i});
                had = mine->cov.size();
                choose();
                idle = sets[0].c < 0.98 * before ? 0 : idle + 1;
                before = std::min(before, sets[0].c);
            }
            hits = collect();
            if (covered()) return true;
            tsa = now() - t0;
            {
                std::lock_guard<std::mutex> l(kcmu_);
                sa_nodes_++, sa_time_ += tsa, sa_before_ += first, sa_after_ += sets[0].c;
            }
            if (d <= 2 && p_.nodelog) {
                std::lock_guard<std::mutex> l(omu_);
                std::printf("ANNEAL %s |P|=%d: %.2f s on %d threads, %ld moves; price %.1f -> %.1f s, %zu children, points left %d -> %d\n", nd.path.empty() ? "/" : nd.path.c_str(), np, tsa, hands, used, first, sets[0].c, sets[0].reps.size(), least, hits.h[0].left);
            }
            if (on) book(least, false);
            solver.reset();
            st.left = hits.h[0].left;
            on = attempt();
        }
        for (auto& s : sets) {  // in the order of the prices; the orbits of the earlier children are not in V
            std::stable_sort(s.reps.begin(), s.reps.end(), [&](int x, int y) { return cls[x]->est < cls[y]->est; });
            Bits Q = P;
            s.c = 0;
            for (int x : s.reps) {
                Class& c = *cls[x];
                int low = c.est;
                if (!c.dead && low > 0) {
                    const Bits a = (Q | c.b) & c.a;
                    for (auto& k : pool) if (const Bits& g = k.p->cov[k.i]; g[x] && c.b.count_minus(g) == 0) low = std::min(low, a.count_minus(g));
                }
                s.est.push_back(c.dead ? -1 : low);
                s.c += price(s.est.back());
                Q.each([&](int v) { if (orb[v] == x) Q.reset(v); });
            }
        }
        std::sort(sets.begin(), sets.end(), [](const Set& a, const Set& b) { return a.c < b.c; });
        const Set& best = sets[0];
        // an order of the children with the exclusions of the earlier ones (plan, greedy_children), with covers for all possible children at hand
        if (types_ && p_.greedy >= 0 && best.reps.size() > 1 && (d <= p_.greedy || best.c > p_.gprice)) {
            const double t0 = now();
            const int hands = std::min(p_.threads, 1 + waiting_.load());
            std::vector<Job> jobs;
            std::vector<int> all;
            P.each([&](int v) { all.push_back(orb[v]); });
            std::sort(all.begin(), all.end());
            all.erase(std::unique(all.begin(), all.end()), all.end());
            exact = true;
            const double feed = std::min(p_.amax, p_.ashare * best.c) * hands;  // seconds of all hands
            const long moves = std::clamp((long)(feed * 2.5e9 / (A.count() * std::max<size_t>(1, all.size()))), 0l, 60000l);
            for (int x : all) if (estimate(x) > 0) {
                Class& c = *cls[x];
                Job j{x, c.a, c.b, {}};
                if (c.who >= 0) j.from = lib_->image(pool[(size_t)c.who].p->ref[pool[(size_t)c.who].i].k->c, pool[(size_t)c.who].p->ref[pool[(size_t)c.who].i].g);
                jobs.push_back(std::move(j));
            }
            Given given;
            if (moves >= 10000) given = anneal_children(jobs, hands, moves, rng);
            const double t1 = now();
            std::vector<ImageRef> top;
            for (size_t i = 0; i < pool.size() && top.size() < 48; i++) {
                const auto& p = *pool[i].p;
                const auto c = lib_->image(p.ref[pool[i].i].k->c, p.ref[pool[i].i].g);
                top.push_back({lib_->single(c, R_.A0.minus(p.cov[pool[i].i])), lib_->identity(), P.count_minus(p.cov[pool[i].i])});
            }
            // In turn: an order of the children with the covers at hand, then annealing for every child of this order with the exclusions of those before it, and for a cover of the rest.
            std::vector<int> order;
            given_ref() = &given;
            const double psecs = d <= p_.greedy ? p_.plan * std::pow(p_.pdec, d) : std::min(p_.pmore, p_.ashare * best.c);
            std::string log;
            for (int round = 0; round < p_.rounds; round++) {
                order = plan(nd, A, B, orb, top, rng, psecs / p_.rounds, hands, order);
                jobs.clear();
                Bits Q = A;
                std::vector<int> reps;
                for (int x : order) {
                    Node c;
                    c.S = nd.S, c.S.push_back(x);
                    const size_t i = reps.size();
                    c.path = nd.path + digits()[i / 62] + digits()[i % 62], c.forb = p_.iso ? forbidden(nd, reps) : nullptr;
                    Job j{x, Q, Bits(), {}};
                    Bits q;
                    bool alive = rules(c.S, Bits(), j.a, j.b, q);
                    if (alive && p_.iso) remove_forbidden(c, j.a), alive = rules(c.S, Bits(), j.a, j.b, q);
                    if (alive) {
                        int low = 1 << 30;
                        for (auto& g : given[x]) {
                            Bits u;
                            const auto k = picture_cover(g, j.a, u);
                            const int v = u.count() + 1000 * u.count_and(j.b);
                            if (v < low) low = v, j.from = k;
                        }
                        if (low) jobs.push_back(std::move(j));
                    }
                    reps.push_back(x);
                    Q.each([&](int v) { if (orb[v] == x) Q.reset(v); });
                }
                const long mv = std::clamp((long)(p_.crowd * psecs / p_.rounds * hands * 2.5e9 / (A.count() * std::max<size_t>(1, jobs.size()))), 5000l, 100000l);
                const Given more = anneal_children(jobs, hands, mv, rng);
                for (auto& [x, v] : more) {
                    auto& g = given[x];
                    g.insert(g.begin(), v.begin(), v.end());
                    if (g.size() > 12) g.resize(12);
                }
                std::vector<uint16_t> w(U_.V, 0);
                Q.each([&](int v) { w[v] = 16; });
                for (int i : anneal(A, B, w, {}, hands, mv, 16, rng)) if (top.size() < 96) {
                    const auto& m = *found_here();
                    const auto c = lib_->image(m.ref[(size_t)i].k->c, m.ref[(size_t)i].g);
                    top.insert(top.begin(), {lib_->single(c, R_.A0.minus(m.cov[(size_t)i])), lib_->identity(), P.count_minus(m.cov[(size_t)i])});
                }
                log += " " + std::to_string(order.size());
            }
            Step g;
            g.left = st.left, g.orb = orb;
            const bool ok = greedy_children(nd, A, B, orb, top, rng, g, (double)best.reps.size(), &order);
            given_ref() = nullptr;
            double sum = 0;
            for (int e : g.kest) sum += price(e);
            if (d <= 3 && p_.nodelog) {
                std::lock_guard<std::mutex> l(omu_);
                std::printf("CHOICE %s: price %.1f s for %zu children; %zu classes annealed with %ld moves in %.2f s; greedy %.2f s (%s): price %.1f s for %zu children\n", nd.path.empty() ? "/" : nd.path.c_str(), best.c, best.reps.size(), all.size(), moves, t1 - t0, now() - t1, log.c_str(), sum, g.reps.size());
            }
            if (ok && sum < best.c) {
                {
                    std::lock_guard<std::mutex> l(kcmu_);
                    snodes_++, skids_ += (long)g.reps.size(), gnodes_++;
                }
                g.used = spent();
                st = g;
                st.found = stock_mine(nd.path);
                return true;
            }
        }
        {
            std::lock_guard<std::mutex> l(kcmu_);
            sprice_ += now() - c1 - tsa, sfirst_ += c1 - c0, snodes_++, skids_ += (long)best.reps.size();
        }
        // the solver goes on for a part of the price of the children
        if (on) {
            const int l0 = st.left;
            const bool won = closed(std::min(p_.ksub, p_.kshare * best.c));
            book(l0, won);
            if (won) {
                stock_mine(nd.path);
                return true;
            }
        }
        st.kind = best.kind, st.reps = best.reps, st.orb = orb, st.kest = best.est;
        if (best.kind == 'c') st.data = enc(lib_->image(pool[(size_t)best.j].p->ref[pool[(size_t)best.j].i].k->c, pool[(size_t)best.j].p->ref[pool[(size_t)best.j].i].g));
        else st.data = std::to_string(best.j);
        st.used = spent();
        st.found = stock_mine(nd.path);
        return true;
    }
    static const Given*& given_ref() { static thread_local const Given* g = nullptr; return g; }
    std::atomic<long> sa_moves_{0};
    long sa_nodes_ = 0;
    double sa_time_ = 0, sa_before_ = 0, sa_after_ = 0;  // annealing: nodes, seconds, price of the children before and after
    long snodes_ = 0, skids_ = 0;  // nodes that expand_stock() branched, their children,
    double sprice_ = 0, sfirst_ = 0;  // the time for the prices, and before
    std::atomic<long> sclosed_{0};  // nodes closed by a cover of the stock
    // The order of the first children decides the size of the tree: a configuration that is closed makes all the others easier, some much more than
    // others. Many orders are tried with little time for every child; the cost of an order is the sum of the estimated costs of its children, each with
    // the exclusions of those before it. In turn: every class as the first child, then changes of the best order; the rest of an order is chosen by
    // the rule of greedy_children. The classes (their representatives) of the best order are returned.
    std::vector<int> plan(const Node& nd, const Bits& A, const Bits& B, const std::vector<int>& orb, const std::vector<ImageRef>& refs, gls::Rng& rng, double secs, int hands, const std::vector<int>& first = {}) {
        const double w0 = now();
        std::vector<int> cls, at(U_.V, -1);
        A.minus(B).each([&](int v) { if (at[orb[v]] < 0) at[orb[v]] = (int)cls.size(), cls.push_back(orb[v]); });
        const int N = (int)cls.size();
        std::vector<std::vector<ImageRef>> pool(N);  // the best images for every class, from all trials
        if (given_ref()) for (int i = 0; i < N; i++) if (const auto it = given_ref()->find(cls[i]); it != given_ref()->end()) pool[i] = it->second;
        std::vector<ImageRef> rest = refs;
        std::vector<double> alone(N, -1);
        std::vector<int> best;
        std::atomic<double> low{1e300};
        std::mutex mu;
        std::atomic<int> turn{0};
        std::atomic<long> passes{0}, since{0};
        std::vector<int> bound(N, 1 << 20);  // the points left at every class without any exclusion
        bool scan = true;                    // only for the first trial, which runs alone
        std::string log;
        auto cost = [&](int u) { return u < 0 ? 0.3 : u == 0 ? 1.0 : 3 * std::pow(1.0 + u, p_.gpow); };
        auto unit = [](gls::Rng& r) { return (double)(r.next() >> 11) * 0x1p-53; };
        auto trial = [&](const std::vector<int>& forced, double noise, gls::Rng& r) {
            std::vector<int> order, reps, code;
            std::vector<std::vector<ImageRef>> mine(N);
            std::vector<ImageRef> cov;
            {
                std::lock_guard<std::mutex> l(mu);
                mine = pool, cov = rest;
            }
            std::vector<int> left = bound;  // -1: no V
            static const double shares[] = {0.15, 0.05, 0.02, 0.3, 0};
            const double share = noise > 0 ? shares[r.below(5)] : N > 200 ? std::min(0.02, p_.gshare) : p_.gshare;
            std::vector<char> taken(N, 0);
            std::vector<uint8_t> weight(U_.V);
            Bits Q = A;
            double total = 0, least_all = 1e300;
            int idle = 0;
            while (total < low && now() - w0 < secs) {
                const auto forb = p_.iso ? forbidden(nd, reps) : nullptr;
                auto look = [&](int i, double t) {  // the points left at the child i, given those before it
                    if (left[i] <= 0) return;
                    Node c;
                    c.S = nd.S, c.S.push_back(cls[i]);
                    c.path = nd.path + digits()[reps.size() / 62] + digits()[reps.size() % 62], c.forb = forb;
                    // only R1 and R6: the other rules cost much more time and change little
                    Bits a = Q.minus(far_k_[cls[i]]);
                    if (p_.iso) remove_forbidden(c, a);
                    std::fill(weight.begin(), weight.end(), 0);
                    a.each([&](int v) { weight[v] = B[v] ? 12 : 1; });
                    weight[cls[i]] = 12;
                    if (t > 0) {
                        std::vector<ImageRef> old = mine[i], o;
                        for (size_t j = 0; j < cov.size() && j < 16; j++) old.push_back(cov[j]);
                        left[i] = std::min(left[i], picture(weight, &old, t, r, o, 6)), mine[i] = o;
                    } else {
                        for (auto* l : {&mine[i], &cov}) for (auto& g : *l) left[i] = std::min(left[i], lib_->value(*g.k, g.g, weight, code));
                    }
                };
                auto take = [&](int i) {
                    total += cost(left[i]), taken[i] = 1, order.push_back(i), reps.push_back(cls[i]);
                    Q.each([&](int v) { if (orb[v] == cls[i]) Q.reset(v); });
                };
                if (order.size() < forced.size()) {
                    const int i = forced[order.size()];
                    look(i, p_.peach);
                    if (order.empty()) {
                        std::lock_guard<std::mutex> l(mu);
                        alone[i] = alone[i] < 0 ? cost(left[i]) : std::min(alone[i], cost(left[i]));
                    }
                    take(i);
                    continue;
                }
                std::vector<int> open;
                // the numbers of the steps before are upper bounds: later only the classes with the least ones and a few others are looked at
                for (int i = 0; i < N; i++) if (!taken[i] && Q[cls[i]]) open.push_back(i);
                auto cheaper = [&](int a, int b) { return left[a] < left[b]; };
                if (scan) {
                    for (int i : open) look(i, 0);
                    std::lock_guard<std::mutex> l(mu);
                    bound = left, scan = false;
                } else {
                    if (open.size() > 40) std::partial_sort(open.begin(), open.begin() + 40, open.end(), cheaper);
                    for (size_t j = 0; j < open.size() && j < 40; j++) look(open[j], 0);
                    for (int j = 0; j < 20 && open.size() > 40; j++) look(open[40 + r.below((int)open.size() - 40)], 0);
                }
                std::sort(open.begin(), open.end(), cheaper);
                for (size_t j = 0; j < open.size() && j < 12; j++) look(open[j], p_.peach);
                std::sort(open.begin(), open.end(), cheaper);
                double high = 1, least = 1e300;
                for (int i : open) high = std::max(high, cost(left[i]));
                std::fill(weight.begin(), weight.end(), 0);
                Q.each([&](int v) { weight[v] = B[v] ? 255 : (uint8_t)(1 + (int)(59 * cost(left[at[orb[v]]]) / high)); });
                std::vector<ImageRef> o;
                std::vector<int> need;
                picture(weight, &cov, 2 * p_.peach, r, o, 24);
                for (auto& g : o) {
                    Bits u;
                    picture_cover(g, Q, u);
                    if (u.meets(B)) continue;
                    std::vector<int> c;
                    u.each([&](int v) { c.push_back(at[orb[v]]); });
                    std::sort(c.begin(), c.end()), c.erase(std::unique(c.begin(), c.end()), c.end());
                    double s = 0;
                    for (int i : c) s += cost(left[i]);
                    if (s < least) least = s, need = c;
                }
                cov.insert(cov.end(), o.begin(), o.end());
                std::sort(cov.begin(), cov.end(), [](const ImageRef& a, const ImageRef& b) { return a.u < b.u; });
                if (cov.size() > 64) cov.resize(64);
                if (least >= 1e300) return;
                // the order may end here: the children that the best cover needs, the easiest first
                const double all = total + least;
                if (all < low) {
                    std::sort(need.begin(), need.end(), cheaper);
                    std::lock_guard<std::mutex> l(mu);
                    if (all < low) {
                        low = all, best = order, best.insert(best.end(), need.begin(), need.end()), since = 0;
                        char s[80];
                        std::snprintf(s, sizeof s, " %.3g(%.1fs)", low.load(), now() - w0);
                        log += s;
                    }
                }
                if (need.empty()) break;
                if (all < 0.999 * least_all) least_all = all, idle = 0;
                else if (++idle > 6 + 6 * r.below(3)) break;  // more children do not make the rest cheaper
                if (cost(left[open[0]]) <= share * least) {
                    const double few = std::max(1.0, 0.003 * least);  // all that cost next to nothing, or the easiest one
                    if (cost(left[open[0]]) <= few) { for (int i : open) if (cost(left[i]) <= few) take(i); }
                    else take(open[0]);
                    continue;
                }
                int pick = need[0];
                double least_c = 1e300;
                for (int i : need) {
                    look(i, p_.peach);
                    const double c = cost(left[i]) * (noise > 0 ? std::exp(noise * (unit(r) + unit(r) + unit(r) - 1.5)) : 1);
                    if (c < least_c) least_c = c, pick = i;
                }
                take(pick);
            }
            passes++, since++;
            std::lock_guard<std::mutex> l(mu);
            for (int i = 0; i < N; i++) if (!mine[i].empty()) pool[i] = mine[i];
            if (rest.size() < cov.size() || r.below(4) == 0) rest = cov;
        };
        trial({}, 0, rng);
        if (!first.empty()) {
            std::vector<int> f;
            for (int x : first) if (at[x] >= 0) f.push_back(at[x]);
            trial(f, 0, rng);
        }
        auto work = [&](uint64_t seed) {
            gls::Rng r(seed);
            while (now() - w0 < secs && since < 60 + 6 * N) {
                std::vector<int> f;
                double noise = 0.6;
                if (const int i = turn++; i < N) {
                    f = {i}, noise = 0;
                } else {
                    std::lock_guard<std::mutex> l(mu);
                    f = best;
                    std::vector<int> good;  // classes that may come first at all
                    for (int j = 0; j < N; j++) if (alone[j] >= 0 && alone[j] < low) good.push_back(j);
                    const int kind = r.below(4);
                    if (f.empty() || (kind == 0 && !good.empty())) {
                        f.clear();
                        if (!good.empty()) f.push_back(good[r.below((int)good.size())]);
                    } else {
                        const int cut = r.below((int)std::min<size_t>(f.size(), 12));
                        if (kind == 1) {          // another class at some place
                            f.resize(cut);
                            const int j = r.below(N);
                            if (std::find(f.begin(), f.end(), j) == f.end()) f.push_back(j);
                        } else if (kind == 2) {   // a later one comes earlier
                            const int from = cut + r.below((int)(f.size() - cut)), x = f[from];
                            f.erase(f.begin() + from), f.insert(f.begin() + cut, x), f.resize(cut + 1);
                        } else {                  // one is left out
                            f.erase(f.begin() + cut), f.resize(std::min<size_t>(f.size(), cut + r.below(3)));
                        }
                    }
                }
                trial(f, noise, r);
            }
        };
        std::vector<std::thread> th;
        for (int t = 1; t < hands; t++) th.emplace_back(work, rng.next()), helpers_++;
        std::atomic<bool> over{false};
        std::thread main([&, seed = rng.next()] { work(seed), over = true; });
        while (!over) {  // threads that have nothing to do help
            if (helpers_ < waiting_ && (int)th.size() + 1 < p_.threads && now() - w0 < 0.8 * secs) th.emplace_back(work, rng.next()), helpers_++;
            else std::this_thread::sleep_for(std::chrono::milliseconds(20));
        }
        main.join();
        for (auto& t : th) t.join(), helpers_--;
        if (p_.nodelog) {
            std::lock_guard<std::mutex> l(omu_);
            std::printf("PLAN %s: %d classes, %ld trials, %zu threads, %.1f s; cost:%s\n", nd.path.empty() ? "/" : nd.path.c_str(), N, passes.load(), th.size() + 1, now() - w0,
                        log.size() > 160 ? (log.substr(0, 40) + " ..." + log.substr(log.size() - 100)).c_str() : log.c_str());
        }
        std::vector<int> x;
        for (int i : best) x.push_back(cls[i]);
        return x;
    }
    // The children of a node, one after another. A child need not be a point that a cover leaves: once a configuration is closed, no V has a copy of
    // it anywhere (R6), so every child makes all later ones easier. In turn: for all classes of free points x the images of the known covers show how
    // many points are left at the child x, given the children chosen so far; the easiest child is taken. It ends when C balls cover all but the
    // classes of the chosen children. If the time is over, the points that the best cover leaves become children, too.
    bool greedy_children(const Node& nd, const Bits& A, const Bits& B, const std::vector<int>& orb, const std::vector<ImageRef>& refs, gls::Rng& rng, Step& st, double kids, const std::vector<int>* planned = nullptr) {
        const double worth = depth_of(nd) <= p_.greedy ? 1e300 : p_.gfrac * left_cost(depth_of(nd), (int)st.left);  // seconds that the choice may take
        const double psecs = depth_of(nd) <= p_.greedy ? p_.plan * std::pow(p_.pdec, depth_of(nd)) : std::min(p_.pmore, worth);
        std::vector<int> order;
        if (planned) order = *planned;
        else if (p_.plan > 0 && psecs > 0.1) order = plan(nd, A, B, orb, refs, rng, psecs, depth_of(nd) <= 1 ? p_.threads : 1);
        const double t0 = cpu();
        double most = p_.gsec * std::pow(p_.gdec, depth_of(nd));
        if (depth_of(nd) > p_.greedy) most = std::min(most, worth);
        (void)kids;
        struct Kid { int x, u = 1 << 20, np = 0; bool dead = false, taken = false; std::vector<ImageRef> refs; double c = 1e300; };
        std::vector<Kid> kid;
        std::vector<int> at(U_.V, -1);
        A.minus(B).each([&](int v) { if (at[orb[v]] < 0) at[orb[v]] = (int)kid.size(), kid.push_back(Kid{orb[v]}); });
        if (given_ref()) for (auto& k : kid) if (const auto it = given_ref()->find(k.x); it != given_ref()->end()) k.refs = it->second;
        std::vector<int> reps;
        std::vector<uint8_t> weight(U_.V);
        Bits Q = A;
        std::vector<ImageRef> mine = refs;
        auto cost = [&](const Kid& k) { return k.dead || !k.u ? 1.0 : 3 * std::pow(1.0 + k.u, p_.gpow); };
        // the admissible set of the child x; false: no V
        auto child = [&](int x, const std::shared_ptr<const Forbidden>& forb, Bits& a, Bits& b) {
            Node c;
            c.S = nd.S, c.S.push_back(x);
            const size_t i = reps.size();
            c.path = nd.path + digits()[i / 62] + digits()[i % 62], c.forb = forb;
            a = Q;
            Bits q;
            if (!rules(c.S, Bits(), a, b, q)) return false;
            if (p_.iso) {
                const int n = a.count();
                remove_forbidden(c, a);
                if (a.count() < n && !rules(c.S, Bits(), a, b, q)) return false;
            }
            return true;
        };
        std::vector<gls::Centre> cover;
        long rounds = 0;
        const int hands = depth_of(nd) <= 1 ? p_.threads : std::min(p_.threads, 1 + std::max(0, waiting_.load() - 1));  // the threads that have nothing to do
        const double w0 = now();
        auto take = [&](int i) {
            Kid& k = kid[i];
            k.taken = true, reps.push_back(k.x);
            st.kid.push_back(nullptr);
            if (!k.refs.empty()) {
                Bits l;
                st.kid.back() = std::make_shared<std::vector<gls::Centre>>(picture_cover(k.refs[0], Q, l));
            }
            Q.each([&](int v) { if (orb[v] == k.x) Q.reset(v); });
        };
        // the best order found by plan(): only the child in question is looked at, and at the end a cover of the rest
        for (size_t j = 0; j < order.size(); j++) {
            const auto forb = p_.iso ? forbidden(nd, reps) : nullptr;
            const int i = at[order[j]];
            Kid& k = kid[i];
            Bits a, b;
            rounds++;
            if (!child(k.x, forb, a, b)) {
                k.dead = true;
            } else {
                std::fill(weight.begin(), weight.end(), 0);
                a.each([&](int v) { weight[v] = b[v] ? 12 : 1; });
                std::vector<ImageRef> old(mine.begin(), mine.begin() + std::min<size_t>(mine.size(), 24)), r;
                old.insert(old.end(), k.refs.begin(), k.refs.end());
                k.u = picture(weight, &old, std::min(p_.gcand, 0.5 * most / order.size()), rng, r, 6), k.refs = r;
            }
            k.c = cost(k);
            take(i);
        }
        bool ready = false;
        if (!order.empty()) {
            std::fill(weight.begin(), weight.end(), 0);
            Q.each([&](int v) { weight[v] = B[v] ? 255 : 1; });
            std::vector<ImageRef> r;
            if (!picture(weight, &mine, 0.05 * most, rng, r, 48)) {
                Bits u;
                cover = picture_cover(r[0], Q, u), ready = true;
            }
            mine.insert(mine.begin(), r.begin(), r.end());
        }
        while (!ready) {
            rounds++;
            const auto forb = p_.iso ? forbidden(nd, reps) : nullptr;
            // all children with the images at hand, then the best of them with new ones
            std::vector<int> open;
            std::vector<Bits> as(kid.size()), bs(kid.size());
            for (size_t i = 0; i < kid.size(); i++) {
                Kid& k = kid[i];
                if (k.taken || !Q[k.x]) continue;
                open.push_back((int)i);
                if (!k.dead && k.u) {
                    if (!child(k.x, forb, as[i], bs[i])) k.dead = true;
                    else {
                        std::fill(weight.begin(), weight.end(), 0);
                        as[i].each([&](int v) { weight[v] = bs[i][v] ? 12 : 1; });
                        std::vector<int> code;
                        k.np = as[i].count_minus(bs[i]);
                        for (auto* l : {&k.refs, &mine}) for (auto& r : *l) k.u = std::min(k.u, lib_->value(*r.k, r.g, weight, code));
                    }
                }
                k.c = cost(k);
            }
            const bool late = now() - w0 > most;
            std::sort(open.begin(), open.end(), [&](int a, int b) { return kid[a].c < kid[b].c; });
            std::vector<int> job;
            for (int i : open) if (!kid[i].dead && kid[i].u && job.size() < (rounds == 1 ? (kid.size() <= 200 ? kid.size() : 64) : 24)) job.push_back(i);
            // a third of the time for the first round, then a tenth for each one
            const double each = std::min(p_.gcand, std::max(p_.wimg, most * hands / ((rounds == 1 ? 3 : 10) * std::max<size_t>(1, job.size()))));
            std::atomic<size_t> next{0};
            auto work = [&](gls::Rng& r1) {
                std::vector<uint8_t> w(U_.V);
                for (size_t j; !late && (j = next++) < job.size();) {
                    Kid& k = kid[job[j]];
                    const Bits &a = as[job[j]], &b = bs[job[j]];
                    std::fill(w.begin(), w.end(), 0);
                    a.each([&](int v) { w[v] = b[v] ? 12 : 1; });
                    std::vector<ImageRef> old = k.refs, r;
                    old.insert(old.end(), mine.begin(), mine.begin() + std::min<size_t>(mine.size(), 24));
                    const int before = k.u;
                    k.u = std::min(k.u, picture(w, &old, each / 2, r1, r, 6)), k.refs = r;
                    if (k.u && each > 0.01 && !r.empty()) child_repair(k.refs, k.u, a, b, each / 2, r1);
                    (void)before;
                    k.c = cost(k);
                    if (now() - w0 > 1.5 * most) break;
                }
            };
            if (hands > 1) {
                std::vector<std::thread> th;
                for (int t = 0; t < hands; t++) th.emplace_back([&, t, seed = rng.next()] { gls::Rng r1(seed + t); work(r1); });
                for (auto& t : th) t.join();
            } else {
                work(rng);
            }
            std::sort(open.begin(), open.end(), [&](int a, int b) { return kid[a].c != kid[b].c ? kid[a].c < kid[b].c : kid[a].np < kid[b].np; });
            // a cover of the rest whose uncovered points are cheap children
            double high = 1;
            for (int i : open) high = std::max(high, kid[i].c);
            std::fill(weight.begin(), weight.end(), 0);
            Q.each([&](int v) { weight[v] = B[v] ? 255 : (uint8_t)(1 + (int)(59 * kid[at[orb[v]]].c / high)); });
            std::vector<ImageRef> r;
            picture(weight, &mine, 4 * p_.wimg, rng, r, 48);
            double least = 1e300;
            std::vector<int> need;
            for (size_t i = 0; i < r.size(); i++) {
                Bits u;
                const auto c = picture_cover(r[i], Q, u);
                if (u.meets(B)) continue;
                std::vector<int> o;
                u.each([&](int v) { o.push_back(at[orb[v]]); });
                std::sort(o.begin(), o.end());
                o.erase(std::unique(o.begin(), o.end()), o.end());
                double s = 0;
                for (int i : o) s += kid[i].c;
                if (s < least) least = s, need = o, cover = c;
            }
            for (auto& i : r) mine.push_back(i);
            std::sort(mine.begin(), mine.end(), [](const ImageRef& a, const ImageRef& b) { return a.u < b.u; });
            if (mine.size() > 96) mine.resize(96);
            if (least >= 1e300) return false;  // no cover of B
            if (need.empty()) break;
            if (late) {
                std::sort(need.begin(), need.end(), [&](int a, int b) { return kid[a].c < kid[b].c; });
                for (int i : need) take(i);
                break;
            }
            // all children that are closed at once, otherwise the easiest one
            const bool cheap = kid[open[0]].c <= p_.gshare * least;
            if (cheap) {
                const double c = kid[open[0]].c;
                if (c <= 1) { for (int i : open) if (kid[i].c <= 1) take(i); }
                else take(open[0]);
            } else {
                take(*std::min_element(need.begin(), need.end(), [&](int a, int b) { return kid[a].c < kid[b].c; }));
            }
            if (reps.size() > 3000) return false;
        }
        st.reps = reps, st.kind = 'c', st.data = enc(cover);
        for (int x : reps) st.kest.push_back(kid[at[x]].dead ? -1 : kid[at[x]].u);
        st.warm = std::make_shared<std::vector<gls::Centre>>(cover);
        if (p_.nodelog) {
            std::lock_guard<std::mutex> l(omu_);
            std::string s;
            for (int x : reps) s += " " + std::to_string(kid[at[x]].dead ? -1 : kid[at[x]].u);
            std::printf("GREEDY %s |P|=%d: %zu children of %zu classes, %ld rounds, %.2f s; points left at each:%s\n", nd.path.empty() ? "/" : nd.path.c_str(), A.count_minus(B), reps.size(), kid.size(), rounds,
                        cpu() - t0, s.c_str());
        }
        return true;
    }
    Step expand(const Node& nd, const Bits& A, const Bits& B, const Bits& compat, gls::Rng& rng) {
        if (p_.tri) return expand_tri(nd, A, B, rng);
        if (p_.modes) return expand_modes(nd, A, B, compat, rng);
        Step st;
        if (p_.ksub > 0 && lib_ && depth_of(nd) >= p_.sdepth && expand_stock(nd, A, B, compat, rng, st)) return st;
        st = Step();
        const Bits P = A.minus(B);
        // cost of a child = exp(-slope * number of points it loses): the points far from the representative and the orbits
        // of the earlier children
        const double alpha = slope();
        const int np = P.count();
        std::vector<double> cost(U_.V, 0);
        double cmax = 1e-300;
        P.each([&](int v) {
            cost[v] = std::exp(-alpha * far_k_[v].count_and(P));
            cmax = std::max(cmax, cost[v]);
        });
        const std::vector<int> orb = orbits(nd, P);
        std::vector<int> head(U_.V, -1), nxt(U_.V, -1);  // the points of P in each orbit
        P.each([&](int v) { nxt[v] = head[orb[v]], head[orb[v]] = v; });
        std::vector<char> seen(U_.V, 0);
        auto cheaper = [&](int a, int b) { return cost[a] != cost[b] ? cost[a] < cost[b] : a < b; };
        // wl: the covers known here, and for each orbit the least number of points that one of them leaves of the child
        const bool wl = p_.wlook > 0 && (depth_of(nd) <= p_.wdepth || expected_cost(np) >= p_.wmin);
        struct Left { int n; Bits u; std::vector<gls::Centre> c; };
        std::vector<Left> left;
        std::vector<int> guess(wl ? U_.V : 0, 1 << 20), upto(wl ? U_.V : 0, 0);
        std::vector<char> tried(wl ? U_.V : 0, 0);
        std::vector<std::shared_ptr<std::vector<gls::Centre>>> own(wl ? U_.V : 0);  // the best cover found for the child itself
        int fewest = 1 << 20;
        struct Near { int n; uint64_t key; std::vector<gls::Centre> c; };
        std::vector<Near> nearest;  // rkeep > 1: the best covers, one for every set of points left
        auto remember = [&](const Bits& u, const auto& centres) {
            const int m = u.count();
            if (!m || ((int)nearest.size() >= p_.rkeep && m >= nearest.back().n)) return;
            const uint64_t key = hash_bits(u);
            for (auto& q : nearest) if (q.key == key) return;
            size_t at = nearest.size();
            while (at && nearest[at - 1].n > m) at--;
            nearest.insert(nearest.begin() + at, Near{m, key, centres()});
            if ((int)nearest.size() > p_.rkeep) nearest.pop_back();
        };
        auto note = [&](const Bits& u, const auto& centres) {
            const int m = u.count();
            fewest = std::min(fewest, m);
            if (m > 2 * fewest + 20 || (int)left.size() >= 4 * p_.wlook) return;
            left.push_back({m, u, centres()});
        };
        auto least = [&](int v) {  // an isometry of the node takes x to v and the balls to others that leave the same number
            int& g = guess[v];
            for (size_t j = upto[v]; j < left.size(); j++) {
                int images = 0;
                for (int x = head[v]; x >= 0 && images < 32; x = nxt[x], images++) g = std::min(g, left[j].u.count_minus(far_k_[x]));
            }
            upto[v] = (int)left.size();
            return g;
        };
        auto price = [&](int v) { return std::pow(1.0 + least(v), p_.wpow); };
        auto eval = [&](const Bits& H, std::vector<int>& r, double bound = 1e300) {  // stops when the sum exceeds the bound
            r.clear();
            H.each([&](int v) {
                if (!seen[orb[v]]) seen[orb[v]] = 1, r.push_back(orb[v]);
            });
            for (int v : r) seen[v] = 0;
            Bits Q = P;
            double c = 0;
            if (wl) {
                std::vector<std::pair<double, int>> o;
                for (int v : r) o.push_back({price(v) * std::pow(cost[v], p_.wslope), v});
                std::sort(o.begin(), o.end());
                for (size_t i = 0; i < r.size(); i++) r[i] = o[i].second;
                for (int v : r) {
                    c += price(v) * std::exp(-alpha * p_.wslope * (np - Q.count_minus(far_k_[v])));
                    if (c >= bound) break;
                    for (int x = head[v]; x >= 0; x = nxt[x]) Q.reset(x);
                }
                return c;
            }
            std::sort(r.begin(), r.end(), cheaper);
            for (int v : r) {
                c += std::exp(-alpha * (np - Q.count_minus(far_k_[v])));
                if (c >= bound) break;
                for (int x = head[v]; x >= 0; x = nxt[x]) Q.reset(x);
            }
            return c;
        };
        // H without `spare` of its points: the orbits are taken in order until fewer than spare + 1 points are left
        auto eval_most = [&](const Bits& H, int spare, std::vector<int>& r, double bound) {
            std::vector<std::pair<double, int>> o;
            H.each([&](int v) { if (!seen[orb[v]]) seen[orb[v]] = 1, o.push_back({cost[orb[v]], orb[v]}); });
            for (auto& q : o) seen[q.second] = 0;
            std::sort(o.begin(), o.end());
            r.clear();
            Bits Q = P;
            double c = 0;
            for (auto& [w, v] : o) {
                if (H.count_and(Q) <= spare) break;
                c += std::exp(-alpha * (np - Q.count_minus(far_k_[v])));
                r.push_back(v);
                if (c >= bound) break;
                for (int x = head[v]; x >= 0; x = nxt[x]) Q.reset(x);
            }
            return c;
        };
        std::vector<std::array<int, 3>> dense;  // points to choose from, spare ones, c; the smallest sets first
        if (R_.deg > 1) {
            for (int c = 0; c < U_.V; c++) {
                if (R_.own && !B[c]) continue;
                const int b = far_m_[c].count_and(B);
                if (b < R_.deg) dense.push_back({far_m_[c].count_and(P), R_.deg - b - 1, c});
            }
            const size_t keep = std::min<size_t>(dense.size(), 12);
            std::partial_sort(dense.begin(), dense.begin() + keep, dense.end(), [](auto& a, auto& b) { return a[0] - a[1] != b[0] - b[1] ? a[0] - a[1] < b[0] - b[1] : a[2] < b[2]; });
            dense.resize(keep);
        }
        std::vector<int> reps, r2;
        if (p_.look > 0) {
            // hitting sets given by the rules, the smallest first
            std::vector<std::pair<int, std::pair<char, int>>> h;
            B.each([&](int v) {
                if (!far_m_[v].meets(B)) h.push_back({far_m_[v].count_and(P), {'e', v}});
            });
            if (!R_.nomax) compat.minus(A).each([&](int x) { h.push_back({far_k_[x].count_and(P), {'m', x}}); });
            std::map<int, int> spare;
            for (auto& [size, sp, c] : dense) h.push_back({size - sp, {'d', c}}), spare[c] = sp;
            std::sort(h.begin(), h.end());
            int found = 2, tries = 0;
            for (auto& [size, what] : h) {
                if (size > 4 * p_.look || found == 0 || ++tries > 40) break;
                if (what.first == 'd') eval_most(far_m_[what.second] & P, spare[what.second], r2, 1e300);
                else eval((what.first == 'e' ? far_m_ : far_k_)[what.second] & P, r2);
                if ((int)r2.size() > p_.look) continue;
                int alive = 0;
                Bits Q = A;
                std::vector<int> T = nd.S;
                T.push_back(0);
                for (int r : r2) {
                    Bits a = Q, b, c;
                    T.back() = r;
                    if (rules(T, Bits(), a, b, c) && ++alive >= found) break;
                    for (int x = head[r]; x >= 0; x = nxt[x]) Q.reset(x);
                }
                if (alive < found) found = alive, st.kind = what.first, st.data = std::to_string(what.second), st.reps = r2;
            }
            if (found < 2) {
                st.orb = orb, st.warm = nd.warm, st.used = 1;
                looked_++;
                return st;
            }
            st = Step();
        }
        // best covers of the pool
        std::vector<std::pair<int, long>> top;
        const long pn = pool_n_.load(std::memory_order_acquire);
        std::vector<gls::Centre> best;
        double bestcost = 1e300;
        Bits W;
        size_t kids = 1000;  // orbits that the best cover leaves
        int wmore = 1;       // so many points of W at least are in V
        const double cpu0 = cpu();
        st.t0 = cpu0;
        const bool lone = p_.lone > 0;
        auto enough = [&] { return !best.empty() && (W.none() || (lone && kids == 1)); };
        struct Cand {
            double cost;
            Bits W;
            char kind;
            int v;
            std::vector<gls::Centre> c;
        };
        std::vector<Cand> cand;  // the cheapest hitting sets
        const bool strong = p_.strong > 0 && expected_cost(np) >= p_.smin;
        auto keep = [&](double cost, const Bits& u, char kind, int v, const auto& centres) {
            if (!strong && !wl && (p_.fam <= 0 || kind != 'c')) return;
            const int most = std::max({p_.fam, strong ? p_.strong : 0, wl ? 24 : 0});
            if ((int)cand.size() >= most && cost >= cand.back().cost) return;
            for (auto& q : cand) if (q.W.count_minus(u) == 0 && u.count_minus(q.W) == 0) return;
            cand.push_back({cost, u, kind, v, centres()});
            std::sort(cand.begin(), cand.end(), [](const Cand& a, const Cand& b) { return a.cost < b.cost; });
            if ((int)cand.size() > most) cand.pop_back();
        };
        // slack > 0: V contains more than slack points of u, the points that the balls leave. Those of B are known; w: the points of P
        // from which at least `more` must come (every one of them is compatible with more - 1 others). false: nothing follows.
        // With the point o = extra_point of the other half: C fixed balls and one more for the rest T of V, if T fits into it. Two points
        // of one half always do; o and x do if they are not at distance k. So if o is covered, V leaves at least 3 points; if not, at least 2
        // points of the half, or one at distance k from o.
        const int o = R_.extra_point;
        auto demand = [&](const Bits& u, Bits& w, int& more) {
            if (o < 0) {
                more = p_.slack + 1 - u.count_and(B);
            } else if (!u[o]) {
                more = 3 - u.count_and(B);
            } else {
                const int b = u.count_and(B) - 1;
                bool far = false;
                (b ? u & B : u & P).each([&](int v) { if (U_.d2(v, o) == R_.k) far = true; });
                if (b && far) return false;
                more = b > 0 || far ? 2 - b : 2;
                if (!b && far) more = 1;
            }
            if (more <= 0) return false;
            w = u.minus(B);
            for (bool ch = more > 1; ch;) {
                ch = false;
                w.each([&](int v) { if (w.count_minus(far_k_[v]) < more) w.reset(v), ch = true; });
            }
            return true;
        };
        auto leaves = [&](const std::vector<gls::Centre>& c, const Bits& u) {  // u: the points of A that the balls leave
            Bits w;
            int more;
            if (p_.rkeep > 1) remember(u, [&] { return c; });
            if (wl) note(u, [&] { return c; });
            if (!demand(u, w, more)) return;
            const double s = w.none() ? 0 : more > 1 ? eval_most(w, more - 1, r2, 1e300) : eval(w, r2);
            keep(s, w, 'c', 0, [&] { return c; });
            if (s < bestcost || best.empty()) bestcost = s, best = c, W = w, kids = w.none() ? 0 : r2.size(), wmore = more;
        };
        auto consider = [&](const std::vector<gls::Centre>& c, const Bits& cov) { leaves(c, A.minus(cov)); };
        const Ring& near = ring();
        const bool rg = p_.ring > 0;
        auto entry = [&](long i) -> const Entry& { return rg ? near.e[i] : *pool_[i]; };
        const long count = rg ? (long)near.e.size() : pn;
        for (long i = 0; i < count; i++) {
            const Bits& cov = entry(i).cov;
            int u = A.count_minus(cov);
            if (rg) u += 3 * B.count_minus(cov);
            if ((int)top.size() < 8 || u < top.back().first) {
                top.emplace_back(u, i);
                std::sort(top.begin(), top.end());
                if (top.size() > 8) top.pop_back();
                if (u == 0) break;
            }
        }
        if (wl) {
            std::vector<std::pair<int, long>> o;
            for (long i = 0; i < count; i++) o.push_back({A.count_minus(entry(i).cov), i});
            const size_t m = std::min<size_t>(o.size(), p_.wlook);
            std::partial_sort(o.begin(), o.begin() + m, o.end());
            for (size_t i = 0; i < m; i++) note(A.minus(entry(o[i].second).cov), [&] { return entry(o[i].second).c; });
        }
        for (auto& t : top) consider(entry(t.second).c, entry(t.second).cov);
        if (p_.slack > 0) {
            Bits cov;
            if (nd.warm) uncovered_all(*nd.warm, cov), consider(*nd.warm, cov);
            if (nd.fam) for (auto& c : *nd.fam) consider(c->c, c->cov);
        }
        if (!best.empty() && W.none()) {
            st.kind = 'c', st.data = enc(best), st.pool = true, st.used = 1;
            return st;
        }
        // local search
        std::vector<int> ids;
        std::vector<std::vector<int>> pts;
        A.each([&](int v) {
            ids.push_back(v);
            pts.push_back(U_.pt[v]);
        });
        double tl = now();
        const int nb = balls(nd, np);
        gls::Search s(U_.n, pts, nb, R_.k, open_, D_, U_.amax);
        s.maxstep = std::max(1, D_/10);
        const int budget = std::min<double>(p_.rmax, std::max<double>(p_.rmin, p_.beta * expected_cost(np)));
        long used = 0;
        // One chain of the iterated local search; every state that is not worse is offered to consider().
        auto chain = [&](int rounds, float scale) {
            std::vector<gls::Centre> cur = s.centres();
            long cu = s.uncovered_weight();
            for (int q = 0; q < rounds && cu > 0; q++) {
                s.set_centres(cur);
                s.swap_move(rng);
                s.anneal(rng, p_.rsteps, 0.1f * scale, 0.01f * scale);
                used++;
                const long u = s.best_uncovered();
                if (u > cu + 3 + cu / 4) continue;
                Bits cov;
                uncovered_all(s.best_centres(), cov);
                consider(s.best_centres(), cov);
                if (u <= cu) cu = u, cur = s.best_centres();
            }
        };
        auto start = [&](const std::vector<gls::Centre>& c) {
            s.set_centres(c);
            Bits cov;
            uncovered_all(c, cov);
            consider(c, cov);
        };
        auto cold = [&](float scale) {
            s.seeded_start(rng);
            s.anneal(rng, 50000, 0.25f * scale, 0.02f * scale);
            used += 2;
            start(std::vector<gls::Centre>(s.best_centres()));
        };
        for (size_t i = 0; i < ids.size(); i++) s.set_weight((int)i, B[ids[i]] ? 4 : 1);
        if (!best.empty())
            s.set_centres(best);
        else if (nd.warm)
            start(*nd.warm);
        else
            cold(1);
        st.first = (int)s.uncovered_weight();
        std::vector<ImageRef> refs;
        std::deque<std::vector<gls::Centre>> shots;
        int seen_left = 1 << 20;  // points that the best image leaves
        if (dic_) {
            auto offer = [&](const std::vector<int>& ball, const Bits& u) {
                Bits w;
                int more;
                auto centres = [&] {
                    std::vector<gls::Centre> c;
                    for (int i : ball) c.push_back(ball_centre(i));
                    return c;
                };
                if (p_.rkeep > 1) remember(u, centres);
                if (wl) note(u, centres);
                if (!demand(u, w, more)) return false;
                const double q = w.none() ? 0 : more > 1 ? eval_most(w, more - 1, r2, 1e300) : eval(w, r2);
                keep(q, w, 'c', 0, [&] {
                    std::vector<gls::Centre> c;
                    for (int i : ball) c.push_back(ball_centre(i));
                    return c;
                });
                if (best.empty() || q < bestcost) {
                    bestcost = q, W = w, kids = w.none() ? 0 : r2.size(), wmore = more;
                    best.clear();
                    for (int i : ball) best.push_back(ball_centre(i));
                }
                return enough();
            };
            std::vector<int> weight;
            for (int v : ids) weight.push_back(B[v] ? p_.wb : 1);
            Polish m(U_.n, U_.V, U_.pt, U_.dist, ids, weight, nb, R_.k, open_, D_, U_.amax);
            m.ext = p_.ext;
            std::vector<std::vector<gls::Centre>> later;  // learned after the search: the dictionary in use refers to the learned balls by number
            auto repair = [&](const std::vector<gls::Centre>& from, int moves) {
                const double before = bestcost;
                m.set_centres(from);
                m.run(moves, rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                    Bits u;
                    for (int p : un) u.set(ids[p]);
                    leaves(c, u);
                    return enough();
                });
                if (bestcost < before) later.push_back(best);
                return enough();
            };
            bool done = false;
            if (p_.effort > 0 || p_.adapt > 0) {
                const double unit = p_.effort * 1e-5 * expected_cost(np, p_.kpow > 0);
                const bool high = p_.topsec > 0 && depth_of(nd) <= p_.topd;
                auto limit = [&] {
                    const double t = std::min(p_.tmax, std::max(p_.tmin, p_.kpow > 0 ? unit * std::pow(best.empty() ? 10.0 : (double)kids, p_.kpow) : unit));
                    return high ? std::max(t, p_.topsec * std::pow(p_.topdec, depth_of(nd))) : t;
                };
                std::vector<std::pair<int, const std::vector<gls::Centre>*>> from;
                if (lib_ && !enough()) {
                    const double c0 = cpu();
                    std::vector<uint8_t> weight(U_.V, 0);
                    A.each([&](int v) { weight[v] = B[v] ? 12 : 1; });
                    picture(weight, nd.imgs.get(), p_.ishare * limit(), rng, refs, p_.images);
                    for (size_t i = 0; i < refs.size() && i < 8 && !enough(); i++) {
                        Bits u;
                        shots.push_back(picture_cover(refs[i], A, u));
                        leaves(shots.back(), u);
                    }
                    if (wl) for (size_t i = 8; i < refs.size(); i++) {
                        Bits u;
                        const auto c = picture_cover(refs[i], A, u);
                        note(u, [&] { return c; });
                    }
                    for (size_t i = 0; i < shots.size(); i++) from.push_back({refs[i].u, &shots[i]});
                    picnodes_++, pictured_ += enough(), tpic_.store(tpic_.load() + cpu() - c0);
                    if (!best.empty()) seen_left = W.count();
                }
                if (nd.warm) {
                    Bits cov;
                    uncovered_all(*nd.warm, cov);
                    from.push_back({A.count_minus(cov) + 3 * B.count_minus(cov), nd.warm.get()});
                }
                for (auto& t : top) from.push_back({t.first + (rg ? 0 : 3 * B.count_minus(entry(t.second).cov)), &entry(t.second).c});
                std::sort(from.begin(), from.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                if ((int)from.size() > p_.prepool + 1) from.resize(p_.prepool + 1);
                int moves = p_.pre, part = 0;
                double at = cpu();
                auto more = [&] {  // one part of the repairs; false: a cover was found or the time is over
                    if (part && !best.empty()) done = repair(std::vector<gls::Centre>(best), 3 * moves);
                    for (size_t i = 0; i < from.size() && !done && (p_.adapt > 0 || cpu() - cpu0 < limit()); i++) done = repair(*from[i].second, moves);
                    moves *= 2;
                    const double t = cpu();
                    if (p_.adapt > 0) {
                        part_done(np, part, done, 1e5 * (t - at));
                        at = t;
                        return !done && worth(np, ++part, rng);
                    }
                    part++;
                    return !done && t - cpu0 < limit();
                };
                if (enough()) {
                    // a cover of the pool leaves one orbit
                } else if (p_.slice > 0) {
                    auto late = [&] { return cpu() - cpu0 >= limit(); };
                    for (size_t i = 0; i < from.size() && !done && (i == 0 || !late()); i++) done = repair(*from[i].second, p_.pre);
                    if (!done) done = iterate(m, ids, weight, best, rng, late, offer, leaves, enough);
                } else if (more()) {
                    dict_search(A, B, nb, p_.rmin, rng, offer, more, high);
                    if (p_.adapt > 0 && !done && !best.empty() && W.none()) part_done(np, part, true, 1e5 * (cpu() - at));  // found by the dictionary
                }
                if (best.empty() && !from.empty()) {  // no cover of B so far: the same repairs with heavy weights for B
                    for (size_t i = 0; i < ids.size(); i++) weight[i] = B[ids[i]] ? 50 : 1;
                    Polish h(U_.n, U_.V, U_.pt, U_.dist, ids, weight, nb, R_.k, open_, D_, U_.amax);
                    h.ext = p_.ext;
                    for (int q = 500; q < 40000 && best.empty(); q *= 3)
                        for (size_t i = 0; i < from.size() && best.empty(); i++) {
                            h.set_centres(*from[i].second);
                            h.run(q, rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                                Bits u;
                                for (int p : un) u.set(ids[p]);
                                leaves(c, u);
                                return !best.empty();
                            });
                        }
                    if (!best.empty()) heavy_++;
                }
                if (!best.empty() && W.none()) (done ? early_ : repaired_)++;
                done = true;
                if (p_.core && best.empty() && !from.empty() && nd.S.size() > 4) {  // experiments: B is not covered: a hard core
                    st.kind = 'u', st.data = "-", st.used = 1 + (long)(1e5 * (cpu() - cpu0));
                    cores_++;
                    return st;
                }
            } else if (p_.meb > 0 && p_.pre > 0) {  // first the covers at hand: that of the parent and the best ones of the pool
                if (nd.fam) {
                    std::vector<std::pair<int, const std::vector<gls::Centre>*>> from;
                    auto add = [&](const Bits& cov, const std::vector<gls::Centre>& c) { from.push_back({A.count_minus(cov) + 3 * B.count_minus(cov), &c}); };
                    if (nd.warm) {
                        Bits cov;
                        uncovered_all(*nd.warm, cov);
                        add(cov, *nd.warm);
                    }
                    for (auto& c : *nd.fam) add(c->cov, c->c);
                    for (auto& t : top) add(entry(t.second).cov, entry(t.second).c);
                    std::sort(from.begin(), from.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                    for (size_t i = 0; i < from.size() && i <= (size_t)p_.prepool && !done; i++) done = repair(*from[i].second, p_.pre);
                } else {
                    if (nd.warm) done = repair(*nd.warm, p_.pre);
                    for (size_t i = 0; i < top.size() && i < (size_t)p_.prepool && !done; i++) done = repair(entry(top[i].second).c, p_.pre);
                }
                if (done) early_++;
            }
            if (!done) {
                used += dict_search(A, B, nb, budget, rng, offer, [] { return false; });
                if (p_.meb > 0 && !best.empty() && !W.none() && repair(std::vector<gls::Centre>(best), p_.meb)) repaired_++;
            }
            for (auto& c : later) learn(c);
            if (!best.empty() && !W.none() && p_.rpolish > 0) {
                const double before = bestcost;
                s.set_centres(best);
                chain(p_.rpolish, 1);
                if (W.none()) polished_++;
                if (bestcost < before) learn(best);
            }
        } else if (p_.rlen > 0) {
            chain(std::min(p_.rwarm, budget), 1);
            while (used < budget && (best.empty() || !W.none())) {
                cold(1);
                chain((int)std::min<long>(p_.rlen, budget - used), 1);
            }
        } else {
            chain(budget >= 400 ? budget * 2 / 5 : budget, 1);
            if (!best.empty() && !W.none() && budget >= 400) {
                cold(1);
                chain(budget * 2 / 5, 1);
            }
        }
        if (best.empty() || (!dic_ && p_.gamma == 0 && W.count() > 3)) {  // B not covered, or: a cheaper leftover
            for (size_t i = 0; i < ids.size(); i++)
                s.set_weight((int)i, B[ids[i]] ? 32 : 1 + (int)std::lround(7 * cost[ids[i]] / cmax));
            if (best.empty())
                cold(8);
            else
                s.set_centres(best);
            chain(std::max(20, budget / 5), 8);
        }
        if (p_.gamma > 0 && !best.empty() && !W.none()) {
            // Children are whole orbits: the points of the orbits that are given up anyway are free. Try to get rid of one
            // of these orbits at a time.
            eval(W, reps);
            const int limit = std::max(6, (int)(p_.gamma * budget));
            for (int spent = 0, q = 0; spent < limit && reps.size() > 1 && !W.none();) {
                const int o = reps[reps.size() - 1 - q++ % reps.size()];
                for (int v : reps) seen[v] = 1;
                for (size_t i = 0; i < ids.size(); i++)
                    s.set_weight((int)i, B[ids[i]] ? 4 : orb[ids[i]] == o || !seen[orb[ids[i]]] ? 1 : 0);
                for (int v : reps) seen[v] = 0;
                const double before = bestcost;
                s.set_centres(best);
                std::vector<gls::Centre> cur = best;
                long cu = s.uncovered_weight();
                for (int i = 0; i < 4 && cu > 0 && bestcost >= before; i++) {
                    s.set_centres(cur);
                    s.swap_move(rng);
                    s.anneal(rng, p_.rsteps, 0.1f, 0.01f);
                    used++, spent++;
                    Bits cov;
                    uncovered_all(s.best_centres(), cov);
                    consider(s.best_centres(), cov);
                    if (s.best_uncovered() <= cu) cu = s.best_uncovered(), cur = s.best_centres();
                }
                if (cu == 0 && bestcost >= before) spent++;  // cannot happen often; keeps the loop finite
                if (bestcost < before) eval(W, reps), q = 0;
            }
        }
        lsruns_ += used;
        tl = now() - tl;
        {
            std::lock_guard<std::mutex> l(fmu_);
            lst_ += tl;
        }
        if (p_.effort > 0 || p_.adapt > 0) used = 1 + (long)(1e5 * (cpu() - cpu0));  // costs in units of 10 microseconds
        st.used = used;
        st.left = best.empty() ? -1 : W.count();
        if (lib_) {
            if (!best.empty() && W.count() < seen_left) {
                Bits cov;
                uncovered_all(best, cov);
                lib_->add(best, R_.A0.minus(cov));
            }
            st.imgs = std::make_shared<const std::vector<ImageRef>>(refs);
        }
        if (!best.empty() && rg) {
            Bits cov;
            if (!W.none()) for (size_t i = nearest.size(); i-- > 0;) uncovered_all(nearest[i].c, cov), ring_put(nearest[i].c, cov);
            uncovered_all(best, cov);
            ring_put(best, cov);
        } else if (!best.empty()) {
            pool_put(best, rng);
        }
        if (!best.empty() && W.none()) {
            st.kind = 'c', st.data = enc(best);
            return st;
        }
        if (p_.ksub > 0 && lib_ && lib_->size() && !best.empty() && depth_of(nd) >= 2) {
            // The attempt may cost a part of what the children would cost: their number times the mean cost of a node of the next depth.
            const int left = (int)W.count();
            const double each = node_cost(depth_of(nd) + 1), most = std::min(p_.ksub, std::max(p_.kleast, p_.kshare * (double)kids * (each < 0 ? 0.4 : each)));
            const int kd = std::min(depth_of(nd), KD - 1), kb = kid_bin(1.0 + left);
            bool hope;  // attempts at such nodes succeed often enough
            {
                std::lock_guard<std::mutex> l(kcmu_);
                hope = kwon_[kd][kb] + 1 >= p_.khope * (ktry_[kd][kb] + 2);
            }
            if (left <= p_.kleft && (hope || rng.below(30) == 0)) {
                const LearnStats q = learn_close(nd, A, B, &refs, most, rng);
                std::lock_guard<std::mutex> l(kcmu_);
                ktry_[kd][kb]++, kwon_[kd][kb] += q.status == 1;
                ktried_++, ktime_ += q.secs;
                kall_.add(q);
                if (q.status == 1) {
                    kdone_++, kdtime_ += q.secs, kdep_[std::min(depth_of(nd), KD - 1)]++;
                    st.kind = 's', st.data = q.record, st.used = 1 + (long)(1e5 * (cpu() - cpu0));
                    return st;
                }
                kfail_[std::min(depth_of(nd), KD - 1)]++;
            }
        }
        if (lib_ && lib_->size() && !best.empty() && (depth_of(nd) <= p_.greedy || (p_.gkids > 0 && kids >= (size_t)p_.gkids && p_.gfrac * left_cost(depth_of(nd), (int)st.left) > 0.05))) {
            st.orb = orb;
            st.t1 = cpu() - cpu0;
            if (greedy_children(nd, A, B, orb, refs, rng, st, (double)kids)) {
                gnodes_++;
                st.used = 1 + (long)(1e5 * (cpu() - cpu0));
                st.t2 = cpu() - cpu0;
                return st;
            }
            st.kid.clear(), st.reps.clear();
        }
        if (wl && !best.empty() && cand.size() > 0) {
            // In turn: covers whose uncovered points make cheap children (repairs with the prices as weights), then covers for the children of
            // the best set, which correct the prices.
            const double t0 = cpu(), cost_now = 1e-5 * expected_cost(np, true) * std::pow((double)std::max<size_t>(1, kids), std::max(p_.kpow, 1.0));
            const double most = std::max(std::min(p_.wmax, p_.wshare * cost_now), depth_of(nd) <= p_.wdepth ? p_.wsec * std::pow(p_.wdec, depth_of(nd)) : 0);
            std::vector<int> ids2, w2;
            A.each([&](int v) { ids2.push_back(v); });
            std::vector<int> rr;
            auto again = [&] {  // the sets by the present prices
                for (auto& q : cand) q.cost = eval(q.W, rr);
                std::sort(cand.begin(), cand.end(), [](const Cand& a, const Cand& b) { return a.cost < b.cost; });
            };
            auto children_of = [&](const Bits& H) {  // true: some price has changed
                eval(H, rr);
                bool changed = false;
                for (int v : std::vector<int>(rr)) {
                    if (tried[v] || cpu() - t0 > most) continue;
                    tried[v] = 1, changed = true;
                    const Bits a = A.minus(far_k_[v]);
                    std::vector<std::pair<int, size_t>> o;
                    for (size_t j = 0; j < left.size(); j++) o.push_back({left[j].u.count_and(a), j});
                    const size_t m = std::min<size_t>(o.size(), 3);
                    std::partial_sort(o.begin(), o.begin() + m, o.end());
                    std::vector<int> ia;
                    a.each([&](int x) { ia.push_back(x); });
                    Polish mm(U_.n, U_.V, U_.pt, U_.dist, ia, std::vector<int>(ia.size(), 1), nb, R_.k, open_, D_, U_.amax);
                    mm.ext = p_.ext;
                    int low = 1 << 20;
                    for (size_t i = 0; i < m && low; i++) {
                        mm.set_centres(left[o[i].second].c);
                        mm.run(p_.wtry, rng, [&](const std::vector<gls::Centre>& c, const std::vector<int>& un) {
                            if ((int)un.size() < low) low = (int)un.size(), own[v] = std::make_shared<std::vector<gls::Centre>>(c);
                            return un.empty();
                        });
                    }
                    if (lib_ && low) {
                        std::vector<uint8_t> weight(U_.V, 0);
                        a.each([&](int x) { weight[x] = 1; });
                        std::vector<ImageRef> r1;
                        if (const int u = picture(weight, &refs, p_.wimg, rng, r1, 4); u < low) {
                            Bits l;
                            low = u, own[v] = std::make_shared<std::vector<gls::Centre>>(picture_cover(r1[0], a, l));
                        }
                    }
                    if (m) guess[v] = std::min(guess[v], std::min(low, o[0].first));
                }
                return changed;
            };
            again();
            while (cpu() - t0 < most && !cand[0].W.none()) {
                for (int q = 0; q < 6 && children_of(cand[0].W); q++) again();
                if (cpu() - t0 >= most) break;
                w2.clear();
                double high = 0;
                P.each([&](int v) { if (orb[v] == v) high = std::max(high, price(v) * std::pow(cost[v], p_.wslope)); });
                for (int v : ids2) w2.push_back(B[v] ? 1000 : 1 + (int)(99 * price(orb[v]) * std::pow(cost[orb[v]], p_.wslope) / high));
                Polish mw(U_.n, U_.V, U_.pt, U_.dist, ids2, w2, nb, R_.k, open_, D_, U_.amax);
                mw.ext = p_.ext;
                std::vector<std::vector<gls::Centre>> st0;
                if (lib_) {
                    std::vector<uint8_t> weight(U_.V, 0);
                    P.each([&](int v) { weight[v] = (uint8_t)(1 + (int)(59 * price(orb[v]) * std::pow(cost[orb[v]], p_.wslope) / high)); });
                    B.each([&](int v) { weight[v] = 255; });
                    std::vector<ImageRef> r1;
                    picture(weight, &refs, 5 * p_.wimg, rng, r1, 12);
                    for (auto& i : r1) {
                        Bits u;
                        const auto c = picture_cover(i, A, u);
                        leaves(c, u);
                        if (st0.size() < 3) st0.push_back(c);
                    }
                }
                for (auto& q : cand) if (!q.c.empty() && st0.size() < 6) st0.push_back(q.c);
                for (auto& c : st0) {
                    if (cpu() - t0 >= most) break;
                    mw.set_centres(c);
                    mw.run(1000, rng, [&](const std::vector<gls::Centre>& x, const std::vector<int>& un) {
                        Bits u;
                        for (int p : un) u.set(ids2[p]);
                        leaves(x, u);
                        return enough();
                    });
                }
                again();
            }
            again();
            for (auto& q : cand) if (!q.c.empty()) {
                best = q.c, W = q.W, bestcost = q.cost;
                break;
            }
            looks_++;
        }
        st.t1 = cpu() - cpu0;
        // choose the cheapest hitting set
        char kind = 0;
        std::string data;
        double bc = 1e300;
        if (!best.empty()) bc = wmore > 1 ? eval_most(W, wmore - 1, reps, 1e300) : eval(W, reps), kind = 'c', data = enc(best);
        B.each([&](int v) {
            if (far_m_[v].meets(B)) return;
            double c = eval(far_m_[v] & P, r2);
            keep(c, far_m_[v] & P, 'e', v, [] { return std::vector<gls::Centre>(); });
            if (c < bc) bc = c, reps = r2, kind = 'e', data = std::to_string(v);
        });
        if (!R_.nomax) compat.minus(A).each([&](int x) {
            double c = eval(far_k_[x] & P, r2);
            keep(c, far_k_[x] & P, 'm', x, [] { return std::vector<gls::Centre>(); });
            if (c < bc) bc = c, reps = r2, kind = 'm', data = std::to_string(x);
        });
        for (auto& [size, sp, v] : dense) {
            const double c = eval_most(far_m_[v] & P, sp, r2, bc);
            if (c < bc) bc = c, reps = r2, kind = 'd', data = std::to_string(v);
        }
        if (p_.piv > 0 && np >= p_.piv)
            P.each([&](int x) {
                if (orb[x] != x) return;
                Bits H = far_k_[x] & P;
                H.set(x);
                const double c = eval(H, r2, bc);
                if (c < bc) bc = c, reps = r2, kind = 'x', data = std::to_string(x);
            });
        if (!kind || (kind != 'c' && best.empty() && P.none())) {
            // B alone could not be covered and no rule gives a hitting set
            st.kind = 'u', st.data = "-";
            return st;
        }
        st.warm = best.empty() ? nd.warm : std::make_shared<std::vector<gls::Centre>>(best);
        Covers fam;
        if (p_.fam > 0) {
            for (auto& q : cand) if (q.kind == 'c') {  // q.W may be only a part of the points that q.c leaves
                Bits cov;
                uncovered_all(q.c, cov);
                fam.push_back(std::make_shared<Cover>(Cover{cov, q.c}));
            }
            if (nd.fam) {  // those of the parent that are still good, up to twice the number
                std::vector<std::pair<int, size_t>> o;
                for (size_t i = 0; i < nd.fam->size(); i++) if (B.count_minus((*nd.fam)[i]->cov) <= p_.slack) o.push_back({A.count_minus((*nd.fam)[i]->cov), i});
                std::sort(o.begin(), o.end());
                for (size_t i = 0; i < o.size() && (int)fam.size() < 2 * p_.fam; i++) fam.push_back((*nd.fam)[o[i].second]);
            }
            st.fam = std::make_shared<const Covers>(fam);
        }
        if (strong && cand.size() > 1) {
            double low = 1e300;
            std::vector<int> rr;
            if ((int)cand.size() > p_.strong) cand.resize(p_.strong);
            for (auto& q : cand) {
                eval(q.W, rr);
                double total = 0;
                std::vector<std::shared_ptr<std::vector<gls::Centre>>> kid;
                Bits Q = A;
                std::vector<int> T = nd.S;
                T.push_back(0);
                for (int r : rr) {
                    Bits a = Q, b, c;
                    T.back() = r;
                    kid.push_back(nullptr);
                    if (rules(T, Bits(), a, b, c)) {
                        const std::vector<gls::Centre>* at = !q.c.empty() ? &q.c : &best;
                        int least = 1 << 30;
                        for (auto& f : fam) if (const int u = a.count_minus(f->cov) + 3 * b.count_minus(f->cov); u < least) least = u, at = &f->c;
                        const auto& from = *at;
                        total += from.empty() || !quick(a, b, nb, from, rng, kid.back()) ? 1 + expected_cost(a.count_minus(b)) : 1;
                    } else {
                        total += 0.1;
                    }
                    if (total >= low) break;
                    for (int x = head[r]; x >= 0; x = nxt[x]) Q.reset(x);
                }
                if (total < low) low = total, kind = q.kind, data = q.kind == 'c' ? enc(q.c) : std::to_string(q.v), reps = rr, st.kid = kid;
            }
            strong_++;
        }
        if (wl) {
            st.kid.clear();
            for (int v : reps) st.kid.push_back(own[v]);
        }
        st.kind = kind, st.data = data, st.reps = reps, st.orb = orb;
        st.t2 = cpu() - cpu0;
        return st;
    }

    void expand_and_write(Node& nd, Bits& A, Bits& B, Bits& compat, gls::Rng& rng, std::vector<Node>& local, std::deque<CoverP>& recent) {
        const double t = now();
        const double c0 = cpu();
        if (p_.subat > 0 && (int)nd.S.size() >= p_.subat && A.count_minus(B) <= p_.subp) {
            Apart ap;
            const double t1 = now();
            if (p_.pairs > 0 && p_.iso && nd.forb && A.count_minus(B) >= p_.pairs) ap = excluded_pairs(nd, A);
            long np = 0;
            for (auto& [a, ex] : ap) np += ex.count();
            const double t2 = now() - t1;
            More more;
            const bool hard = p_.trip > 0 && p_.iso && nd.forb && A.count_minus(B) >= p_.pairs;
            if (hard) more.triples = [&] { return excluded_triples(nd, A, ap); }, more.confs = earlier(nd);
            const SubResult q = close_subtree(nd.S, A, p_.sublim, rng, ap.empty() ? nullptr : &ap, hard ? &more : nullptr);
            std::unique_lock<std::mutex> l(submu_);
            sub_ += q.stats, (q.status == 1 ? subok_ : subno_)++;
            if (p_.dump == 14 && q.status != 1) {
                std::string h;
                for (int i = 0; i < U_.V; i += 4) h += "0123456789abcdef"[A[i] + 2 * A[i + 1] + 4 * A[i + 2] + 8 * A[i + 3]];
                std::printf("HARD %s %s %s\n", nd.path.c_str(), join(nd.S).c_str(), h.c_str());
            }
            if (p_.dump == 14)
                std::printf("SUB %s |S|=%zu |A|=%d: %d, %ld cubes, %.3f s, %ld pairs in %.3f s, %ld triples in %.3f s, %ld clauses, %ld copies of %ld maps in %.3f s (search %.3f, sat %.3f, table %.3f); %ld tried, %ld limits, %ld divided, %ld given, %ld used, %ld searches, %ld found, %d cores, %ld conflicts, depth %d, proof %zu; %s\n",
                            nd.path.c_str(), nd.S.size(), A.count(), q.status, q.stats.cubes, q.stats.secs, np / 2, t2, q.triples, q.ttri, q.stats.triples, q.stats.copies, q.stats.maps, q.stats.tcopy, q.stats.tsearch, q.stats.tsat, q.stats.ttable, q.stats.tried, q.stats.limits, q.stats.divided, q.stats.given, q.stats.used,
                            q.stats.searches, q.stats.found, q.stats.cores, q.stats.conflicts, q.stats.depth, q.proof.size(), join(nd.S).c_str());
            if (q.status == 1) {
                if (!fam_) fam_ = std::fopen((dir_ + "/" + R_.name + ".fam").c_str(), "a");
                std::string b = "= " + (nd.path.empty() ? std::string("/") : nd.path) + " " + std::to_string(q.proof.size()) + " " + std::to_string(q.cores.size() + q.bigs.size() + q.excluded.size()) + "\n";
                for (auto& f : q.proof) b += enc(f) + "\n";
                for (auto& c : q.cores) b += "! " + join(c) + "\n";
                for (auto& c : q.bigs) b += "% " + join(c) + "\n";
                for (auto& [i, y] : q.excluded) b += "~ " + std::to_string(i) + " " + join(y) + "\n";
                std::fwrite(b.data(), 1, b.size(), fam_), std::fflush(fam_);
                l.unlock();
                write(nd.path, 'S', std::to_string(q.proof.size()) + (q.triples || !q.excluded.empty() ? "t" : ap.empty() ? "" : "p"), {});  // p: the pairs were used, t: pairs and triples
                bycover_++;
                return finish(nd, 1 + (long)(1e5 * q.stats.secs));
            }
        }
        if (!bench_.empty()) return finish(nd, 0, true);  // only the nodes of the list
        if (p_.dump == 99 && nd.path == p_.only) {  // experiments: the sets of one node
            auto hex = [&](const Bits& X) {
                std::string s;
                for (int i = 0; i < U_.V; i += 4) {
                    int q = 0;
                    for (int j = 0; j < 4 && i + j < U_.V; j++) q |= X[i + j] << j;
                    s += "0123456789abcdef"[q];
                }
                return s;
            };
            std::printf("NODE %s %d %d %s %s\n", nd.path.empty() ? "." : nd.path.c_str(), A.count(), B.count(), hex(A).c_str(), hex(B).c_str());
            std::fflush(stdout);
            std::_Exit(0);
        }
        if (p_.cdl > 0 && nd.path == p_.only) {
            const LearnStats q = learn_close(nd, p_.cdl, rng);
            if (q.opened) std::printf("LEARN open %.0f times: %.0f -> %.0f\n", q.opened, q.obefore / q.opened, q.oafter / q.opened);
            std::printf("LEARN %s |P|=%d: %s %.3f s; pairs %ld + %ld; covers %ld: %ld of %ld in stock, %ld at the start, %ld repaired, mean size %.1f, needed %ld; models %ld of mean size %.1f, branches %ld, conflicts %ld; seconds: pairs %.3f (excluded %.3f) stock %.3f start %.3f solver %.3f images %.3f repairs %.3f\n",
                        nd.path.c_str(), q.vars, q.status == 1 ? "CLOSED" : q.status == 0 ? "NO COVER" : "limit", q.secs, q.bin, q.expairs, q.covers, q.stocked, q.seen, q.start, q.polished, q.sumh / std::max(1l, q.covers), q.needed,
                        q.models, q.sumq / std::max(1l, q.models), q.paths, q.conflicts, q.tpairs, q.tex, q.tstock, q.tpre, q.tsat, q.timg, q.tpol);
            std::fflush(stdout);
            stop_ = true;
        }
        Step st = p_.units ? expand_units(nd, A, B, compat, rng, recent) : expand(nd, A, B, compat, rng);
        if (st.kind == 'u' && p_.tdepth) {
            all_balls() = true;
            st = p_.units ? expand_units(nd, A, B, compat, rng, recent) : expand(nd, A, B, compat, rng);
            all_balls() = false;
        }
        if (p_.finish > 0 && st.reps.empty() && (st.kind == 'c' || st.kind == 't')) {
            std::vector<std::vector<gls::Centre>> from = {dec(st.data)};
            if (nd.fam) for (auto& f : *nd.fam) from.push_back(f->c);
            for (size_t i = 0; i < ring().e.size() && i < 40; i++) from.push_back(ring().e[ring().e.size() - 1 - i].c);
            Proof pr;
            const bool ok = complete(nd.S, A, B, from, rng, p_.finish, pr);
            std::lock_guard<std::mutex> l(fmu_);
            std::printf("LEAF %s |S|=%zu |P|=%d: %s, l=%d, %zu families, %d searches, %d bad pairs, %.4f s\n", nd.path.c_str(), nd.S.size(), A.count_minus(B), ok ? "ok" : "OPEN", pr.ell, pr.f.size(), pr.searches, pr.pairs, pr.secs);
        }
        if (!st.reps.empty() && A.count_minus(B) <= p_.clause) {
            const double c1 = cpu();
            const CegarResult q = close_by_clauses(nd.S, A, p_.cegar > 0 ? p_.cegar : 60, rng);
            cln_++, clset_ += q.iters, clst_ += q.useful, clfd_ += q.found, clcore_ += q.cores, clconf_ += q.conflicts;
            if (p_.dump == 9) std::printf("SAT %zu |S|=%zu |P|=%d: %d, %ld sets, store %ld used %ld, found %ld, %ld conflicts, solver %.3f covers %.3f table %.3f before %.3f all %.3f, cores %ld new %ld\n", nd.path.size() / 2, nd.S.size(),
                                          A.count_minus(B), q.status, q.iters, q.stored, q.useful, q.found, q.conflicts, q.tsat, q.tcov, q.tset, c1 - c0, cpu() - c0, q.cores, q.news);
            if (q.status == 1) {
                write(nd.path, 's', "-", {});
                bycover_++;
                return finish(nd, st.used + q.iters);
            }
            cllim_++;
        }
        forced_ += st.units;
        nd.wleft = std::max(0, (int)st.left);
        if (st.kind == 'c' && p_.slack == 0 && !p_.tri) {  // the record must be right: the cover leaves nothing but points of the orbits of the representatives
            Bits cov;
            uncovered_all(dec(st.data), cov);
            Bits H = A.minus(cov), Q;
            for (int r : st.reps) for (int v = 0; v < U_.V; v++) if (st.orb[v] == r) Q.set(v);
            if (H.meets(B) || H.count_minus(Q)) std::fprintf(stderr, "wrong cover at node %s\n", nd.path.c_str()), std::abort();
        }
        write(nd.path, st.kind, st.data, st.reps);
        if (log_) {
            std::lock_guard<std::mutex> l(omu_);
            std::fprintf(log_, "%d %d %d %ld %c %zu %.4f %d %d %s %.3f %.3f %.3f\n", depth_of(nd), A.count(), B.count(), st.used, st.kind, st.reps.size(),
                         now() - t, st.first, st.left, nd.path.empty() ? "/" : nd.path.c_str(), 1e3 * (st.t0 - c0), 1e3 * st.t1, 1e3 * st.t2);
            if (p_.logkids && !st.reps.empty()) std::fprintf(log_, "KIDS %s %s\n", nd.path.empty() ? "/" : nd.path.c_str(), st.kest.empty() ? "-" : join(st.kest).c_str());
            if (p_.logkids) std::fflush(log_);
        }
        if (st.kind == 'u') {
            unresolved_++;
            {
                std::lock_guard<std::mutex> l(omu_);
                std::string f = dir_ + "/" + R_.name + ".unresolved";
                if (std::FILE* g = std::fopen(f.c_str(), "a")) {
                    std::vector<int> b, pp;
                    B.each([&](int v) { b.push_back(v); });
                    A.minus(B).each([&](int v) { pp.push_back(v); });
                    std::fprintf(g, "%s B=%s P=%s\n", nd.path.c_str(), join(b).c_str(), join(pp).c_str());
                    std::fclose(g);
                }
            }
            done_cost(nd.sub, st.used);
        } else if (st.reps.empty()) {
            (st.kind == 'r' ? byrule_ : bycover_)++;
            bypool_ += st.pool;
            finish(nd, st.used);
        } else {
            kinds_[st.kind == 'c' ? 0 : st.kind == 'e' ? 1 : st.kind == 'm' ? 2 : 3]++;
            push_children(nd, st.reps, A, st.orb, st.warm, local, A.count_minus(B), st.used, p_.units ? B : Bits(), st.cl, st.kid, st.fam, st.dead, st.imgs, st.kest, st.found);
        }
        if ((p_.max_nodes && nodes_ - replayed_ >= p_.max_nodes) || (p_.max_rounds && lsruns_ >= p_.max_rounds)) {
            std::lock_guard<std::mutex> l(mu_);
            if (pending_ > 1) stop_ = true;  // else this was the last node: the tree is complete
            cv_.notify_all();
        }
    }

    // Nodes expanded by earlier dives: all dives of one estimate walk in the same tree.
    std::unordered_map<std::string, std::pair<Step, double>> cache_;
    std::mutex cmu_;

    // One dive of estimate(); returns the depth of the path.
    int dive(gls::Rng& rng, double& nodes, double& rounds, double& secs) {
        struct Level {
            int np;
            double w, rounds;
            bool expanded;
        };
        std::vector<Level> path;
        Node nd;
        nd.S = R_.S0;
        nd.A = R_.A0;
        double w = 1;
        while (true) {
            Bits A = nd.A, B, compat;
            nodes += w;
            if (!rules(nd.S, nd.F, A, B, compat)) break;
            Step st;
            double t = -1;
            {
                std::lock_guard<std::mutex> l(cmu_);
                auto it = cache_.find(nd.path);
                if (it != cache_.end()) st = it->second.first, t = it->second.second;
            }
            if (t < 0) {
                t = now();
                std::deque<CoverP> recent;
                if (p_.units) std::fprintf(stderr, "no estimates with units=1\n"), std::exit(2);
                st = expand(nd, A, B, compat, rng);
                t = now() - t;
                std::lock_guard<std::mutex> l(cmu_);
                cache_[nd.path] = {st, t};
            }
            secs += w * t;
            rounds += w * st.used;
            path.push_back({A.count_minus(B), w, (double)st.used, !st.reps.empty()});
            if (st.reps.empty()) break;
            std::vector<Node> ch;
            std::vector<double> g;
            double sum = 0;
            for (Node& c : children(nd, st.reps, A, st.orb, st.warm)) {
                c.imgs = st.imgs;
                Bits a = c.A, b, q;
                if (rules(c.S, a, b, q)) {
                    g.push_back(expected_cost(a.count_minus(b)));
                    sum += g.back();
                    ch.push_back(std::move(c));
                } else {
                    nodes += w;
                }
            }
            if (ch.empty()) break;
            for (double& x : g) x = 0.9 * x / sum + 0.1 / ch.size();
            double u = rng.unit();
            size_t i = 0;
            while (i + 1 < ch.size() && u >= g[i]) u -= g[i++];
            w /= g[i];
            nd = std::move(ch[i]);
        }
        double below = 0;
        for (size_t i = path.size(); i-- > 0;) {
            below += path[i].w * path[i].rounds;
            if (path[i].expanded) add_cost(path[i].np, below / path[i].w);
        }
        return (int)path.size() - 1;
    }

    void status(bool last) {
        std::map<int, long> dummy;
        long pend;
        {
            std::lock_guard<std::mutex> l(mu_);
            pend = pending_;
        }
        std::string lev;  // not a share of the work: a level with few unfinished branches shows where the run sits
        for (int d = 1; d <= LEVELS && made_[d]; d++)
            lev += " " + std::to_string(d) + ":" + std::to_string(over_[d]) + "/" + std::to_string(made_[d]);
        std::string kl;
        for (int d = 2; d < KD; d++) if (kdep_[d] + kfail_[d] > 0) kl += " " + std::to_string(d) + ":" + std::to_string(kdep_[d]) + "/" + std::to_string(kdep_[d] + kfail_[d]);
        if (ktried_) {  // means of a call of learn_close
            char m[400];
            const double q = 1.0 / (double)ktried_;
            std::snprintf(m, sizeof m, " (covers %.0f: %.0f from the stock of %.0f thousand, %.0f at the start; needed %.0f; %.0f models, %.1f thousand conflicts; ms: pairs %.0f stock %.0f first images %.0f solver %.0f spare %.1f (%.1f covers) images %.0f repairs %.0f)",
                          q * kall_.covers, q * kall_.stocked, 1e-3 * stock_.size, q * kall_.start, (double)kall_.needed / std::max(1l, kdone_), q * kall_.models, 1e-3 * q * kall_.conflicts,
                          1e3 * q * kall_.tpairs, 1e3 * q * kall_.tstock, 1e3 * q * (kall_.tpre - kall_.tpairs - kall_.tstock), 1e3 * q * kall_.tsat, 1e3 * q * kall_.tlend, q * (double)kall_.lent, 1e3 * q * kall_.timg, 1e3 * q * kall_.tpol);
            kl += m;
            if (sa_nodes_) {
                std::snprintf(m, sizeof m, " (annealing: %ld nodes, %.3f s each, %.0f million moves, price of the children %.2f -> %.2f s)", sa_nodes_, sa_time_ / (double)sa_nodes_, 1e-6 * (double)sa_moves_, sa_before_ / (double)sa_nodes_, sa_after_ / (double)sa_nodes_);
                kl += m;
            }
            if (snodes_) {
                std::snprintf(m, sizeof m, " (children from the stock: %ld nodes, %.1f children, ms: before %.0f prices %.0f; closed by a cover of the stock: %ld)", snodes_, (double)skids_ / (double)snodes_, 1e3 * sfirst_ / (double)snodes_, 1e3 * sprice_ / (double)snodes_, sclosed_.load());
                kl += m;
            }
        }
        char b[2800];
        std::snprintf(b, sizeof b,
                      "%s %s C=%d t=%.2fs root=%.2fs nodes=%ld closed=%ld (cover %ld, of them pool %ld, early repair %ld, repair %ld, annealing %ld; rules %ld) c/e/m=%ld/%ld/%ld "
                      "pending=%ld depth<=%d share=%.3g branches done/known by depth%s; library=%ld closed by images=%ld of %ld, %.0f s; children in turn=%ld; solver closed %ld of %ld, %.0f of %.0f s, by depth%s; forced=%ld without search=%ld, heavy=%ld rounds=%ld slope=%.4f replayed=%ld unresolved=%ld%s",
                      R_.name.c_str(), open_ ? "open" : "closed", C_, last ? end_s_ : seconds(), root_s_.load(), nodes_.load(), closed_.load(), bycover_.load(),
                      bypool_.load(), early_.load(), repaired_.load(), polished_.load(), byrule_.load(), kinds_[0].load(), kinds_[1].load(), kinds_[2].load(), pend, maxdepth_.load(),
                      frac_, lev.c_str(), lib_ ? (long)lib_->size() : 0l, pictured_.load(), picnodes_.load(), tpic_.load(), gnodes_.load(), kdone_, ktried_, kdtime_, ktime_, kl.c_str(), forced_.load(), looked_.load(), heavy_.load(), lsruns_.load(), slope(), replayed_.load(), unresolved_.load(),
                      last ? (unresolved_ ? " UNRESOLVED" : stop_ ? " STOPPED" : " CLOSED") : "");
        std::string f = dir_ + "/status.txt";
        if (std::FILE* g = p_.status ? std::fopen(f.c_str(), "w") : nullptr) {
            std::fprintf(g, "%s\n", b);
            std::fclose(g);
        }
        line_ = b;
    }

    void monitor(bool verbose) {
        double lp = now(), lf = now(), ls = now();
        const uint64_t awake = born_;  // the training counts, too
        while (!done_) {
            std::this_thread::sleep_for(std::chrono::milliseconds(50));
            if (p_.max_secs > 0 && !stop_ && 1e-9 * (double)(clock_gettime_nsec_np(CLOCK_UPTIME_RAW) - awake) > p_.max_secs) {
                stop_ = true;
                cv_.notify_all();
            }
            if (lib_ && now() - ls > 60) ls = now(), lib_->save(library_file());
            if (now() - lf > 2) {
                lf = now();
                {
                    std::lock_guard<std::mutex> l(omu_);
                    std::fflush(out_);
                }
                if (stop_file()) {
                    stop_ = true;
                    cv_.notify_all();
                }
                status(false);
            }
            if (verbose && now() - lp > 30) {
                lp = now();
                std::printf("  .. %s\n", line_.c_str());
                std::fflush(stdout);
            }
        }
    }

   public:
    std::string line_;
};

}  // namespace gt
