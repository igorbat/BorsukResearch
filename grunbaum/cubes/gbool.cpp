// Grünbaum problem on {0,1}^n: every V of Hamming diameter k is covered by C balls of diameter sqrt(k)?
// Roots: lenses L(k, m), ceil(k/2) <= m <= k: 0 has the least eccentricity m, t = 1^m 0^(n-m) is at distance m.
// usage: gbool <dir> n C open|closed [k=..] [m=..] [threads=7] [beta=..] [rmax=..] [celim=..] [max_nodes=..] ...
// The directory holds one certificate per lens; the same command continues an interrupted run. STOP file: graceful stop.
#include "gtree.h"
#include "report.h"

// Claim 3: the pairs of the types before ty, a point of weight k and one of weight < 2 ty + 1 at distance k - 1, do not occur in V.
static void earlier_types(const gt::Universe& U, int k, int ty, gt::Root& R) {
    R.apart.assign(U.V, gt::Bits());
    for (int x = 0; x < U.V; x++) for (int z = 0; z < U.V; z++) {
        const int a = __builtin_popcount(x), b = __builtin_popcount(z);
        if (__builtin_popcount(x ^ z) == k - 1 && ((a == k && b < 2 * ty + 1 && (b & 1)) || (b == k && a < 2 * ty + 1 && (a & 1)))) R.apart[x].set(z);
    }
}

// Claim J of the parity proof (verify_parity.py): for a core K (C1 = 0) every V of distances <= k that contains K is covered by C balls; for a maximal
// set M (C1 > 0) every V whose points of the parity of M lie in M, see close_joint(). Lines of the file: "name M T R", the points separated by commas, "-" for none; T: points of V, R: points that are not in V. The families of a closed problem are appended to DIR/cores.fam; problems found there are skipped.
static int joint(const gt::Universe& U, const std::string& file, const std::string& dir, int k, int C, bool open, int D, const gt::Params& p, double maxsec, int threads, int C1, bool talk) {
    const std::string out = dir + "/cores.fam";
    std::set<std::string> done;
    if (std::FILE* f = std::fopen(out.c_str(), "r")) {  // a block counts when its last line is there
        std::string l, name;
        long left = 0;
        for (int ch; (ch = std::fgetc(f)) != EOF;) {
            if (ch != '\n') { l += (char)ch; continue; }
            if (l[0] == '=') name = l.substr(2, l.find(' ', 2) - 2), left = std::atol(&l[l.find(' ', 2)]);
            else left--;
            if (!left) done.insert(name);
            l.clear();
        }
        std::fclose(f);
        if (!l.empty()) if (std::FILE* g = std::fopen(out.c_str(), "a")) std::fputc('\n', g), std::fclose(g);
    }
    struct Job { std::string name; std::vector<int> K, T, R; };
    auto numbers = [](const char* q) {
        std::vector<int> v;
        for (; *q && *q != '-'; q++) {
            v.push_back(std::atoi(q));
            while (q[1] && *q != ',') q++;
        }
        return v;
    };
    std::vector<Job> jobs;
    std::FILE* f = std::fopen(file.c_str(), "r");
    if (!f) return std::perror(file.c_str()), 2;
    static char a[200], b[20000], c1[20000], c2[20000];  // name, M, points of V, removed points; "-": none
    long all = 0;
    while (std::fscanf(f, "%199s %19999s %19999s %19999s", a, b, c1, c2) == 4) {
        all++;
        if (done.count(a)) continue;
        jobs.push_back({a, numbers(b), numbers(c1), numbers(c2)});
    }
    std::fclose(f);
    std::FILE* g = std::fopen(out.c_str(), "a");
    std::atomic<size_t> next{0};
    std::atomic<long> ok{0}, bad{0};
    std::mutex mu;
    double secs = 0, worst = 0;
    const uint64_t t0 = clock_gettime_nsec_np(CLOCK_UPTIME_RAW);  // time awake: sleep of the laptop does not count
    auto passed = [&] { return 1e-9 * (double)(clock_gettime_nsec_np(CLOCK_UPTIME_RAW) - t0); };
    std::vector<std::thread> th;
    for (int t = 0; t < threads; t++)
        th.emplace_back([&, t] {
            gls::Rng rng(p.seed * 1000003 + t * 7919);
            for (size_t i; (i = next++) < jobs.size() && passed() < maxsec;) {
                gt::Root R;
                R.k = k, R.m = 0, R.rooted = true, R.free = 0, R.name = "core", R.nomax = true, R.S0 = R.ref = jobs[i].K;
                for (int x = 0; x < U.V; x++) {
                    bool in = true;
                    for (int y : jobs[i].K) in &= __builtin_popcount(x ^ y) <= k;
                    if (in) R.A0.set(x);
                }
                if (C1) R.S0.clear(), R.ref.clear();
                gt::Solver S(U, R, C, open, D, p, dir);
                gt::Solver::SubResult r;
                if (C1) {
                    const auto t1 = passed();
                    auto q = S.close_joint(jobs[i].K, jobs[i].T, jobs[i].R, C1, p.sublim, rng);
                    r.status = q.status, r.proof = q.proof, r.stats = q.stats;
                    if (talk) std::printf("J %s |M|=%zu |A|=%d: %d, %.3f s, %ld cubes, depth %d (search %.3f, table %.3f; side: %ld searches %.3f s), %d points left out, proof %zu\n", jobs[i].name.c_str(), jobs[i].K.size(),
                                          q.A, q.status, passed() - t1, q.stats.cubes, q.stats.depth, q.stats.tsearch, q.stats.ttable, q.side.searches, q.side.tsearch, q.out, q.proof.size());
                    r.stats.secs = passed() - t1;
                } else {
                    r = S.close_root(p.sublim, rng);
                }
                std::lock_guard<std::mutex> l(mu);
                secs += r.stats.secs, worst = std::max(worst, r.stats.secs);
                if (r.status == 1 && r.cores.empty()) {
                    std::string o = "= " + jobs[i].name + " " + std::to_string(r.proof.size()) + " 0\n";
                    for (auto& c : r.proof) o += S.encoded(c) + "\n";
                    std::fwrite(o.data(), 1, o.size(), g), std::fflush(g), ok++;
                } else {
                    std::printf("NOT CLOSED %s: %d, %zu cores, %.1f s\n", jobs[i].name.c_str(), r.status, r.cores.size(), r.stats.secs), bad++;
                }
                if ((ok + bad) % 200 == 0) std::printf("  .. %ld of %zu, %ld not closed, %.0f thread-seconds, worst %.1f s, t=%.0f s\n", ok + bad, jobs.size(), (long)bad, secs, worst, passed());
            }
        });
    for (auto& t : th) t.join();
    std::fclose(g);
    std::printf("claim J: %ld cores, %ld were ready, %ld closed now, %ld not closed, %ld left; %.0f thread-seconds, worst %.1f s, t=%.0f s\n", all, all - (long)jobs.size(), (long)ok, (long)bad,
                (long)jobs.size() - ok - bad, secs, worst, passed());
    return ok == (long)jobs.size() ? 0 : 1;
}

int main(int argc, char** argv) {
    if (argc < 5) return std::fprintf(stderr, "usage: gbool <dir> n C open|closed [key=value ...]\n"), 2;
    const std::string dir = argv[1];
    const int n = std::atoi(argv[2]), C = std::atoi(argv[3]);
    const bool open = std::string(argv[4]) == "open";
    gt::Params p;
    int k0 = 1, k1 = n, ms = 0, D = 60;
    bool verbose = true;
    std::vector<int> T0, Tt;  // all partners of 0, and of T0[0] besides 0
    bool closet = false;
    int deg = 1, near = -1;
    bool half = false, one = false, own = false, nomax = false;
    std::string cores;  // claim J: the file of the cores
    double jsec = 1e9;
    int c1 = 0;
    int side = 0, cen = -1, claim = 0, fast = 0, ty = 0, real = 0;
    static gt::CoreLibrary lib;
    std::string cnf, nodesf;
    std::vector<std::vector<int>> log;
    std::vector<int> nodeS, S0L;
    int clq = 0;
    std::string nodeA;
    bool both = true;
    std::vector<int> SX;
    std::string beta;
    int sub = -1;  // experiments: the subcube of all x <= sub is covered already
    double samp = 0;           // samp=T: no search, stratified samples of the trees for T seconds per lens
    int swid = 16, sskip = 1, srep = 4;  // width of a stratum; samples that only warm up the statistics, per thread; nodes for a stratum
    int est = 0;  // est=N: no search, only an estimate of the trees from N random dives per lens (at most estsec seconds)
    double estsec = 60;
    for (int i = 5; i < argc; i++) {
        std::string a = argv[i];
        size_t e = a.find('=');
        std::string key = a.substr(0, e);
        double v = e == std::string::npos ? 1 : std::atof(a.c_str() + e + 1);
        if (key == "k") k0 = k1 = (int)v;
        else if (key == "kmin") k0 = (int)v;
        else if (key == "kmax") k1 = (int)v;
        else if (key == "m") ms = (int)v;
        else if (key == "threads") p.threads = (int)v;
        else if (key == "rsteps") p.rsteps = (long)v;
        else if (key == "rmin") p.rmin = (int)v;
        else if (key == "rmax") p.rmax = (int)v;
        else if (key == "beta") p.beta = v;
        else if (key == "celim") p.celim = v;
        else if (key == "piv") p.piv = (int)v;
        else if (key == "deep") p.deep = (int)v;
        else if (key == "pool") p.pool_cap = (int)v;
        else if (key == "images") p.pool_images = (int)v;
        else if (key == "max_nodes") p.max_nodes = (long)v;
        else if (key == "seed") p.seed = (uint64_t)v;
        else if (key == "iso") p.iso = (int)v;
        else if (key == "gamma") p.gamma = v;
        else if (key == "rlen") p.rlen = (int)v;
        else if (key == "units") p.units = (int)v;
        else if (key == "hmax") p.hmax = (int)v;
        else if (key == "clcap") p.clcap = (int)v;
        else if (key == "late") p.late = (int)v;
        else if (key == "recent") p.recent = (int)v;
        else if (key == "tdepth") p.tdepth = (int)v;
        else if (key == "tless") p.tless = (int)v;
        else if (key == "rwarm") p.rwarm = (int)v;
        else if (key == "maxsec") p.max_secs = v;
        else if (key == "full") p.full = (int)v;
        else if (key == "dict") p.dict = a.substr(e + 1);
        else if (key == "maxorb") p.maxorb = v;
        else if (key == "dcap") p.dcap = (int)v;
        else if (key == "rpolish") p.rpolish = (int)v;
        else if (key == "learn") p.learn = (int)v;
        else if (key == "meb") p.meb = (int)v;
        else if (key == "strong") p.strong = (int)v;
        else if (key == "fam") p.fam = (int)v;
        else if (key == "ext") p.ext = (int)v;
        else if (key == "wb") p.wb = (int)v;
        else if (key == "effort") p.effort = v;
        else if (key == "lone") p.lone = (int)v;
        else if (key == "kpow") p.kpow = v;
        else if (key == "ring") p.ring = (int)v;
        else if (key == "adapt") p.adapt = v;
        else if (key == "tmin") p.tmin = v;
        else if (key == "tmax") p.tmax = v;
        else if (key == "dmin") p.dmin = (int)v;
        else if (key == "smoves") p.smoves = (int)v;
        else if (key == "smin") p.smin = v;
        else if (key == "pre") p.pre = (int)v;
        else if (key == "prepool") p.prepool = (int)v;
        else if (key == "grow") p.grow = (int)v;
        else if (key == "look") p.look = (int)v;
        else if (key == "only") p.only = a.substr(e + 1);
        else if (key == "nodelog") p.nodelog = v != 0;
        else if (key == "est") est = (int)v;
        else if (key == "estsec") estsec = v;
        else if (key == "samp") samp = v;
        else if (key == "deg") deg = (int)v;
        else if (key == "own") own = v != 0;
        else if (key == "nomax") nomax = v != 0;
        else if (key == "half") half = v != 0;
        else if (key == "halves") p.he = p.ho = (int)v, p.modes = true;
        else if (key == "he") p.he = (int)v, p.modes = true;
        else if (key == "ho") p.ho = (int)v, p.modes = true;
        else if (key == "whole") p.whole = v != 0;
        else if (key == "sub") sub = (int)v;
        else if (key == "cegar") p.cegar = v;
        else if (key == "lib") p.cg.lib = v != 0 ? &lib : nullptr, lib.say = v == 2;
        else if (key == "clause") p.clause = (int)v;
        else if (key == "claim") claim = (int)v;
        else if (key == "cores") cores = a.substr(e + 1);
        else if (key == "jsec") jsec = v;
        else if (key == "c1") c1 = (int)v;
        else if (key == "ty") ty = (int)v;
        else if (key == "tri") p.tri = v != 0;
        else if (key == "sigma") p.sigma = v != 0;
        else if (key == "two") p.two = v != 0;
        else if (key == "tfam") p.tfam = (int)v;
        else if (key == "tmoves") p.tmoves = (int)v;
        else if (key == "tdict") p.tdict = (int)v;
        else if (key == "finish") p.finish = v;
        else if (key == "fast") fast = (int)v;
        else if (key == "fbudget") p.fast.budget = (long)v;
        else if (key == "fstarts") p.fast.starts = (int)v;
        else if (key == "fmoves") p.fast.moves = (int)v;
        else if (key == "fcand") p.fast.cand = (int)v;
        else if (key == "falpha") p.fast.alpha = v;
        else if (key == "cnf") cnf = a.substr(e + 1), p.cg.log = &log;
        else if (key == "sphase") p.cg.sat.phase = (int)v;
        else if (key == "sglue") p.cg.sat.glue = (int)v;
        else if (key == "skeep") p.cg.sat.keep = (int)v;
        else if (key == "smore") p.cg.sat.more = (int)v;
        else if (key == "sdeep") p.cg.sat.deep = v != 0;
        else if (key == "nodes") nodesf = a.substr(e + 1);
        else if (key == "cslack") p.cg.slack = (int)v;
        else if (key == "ddepth") p.ddepth = (int)v;
        else if (key == "real") real = (int)v;
        else if (key == "subat") p.subat = (int)v;
        else if (key == "subp") p.subp = (int)v;
        else if (key == "model") p.model = v;
        else if (key == "sublim") p.sublim = v;
        else if (key == "substore") p.substore = (int)v;
        else if (key == "pairs") p.pairs = (int)v;
        else if (key == "trip") p.trip = v;
        else if (key == "quad") p.sub.quad = (int)v;
        else if (key == "qsec") p.qsec = v;
        else if (key == "qmaps") p.qmaps = (int)v;
        else if (key == "utop") p.sub.top = (int)v;
        else if (key == "uconf") p.sub.conf = (long)v;
        else if (key == "ufirst") p.sub.first = (int)v;
        else if (key == "ubatch") p.sub.batch = (int)v;
        else if (key == "ucand") p.sub.cand = (int)v;
        else if (key == "ualpha") p.sub.alpha = v;
        else if (key == "ustarts") p.sub.starts = (int)v;
        else if (key == "umoves") p.sub.moves = (int)v;
        else if (key == "upmoves") p.sub.pmoves = (int)v;
        else if (key == "utries") p.sub.tries = (int)v;
        else if (key == "usplit") p.sub.split = (int)v;
        else if (key == "uslack") p.sub.slack = (int)v;
        else if (key == "uglue") p.sub.sat.glue = (int)v;
        else if (key == "ukeep") p.sub.sat.keep = (int)v;
        else if (key == "umore") p.sub.sat.more = (int)v;
        else if (key == "udeep") p.sub.sat.deep = v != 0;
        else if (key == "uphase") p.sub.sat.phase = (int)v;
        else if (key == "ubig") p.sub.big = v != 0;
        else if (key == "umax") p.sub.maximal = v != 0;
        else if (key == "ulcap") p.sub.lcap = (int)v;
        else if (key == "ucap") p.sub.cap = (int)v;
        else if (key == "ueffort") p.sub.effort = (int)v;
        else if (key == "uquick") p.sub.quick = (int)v;
        else if (key == "umaxcores") p.sub.maxcores = (int)v;
        else if (key == "ueff") p.sub.eff = v;
        else if (key == "umost") p.sub.most = v;
        else if (key == "ucare") p.sub.care = v;
        else if (key == "uafter") p.sub.after = (int)v;
        else if (key == "ulazy") p.sub.lazy = v != 0;
        else if (key == "ucalm") p.sub.calm = (int)v;
        else if (key == "sure") p.cg.sure = v != 0;
        else if (key == "ctries") p.cg.tries = (int)v;
        else if (key == "slack") p.slack = (int)v;
        else if (key == "store") p.store = (int)v;
        else if (key == "batch") p.cg.batch = (int)v;
        else if (key == "cstarts") p.cg.starts = (int)v;
        else if (key == "cmoves") p.cg.moves = (int)v;
        else if (key == "cpmoves") p.cg.pmoves = (int)v;
        else if (key == "ccap") p.cg.cap = (int)v;
        else if (key == "clq") clq = (int)v;
        else if (key == "both") both = v != 0;
        else if (key == "nodeA") nodeA = a.substr(e + 1);
        else if (key == "cen") cen = (int)v;
        else if (key == "side") side = (int)v;
        else if (key == "given") beta = a.substr(e + 1);
        else if (key == "one") one = v != 0;
        else if (key == "core") p.core = (int)v;
        else if (key == "hshare") p.hshare = v;
        else if (key == "near") near = (int)v;
        else if (key == "closet") closet = v != 0;
        else if (key == "T0" || key == "Tt" || key == "SX" || key == "nodeS" || key == "S0") {
            for (size_t i = e + 1; i < a.size(); i++) {
                (key == "T0" ? T0 : key == "Tt" ? Tt : key == "SX" ? SX : key == "S0" ? S0L : nodeS).push_back(std::atoi(&a[i]));
                while (i < a.size() && a[i] != ',') i++;
            }
        }
        else if (key == "swid") swid = (int)v;
        else if (key == "sskip") sskip = (int)v;
        else if (key == "srep") srep = (int)v;
        else if (key == "D") D = (int)v;
        else if (key == "quiet") verbose = false;
        else if (key == "dump") p.dump = (int)v;
        else return std::fprintf(stderr, "unknown option %s\n", a.c_str()), 2;
    }
    setvbuf(stdout, nullptr, _IOLBF, 0);
    mkdir(dir.c_str(), 0755);
    unlink((dir + "/STOP").c_str());
    gt::Universe U(n, 1);
    if (!cores.empty()) return joint(U, cores, dir, k0, C, open, D, p, jsec, p.threads, c1, p.dump == 14);
    if (!nodesf.empty()) {  // experiments: nodes of a tree, one after another in one thread: the points S and the set A
        std::FILE* f = std::fopen(nodesf.c_str(), "r");
        char a[2000], b[2000];
        while (std::fscanf(f, "%1999s %1999s", a, b) == 2) {
            gt::Root R;
            R.k = k0, R.m = 0, R.rooted = true, R.free = 0, R.name = "node", R.nomax = true;
            for (const char* q = a; *q && *a != '-'; q++) {
                R.S0.push_back(std::atoi(q));
                while (q[1] && *q != ',') q++;
            }
            R.ref = R.S0;
            for (int x = 0; x < U.V; x++) {
                const char c = b[x/4];
                if ((c <= '9' ? c - '0' : c - 'a' + 10) >> (x & 3) & 1) R.A0.set(x);
            }
            if (claim == 3) earlier_types(U, k0, ty, R);
            for (int x = 0; x < U.V; x++) {
                const int w = __builtin_popcount(x);
                if (half ? (w - __builtin_popcount(R.S0[0])) % 2 == 0 : claim == 3 && (!x || (w % 2 == k0 % 2 && w <= k0))) R.world.set(x);
            }
            if (real == 2) {  // the whole subtree with one store
                gt::Solver S(U, R, C, open, D, p, dir);
                const auto [q, t] = S.test_sub(p.cegar > 0 ? p.cegar : 1e9, p.seed);
                std::printf("SUB |S|=%zu |A|=%d: %d, %ld cubes, %.3f s (search %.3f, sat %.3f, table %.3f); %ld tried, %ld limits, %ld divided, %ld used, %ld searches, %ld found, %d cores, %ld conflicts, depth %d, %d maximal sets, %d families of the library, %d long searches %.3f s; %s\n",
                            R.S0.size(), R.A0.count(), q, t.cubes, t.secs, t.tsearch, t.tsat, t.ttable, t.tried, t.limits, t.divided, t.used, t.searches, t.found, t.cores, t.conflicts, t.depth, t.bigs, t.lib, t.longs, t.tlong, a);
                continue;
            }
            if (real) {  // the whole subtree
                static int num = 0;
                R.name = "node" + std::to_string(num++);
                gt::Solver S(U, R, C, open, D, p, dir);
                const double c0 = (double)std::clock()/CLOCKS_PER_SEC;
                const int q = S.run(false);
                std::printf("REAL |S|=%zu |A|=%d: %d, %ld nodes, %.3f s; clauses: %ld nodes (%ld limits), %ld sets, %ld of the store, %ld found, %ld cores, %ld conflicts; %s\n", R.S0.size(), R.A0.count(), q, (long)S.nodes_,
                            (double)std::clock()/CLOCKS_PER_SEC - c0, (long)S.cln_, (long)S.cllim_, (long)S.clset_, (long)S.clst_, (long)S.clfd_, (long)S.clcore_, (long)S.clconf_, a);
                continue;
            }
            gt::Solver S(U, R, C, open, D, p, dir);
            const gt::CegarResult q = S.test_clauses(p.cegar, p.seed);
            std::printf("|S|=%zu |A|=%d: %s, %ld sets, store %ld used %ld, found %ld, %ld conflicts, %.2f s (solver %.2f, covers %.2f, table %.2f), cores %ld new %ld exact %ld %.2f s; %s\n", R.S0.size(), q.vars, q.status == 1 ? "CLOSED" : "limit", q.iters, q.stored,
                        q.useful, q.found, q.conflicts, q.secs, q.tsat, q.tcov, q.tset, q.cores, q.news, q.exact, q.texact, a);
        }
        return 0;
    }
    bool all = true;
    for (int k = k0; k <= k1; k++)
        for (int m = half ? 2 : (k + 1)/2; m <= k; m++) {
            if (ms && m != ms) continue;
            if (half && (m % 2 || m == k)) continue;  // distances inside a half are even
            const int t = (1 << m) - 1;
            gt::Root R;
            R.k = k, R.m = m, R.S0 = {0, t}, R.sw = m == k ? t : 0;
            R.name = "n" + std::to_string(n) + "_k" + std::to_string(k) + "_m" + std::to_string(m);
            for (int x = 0; x < U.V; x++)
                if (__builtin_popcount(x) <= m && __builtin_popcount(x ^ t) <= k) R.A0.set(x);
            if (one) {  // experiments: E contains 0, nothing else is known; t is in the other half
                R.S0 = {0}, R.m = 0, R.half = false, R.rooted = true, R.sw = 0, R.free = 0, R.ref = {0, t}, R.name += "_one";
                for (int x = 0; x < U.V; x++) if (__builtin_popcount(x ^ t) > k) R.A0.reset(x);
            }
            if (cen >= 0) {  // half problem: V = odd points; the vertex 0 has exactly the points T0 of V at distance > cen
                R.S0 = T0, R.A0 = gt::Bits(), R.world = gt::Bits(), R.ref = {0}, R.m = 0, R.half = false, R.rooted = true, R.sw = 0, R.free = (int)T0.size();
                R.name += "_c" + std::to_string(T0.size());
                for (int x = 0; x < U.V; x++) {
                    if (!(__builtin_popcount(x) & 1)) continue;
                    R.world.set(x);
                    bool ok = __builtin_popcount(x) <= cen || std::count(T0.begin(), T0.end(), x);
                    for (int y : T0) ok &= __builtin_popcount(x ^ y) <= k;
                    if (ok) R.A0.set(x);
                }
            }
            if (!S0L.empty()) {  // experiments: V contains S0L, a largest set of points at mutual distances m (clq: no larger one)
                R.S0 = S0L, R.A0 = gt::Bits(), R.sw = 0, R.all_free = true, R.name += "_w" + std::to_string(S0L.size());
                R.clq = clq;
                for (int x = 0; x < U.V; x++) {
                    bool ok = true;
                    for (int y : S0L) ok &= __builtin_popcount(x ^ y) <= k;
                    int far = 0;
                    for (int y : S0L) far += __builtin_popcount(x ^ y) >= m;
                    if (ok && (!clq || far < clq || (std::count(S0L.begin(), S0L.end(), x) && (int)S0L.size() <= clq))) R.A0.set(x);
                }
            }
            if (!nodeS.empty()) {  // experiments: V contains the even points nodeS, its even points lie in nodeA, the odd ones are free
                R.S0 = nodeS, R.ref = nodeS, R.A0 = gt::Bits(), R.m = 0, R.half = false, R.rooted = true, R.sw = 0, R.free = 0, R.name += "_node";
                for (int x = 0; x < U.V; x++) {
                    const char c = nodeA[x/4];
                    bool ok = (__builtin_popcount(x) & 1) ? both : ((c <= '9' ? c - '0' : c - 'a' + 10) >> (x & 3) & 1);
                    for (int y : nodeS) ok &= __builtin_popcount(x ^ y) <= k;
                    if (ok) R.A0.set(x);
                }
            }
            if (!SX.empty()) {  // experiments: one half (side = 0: even, 1: odd points) of the V that contain the points SX; beta: balls given for free
                R.S0.clear(), R.A0 = gt::Bits(), R.world = gt::Bits(), R.ref = SX, R.m = 0, R.half = false, R.rooted = true, R.sw = 0, R.free = 0;
                R.name += side ? "_O" : "_E";
                for (int x : SX) if ((__builtin_popcount(x) & 1) == side) R.S0.push_back(x);
                for (int x = 0; x < U.V; x++) {
                    bool ok = (__builtin_popcount(x) & 1) == side;
                    for (int y : SX) ok &= __builtin_popcount(x ^ y) <= k;
                    if (ok) R.A0.set(x), R.world.set(x);
                }
                const long T = gls::threshold(k, D, open);
                for (size_t j = 0; j + n <= beta.size(); j += n)
                    for (int x = 0; x < U.V; x++) {
                        long d = 0;
                        for (int i = 0; i < n; i++) {
                            const char c = beta[j + i];
                            const long t = (long)D * (x >> i & 1) - (c <= '9' ? c - '0' : c >= 'a' ? c - 'a' + 10 : c - 'A' + 36);
                            d += t * t;
                        }
                        if (d <= T) R.gratis.set(x);
                    }
                std::printf("%s: |S| = %zu, |A| = %d, free %d\n", R.name.c_str(), R.S0.size(), R.A0.count(), (R.A0 & R.gratis).count());
            }
            if (sub >= 0) for (int x = 0; x < U.V; x++) if (!(x & ~sub)) R.gratis.set(x);
            R.deg = deg, R.own = own && deg > 1;
            if (near >= 0) {  // 0 has the most neighbours (at distance 1) in V: they are e_0, ..., e_(near-1); no point has more
                R.near = near, R.rooted = true, R.sw = 0, R.free = 1;
                R.name += "_r" + std::to_string(near), R.extra += " near=" + std::to_string(near);
                const int in = (1 << near) - 1;
                R.ref = {0, in}, R.S0 = {0};
                for (int i = 0; i < near; i++) R.S0.push_back(1 << i);
                R.S0.push_back(t);
                for (int x = 0; x < U.V; x++) {
                    const int w = __builtin_popcount(x);
                    if ((w == 1 && !(x & in)) || (w == m && (x & in) != in)) R.A0.reset(x);
                }
            }
            if (deg > 1) R.name += "_d" + std::to_string(deg);
            if (!T0.empty() && cen < 0) {  // experiments: 0 has the partners T0 and no others; Tt: the same for t = T0[0] (0 included)
                R.S0 = {0};
                for (int x : T0) R.S0.push_back(x);
                R.rooted = true, R.sw = 0, R.name += "_p" + std::to_string(T0.size()), R.A0 = gt::Bits();
                for (int x : Tt) R.S0.push_back(x);
                for (int x = 0; x < U.V; x++) {
                    bool ok = __builtin_popcount(x) < m || std::count(T0.begin(), T0.end(), x);
                    if (!Tt.empty() || closet) ok &= __builtin_popcount(x ^ T0[0]) != k || x == 0 || std::count(Tt.begin(), Tt.end(), x);
                    for (int s : R.S0) ok &= __builtin_popcount(x ^ s) <= k;
                    if (ok) R.A0.set(x);
                }
                if (closet) R.name += "_q" + std::to_string(Tt.size() + 1);
            }
            if (half) {  // V = even points, maximal among them; distance <= k means <= k - 1 for odd k
                for (int x = 0; x < U.V; x++) if (__builtin_popcount(x) & 1) R.A0.reset(x); else R.world.set(x);
                R.half = m == k - 1 && !R.rooted, R.sw = R.half ? t : 0, R.name += "_h", R.extra += " half=1";
            }
            if (claim == 2) {  // E = points of odd weight, o = 0 in the other half, a point of E at distance 7 from o
                const int e = (1 << k) - 1;
                R.S0 = {0, e}, R.ref = {0}, R.free = 1, R.rooted = true, R.half = false, R.sw = 0, R.m = 0, R.A0 = gt::Bits(), R.world = gt::Bits(), R.extra_point = 0;
                R.name = "n" + std::to_string(n) + "_k" + std::to_string(k) + "_o", R.extra = "";
                R.world.set(0), R.A0.set(0);
                for (int x = 0; x < U.V; x++) {
                    if (!(__builtin_popcount(x) & 1)) continue;
                    R.world.set(x);
                    if (__builtin_popcount(x) <= k && __builtin_popcount(x ^ e) < k) R.A0.set(x);
                }
            }
            if (claim == 3) {  // o = 0; E: odd weights; e in E at distance 7 from o with a partner y (distance 6) of weight 2 ty + 1; ty = 4: no partner
                const int e = (1 << k) - 1;
                R.ref = {0}, R.rooted = true, R.half = false, R.sw = 0, R.m = 0, R.A0 = gt::Bits(), R.world = gt::Bits();
                R.name = "n" + std::to_string(n) + "_k" + std::to_string(k) + "_o" + std::to_string(ty), R.extra = "";
                R.S0 = {0, e}, R.free = 1;
                if (ty <= (k - 1) / 2) {
                    int y = 0;
                    for (int i = 0; i <= ty; i++) y |= 1 << i;
                    for (int i = 0; i < ty; i++) y |= 1 << (k + i);
                    R.S0.push_back(y), R.free = 2;
                }
                R.world.set(0), R.A0.set(0);
                earlier_types(U, k, ty, R);
                for (int x = 0; x < U.V; x++) {
                    if (!(__builtin_popcount(x) & 1)) continue;
                    R.world.set(x);
                    bool ok = __builtin_popcount(x) <= k;
                    for (size_t i = 1; i < R.S0.size(); i++) ok &= __builtin_popcount(x ^ R.S0[i]) < k && !R.apart[x][R.S0[i]];
                    if (ok) R.A0.set(x);
                }
                std::printf("type %d: %d points\n", ty, R.A0.count());
            }
            R.nomax = nomax;
            gt::Solver S(U, R, C, open, D, p, dir);
            if (est) {
                const auto e = S.estimate(est, estsec);
                std::printf("EST %s |L|=%d dives=%ld nodes=%.3g rounds=%.3g thread-seconds=%.3g +- %.2g depth<=%d wall=%.0fs\n",
                            R.name.c_str(), R.A0.count(), e.dives, e.nodes, e.rounds, e.secs, e.err, e.depth, S.seconds());
                continue;
            }
            if (fast) {
                S.test_fast(p.cegar > 0 ? p.cegar : 60, p.seed, fast);
                continue;
            }
            if (p.cegar > 0 && samp <= 0) {
                const gt::CegarResult q = S.test_clauses(p.cegar, p.seed);
                if (p.cg.log) {
                    std::FILE* f = std::fopen(cnf.c_str(), "w");
                    std::fprintf(f, "p cnf %d %zu\n", q.vars, p.cg.log->size());
                    for (auto& c : *p.cg.log) {
                        for (int l : c) std::fprintf(f, "%d ", l & 1 ? -(l/2 + 1) : l/2 + 1);
                        std::fprintf(f, "0\n");
                    }
                    std::fclose(f);
                }
                std::printf("CLAUSES %s |A|=%d: %s, %ld sets, %d traces, %d other balls, %ld conflicts, mean |H| %.1f, %.2f s (solver %.2f, covers %.2f), cores: %ld, new %ld, %ld exact tests %.2f s\n", R.name.c_str(), q.vars,
                            q.status == 1 ? "CLOSED" : q.status == 0 ? "core" : "limit", q.iters, q.traces, q.balls, q.conflicts, q.sumH/std::max(1L, q.iters), q.secs, q.tsat, q.tcov, q.cores, q.news, q.exact, q.texact);
                for (auto& t : lib.types) { std::printf("  type %zu points, seen %ld:", t.K.size(), t.seen); for (int x : t.K) std::printf(" %d", x); std::printf("\n"); }
                if (q.status == 0) { std::printf("  core of %zu points:", q.core.size()); for (int x : q.core) std::printf(" %d", x); std::printf("\n"); }
                continue;
            }
            if (samp > 0) {
                report(S.sample(samp, swid, sskip, srep), R.name);
                continue;
            }
            int r = S.run(verbose);
            all &= r == 1;
            std::printf("|L|=%d %s\n", R.A0.count(), S.line_.c_str());
            if (p.clause) std::printf("clauses: %ld nodes (%ld limits), %ld sets, %ld families of the store, %ld found, %ld cores, %ld conflicts\n", (long)S.cln_, (long)S.cllim_, (long)S.clset_, (long)S.clst_, (long)S.clfd_, (long)S.clcore_, (long)S.clconf_);
            if (p.subat) std::printf("subtrees: %ld closed, %ld not; %ld cubes, %.0f thread-seconds (search %.0f, sat %.0f, table %.0f), %ld families found, %ld given, %d cores, %ld conflicts\n", S.subok_, S.subno_, S.sub_.cubes,
                                     S.sub_.secs, S.sub_.tsearch, S.sub_.tsat, S.sub_.ttable, S.sub_.found, S.sub_.given, S.sub_.cores, S.sub_.conflicts);
            if (r == 0) return std::printf("STOPPED\n"), 1;
        }
    std::printf("n=%d C=%d %s: %s\n", n, C, open ? "open" : "closed", all ? "ALL PROCESSED ROOTS CLOSED" : "NOT CLOSED");
    return all ? 0 : 1;
}
