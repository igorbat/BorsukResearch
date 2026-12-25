// Grünbaum problem on {-1,0,1}^n (stored shifted to {0,1,2}^n): every V of squared diameter k is covered by C balls of
// squared radius k/4?
// Roots (k, m, z): V is inclusion-maximal of squared diameter <= k; s in V has the least squared eccentricity m, and among
// such points the least (order=min) or the largest (order=max) number z of zero coordinates. Up to a symmetry of the cube
// s = (0^z, (-1)^(n-z)). So V lies in {v : d2(v, s) <= m}, every v in V has a partner in V at d2 >= m, and at d2 >= m + 1
// if v comes before s in the order. k/4 <= m <= k by the triangle inequality.
//
// Pass 1: all roots, `threads` of them at a time, each on one thread and stopped after `first` rounds of local search.
// Pass 2: the unfinished roots one after another on all threads (pass2=0: only list them).
// est=N: no search, only an estimate of the unfinished trees from N random dives per root.
//
// usage: gtern <dir> n C open|closed [order=min|max] [k= kmin= kmax= m= z=] [D=30] [threads=7] [first=3000] [pass2=0|1]
//              [est=N] [estsec=S] [rsteps= rmin= rmax= beta= celim= max_nodes= seed= quiet]
//              [iso=E] [dict=FILE] [maxorb= dcap= rpolish=] [maxsec=S] [total=S]
// dict: ball types from ball_types.cpp, %k in the name stands for the squared diameter. maxsec: limit for one root, total: for
// the whole program; the same command continues from the certificate files.
#include <fstream>
#include <functional>

#include "gtree.h"
#include "report.h"

int main(int argc, char** argv) {
    if (argc < 5) return std::fprintf(stderr, "usage: gtern <dir> n C open|closed [key=value ...]\n"), 2;
    const std::string dir = argv[1];
    const int n = std::atoi(argv[2]), C = std::atoi(argv[3]);
    const bool open = std::string(argv[4]) == "open";
    gt::Params p;
    int k0 = 1, k1 = 4 * n, ms = 0, zs = -1, D = 30, est = 0;
    long first = 3000;
    double estsec = 60, total = 1e9;
    bool verbose = true, small_first = true, pass2 = true;
    double samp = 0;                     // samp=T: no search, stratified samples of the trees for T seconds per root
    int swid = 32, sskip = 1, srep = 4;  // width of a stratum; samples that only warm up the statistics, per thread; nodes for a stratum
    std::set<std::string> names;         // roots=FILE: only the roots named there
    // the subtree solver (sub.h) and what it is told
    const std::map<std::string, std::function<void(double)>> more = {
        {"subat", [&](double v) { p.subat = (int)v; }}, {"subp", [&](double v) { p.subp = (int)v; }}, {"sublim", [&](double v) { p.sublim = v; }},
        {"substore", [&](double v) { p.substore = (int)v; }}, {"pairs", [&](double v) { p.pairs = (int)v; }}, {"trip", [&](double v) { p.trip = v; }},
        {"utop", [&](double v) { p.sub.top = (int)v; }}, {"uconf", [&](double v) { p.sub.conf = (long)v; }}, {"ufirst", [&](double v) { p.sub.first = (int)v; }},
        {"ubatch", [&](double v) { p.sub.batch = (int)v; }}, {"ucand", [&](double v) { p.sub.cand = (int)v; }}, {"ualpha", [&](double v) { p.sub.alpha = v; }},
        {"ustarts", [&](double v) { p.sub.starts = (int)v; }}, {"umoves", [&](double v) { p.sub.moves = (int)v; }}, {"upmoves", [&](double v) { p.sub.pmoves = (int)v; }},
        {"utries", [&](double v) { p.sub.tries = (int)v; }}, {"usplit", [&](double v) { p.sub.split = (int)v; }}, {"umax", [&](double v) { p.sub.maximal = v != 0; }},
        {"ucap", [&](double v) { p.sub.cap = (int)v; }}, {"umaxcores", [&](double v) { p.sub.maxcores = (int)v; }}, {"ucare", [&](double v) { p.sub.care = v; }},
        {"uafter", [&](double v) { p.sub.after = (int)v; }}, {"ulazy", [&](double v) { p.sub.lazy = v != 0; }}, {"ucalm", [&](double v) { p.sub.calm = (int)v; }},
        {"uglue", [&](double v) { p.sub.sat.glue = (int)v; }}, {"ukeep", [&](double v) { p.sub.sat.keep = (int)v; }}, {"umore", [&](double v) { p.sub.sat.more = (int)v; }},
        {"udeep", [&](double v) { p.sub.sat.deep = v != 0; }}, {"uphase", [&](double v) { p.sub.sat.phase = (int)v; }},
        {"rkeep", [&](double v) { p.rkeep = (int)v; }}, {"prior", [&](double v) { p.prior = v; }}, {"slice", [&](double v) { p.slice = (int)v; }}, {"sfix", [&](double v) { p.sfix = (int)v; }}, {"images", [&](double v) { p.images = (int)v; }}, {"imin", [&](double v) { p.imin = (int)v; }}, {"ishare", [&](double v) { p.ishare = v; }},
        {"icap", [&](double v) { p.icap = (int)v; }}, {"wimg", [&](double v) { p.wimg = v; }}, {"greedy", [&](double v) { p.greedy = (int)v; }}, {"gsec", [&](double v) { p.gsec = v; }}, {"gdec", [&](double v) { p.gdec = v; }},
        {"gpow", [&](double v) { p.gpow = v; }}, {"gkids", [&](double v) { p.gkids = (int)v; }}, {"cdl", [&](double v) { p.cdl = v; }}, {"cphase", [&](double v) { p.cphase = (int)v; }}, {"cbatch", [&](double v) { p.cbatch = (int)v; }}, {"clong", [&](double v) { p.clong = (int)v; }},
              {"cimg", [&](double v) { p.cimg = v; }}, {"cstock", [&](double v) { p.cstock = (int)v; }}, {"ashare", [&](double v) { p.ashare = v; }}, {"cspare", [&](double v) { p.cspare = (int)v; }}, {"logkids", [&](double v) { p.logkids = v != 0; }}, {"csample", [&](double v) { p.csample = (int)v; }}, {"cflat", [&](double v) { p.cflat = v; }}, {"csa", [&](double v) { p.csa = (int)v; }}, {"cuse", [&](double v) { p.cuse = (int)v; }}, {"cprior", [&](double v) { p.cprior = v; }}, {"rounds", [&](double v) { p.rounds = (int)v; }}, {"crowd", [&](double v) { p.crowd = v; }}, {"gprice", [&](double v) { p.gprice = v; }}, {"akeep", [&](double v) { p.akeep = (int)v; }}, {"amin", [&](double v) { p.amin = v; }}, {"amax", [&](double v) { p.amax = v; }}, {"aexact", [&](double v) { p.aexact = v; }}, {"sdepth", [&](double v) { p.sdepth = (int)v; }}, {"shits", [&](double v) { p.shits = (int)v; }}, {"sfill", [&](double v) { p.sfill = v; }},
              {"slook", [&](double v) { p.slook = (int)v; }}, {"scand", [&](double v) { p.scand = (int)v; }}, {"kfirst", [&](double v) { p.kfirst = v; }}, {"epow", [&](double v) { p.epow = v; }}, {"ebase", [&](double v) { p.ebase = v; }}, {"cglue", [&](double v) { p.cglue = (int)v; }}, {"ckeep", [&](double v) { p.ckeep = (int)v; }}, {"crestart", [&](double v) { p.crestart = (int)v; }}, {"cdecay", [&](double v) { p.cdecay = v; }}, {"stockfile", [&](double v) { p.stockfile = v != 0; }}, {"stock", [&](double v) { p.stock = v; }}, {"ksub", [&](double v) { p.ksub = v; }}, {"kleft", [&](double v) { p.kleft = v; }}, {"kshare", [&](double v) { p.kshare = v; }}, {"kleast", [&](double v) { p.kleast = v; }}, {"cpre", [&](double v) { p.cpre = v; }}, {"cbal", [&](double v) { p.cbal = v; }}, {"cstart", [&](double v) { p.cstart = (int)v; }}, {"climit", [&](double v) { p.climit = (int)v; }}, {"cpol", [&](double v) { p.cpol = v; }}, {"plan", [&](double v) { p.plan = v; }}, {"pdec", [&](double v) { p.pdec = v; }}, {"pmore", [&](double v) { p.pmore = v; }}, {"khope", [&](double v) { p.khope = v; }}, {"peach", [&](double v) { p.peach = v; }}, {"gfrac", [&](double v) { p.gfrac = v; }}, {"train", [&](double v) { p.train = v; }}, {"tnode", [&](double v) { p.tnode = v; }}, {"tdeep", [&](double v) { p.tdeep = (int)v; }}, {"gcand", [&](double v) { p.gcand = v; }}, {"gshare", [&](double v) { p.gshare = v; }}, {"shakes", [&](double v) { p.shakes = (int)v; }}, {"again", [&](double v) { p.again = (int)v; }},
        {"wlook", [&](double v) { p.wlook = (int)v; }}, {"wpow", [&](double v) { p.wpow = v; }}, {"wslope", [&](double v) { p.wslope = v; }},
        {"wmin", [&](double v) { p.wmin = v; }}, {"wdepth", [&](double v) { p.wdepth = (int)v; }}, {"wsec", [&](double v) { p.wsec = v; }},
        {"wshare", [&](double v) { p.wshare = v; }}, {"wmax", [&](double v) { p.wmax = v; }}, {"wdec", [&](double v) { p.wdec = v; }}, {"wtry", [&](double v) { p.wtry = (int)v; }},
        {"topsec", [&](double v) { p.topsec = v; }}, {"topd", [&](double v) { p.topd = (int)v; }}, {"topdec", [&](double v) { p.topdec = v; }},
        {"samp", [&](double v) { samp = v; }}, {"swid", [&](double v) { swid = (int)v; }}, {"sskip", [&](double v) { sskip = (int)v; }}, {"srep", [&](double v) { srep = (int)v; }},
        {"dump", [&](double v) { p.dump = (int)v; }}, {"ddepth", [&](double v) { p.ddepth = (int)v; }}};
    for (int i = 5; i < argc; i++) {
        std::string a = argv[i];
        size_t e = a.find('=');
        std::string key = a.substr(0, e), val = e == std::string::npos ? "1" : a.substr(e + 1);
        double v = std::atof(val.c_str());
        if (key == "ilib") p.ilib = val;
        else if (key == "dict2") p.dict2 = val;
        else if (key == "k") k0 = k1 = (int)v;
        else if (key == "kmin") k0 = (int)v;
        else if (key == "kmax") k1 = (int)v;
        else if (key == "m") ms = (int)v;
        else if (key == "z") zs = (int)v;
        else if (key == "order" && (val == "min" || val == "max")) small_first = val == "min";
        else if (key == "threads") p.threads = (int)v;
        else if (key == "first") first = (long)v;
        else if (key == "pass2") pass2 = v != 0;
        else if (key == "est") est = (int)v;
        else if (key == "estsec") estsec = v;
        else if (key == "rsteps") p.rsteps = (long)v;
        else if (key == "rmin") p.rmin = (int)v;
        else if (key == "rmax") p.rmax = (int)v;
        else if (key == "beta") p.beta = v;
        else if (key == "celim") p.celim = v;
        else if (key == "piv") p.piv = (int)v;
        else if (key == "max_nodes") p.max_nodes = (long)v;
        else if (key == "seed") p.seed = (uint64_t)v;
        else if (key == "iso") p.iso = (int)v;
        else if (key == "gamma") p.gamma = v;
        else if (key == "rlen") p.rlen = (int)v;
        else if (key == "dict") p.dict = val;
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
        else if (key == "only") p.only = val;
        else if (key == "bench") p.bench = val;
        else if (key == "cnf") p.cnf = val;
        else if (key == "total") total = v;
        else if (key == "rwarm") p.rwarm = (int)v;
        else if (key == "maxsec") p.max_secs = v;
        else if (key == "nodelog") p.nodelog = v != 0;
        else if (key == "D") D = (int)v;
        else if (key == "quiet") verbose = false;
        else if (auto it = more.find(key); it != more.end()) it->second(v);
        else if (key == "roots") {
            std::ifstream f(val);
            for (std::string s; f >> s;) names.insert(s);
            if (names.empty()) return std::fprintf(stderr, "no roots in %s\n", val.c_str()), 2;
        }
        else return std::fprintf(stderr, "unknown option %s\n", a.c_str()), 2;
    }
    setvbuf(stdout, nullptr, _IOLBF, 0);
    mkdir(dir.c_str(), 0755);
    unlink((dir + "/STOP").c_str());
    gt::Universe U(n, 2);
    std::vector<int> zeros(U.V), sz(n + 1);
    for (int x = 0; x < U.V; x++) zeros[x] = (int)std::count(U.pt[x].begin(), U.pt[x].end(), 1);
    for (int z = 0; z <= n; z++) {
        std::vector<int> c(n, 0);
        std::fill(c.begin(), c.begin() + z, 1);
        sz[z] = U.code(c);
    }
    std::vector<gt::Root> roots;
    int empty = 0;
    for (int k = k0; k <= std::min(k1, 4 * n); k++) {
        if (std::find(U.dist.begin(), U.dist.end(), k) == U.dist.end()) continue;  // not a squared distance
        for (int m = (k + 3)/4; m <= k; m++)
            for (int z = 0; z <= n; z++) {
                if ((ms && m != ms) || (zs >= 0 && z != zs)) continue;
                gt::Root R;
                R.k = k, R.m = m, R.S0 = {sz[z]};
                R.name = "t" + std::to_string(n) + "_k" + std::to_string(k) + "_m" + std::to_string(m) + "_z" + std::to_string(z);
                if (!names.empty() && !names.count(R.name)) continue;
                R.extra = small_first ? " order=min" : " order=max";
                R.need.resize(U.V);
                bool ecc = false;
                for (int x = 0; x < U.V; x++) {
                    const int d = U.d2(x, sz[z]);
                    if (d <= m) R.A0.set(x);
                    ecc |= d == m;
                    R.need[x] = m + (small_first ? zeros[x] < z : zeros[x] > z);
                }
                if (ecc)
                    roots.push_back(std::move(R));
                else  // no point at squared distance m from s: rule R2 closes the root
                    empty++;
            }
    }
    if (samp > 0) {
        for (const auto& R : roots) report(gt::Solver(U, R, C, open, D, p, dir).sample(samp, swid, sskip, srep), R.name);
        return 0;
    }
    if (est) {
        double tot = 0;
        for (const auto& R : roots) {
            gt::Solver S(U, R, C, open, D, p, dir);
            const auto e = S.estimate(est, estsec);
            tot += e.secs;
            std::printf("EST %s |L|=%d dives=%ld nodes=%.3g rounds=%.3g thread-seconds=%.3g +- %.2g depth<=%d wall=%.0fs\n",
                        R.name.c_str(), R.A0.count(), e.dives, e.nodes, e.rounds, e.secs, e.err, e.depth, S.seconds());
        }
        std::printf("TOTAL thread-seconds=%.3g\n", tot);
        return 0;
    }
    const double t0 = gt::now();
    std::vector<double> frac(roots.size(), 1);
    std::vector<char> res(roots.size(), 0);
    std::mutex mu;
    std::atomic<size_t> next{0};
    std::atomic<bool> stop{false};
    size_t done = 0;
    long nodes = 0;
    auto limit = [&](gt::Params& q) {  // false: the time of the program is over
        const double left = total - (gt::now() - t0);
        if (q.max_secs <= 0 || q.max_secs > left) q.max_secs = left;
        return left > 0.5;
    };
    auto small = [&] {
        for (size_t i; !stop && (i = next++) < roots.size();) {
            gt::Params q = p;
            q.threads = 1, q.max_rounds = first, q.status = false;
            if (!limit(q)) break;
            gt::Solver S(U, roots[i], C, open, D, q, dir);
            const int r = S.run(false);
            if (S.stop_file()) stop = true;
            std::lock_guard<std::mutex> l(mu);
            res[i] = (char)r, frac[i] = S.fraction(), nodes += S.nodes_;
            if (verbose || r != 1) std::printf("|L|=%d %s\n", roots[i].A0.count(), S.line_.c_str());
            if (++done % 100 == 0 || done == roots.size())
                std::printf("pass 1: %zu of %zu roots, t=%.0fs, %ld nodes\n", done, roots.size(), gt::now() - t0, nodes);
        }
    };
    std::vector<std::thread> th;
    if (first > 0) for (int t = 0; t < p.threads; t++) th.emplace_back(small);  // first=0: no pass 1
    for (auto& t : th) t.join();
    std::vector<size_t> hard;
    for (size_t i = 0; i < roots.size(); i++)
        if (res[i] != 1) hard.push_back(i);
    std::sort(hard.begin(), hard.end(), [&](size_t a, size_t b) { return frac[a] > frac[b]; });
    std::printf("pass 1 done: %zu of %zu roots are not closed, t=%.0fs\n", hard.size(), roots.size(), gt::now() - t0);
    for (size_t i : hard) std::printf("  left: %s\n", roots[i].name.c_str());
    if (pass2)
        for (size_t i : hard) {
            gt::Params q = p;
            if (stop || !limit(q)) break;
            gt::Solver S(U, roots[i], C, open, D, q, dir);
            res[i] = (char)S.run(verbose);
            std::printf("|L|=%d %s\n", roots[i].A0.count(), S.line_.c_str());
            if (S.stop_file()) stop = true;
        }
    if (stop) return std::printf("STOPPED\n"), 1;
    const bool all = std::all_of(res.begin(), res.end(), [](char r) { return r == 1; });
    std::printf("n=%d C=%d %s, %zu roots (%d of them empty): %s, t=%.0fs\n", n, C, open ? "open" : "closed",
                roots.size() + empty, empty, all ? "ALL PROCESSED ROOTS CLOSED" : "NOT CLOSED", gt::now() - t0);
    return all ? 0 : 1;
}
