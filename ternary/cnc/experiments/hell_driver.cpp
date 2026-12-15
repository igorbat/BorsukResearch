// Драйвер «ада» {-1,0,1}^n (Борсук, N+1 цветов).
//
// Вход: список пар (n, d, k²) из файла (по умолчанию pairs_n8_hell.txt). Для пары:
//   start = первая вершина с num_zeros == d (d нулей в младших координатах, остальные −1),
//   типы стартового ребра (start, t), dist²(start,t) = k², под stab(start) = (S_d ⋉ Z2^d) × S_{n−d}:
//   тип = (z1, a0, a1): z1 ненулей t на нулевых координатах старта; a0 нулей и a1 плюс-единиц
//   t на (−1)-координатах старта. z1 + a0 + 4·a1 = k², a0 ≥ z1 (t не угловатее старта).
//   Обоснование: в минимальном контрпримере у самой угловатой вершины есть диаметральный сосед.
// Каждый тип = отдельный cube-and-conquer (cnc101.h) с base = {start, t}, линзой
// {v: dist² ≤ k² до обоих, num_zeros ≥ d} и дедупом под stab(base). Типы и пары — строго
// последовательно, каждый кейс на всех --cores. Пара закрыта, когда все её типы colorable.
//
// Resume: results.tsv хранит вердикты закрытых кейсов (пропускаются), текущий кейс
// поднимается из своего чекпоинта. STOP-файл в run-dir или SIGTERM — мягкая остановка.
//
// v2 (2026-12-09; v1 заморожен в ../v1/):
//  * фильтр чётности нулей при чётном k² (zero_parity_filter, core.h; --no-parity отключает):
//    минимальный контрпример связен и целиком лежит в классе чётности num_zeros старта;
//  * корневая фаза до деревьев: полная линза каждого кейса всех пар красится kissat-ом параллельно
//    (до --cores проб), лимиты по раундам --tl-root (раунд r пробует только UNKNOWN раунда r−1,
//    seed = r−1). SAT → модель проверяется здесь же (все вершины покрашены, ни одна пара на
//    dist² == k2 не одноцветна), раскраска пишется в certs/<кейс>.col, кейс закрыт без дерева.
//    UNSAT/UNKNOWN → дерево как в v1, без повторной пробы m=0. root.tsv хранит пробы для resume;
//  * UNKNOWN (таймаут) считается отдельно от UNSAT (sat_unknown в SNAPSHOT), по-прежнему
//    трактуется как «не красится»: таймаут стоит времени, но никогда не закрывает узел.
//
// v3 (2026-12-10; v2 заморожен в ../v2/):
//  * усиленное исключение ранних типов (core.h, Excl2; --no-excl2 возвращает маску v2): ранние рёбра
//    запрещены у любой вершины с d нулями, фильтром по базе — в корне (t тоже даёт запреты, если у неё
//    d нулей) и в дереве. Кейс, у которого корневое множество |U| изменилось против root.tsv,
//    пробуется в корне заново;
//  * локальный поиск — первый оракул A1/A2 в движке (--ls-ms, 0 = выкл; cnc101.h).
//
// Лог-контракт (для status-проверок одной командой):
//   PAIR i/N n=.. d=.. k2=.. types=m START | DONE verdict=colorable|KERNEL
//   CASE j/m pair=(d,k2) type=(z1,a0,a1) ... START | DONE verdict=... | SKIP verdict=...
//   --- SNAPSHOT <время> t=..s nodes=.. ... (из cnc101.h, раз в --snapshot-sec)
//   KERNEL candidate ... — только при реальном кандидате в контрпример
//   ALL DONE ...

#include <algorithm>
#include <csignal>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <tuple>
#include <vector>

#include "../cnc101.h"

static const std::string PROJECT_DIR = ".";
static const std::string DEFAULT_KISSAT = "/Users/ibatmanov/personal/science/kissat/build/kissat";

struct EdgeType { int z1 = -1, a0 = -1, a1 = -1; };
struct Pair { int n, d, k2; };

static int start_vertex(int n, int d) {
    std::vector<int> c(n, -1);
    for (int i = 0; i < d; i++) c[i] = 0;
    return make_vertex(c);
}

static int type_vertex(int n, int d, const EdgeType& t) {
    std::vector<int> c(n, -1);
    for (int i = 0; i < d; i++) c[i] = (i < t.z1) ? 1 : 0;
    for (int i = 0; i < t.a0; i++) c[d + i] = 0;
    for (int i = 0; i < t.a1; i++) c[d + t.a0 + i] = 1;
    return make_vertex(c);
}

static std::vector<EdgeType> edge_types(int n, int d, int k2) {
    std::vector<EdgeType> r;
    for (int z1 = 0; z1 <= d; z1++)
        for (int a1 = 0; a1 <= n - d; a1++) {
            int a0 = k2 - z1 - 4 * a1;
            if (a0 < 0 || a0 + a1 > n - d || a0 < z1) continue;
            r.push_back({z1, a0, a1});
        }
    return r;
}

static std::string type_str(const EdgeType& t) {
    if (t.z1 < 0) return "single";
    return "(" + std::to_string(t.z1) + "," + std::to_string(t.a0) + "," + std::to_string(t.a1) + ")";
}

static bool same_type(const EdgeType& a, const EdgeType& b) {
    return a.z1 == b.z1 && a.a0 == b.a0 && a.a1 == b.a1;
}

// Тип диаметрального соседа v старта s (dist² == k2): (z1, a0, a1) как в edge_types.
// false → v не диаметральный сосед старта.
static bool neighbor_type(int v, int s, int n, int d, int k2, EdgeType& out) {
    if (dist2(s, v, n) != k2) return false;
    int z1 = 0, a0 = 0, a1 = 0;
    for (int i = 0; i < n; i++) {
        int c = coord(v, i);
        if (i < d) { if (c != 0) z1++; }          // нулевые координаты старта
        else { if (c == 0) a0++; else if (c == 1) a1++; }  // (−1)-координаты старта
    }
    out = {z1, a0, a1};
    return true;
}

// Исключение рёбер ранних типов: в кейсе j у старта нет соседей типов кейсов 1..j−1
// (иначе множество разобрано раньше). Такие вершины линзы помечаются в маске запрета
// (g_cnc_forbidden в cnc101.h); сама линза не меняется, чекпоинты остаются совместимыми.
static int forbidden_mask(const std::vector<int>& lens, int s, int n, int d, int k2,
                          const std::vector<EdgeType>& excluded, std::vector<char>& mask) {
    mask.assign(POW3[n], 0);
    if (excluded.empty()) return 0;
    int cnt = 0;
    for (int v : lens) {
        EdgeType tv;
        if (!neighbor_type(v, s, n, d, k2, tv)) continue;
        for (auto& e : excluded) if (same_type(e, tv)) { mask[v] = 1; cnt++; break; }
    }
    return cnt;
}

// Заголовок чекпоинта: |V| и chunk_end (для --dry: совместим ли чекпоинт с линзой)
static bool peek_checkpoint(const std::string& path, int& V, int& chunk_end) {
    std::ifstream f(path, std::ios::binary);
    if (!f.is_open()) return false;
    uint64_t magic = 0; int32_t n = 0, k2 = 0, v = 0, ce = 0;
    f.read((char*)&magic, 8); f.read((char*)&n, 4); f.read((char*)&k2, 4);
    f.read((char*)&v, 4); f.read((char*)&ce, 4);
    if (!f || magic != 0xC3C31010ULL) return false;
    V = v; chunk_end = ce;
    return true;
}

static std::vector<int> lens_of(const std::vector<int>& base, int n, int k2, int d,
                                const std::vector<FuncPtr101>& filters) {
    std::vector<int> v;
    for (int w = 0; w < POW3[n]; w++) {
        if (std::find(base.begin(), base.end(), w) != base.end()) continue;
        if (is_allowed_101(w, base, n, k2, filters, d)) v.push_back(w);
    }
    return v;
}

// Независимая проверка перечисления типов: орбиты диаметральных соседей старта
// под all_perms_101({start}) должны взаимно-однозначно соответствовать типам.
static bool check_types(int n, int d, int k2) {
    int s = start_vertex(n, d);
    auto ops = all_perms_101({s}, n);
    std::vector<int> nbrs;
    for (int v = 0; v < POW3[n]; v++)
        if (v != s && dist2(s, v, n) == k2 && num_zeros(v, n) >= d) nbrs.push_back(v);
    std::set<int> canon;
    std::map<int, int> canon_of;
    for (int v : nbrs) {
        int best = v;
        for (auto& [signs, perm] : ops) best = std::min(best, apply_transform_101(v, signs, perm, n));
        canon.insert(best);
        canon_of[v] = best;
    }
    auto types = edge_types(n, d, k2);
    std::set<int> type_canon;
    bool ok = true;
    for (auto& t : types) {
        int tv = type_vertex(n, d, t);
        if (dist2(s, tv, n) != k2 || num_zeros(tv, n) < d || !canon_of.count(tv)) { ok = false; continue; }
        type_canon.insert(canon_of[tv]);
    }
    ok = ok && type_canon.size() == types.size() && type_canon == canon;
    std::cout << "check-types n=" << n << " d=" << d << " k2=" << k2
              << " |stab(start)|=" << ops.size() << " neighbors=" << nbrs.size()
              << " orbits=" << canon.size() << " types=" << types.size()
              << " -> " << (ok ? "OK" : "MISMATCH") << std::endl;
    return ok;
}

static bool file_exists(const std::string& p) {
    struct stat sb;
    return stat(p.c_str(), &sb) == 0;
}

static void write_file_atomic(const std::string& path, const std::string& content) {
    std::string tmp = path + ".tmp";
    { std::ofstream f(tmp, std::ios::trunc); f << content; }
    std::rename(tmp.c_str(), path.c_str());
}

// Порядок вершин линзы в корневой CNF: лексикографический по (x_0, ..., x_{n−1}), как itertools.product.
// На (2,14)/(1,1,3) и (1,14)/(0,2,3) kissat с ним красит за 165–445 с (3 seed-а), с порядком по id
// (x_0 — младший трит) не успевал за 400 с.
static int lex_key(int v, int n) {
    int k = 0;
    for (int i = 0; i < n; i++) k = 3 * k + coord(v, i) + 1;
    return k;
}

static std::string case_key(const Pair& p, const EdgeType& t) {
    return std::to_string(p.n) + " " + std::to_string(p.d) + " " + std::to_string(p.k2) + " " +
           std::to_string(t.z1) + " " + std::to_string(t.a0) + " " + std::to_string(t.a1);
}

static std::string case_tag(const Pair& p, const EdgeType& t) {
    std::string s = "n" + std::to_string(p.n) + "_d" + std::to_string(p.d) + "_k" + std::to_string(p.k2);
    if (t.z1 < 0) return s + "_single";
    return s + "_t" + std::to_string(t.z1) + "_" + std::to_string(t.a0) + "_" + std::to_string(t.a1);
}

int main(int argc, char** argv) {
    std::string pairs_file = PROJECT_DIR + "/pairs_n8_hell.txt";
    std::string run_dir = PROJECT_DIR + "/build/hell_n8";
    std::string kissat = DEFAULT_KISSAT;
    int cores = 6, snapshot_sec = 1800, checkpoint_sec = 1800;
    // Дефолты подняты 2026-10-09 после ложного KERNEL на (0,18): линзы 4-5 тыс. вершин,
    // A2-граф 4148 вершин / 90k рёбер красится за ~12 с, а 1 с / 10 с не хватало.
    // Длиннее лимит = меньше ложных кандидатов и больше A1-прунинга; корректность не меняется.
    int tl = 10, tl_retry = 120, tl_verify = 600, tl_binsearch = 60, margin = 100, dedup_depth = INT_MAX;
    bool resume = false, single_start = false, probe = false, do_check_types = false;
    bool dry = false;            // только план: кейсы, порядок, линзы с/без исключений, чекпоинты
    bool exclude_earlier = true; // --no-exclude: линзы без исключения ранних типов (как до 2026-11-25)
    std::string order = "lens";  // lens | list
    bool parity = true;          // v2: --no-parity — линзы без фильтра чётности нулей
    std::vector<int> tl_root = {300, 1800};  // v2: лимиты раундов корневой фазы, сек; --tl-root 0 = без неё
    bool root_only = false;      // v2: только корневая фаза (пробы), деревья не запускать
    bool excl2 = true;           // v3: --no-excl2 — запрет ранних типов только у старта (маска v2)
    int ls_ms = 500;             // v3: локальный поиск в движке, мс на вызов A1/A2; --ls-ms 0 = только kissat
    long long ls_unit = 100000;  // v3: единица рестартов Luby
    bool a1_kissat_fallback = false;  // v3: A1 после неудачи LS ещё и через kissat

    for (int a = 1; a < argc; a++) {
        std::string s = argv[a];
        auto next = [&]() -> std::string {
            if (a + 1 >= argc) { std::cerr << "missing value for " << s << std::endl; std::exit(2); }
            return argv[++a];
        };
        if (s == "--pairs") pairs_file = next();
        else if (s == "--run-dir") run_dir = next();
        else if (s == "--kissat") kissat = next();
        else if (s == "--cores") cores = std::stoi(next());
        else if (s == "--snapshot-sec") snapshot_sec = std::stoi(next());
        else if (s == "--checkpoint-sec") checkpoint_sec = std::stoi(next());
        else if (s == "--tl") tl = std::stoi(next());
        else if (s == "--tl-retry") tl_retry = std::stoi(next());
        else if (s == "--tl-verify") tl_verify = std::stoi(next());
        else if (s == "--tl-binsearch") tl_binsearch = std::stoi(next());
        else if (s == "--margin") margin = std::stoi(next());
        else if (s == "--dedup-depth") dedup_depth = std::stoi(next());
        else if (s == "--order") order = next();
        else if (s == "--resume") resume = true;
        else if (s == "--single-start") single_start = true;
        else if (s == "--probe") probe = true;
        else if (s == "--check-types") do_check_types = true;
        else if (s == "--dry") dry = true;
        else if (s == "--no-exclude") exclude_earlier = false;
        else if (s == "--no-parity") parity = false;
        else if (s == "--root-only") root_only = true;
        else if (s == "--no-excl2") excl2 = false;
        else if (s == "--ls-ms") ls_ms = std::stoi(next());
        else if (s == "--ls-unit") ls_unit = std::stoll(next());
        else if (s == "--a1-kissat-fallback") a1_kissat_fallback = true;
        else if (s == "--tl-root") {
            tl_root.clear();
            std::stringstream ss(next());
            for (std::string x; std::getline(ss, x, ',');)
                if (std::stoi(x) > 0) tl_root.push_back(std::stoi(x));
        }
        else if (s == "--help" || s == "-h") {
            std::cout << "usage: hell_driver [--pairs file] [--run-dir dir] [--cores N] [--resume]\n"
                         "  [--snapshot-sec S] [--checkpoint-sec S] [--tl T] [--tl-retry T] [--tl-verify T] [--tl-binsearch T]\n"
                         "  [--margin M] [--dedup-depth D] [--order lens|list] [--single-start] [--probe]\n"
                         "  [--check-types] [--dry] [--no-exclude] [--kissat path]\n"
                         "  [--no-parity] [--tl-root T1,T2,..|0] [--root-only]\n"
                         "  [--no-excl2] [--ls-ms MS] [--ls-unit U] [--a1-kissat-fallback]\n";
            return 0;
        } else { std::cerr << "unknown arg " << s << std::endl; return 2; }
    }
    if (tl_retry <= 0) {
        std::cerr << "tl_retry must stay > 0 (guards against false KERNEL candidates)" << std::endl;
        return 2;
    }

    std::vector<Pair> pairs;
    {
        std::ifstream in(pairs_file);
        if (!in.is_open()) { std::cerr << "cannot open pairs file " << pairs_file << std::endl; return 2; }
        std::string line;
        while (std::getline(in, line)) {
            auto h = line.find('#');
            if (h != std::string::npos) line = line.substr(0, h);
            std::istringstream ss(line);
            Pair p;
            if (ss >> p.n >> p.d >> p.k2) {
                if (p.n < 1 || p.n > 12 || p.d < 0 || p.d > p.n || p.k2 < 1 || p.k2 > 4 * p.n) {
                    std::cerr << "bad pair line: " << line << std::endl; return 2;
                }
                pairs.push_back(p);
            }
        }
    }
    if (pairs.empty()) { std::cerr << "no pairs in " << pairs_file << std::endl; return 2; }

    if (do_check_types) {
        bool all = true;
        for (auto& p : pairs) all = check_types(p.n, p.d, p.k2) && all;
        std::cout << (all ? "CHECK-TYPES OK" : "CHECK-TYPES MISMATCH") << std::endl;
        return all ? 0 : 1;
    }

    mkdir(run_dir.c_str(), 0755);
    const std::string results_file = run_dir + "/results.tsv";
    const std::string status_file = run_dir + "/status.txt";
    const std::string stop_file = run_dir + "/STOP";
    const std::string kernels_file = run_dir + "/kernels.txt";
    std::remove(stop_file.c_str());
    std::signal(SIGTERM, cnc_stop_signal_handler);
    std::signal(SIGINT, cnc_stop_signal_handler);

    std::string tl_root_str;
    for (int t : tl_root) tl_root_str += (tl_root_str.empty() ? "" : ",") + std::to_string(t);
    std::cout << "hell_driver v3 start: pairs=" << pairs.size() << " file=" << pairs_file
              << " excl2=" << excl2 << " ls_ms=" << ls_ms << " ls_unit=" << ls_unit
              << " a1_kissat_fallback=" << a1_kissat_fallback
              << " cores=" << cores << " resume=" << resume << " single_start=" << single_start
              << " parity=" << parity << " tl_root=" << (tl_root.empty() ? std::string("off") : tl_root_str)
              << " root_only=" << root_only
              << " order=" << order << " tl=" << tl << "/" << tl_retry << "/" << tl_verify << "/" << tl_binsearch
              << " margin=" << margin << " dedup_depth="
              << (dedup_depth == INT_MAX ? std::string("inf") : std::to_string(dedup_depth))
              << " snapshot=" << snapshot_sec << "s checkpoint=" << checkpoint_sec << "s"
              << " run_dir=" << run_dir << std::endl;

    // Закрытые кейсы (resume)
    std::map<std::string, std::string> done;  // key → verdict
    std::set<std::string> root_cert;           // v2: кейсы, закрытые корневой раскраской-сертификатом
    if ((resume || dry) && file_exists(results_file)) {
        std::ifstream in(results_file);
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream ss(line);
            int n, d, k2, z1, a0, a1; std::string verdict;
            if (ss >> n >> d >> k2 >> z1 >> a0 >> a1 >> verdict) {
                done[case_key({n, d, k2}, {z1, a0, a1})] = verdict;
                if (line.find(" root_cert=") != std::string::npos) root_cert.insert(case_key({n, d, k2}, {z1, a0, a1}));
            }
        }
        std::cout << "resume: " << done.size() << " cases already closed in " << results_file << std::endl;
    }
    // v2: корневые пробы прошлых запусков (root.tsv: key раунд лимит seed вердикт сек |U| рёбра)
    const std::string root_file = run_dir + "/root.tsv";
    std::map<std::string, std::pair<int, std::string>> root_last;  // key → (последний раунд, вердикт)
    std::map<std::string, size_t> root_u;  // v3: key → |U| последней пробы (другой |U| → проба заново)
    if ((resume || dry) && file_exists(root_file)) {
        std::ifstream in(root_file);
        std::string line;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream ss(line);
            int n, d, k2, z1, a0, a1, round, tlr, seed; std::string verdict; long long secs = 0; size_t u = 0;
            if (ss >> n >> d >> k2 >> z1 >> a0 >> a1 >> round >> tlr >> seed >> verdict) {
                ss >> secs >> u;
                root_last[case_key({n, d, k2}, {z1, a0, a1})] = {round, verdict};
                root_u[case_key({n, d, k2}, {z1, a0, a1})] = u;
            }
        }
        std::cout << "resume: " << root_last.size() << " cases with root probes in " << root_file << std::endl;
    }
    if (!dry && !file_exists(results_file)) {
        std::ofstream f(results_file);
        f << "# n d k2 z1 a0 a1 verdict lens chunk stab nodes pruned dedup_skipped sat_calls anomalies seconds [excl=types]\n";
    }
    if (dry) std::cout << "DRY RUN: plan only, nothing is started" << std::endl;

    // v2: все пары и кейсы строятся заранее — корневая фаза идёт по кейсам всех пар сразу.
    struct Case {
        EdgeType t; std::vector<int> base; std::vector<int> lens;
        size_t lens_full = 0; std::vector<EdgeType> excluded;
        std::vector<char> mask; int forbidden = 0;
        Excl2 e2{};    // v3: усиленный запрет (e2.j = 0 → выкл)
        size_t u = 0;  // |U| корневого множества (база + допустимая линза)
        std::string key, tag, hdr;
        bool root_allowed(int v, const Pair& p) const {
            return e2.j > 0 ? excl2_ok(e2, v, base, p.n, p.k2) : !(forbidden > 0 && mask[v]);
        }
    };
    struct PairPlan {
        Pair p{}; int s = 0; bool parity = false;
        std::vector<FuncPtr101> filters; std::vector<Case> cases; std::string hdr;
    };
    auto excl_str = [](const std::vector<EdgeType>& ex) {
        std::string r;
        for (auto& e : ex) r += (r.empty() ? "" : "+") + type_str(e);
        return r.empty() ? std::string("none") : r;
    };
    std::vector<PairPlan> plans;
    for (size_t pi = 0; pi < pairs.size(); pi++) {
        PairPlan pp;
        pp.p = pairs[pi];
        const Pair& p = pp.p;
        pp.s = start_vertex(p.n, p.d);
        pp.parity = parity && p.k2 % 2 == 0;
        pp.filters = {is_within_101, min_zeros_filter};
        if (pp.parity) pp.filters.push_back(zero_parity_filter);
        std::vector<EdgeType> types;
        if (single_start) types.push_back(EdgeType{});
        else types = edge_types(p.n, p.d, p.k2);

        // Кейсы: base, линза; порядок — по размеру линзы (или как перечислено).
        // Порядок фиксируется ДО исключений, чтобы быть одинаковым между запусками.
        for (auto& t : types) {
            Case c;
            c.t = t;
            c.base = {pp.s};
            if (t.z1 >= 0) {
                int tv = type_vertex(p.n, p.d, t);
                if (dist2(pp.s, tv, p.n) != p.k2 || num_zeros(tv, p.n) < p.d) {
                    std::cerr << "BUG: type vertex invalid for " << type_str(t) << std::endl; return 3;
                }
                c.base.push_back(tv);
            }
            c.lens = lens_of(c.base, p.n, p.k2, p.d, pp.filters);
            c.lens_full = c.lens.size();
            pp.cases.push_back(std::move(c));
        }
        if (order == "lens")
            std::stable_sort(pp.cases.begin(), pp.cases.end(),
                             [](const Case& a, const Case& b) { return a.lens_full < b.lens_full; });
        // Исключение ранних типов: в кейсе j соседи старта типов кейсов 1..j−1 запрещены.
        if (exclude_earlier && !single_start) {
            std::vector<EdgeType> excluded;
            for (auto& c : pp.cases) {
                c.excluded = excluded;
                c.forbidden = forbidden_mask(c.lens, pp.s, p.n, p.d, p.k2, excluded, c.mask);
                excluded.push_back(c.t);
            }
        }
        // v3: усиленный запрет — ранги типов по порядку кейсов; forbidden = сколько вершин линзы он
        // выкидывает из корневого множества (база {s, t}).
        if (exclude_earlier && !single_start && excl2) {
            Excl2 e{};
            std::memset(e.rank, 255, sizeof(e.rank));
            e.d = p.d;
            for (size_t ci = 0; ci < pp.cases.size(); ci++) {
                const EdgeType& t = pp.cases[ci].t;
                e.rank[t.z1][t.a0][t.a1] = (unsigned char)ci;
            }
            for (size_t ci = 0; ci < pp.cases.size(); ci++) {
                Case& c = pp.cases[ci];
                c.e2 = e;
                c.e2.j = (int)ci;
                c.forbidden = 0;
                for (int v : c.lens) if (!excl2_ok(c.e2, v, c.base, p.n, p.k2)) c.forbidden++;
            }
        }
        for (auto& c : pp.cases) {
            c.u = c.base.size();
            for (int v : c.lens) if (c.root_allowed(v, p)) c.u++;
        }
        pp.hdr = "PAIR " + std::to_string(pi + 1) + "/" + std::to_string(pairs.size()) +
                 " n=" + std::to_string(p.n) + " d=" + std::to_string(p.d) +
                 " k2=" + std::to_string(p.k2) + " types=" + std::to_string(pp.cases.size());
        for (size_t ci = 0; ci < pp.cases.size(); ci++) {
            Case& c = pp.cases[ci];
            c.key = case_key(p, c.t);
            c.tag = case_tag(p, c.t);
            c.hdr = "CASE " + std::to_string(ci + 1) + "/" + std::to_string(pp.cases.size()) +
                    " pair=(" + std::to_string(p.d) + "," + std::to_string(p.k2) + ")" + " type=" + type_str(c.t);
        }
        plans.push_back(std::move(pp));
    }

    if (dry) {
        for (auto& pp : plans) {
            std::cout << "\n" << pp.hdr << " parity=" << pp.parity << std::endl;
            for (auto& c : pp.cases) {
                std::string ck = run_dir + "/case_" + c.tag + "_ckpt.bin";
                int cv = 0, cce = 0;
                std::string ckinfo = "no checkpoint";
                if (peek_checkpoint(ck, cv, cce))
                    ckinfo = "checkpoint |V|=" + std::to_string(cv) + " chunk=" + std::to_string(cce) +
                             (cv == (int)c.lens.size() ? " (compatible, resumes)" : " (|V| mismatch: would restart fresh)");
                std::string rinfo = root_last.count(c.key)
                    ? " root=r" + std::to_string(root_last[c.key].first) + ":" + root_last[c.key].second : "";
                std::cout << c.hdr << " PLAN: " << (done.count(c.key) ? "closed verdict=" + done[c.key] : "to run")
                          << " |V|=" << c.lens.size() << " forbidden=" << c.forbidden
                          << " (excl=" << excl_str(c.excluded) << ")" << rinfo << " " << ckinfo << std::endl;
            }
            std::cout << pp.hdr << " PLAN DONE" << std::endl;
        }
        std::cout << "\nDRY RUN DONE (nothing started)" << std::endl;
        return 0;
    }

    auto stop_wanted = [&]() { return g_cnc_stop_signal.load() || file_exists(stop_file); };
    bool stopped = false;

    // ---------- v2: корневая фаза ----------
    // Раунд r: полная линза (base ∪ линза без запрещённых) каждого открытого кейса, у которого
    // раунд r−1 дал UNKNOWN (раунд 1 — все открытые). Мелкие линзы первыми, до --cores проб разом.
    if (!probe && !tl_root.empty()) {
        const std::string root_dir = run_dir + "/root", cert_dir = run_dir + "/certs";
        mkdir(root_dir.c_str(), 0755);
        mkdir(cert_dir.c_str(), 0755);
        if (!file_exists(root_file)) {
            std::ofstream f(root_file);
            f << "# n d k2 z1 a0 a1 round tl seed verdict seconds U edges\n";
        }
        for (int r = 1; r <= (int)tl_root.size() && !stopped; r++) {
            struct Task { size_t pi, ci, u; };
            std::vector<Task> tasks;
            for (size_t pi = 0; pi < plans.size(); pi++)
                for (size_t ci = 0; ci < plans[pi].cases.size(); ci++) {
                    const Case& c = plans[pi].cases[ci];
                    if (done.count(c.key)) continue;
                    auto it = root_last.find(c.key);
                    // v3: проба на другом |U| (например, с маской v2) не в счёт — кейс идёт с раунда 1
                    const bool fresh = it == root_last.end() || root_u[c.key] != c.u;
                    int lr = fresh ? 0 : it->second.first;
                    if (lr != r - 1 || (r > 1 && it->second.second != "UNKNOWN")) continue;
                    tasks.push_back({pi, ci, c.u});
                }
            std::stable_sort(tasks.begin(), tasks.end(), [](const Task& a, const Task& b) { return a.u < b.u; });
            const int tlr = tl_root[r - 1], seed = r - 1;
            const int par = (int)std::min<size_t>(cores, tasks.size());
            std::cout << "\nROOT ROUND " << r << "/" << tl_root.size() << " START " << cnc_wallclock() << ": "
                      << tasks.size() << " cases, limit " << tlr << "s, seed " << seed << ", " << par
                      << " parallel" << std::endl;
            std::mutex mu;
            size_t next = 0;
            int n_sat = 0, n_unsat = 0, n_unknown = 0, n_done = 0;
            auto t_round = std::chrono::steady_clock::now();
            auto worker = [&]() {
                for (;;) {
                    size_t idx;
                    {
                        std::lock_guard<std::mutex> lk(mu);
                        if (next >= tasks.size() || stop_wanted()) return;
                        idx = next++;
                    }
                    const PairPlan& pp = plans[tasks[idx].pi];
                    const Case& c = pp.cases[tasks[idx].ci];
                    const Pair& p = pp.p;
                    const int ncolors = p.n + 1;
                    std::vector<int> U = c.base;
                    for (int v : c.lens) if (c.root_allowed(v, p)) U.push_back(v);
                    std::sort(U.begin() + c.base.size(), U.end(),
                              [&](int a, int b) { return lex_key(a, p.n) < lex_key(b, p.n); });
                    const std::string cnf = root_dir + "/" + c.tag + ".cnf";
                    const std::string out = root_dir + "/" + c.tag + ".r" + std::to_string(r) + ".out";
                    long long edges = 0;
                    write_coloring_cnf(U, (int)c.base.size(), ncolors, p.k2, p.n, cnf, edges);
                    auto t0 = std::chrono::steady_clock::now();
                    SatVerdict sv = run_kissat_to_file(kissat, cnf, tlr, seed, out, stop_wanted);
                    long long secs = std::chrono::duration_cast<std::chrono::seconds>(
                                         std::chrono::steady_clock::now() - t0).count();
                    std::remove(cnf.c_str());
                    if (sv == SatVerdict::INTERRUPTED) { std::remove(out.c_str()); return; }
                    std::string verdict = sv == SatVerdict::SAT ? "SAT" : sv == SatVerdict::UNSAT ? "UNSAT" : "UNKNOWN";
                    std::string note, warning;
                    if (sv == SatVerdict::SAT) {
                        std::vector<int> colors;
                        bool coloured = read_coloring_model(out, (int)U.size(), ncolors, colors);
                        long long bad = coloured ? coloring_conflicts(U, colors, p.k2, p.n) : -1;
                        if (coloured && bad == 0) {
                            std::ostringstream os;
                            os << "# " << ncolors << "-colouring certificate (hell_driver v3 root probe)\n"
                               << "# n=" << p.n << " d=" << p.d << " k2=" << p.k2 << " type=" << type_str(c.t)
                               << " excl=" << excl_str(c.excluded) << " forbidden=" << c.forbidden
                               << " excl2=" << excl2 << " parity=" << pp.parity << " U=" << U.size()
                               << " edges=" << edges << "\n"
                               << "# lines: vertex colour; vertex = sum (x_i+1)*3^i, x_i in {-1,0,1}; "
                                  "first lines = base (start, type vertex)\n";
                            for (size_t i = 0; i < U.size(); i++) os << U[i] << " " << colors[i] << "\n";
                            write_file_atomic(cert_dir + "/" + c.tag + ".col", os.str());
                            note = " certified certs/" + c.tag + ".col";
                        } else {
                            verdict = "UNKNOWN";
                            warning = "WARNING: root model of " + c.hdr + " failed verification (" +
                                      (coloured ? std::to_string(bad) + " conflicts" : std::string("uncoloured vertex")) +
                                      "), counted as UNKNOWN";
                        }
                    }
                    std::remove(out.c_str());

                    std::lock_guard<std::mutex> lk(mu);
                    if (verdict == "SAT") {
                        std::ofstream f(results_file, std::ios::app);
                        f << c.key << " colorable " << U.size() - c.base.size() << " 0 0 0 0 0 1 0 " << secs
                          << " excl=" << excl_str(c.excluded) << " forbidden=" << c.forbidden
                          << " root_cert=certs/" << c.tag << ".col round=" << r << (excl2 ? " excl2=1" : "") << "\n";
                        done[c.key] = "colorable";
                        root_cert.insert(c.key);
                        n_sat++;
                    } else if (verdict == "UNSAT") {
                        n_unsat++;
                    } else {
                        n_unknown++;
                    }
                    {
                        std::ofstream f(root_file, std::ios::app);
                        f << c.key << " " << r << " " << tlr << " " << seed << " " << verdict << " " << secs
                          << " " << U.size() << " " << edges << "\n";
                    }
                    root_last[c.key] = {r, verdict};
                    root_u[c.key] = U.size();
                    n_done++;
                    if (!warning.empty()) std::cout << warning << std::endl;
                    std::cout << "ROOT r" << r << " " << c.hdr << " |U|=" << U.size() << " edges=" << edges
                              << " -> " << verdict << note << " t=" << secs << "s" << std::endl;
                    write_file_atomic(status_file, "ROOT round " + std::to_string(r) + "/" +
                                      std::to_string(tl_root.size()) + ": " + std::to_string(n_done) + "/" +
                                      std::to_string(tasks.size()) + " probed (SAT " + std::to_string(n_sat) +
                                      ", UNSAT " + std::to_string(n_unsat) + ", UNKNOWN " +
                                      std::to_string(n_unknown) + "), cases closed by certificate so far " +
                                      std::to_string(root_cert.size()) + " | updated " + cnc_wallclock() + "\n");
                }
            };
            std::vector<std::thread> th;
            for (int i = 0; i < par; i++) th.emplace_back(worker);
            for (auto& t : th) t.join();
            long long rsecs = std::chrono::duration_cast<std::chrono::seconds>(
                                  std::chrono::steady_clock::now() - t_round).count();
            if (stop_wanted()) {
                std::cout << "STOP requested during root round " << r << " " << cnc_wallclock()
                          << ": in-flight probes killed, resume repeats them" << std::endl;
                write_file_atomic(status_file, "STOPPED in root round " + std::to_string(r) +
                                               ", resume with --resume\n");
                stopped = true;
                break;
            }
            std::cout << "ROOT ROUND " << r << " DONE " << cnc_wallclock() << ": probed " << n_done << "/"
                      << tasks.size() << ", SAT " << n_sat << " (certified), UNSAT " << n_unsat
                      << ", UNKNOWN " << n_unknown << ", wall " << rsecs << "s" << std::endl;
        }
        if (!stopped) {
            int open = 0, unsat = 0, unknown = 0, total = 0;
            for (auto& pp : plans)
                for (auto& c : pp.cases) {
                    total++;
                    if (done.count(c.key)) continue;
                    open++;
                    if (root_last.count(c.key) && root_last[c.key].second == "UNSAT") unsat++; else unknown++;
                }
            std::cout << "ROOT PHASE DONE " << cnc_wallclock() << ": cases " << total << ", closed by certificate "
                      << root_cert.size() << ", to tree " << open << " (root UNSAT " << unsat
                      << ", UNKNOWN " << unknown << ")" << std::endl;
        }
    }
    if (root_only && !stopped) {
        std::cout << "\nROOT-ONLY DONE (trees not started)" << std::endl;
        write_file_atomic(status_file, "ROOT-ONLY DONE | updated " + cnc_wallclock() + "\n");
        return 0;
    }

    int pairs_colorable = 0, pairs_kernel = 0;
    for (size_t pi = 0; pi < plans.size() && !stopped; pi++) {
        PairPlan& pp = plans[pi];
        const Pair& p = pp.p;
        const int ncolors = p.n + 1;

        auto& cases = pp.cases;
        const std::string& pair_hdr = pp.hdr;
        std::cout << "\n" << pair_hdr << " START" << std::endl;
        int kernels_in_pair = 0, cases_done = 0;

        for (size_t ci = 0; ci < cases.size(); ci++) {
            Case& c = cases[ci];
            const std::string& key = c.key;
            const std::string& case_hdr = c.hdr;
            if (done.count(key)) {
                std::cout << case_hdr << " SKIP verdict=" << done[key]
                          << (root_cert.count(key) ? " (root certificate)" : " (from results.tsv)") << std::endl;
                if (done[key] == "KERNEL") kernels_in_pair++;
                cases_done++;
                continue;
            }
            if (g_cnc_stop_signal.load() || file_exists(stop_file)) {
                std::cout << case_hdr << " not started: STOP requested " << cnc_wallclock() << std::endl;
                stopped = true;
                break;
            }
            std::string status_prefix = pair_hdr + " | " + case_hdr;
            std::cout << case_hdr << " base=[";
            for (int v : c.base) std::cout << v << " ";
            std::cout << "] |V|=" << c.lens.size() << " forbidden=" << c.forbidden
                      << " (excl=" << excl_str(c.excluded) << ") ncolors=" << ncolors << " parity=" << pp.parity
                      << " root=" << (root_last.count(key) ? "r" + std::to_string(root_last[key].first) + ":" +
                                                                 root_last[key].second : std::string("none"))
                      << " START" << std::endl;
            write_file_atomic(status_file, status_prefix + " | START | updated " + cnc_wallclock() + "\n");

            CncParams101 P;
            P.n = p.n; P.k2 = p.k2; P.ncolors = ncolors; P.extra = p.d;
            P.dedup_depth = dedup_depth; P.chunk_margin = margin; P.n_workers = cores;
            P.tl = tl; P.tl_retry = tl_retry; P.tl_verify = tl_verify; P.tl_binsearch = tl_binsearch;
            P.snapshot_period_s = snapshot_sec; P.checkpoint_period_s = checkpoint_sec;
            P.probe_only = probe; P.resume = resume;
            P.skip_full_probe = root_last.count(key) > 0 && root_u[key] == c.u;
            P.ls_ms = ls_ms; P.ls_unit = ls_unit; P.a1_kissat_fallback = a1_kissat_fallback;
            P.kissat_path = kissat;
            P.filename_prefix = run_dir + "/case_" + case_tag(p, c.t);
            P.anomaly_file = kernels_file;
            P.stop_file = stop_file;
            P.status_file = status_file;
            P.status_prefix = status_prefix;

            std::vector<FuncPtr101> engine_filters = pp.filters;
            if (c.e2.j > 0) {               // v3: усиленный запрет фильтром по базе
                g_excl2 = &c.e2;
                engine_filters.push_back(excl2_filter_101);
            } else if (c.forbidden > 0) {   // v2 (--no-excl2): маска соседей старта
                g_cnc_forbidden = &c.mask;
                engine_filters.push_back(not_forbidden_101);
            }
            CncSolver101 solver(P);
            CncStats101 st = solver.run(c.base, c.lens, engine_filters);
            g_cnc_forbidden = nullptr;
            g_excl2 = nullptr;

            if (probe) continue;
            if (st.stopped) {
                std::cout << case_hdr << " STOPPED (no verdict"
                          << (st.nodes > 0 ? ", checkpoint written" : ", before tree phase")
                          << ") t=" << st.seconds << "s" << std::endl;
                write_file_atomic(status_file, status_prefix + " | STOPPED, resume with --resume\n");
                stopped = true;
                break;
            }
            std::string verdict = st.anomalies > 0 ? "KERNEL" : "colorable";
            if (st.full_colorable) verdict = "colorable";
            {
                std::ofstream f(results_file, std::ios::app);
                f << key << " " << verdict << " " << st.lens << " " << st.chunk << " " << st.stab
                  << " " << st.nodes << " " << st.pruned << " " << st.dedup_skipped << " " << st.sat_calls
                  << " " << st.anomalies << " " << st.seconds << " excl=" << excl_str(c.excluded)
                  << " forbidden=" << c.forbidden << (excl2 ? " excl2=1" : "") << "\n";
            }
            done[key] = verdict;
            if (verdict == "KERNEL") kernels_in_pair++;
            cases_done++;
            std::cout << case_hdr << " DONE verdict=" << verdict
                      << (st.full_colorable ? " (full lens colorable)" : "")
                      << " nodes=" << st.nodes << " pruned=" << st.pruned
                      << " dedup_skipped=" << st.dedup_skipped << " sat_calls=" << st.sat_calls
                      << " anomalies=" << st.anomalies << " t=" << st.seconds << "s" << std::endl;
            write_file_atomic(status_file, status_prefix + " | DONE verdict=" + verdict + "\n");
        }
        if (stopped || probe || dry) {
            if (probe) std::cout << pair_hdr << " PROBE DONE" << std::endl;
            if (dry) std::cout << pair_hdr << " PLAN DONE" << std::endl;
            continue;
        }
        std::string pv = kernels_in_pair > 0 ? "KERNEL" : "colorable";
        if (pv == "KERNEL") pairs_kernel++; else pairs_colorable++;
        std::cout << pair_hdr << " DONE verdict=" << pv << " (cases " << cases_done << "/" << cases.size()
                  << ", kernel cases " << kernels_in_pair << ")" << std::endl;
    }

    if (stopped) {
        std::cout << "\nSTOPPED: " << pairs_colorable + pairs_kernel << "/" << pairs.size()
                  << " pairs closed; relaunch with --resume" << std::endl;
        return 0;
    }
    if (probe) { std::cout << "\nPROBE DONE" << std::endl; return 0; }
    if (dry) { std::cout << "\nDRY RUN DONE (nothing started)" << std::endl; return 0; }
    std::cout << "\nALL DONE: pairs=" << pairs.size() << " colorable=" << pairs_colorable
              << " kernel_pairs=" << pairs_kernel << std::endl;
    write_file_atomic(status_file, "ALL DONE: pairs=" + std::to_string(pairs.size()) +
                                       " colorable=" + std::to_string(pairs_colorable) +
                                       " kernel_pairs=" + std::to_string(pairs_kernel) + "\n");
    return 0;
}
