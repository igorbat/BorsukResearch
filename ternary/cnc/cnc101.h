#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <condition_variable>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <deque>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <string>
#include <sys/stat.h>
#include <thread>
#include <vector>

#include "col_check.h"
#include "col_ls.h"
#include "core.h"
#include "sat.h"

// Cube-and-conquer для {-1,0,1}^n — порт boolcube_sched/cnc.h на тернарную геометрию.
//
// Что как в эталоне: воркеры = SAT-оракулы, дерево — у однопоточного координатора;
// препроцесс (сортировка по max_elimination, бинпоиск границы, чанк = граница+margin,
// выравнивание границы по смене elimination-счёта, чтобы чанк был setwise-инвариантен
// под группой); узел = (base, pos); A1 = base ∪ chunk[pos..] ∪ remaining, SAT → prune;
// A1 UNSAT → A2 = base ∪ remaining (+ дети); A2 UNSAT → ретрай tl_retry; снова UNSAT →
// KERNEL-кандидат (лог + файл); снапшоты, атомарный чекпоинт, resume.
//
// Что иначе:
//  * геометрия: dist², num_zeros, фильтры FuncPtr101 + extra (= d для min_zeros_filter);
//  * группа: all_perms_101(base) — setwise-стабилизатор base в B_n = S_n ⋉ (Z/2)^n;
//  * дедуп КАНОНИЧЕСКИЙ, без seen-set: узел с добавленным множеством A раскрывается,
//    только если A лексикографически минимально (по позициям в чанке) в своей орбите
//    под stab(base). Префиксы лекс-минимального множества сами лекс-минимальны, поэтому
//    канонические узлы образуют поддерево и корректность не зависит от порядка
//    обработки и числа воркеров (у seen-set с «первым созданным» представителем в
//    параллели есть дыра: пропущенный префикс может не иметь покрытого образа).
//    Памяти не ест → глубина не ограничена (dedup_depth по умолчанию без лимита).
//    Любая ошибка в проверке трактуется как «канонический» — лишняя работа безопасна.
//  * graceful stop: файл stop_file или SIGTERM/SIGINT → новых джобов не раздаём,
//    дорабатываем in-flight, пишем чекпоинт, выходим (stats.stopped = true, вердикта нет);
//  * status_file: одна строка состояния при каждом SNAPSHOT (атомарно через rename).
//
// v3 (2026-12-10; v2 заморожен в v2/):
//  * ls_ms > 0: A1/A2 сначала красит локальный поиск в процессе (col_ls.h: TabuCol с рестартами по Luby,
//    подсказка — последняя удачная раскраска воркера), раскраска проверяется с нуля (col_check.h) и только
//    тогда режет узел. A1 без раскраски раскрывается сразу; A2 без раскраски — в цепочку kissat как в v2.
//  * g_excl2 (core.h): усиленный запрет ранних типов фильтром по базе; при resume выбрасываются джобы,
//    в базе которых есть раннее ребро.

inline std::atomic<bool> g_cnc_stop_signal{false};
inline void cnc_stop_signal_handler(int) { g_cnc_stop_signal.store(true); }

inline std::string cnc_wallclock() {
    std::time_t t = std::time(nullptr);
    char buf[32];
    std::strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S", std::localtime(&t));
    return buf;
}

// Запрещённые вершины кейса (исключение рёбер ранних типов из старта): маска по id вершины.
// Драйвер ставит её до запуска солвера и снимает после; воркеры только читают.
// Линза и порядок V не меняются (чекпоинты совместимы): запрещённые вершины не становятся
// детьми и выкидываются из графов A1/A2/бинпоиска (фильтр not_forbidden_101), а при resume
// отбрасываются ожидающие джобы, в базе которых уже есть запрещённая вершина.
inline const std::vector<char>* g_cnc_forbidden = nullptr;
inline bool not_forbidden_101(int v, const std::vector<int>&, int, int, int) {
    return !g_cnc_forbidden || !(*g_cnc_forbidden)[v];
}
inline bool cnc_base_has_forbidden(const std::vector<int>& base) {
    if (!g_cnc_forbidden) return false;
    for (int v : base) if ((*g_cnc_forbidden)[v]) return true;
    return false;
}

struct CncParams101 {
    int n = 0;
    int k2 = 0;
    int ncolors = 0;              // 0 → n+1
    int extra = 0;                // параметр фильтров (d для min_zeros_filter)
    int dedup_depth = INT_MAX;    // канонический дедуп до этой глубины (добавленных вершин); 0 = выкл
    int chunk_margin = 100;       // чанк = бинпоиск-граница + margin
    int n_workers = 6;
    int tl = 1;                   // сек, обычные вызовы
    int tl_retry = 10;            // сек, ретрай A2 — НЕ ОБНУЛЯТЬ (страховка от ложных KERNEL)
    int tl_verify = 600;          // сек, третья попытка A2 перед объявлением KERNEL-кандидата (0 = выкл)
    int tl_binsearch = 30;        // сек, пробы бинпоиска
    int snapshot_period_s = 1800;
    int checkpoint_period_s = 1800;
    bool probe_only = false;      // только сортировка + бинпоиск + статистика
    bool skip_full_probe = false; // v2: полный граф уже пробовали в корневой фазе драйвера — пробу m=0 не повторять
    bool resume = false;          // продолжить с чекпоинта, если он есть
    // v3: локальный поиск (TabuCol с рестартами по Luby, col_ls.h) — первый оракул A1/A2, в процессе,
    // без CNF-файла и kissat. Узел режется только раскраской, прошедшей независимую проверку col_check.h.
    int ls_ms = 0;                // мс на вызов; 0 = выкл (как v2: только kissat)
    long long ls_unit = 100000;   // единица рестартов Luby, итераций TabuCol
    bool a1_kissat_fallback = false;  // A1 после неудачи LS ещё и через kissat (иначе узел сразу раскрывается)
    std::string kissat_path;
    std::string filename_prefix;
    std::string anomaly_file;
    std::string checkpoint_file;  // пусто → <filename_prefix>_ckpt.bin
    std::string stop_file;        // пусто → без файла-стопа
    std::string status_file;      // пусто → без status-файла
    std::string status_prefix;    // дописывается перед строкой состояния
};

struct CncStats101 {
    long long nodes = 0, pruned = 0, dedup_skipped = 0, anomalies = 0, sat_calls = 0;
    long long seconds = 0;        // суммарно по всем запускам кейса (с учётом resume)
    size_t lens = 0, chunk = 0, stab = 0;
    bool full_colorable = false;  // линза покрасилась целиком на пробе m=0
    bool stopped = false;         // остановлен по stop_file/сигналу — вердикта нет
    std::map<int, int> results;
};

class CncSolver101 {
public:
    explicit CncSolver101(const CncParams101& params) : P(params) {
        if (P.ncolors == 0) P.ncolors = P.n + 1;
        if (P.checkpoint_file.empty())
            P.checkpoint_file = P.filename_prefix + "_ckpt.bin";
    }

    CncStats101 run(const std::vector<int>& start_base,
                    const std::vector<int>& candidates,
                    const std::vector<FuncPtr101>& filters) {
        t_start_ = std::chrono::steady_clock::now();
        sat_calls_at_start_ = sat_calls_total.load();
        sat_unknown_at_start_ = sat_unknown_total.load();
        start_ = start_base;
        start_len_ = start_base.size();
        filters_ = filters;

        std::cout << "CncSolver101: n=" << P.n << " k2=" << P.k2
                  << " ncolors=" << P.ncolors << " extra=" << P.extra
                  << " workers=" << P.n_workers
                  << " tl=" << P.tl << "/" << P.tl_retry << "/" << P.tl_verify << "/" << P.tl_binsearch
                  << " dedup_depth=" << (P.dedup_depth == INT_MAX ? std::string("inf")
                                                                  : std::to_string(P.dedup_depth))
                  << " margin=" << P.chunk_margin
                  << " ls=" << (P.ls_ms > 0 ? std::to_string(P.ls_ms) + "ms/unit" + std::to_string(P.ls_unit) +
                                                  (P.a1_kissat_fallback ? "+a1_kissat" : "")
                                            : std::string("off"))
                  << " excl2=" << (g_excl2 ? "j" + std::to_string(g_excl2->j) : std::string("off")) << " base=[";
        for (int v : start_) std::cout << v << " ";
        std::cout << "]" << std::endl;

        V_ = reorder_by_max_elimination_101(candidates, 0, (int)candidates.size(), P.n, P.k2);
        pos_of_.assign(POW3[P.n], -1);
        for (int i = 0; i < (int)V_.size(); i++) pos_of_[V_[i]] = i;
        if (P.ls_ms > 0) prepare_ls();
        std::cout << "|V|=" << V_.size() << " (sorted by max_elimination)" << std::endl;

        CncStats101 st;
        st.lens = V_.size();
        if (V_.empty()) {
            std::cout << "EMPTY LENS — base alone, nothing to do" << std::endl;
            st.full_colorable = true;
            st.seconds = uptime_s();
            return st;
        }

        if (P.probe_only) {
            int bs = binsearch_boundary();
            if (bs == BS_OK) {
                std::cout << "probe done: chunk=" << chunk_end_
                          << " remaining=" << V_.size() - chunk_end_ << std::endl;
            } else if (bs == BS_CLOSED) {
                st.full_colorable = true;
            } else {
                st.stopped = true;
            }
            st.chunk = chunk_end_;
            st.seconds = uptime_s();
            return st;
        }

        bool resumed = P.resume && try_load_checkpoint();
        if (!resumed) {
            int bs = binsearch_boundary();
            if (bs != BS_OK) {  // полный граф покрасился (кейс закрыт) или стоп
                st.full_colorable = (bs == BS_CLOSED);
                st.stopped = (bs == BS_STOPPED);
                st.chunk = chunk_end_;
                st.seconds = uptime_s();
                st.sat_calls = sat_calls_total.load() - sat_calls_at_start_;
                return st;
            }
            Job root;
            root.base = start_;
            root.pos = 0;
            root.kind = KIND_A1;
            lo_.push_back(std::move(root));
            nodes_created_ = 1;
        }

        ops_ = all_perms_101(start_, P.n);
        std::cout << "|stab(base)|=" << ops_.size() << std::endl;
        prepare_gpos();

        cur_job_.resize(P.n_workers);
        cur_busy_.assign(P.n_workers, false);

        std::vector<std::thread> ws;
        ws.reserve(P.n_workers);
        for (int w = 0; w < P.n_workers; w++) {
            ws.emplace_back(&CncSolver101::worker, this, w);
        }
        coordinator();
        for (auto& th : ws) th.join();
        write_checkpoint();  // финальный дамп (при естественном завершении — пустой стек)
        final_report();

        st.nodes = nodes_created_;
        st.pruned = nodes_pruned_;
        st.dedup_skipped = dedup_skipped_;
        st.anomalies = anomalies_;
        st.sat_calls = sat_calls_total.load() - sat_calls_at_start_;
        st.seconds = uptime_s();
        st.chunk = chunk_end_;
        st.stab = ops_.size();
        st.stopped = stop_requested_;
        st.results = results_;
        return st;
    }

private:
    enum { KIND_A1 = 0, KIND_A2 = 1, KIND_A2R = 2, KIND_A2V = 3 };

    struct Job {
        std::vector<int> base;
        int pos = 0;      // для A1: откуда начинается хвост чанка
        int kind = KIND_A1;
    };
    struct Result {
        Job job;
        bool sat = false;
    };

    CncParams101 P;
    std::vector<int> start_;
    size_t start_len_ = 1;
    std::vector<FuncPtr101> filters_;
    std::vector<int> V_;
    std::vector<int> pos_of_;     // вершина → позиция в V_ (−1 если не в линзе)
    int chunk_end_ = 0;
    std::vector<int> chunk_;      // V_[0..chunk_end_)
    std::vector<int> remaining_;  // V_[chunk_end_..)

    std::vector<std::pair<std::vector<int>, std::vector<int>>> ops_;  // (signs, perm)

    // Общение координатора и воркеров
    std::mutex m_;
    std::condition_variable cv_work_, cv_res_;
    std::deque<Job> hi_;      // A2 и ретраи — первыми (кандидаты всплывают сразу)
    std::vector<Job> lo_;     // A1 новых узлов, LIFO ≈ DFS
    std::vector<Result> res_;
    int in_flight_ = 0;
    bool shutdown_ = false;
    bool stop_requested_ = false;
    std::vector<Job> cur_job_;     // что сейчас в работе у каждого воркера
    std::vector<bool> cur_busy_;   // (для чекпоинта: in-flight не должны теряться)

    // Счётчики (трогает только координатор, кроме sat_calls_total из sat.cpp)
    long long nodes_created_ = 0;
    long long nodes_pruned_ = 0;
    long long dedup_skipped_ = 0;
    long long results_handled_ = 0;
    long long anomalies_ = 0;
    long long dedup_violations_ = 0;
    long long t_offset_s_ = 0;     // время предыдущих запусков кейса (из чекпоинта)
    long long sat_calls_at_start_ = 0;
    long long sat_unknown_at_start_ = 0;
    std::map<int, int> results_;
    std::chrono::steady_clock::time_point t_start_, t_last_snapshot_, t_last_ckpt_;

    long long uptime_s() const {
        return t_offset_s_ + std::chrono::duration_cast<std::chrono::seconds>(
                                 std::chrono::steady_clock::now() - t_start_).count();
    }

    static std::string wallclock() { return cnc_wallclock(); }

    // ---------- препроцесс ----------

    int elim_count(int v) const {
        int c = 0;
        for (int u : V_) if (u != v && dist2(v, u, P.n) > P.k2) c++;
        return c;
    }

    bool solve_inline(const std::vector<int>& verts, int tl, const std::string& fname) {
        std::string cmd = P.kissat_path + " " + fname + " -q --time=" + std::to_string(tl);
        return is_colorable_101(verts, start_len_, P.ncolors, P.k2, P.n, fname, cmd);
    }

    enum { BS_CLOSED = 0, BS_OK = 1, BS_STOPPED = 2 };

    bool stop_wanted() const { return g_cnc_stop_signal.load() || stop_file_exists(); }

    // BS_CLOSED → полный граф покрасился, кейс закрыт; BS_STOPPED → стоп между пробами
    // (чекпоинта нет, на resume бинпоиск повторится).
    int binsearch_boundary() {
        const std::string fname = P.filename_prefix + "_bs.cnf";
        auto graph_from = [&](int m) {
            std::vector<int> tail(V_.begin() + m, V_.end());
            return prepare_to_color_101(start_, tail, 0, {}, 0, P.n, P.k2, filters_, P.extra);
        };

        auto t0 = std::chrono::steady_clock::now();
        if (P.skip_full_probe) {
            std::cout << "binsearch probe m=0 |g|=" << V_.size() + start_len_
                      << " skipped (root phase: not colourable within its limit)" << std::endl;
        } else {
            bool full_sat = solve_inline(graph_from(0), P.tl_binsearch, fname);
            std::cout << "binsearch probe m=0 |g|=" << V_.size() + start_len_
                      << " -> " << (full_sat ? "SAT" : "UNSAT") << std::endl;
            if (full_sat) {
                std::cout << "FULL GRAPH COLORABLE — case closed, nothing to do" << std::endl;
                return BS_CLOSED;
            }
        }

        int lo = 0, hi = (int)V_.size();  // V[hi..] пусто → base один → SAT
        while (lo + 1 < hi) {
            if (stop_wanted()) {
                std::cout << "STOP requested during binsearch " << wallclock()
                          << ": case abandoned, binsearch repeats on resume" << std::endl;
                return BS_STOPPED;
            }
            int mid = (lo + hi) / 2;
            bool sat = solve_inline(graph_from(mid), P.tl_binsearch, fname);
            std::cout << "binsearch probe m=" << mid << " -> "
                      << (sat ? "SAT" : "UNSAT") << std::endl;
            if (sat) hi = mid; else lo = mid;
        }
        int boundary = hi;

        chunk_end_ = std::min((int)V_.size(), boundary + P.chunk_margin);
        // Выравнивание границы по смене elimination-счёта: чанк должен быть
        // setwise-инвариантен относительно stab(base), иначе дедуп сравнивает
        // позиции вершин, часть которых вне чанка.
        while (chunk_end_ < (int)V_.size() && chunk_end_ > 0 &&
               elim_count(V_[chunk_end_]) == elim_count(V_[chunk_end_ - 1])) {
            chunk_end_++;
        }
        chunk_.assign(V_.begin(), V_.begin() + chunk_end_);
        remaining_.assign(V_.begin() + chunk_end_, V_.end());

        long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                           std::chrono::steady_clock::now() - t0).count();
        std::cout << "binsearch done: boundary=" << boundary
                  << " chunk=" << chunk_end_ << " (margin " << P.chunk_margin
                  << " + tie-alignment), remaining=" << remaining_.size()
                  << " (" << ms << " ms)" << std::endl;
        return BS_OK;
    }

    // ---------- дедуп: канонический представитель, без памяти ----------
    // gpos_: таблица |ops| × chunk_end позиций образов (если влезает), иначе на лету.

    std::vector<int32_t> gpos_;
    bool gpos_ok_ = false;

    int image_pos(size_t gi, int p) const {
        int w = apply_transform_101(V_[p], ops_[gi].first, ops_[gi].second, P.n);
        if (w < 0 || w >= (int)pos_of_.size()) return -1;
        return pos_of_[w];
    }
    int gpos(size_t gi, int p) const {
        return gpos_ok_ ? gpos_[gi * (size_t)chunk_end_ + p] : image_pos(gi, p);
    }
    void prepare_gpos() {
        size_t cells = ops_.size() * (size_t)chunk_end_;
        if (P.dedup_depth <= 0 || cells > 50000000) {
            gpos_ok_ = false;
            std::cout << "dedup: group images computed on the fly (" << cells << " cells)" << std::endl;
            return;
        }
        gpos_.resize(cells);
        long long bad = 0;
        for (size_t gi = 0; gi < ops_.size(); gi++)
            for (int p = 0; p < chunk_end_; p++) {
                int q = image_pos(gi, p);
                if (q < 0 || q >= chunk_end_) bad++;
                gpos_[gi * (size_t)chunk_end_ + p] = q;
            }
        gpos_ok_ = true;
        std::cout << "dedup: group image table " << ops_.size() << "x" << chunk_end_
                  << (bad ? " WARNING: chunk NOT group-invariant, cells=" + std::to_string(bad)
                          : " (chunk is group-invariant)")
                  << std::endl;
    }

    // true → узел канонический (раскрываем). Любая нештатность → true (безопасная сторона).
    bool is_canonical(const std::vector<int>& base) {
        int depth = (int)base.size() - (int)start_len_;
        if (depth <= 0 || depth > P.dedup_depth || depth > 64) return true;
        int a[64], b[64];
        for (int i = 0; i < depth; i++) {
            a[i] = pos_of_[base[start_len_ + i]];
            if (a[i] < 0 || a[i] >= chunk_end_) { dedup_violations_++; return true; }
        }
        // a возрастает по построению (дети добавляются на позициях ≥ pos)
        for (size_t gi = 0; gi < ops_.size(); gi++) {
            for (int i = 0; i < depth; i++) {
                int q = gpos(gi, a[i]);
                if (q < 0 || q >= chunk_end_) { dedup_violations_++; return true; }
                b[i] = q;
            }
            std::sort(b, b + depth);
            for (int i = 0; i < depth; i++) {
                if (b[i] != a[i]) {
                    if (b[i] < a[i]) return false;  // есть лекс-меньший образ → не канонический
                    break;
                }
            }
        }
        return true;
    }

    // ---------- v3: локальный поиск ----------
    // W = старт ++ V; смежность на dist² == k2 считается один раз на кейс, подграф узла берётся из неё.

    std::vector<int> W_, widx_, woff_, wadj_;
    std::atomic<long long> ls_calls_{0}, ls_sat_{0}, ls_check_failed_{0};

    void prepare_ls() {
        auto t0 = std::chrono::steady_clock::now();
        W_ = start_;
        W_.insert(W_.end(), V_.begin(), V_.end());
        const int NW = (int)W_.size();
        widx_.assign(POW3[P.n], -1);
        for (int i = 0; i < NW; i++) widx_[W_[i]] = i;
        std::vector<signed char> x((size_t)NW * P.n);
        for (int i = 0; i < NW; i++)
            for (int q = 0; q < P.n; q++) x[(size_t)i * P.n + q] = (signed char)coord(W_[i], q);
        std::vector<std::vector<int>> adj(NW);
        for (int i = 0; i < NW; i++)
            for (int j = i + 1; j < NW; j++) {
                int s = 0;
                for (int q = 0; q < P.n; q++) { int dd = x[(size_t)i * P.n + q] - x[(size_t)j * P.n + q]; s += dd * dd; }
                if (s == P.k2) { adj[i].push_back(j); adj[j].push_back(i); }
            }
        woff_.assign(NW + 1, 0);
        for (int i = 0; i < NW; i++) woff_[i + 1] = woff_[i] + (int)adj[i].size();
        wadj_.clear();
        wadj_.reserve(woff_[NW]);
        for (auto& a : adj) wadj_.insert(wadj_.end(), a.begin(), a.end());
        long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                           std::chrono::steady_clock::now() - t0).count();
        std::cout << "LS adjacency: |W|=" << NW << " edges=" << woff_[NW] / 2 << " (" << ms << " ms)" << std::endl;
    }

    // Раскрасить вершины g (первые start_len_ — старт, цвета 1..start_len_, как в CNF) локальным поиском.
    // last — цвета последней удачной раскраски воркера по индексам W (подсказка), loc — рабочий массив (−1).
    bool ls_colour(const std::vector<int>& g, colls::Rng& rng, std::vector<int>& last, std::vector<int>& loc) {
        ls_calls_++;
        const int N = (int)g.size();
        for (int i = 0; i < N; i++) loc[widx_[g[i]]] = i;
        std::vector<std::pair<int, int>> E;
        for (int i = 0; i < N; i++) {
            int wi = widx_[g[i]];
            for (int e = woff_[wi]; e < woff_[wi + 1]; e++) {
                int q = loc[wadj_[e]];
                if (q > i) E.push_back({i, q});
            }
        }
        for (int v : g) loc[widx_[v]] = -1;
        colls::Graph G = colls::graph_from_edges(N, E);
        std::vector<int> pinned(N, -1), hint(N);
        for (int i = 0; i < (int)start_len_ && i < N; i++) pinned[i] = i;
        bool have_hint = false;
        for (int i = 0; i < N; i++) { hint[i] = last[widx_[g[i]]]; have_hint |= hint[i] >= 0; }
        colls::LsResult r = colls::run_tabucol_restarts(G, P.ncolors, pinned, have_hint ? &hint : nullptr,
                                                       colls::Deadline::in(P.ls_ms / 1000.0), rng, P.ls_unit);
        if (r.f != 0) return false;
        std::vector<int> c1(N);
        for (int i = 0; i < N; i++) c1[i] = r.col[i] + 1;
        colcheck::Report rep = colcheck::check_colouring(g, c1, P.n, P.k2, P.ncolors, (int)start_len_);
        if (!rep.ok || rep.edges != G.edges()) {  // не должно случаться никогда: узел не режем
            ls_check_failed_++;
            std::cout << "WARNING: LS colouring failed the independent check (" << rep.msg << ", edges "
                      << rep.edges << " vs " << G.edges() << "), node not pruned" << std::endl;
            return false;
        }
        for (int i = 0; i < N; i++) last[widx_[g[i]]] = r.col[i];
        ls_sat_++;
        return true;
    }

    // ---------- воркер: SAT-оракул ----------

    void worker(int wid) {
        const std::string fname =
            P.filename_prefix + "_w" + std::to_string(wid) + ".cnf";
        const std::string cmd_tl =
            P.kissat_path + " " + fname + " -q --time=" + std::to_string(P.tl);
        const std::string cmd_retry =
            P.kissat_path + " " + fname + " -q --time=" + std::to_string(P.tl_retry);
        const std::string cmd_verify =
            P.kissat_path + " " + fname + " -q --time=" + std::to_string(P.tl_verify);
        colls::Rng rng((uint64_t)(wid + 1) * 0x9E3779B97F4A7C15ULL ^
                       (uint64_t)std::chrono::steady_clock::now().time_since_epoch().count());
        std::vector<int> last(W_.size(), -1), loc(W_.size(), -1);

        std::unique_lock<std::mutex> lk(m_);
        while (true) {
            cv_work_.wait(lk, [&] { return shutdown_ || !hi_.empty() || !lo_.empty(); });
            if (shutdown_) return;
            Job j;
            if (!hi_.empty()) { j = std::move(hi_.front()); hi_.pop_front(); }
            else { j = std::move(lo_.back()); lo_.pop_back(); }
            in_flight_++;
            cur_job_[wid] = j;
            cur_busy_[wid] = true;
            lk.unlock();

            std::vector<int> g;
            if (j.kind == KIND_A1) {
                g = prepare_to_color_101(j.base, chunk_, j.pos, remaining_, 0, P.n, P.k2, filters_, P.extra);
            } else {
                g = prepare_to_color_101(j.base, {}, 0, remaining_, 0, P.n, P.k2, filters_, P.extra);
            }
            // v3: A1/A2 сначала локальный поиск. A1 без раскраски сразу раскрывается (kissat — только с
            // a1_kissat_fallback); A2 без раскраски идёт в прежнюю цепочку kissat tl → tl_retry → tl_verify,
            // так что KERNEL-кандидата по-прежнему объявляет только полный решатель.
            const bool ls_job = P.ls_ms > 0 && (j.kind == KIND_A1 || j.kind == KIND_A2);
            bool sat = ls_job && ls_colour(g, rng, last, loc);
            if (!sat && !(ls_job && j.kind == KIND_A1 && !P.a1_kissat_fallback))
                sat = is_colorable_101(g, start_len_, P.ncolors, P.k2, P.n, fname,
                                       j.kind == KIND_A2R ? cmd_retry
                                       : j.kind == KIND_A2V ? cmd_verify : cmd_tl);

            lk.lock();
            in_flight_--;
            cur_busy_[wid] = false;
            res_.push_back({std::move(j), sat});
            cv_res_.notify_one();
        }
    }

    // ---------- координатор ----------

    bool stop_file_exists() const {
        if (P.stop_file.empty()) return false;
        struct stat sb;
        return stat(P.stop_file.c_str(), &sb) == 0;
    }

    void coordinator() {
        t_last_snapshot_ = std::chrono::steady_clock::now();
        t_last_ckpt_ = t_last_snapshot_;
        std::unique_lock<std::mutex> lk(m_);
        cv_work_.notify_all();
        while (true) {
            bool all_idle = res_.empty() && hi_.empty() && lo_.empty() && in_flight_ == 0;
            if (all_idle) break;
            if (stop_requested_ && res_.empty() && in_flight_ == 0) break;
            cv_res_.wait_for(lk, std::chrono::seconds(1), [&] { return !res_.empty(); });

            std::vector<Result> batch;
            batch.swap(res_);
            lk.unlock();

            std::vector<Job> new_hi, new_lo;
            for (auto& r : batch) handle(r, new_hi, new_lo);
            maybe_snapshot();
            maybe_checkpoint();
            bool stop_now = !stop_requested_ && (g_cnc_stop_signal.load() || stop_file_exists());

            lk.lock();
            for (auto& j : new_hi) hi_.push_back(std::move(j));
            for (auto& j : new_lo) lo_.push_back(std::move(j));
            if (stop_now) {
                stop_requested_ = true;
                shutdown_ = true;  // воркеры дорабатывают текущий вызов и выходят
                sat_io_give_up.store(true);  // застрявший в повторах записи воркер — сдаётся
                std::cout << "STOP requested (" << (g_cnc_stop_signal.load() ? "signal" : "stop file")
                          << ") at " << wallclock() << ": finishing in-flight=" << in_flight_
                          << ", then checkpoint" << std::endl;
                cv_work_.notify_all();
            }
            if (!stop_requested_ && (!hi_.empty() || !lo_.empty())) cv_work_.notify_all();
        }
        shutdown_ = true;
        cv_work_.notify_all();
    }

    void handle(Result& r, std::vector<Job>& new_hi, std::vector<Job>& new_lo) {
        results_handled_++;
        int sz = (int)r.job.base.size();

        if (r.job.kind == KIND_A1) {
            if (r.sat) {
                results_[1000 + sz]++;
                nodes_pruned_++;
                return;
            }
            // A2 этого узла — приоритетно
            Job a2;
            a2.base = r.job.base;
            a2.kind = KIND_A2;
            new_hi.push_back(std::move(a2));
            // Дети (в обратном порядке: первый ребёнок наверху LIFO)
            std::vector<Job> kids;
            for (int p = r.job.pos; p < chunk_end_; p++) {
                int v = V_[p];
                if (!is_allowed_101(v, r.job.base, P.n, P.k2, filters_, P.extra)) continue;
                std::vector<int> child_base = r.job.base;
                child_base.push_back(v);
                if (!is_canonical(child_base)) { dedup_skipped_++; continue; }
                nodes_created_++;
                Job c;
                c.base = std::move(child_base);
                if (p + 1 >= chunk_end_) {
                    c.kind = KIND_A2;  // хвост пуст: A1-граф == A2-графу
                    new_hi.push_back(std::move(c));
                } else {
                    c.kind = KIND_A1;
                    c.pos = p + 1;
                    kids.push_back(std::move(c));
                }
            }
            for (auto it = kids.rbegin(); it != kids.rend(); ++it)
                new_lo.push_back(std::move(*it));
            return;
        }

        if (r.job.kind == KIND_A2) {
            if (r.sat) { results_[sz]++; return; }
            Job retry = r.job;
            retry.kind = KIND_A2R;
            new_hi.push_back(std::move(retry));
            return;
        }

        if (r.job.kind == KIND_A2R) {
            if (r.sat) { results_[2000 + sz]++; return; }
            if (P.tl_verify > 0) {  // третья попытка с длинным лимитом — отсев артефактов таймаута
                Job verify = r.job;
                verify.kind = KIND_A2V;
                new_hi.push_back(std::move(verify));
                return;
            }
        } else if (r.sat) {  // KIND_A2V
            results_[4000 + sz]++;
            std::ostringstream os;
            os << "A2 SAT only with verify TL (" << P.tl_verify << "s) " << wallclock() << ": [";
            for (int v : r.job.base) os << v << ", ";
            os << "]";
            std::cout << os.str() << std::endl;
            return;
        }
        // KIND_A2V UNSAT (или A2R UNSAT при выключенном verify)
        anomalies_++;
        results_[3000 + sz]++;
        std::ostringstream os;
        os << "KERNEL candidate (base+remaining UNSAT after retry"
           << (P.tl_verify > 0 ? " and " + std::to_string(P.tl_verify) + "s verify" : "")
           << ") " << wallclock() << ": [";
        for (int v : r.job.base) os << v << ", ";
        os << "]";
        std::cout << os.str() << std::endl;
        if (!P.anomaly_file.empty()) {
            std::ofstream f(P.anomaly_file, std::ios::app);
            f << "n=" << P.n << " k2=" << P.k2 << " extra=" << P.extra << " base:";
            for (int v : r.job.base) f << " " << v;
            f << "\n";
        }
    }

    void write_status(const std::string& line) {
        if (P.status_file.empty()) return;
        std::string tmp = P.status_file + ".tmp";
        {
            std::ofstream f(tmp, std::ios::trunc);
            if (!f.is_open()) return;
            f << line << "\n";
        }
        std::rename(tmp.c_str(), P.status_file.c_str());
    }

    std::string progress_line() {
        size_t hi_sz, lo_sz;
        int fly;
        {
            std::lock_guard<std::mutex> lk(m_);
            hi_sz = hi_.size(); lo_sz = lo_.size(); fly = in_flight_;
        }
        std::ostringstream os;
        os << "t=" << uptime_s() << "s"
           << " nodes=" << nodes_created_
           << " pruned=" << nodes_pruned_
           << " dedup_skipped=" << dedup_skipped_
           << " handled=" << results_handled_
           << " sat_calls=" << sat_calls_total.load() - sat_calls_at_start_
           << " queues=" << hi_sz << "/" << lo_sz << "/" << fly
           << " anomalies=" << anomalies_
           << " sat_unknown=" << sat_unknown_total.load() - sat_unknown_at_start_;
        if (P.ls_ms > 0)
            os << " ls_sat=" << ls_sat_.load() << "/" << ls_calls_.load() << " ls_check_failed=" << ls_check_failed_.load();
        return os.str();
    }

    void maybe_snapshot() {
        auto now = std::chrono::steady_clock::now();
        if (std::chrono::duration_cast<std::chrono::seconds>(now - t_last_snapshot_).count()
            < P.snapshot_period_s) return;
        t_last_snapshot_ = now;
        std::string pl = progress_line();
        std::cout << "--- SNAPSHOT " << wallclock() << " " << pl << std::endl;
        std::cout << "results:";
        for (auto& [key, cnt] : results_) std::cout << " " << key << ":" << cnt;
        std::cout << std::endl;
        std::cout.flush();
        write_status(P.status_prefix + " | " + pl + " | updated " + wallclock());
    }

    // ---------- чекпоинт ----------
    // Формат (бинарный, той же машины): magic, [n,k2,|V|,chunk_end,|base|], base,
    // счётчики, results, pending-джобы (стек + in-flight), trailer-magic.

    static constexpr uint64_t CKPT_MAGIC = 0xC3C31010ULL;
    static constexpr uint64_t CKPT_TRAILER = 0x1010C3C3ULL;

    void maybe_checkpoint() {
        auto now = std::chrono::steady_clock::now();
        if (std::chrono::duration_cast<std::chrono::seconds>(now - t_last_ckpt_).count()
            < P.checkpoint_period_s) return;
        t_last_ckpt_ = now;
        write_checkpoint();
    }

    void write_checkpoint() {
        auto t0 = std::chrono::steady_clock::now();
        std::vector<Job> pending;
        {
            std::lock_guard<std::mutex> lk(m_);
            pending.reserve(hi_.size() + lo_.size() + P.n_workers);
            for (auto& j : hi_) pending.push_back(j);
            for (auto& j : lo_) pending.push_back(j);
            for (int w = 0; w < (int)cur_busy_.size(); w++)
                if (cur_busy_[w]) pending.push_back(cur_job_[w]);  // in-flight перезапустятся
        }
        std::string tmp = P.checkpoint_file + ".tmp";
        std::ofstream f(tmp, std::ios::binary | std::ios::trunc);
        if (!f.is_open()) {
            std::cout << "CHECKPOINT ERROR: cannot open " << tmp << std::endl;
            return;
        }
        auto w64 = [&](uint64_t v) { f.write((const char*)&v, 8); };
        auto w32 = [&](int32_t v) { f.write((const char*)&v, 4); };
        w64(CKPT_MAGIC);
        w32(P.n); w32(P.k2); w32((int32_t)V_.size()); w32(chunk_end_); w32((int32_t)start_.size());
        for (int v : start_) w32(v);
        w64((uint64_t)nodes_created_); w64((uint64_t)nodes_pruned_);
        w64((uint64_t)dedup_skipped_); w64((uint64_t)anomalies_);
        w64((uint64_t)results_handled_); w64((uint64_t)uptime_s());
        w64(results_.size());
        for (auto& [key, cnt] : results_) { w32(key); w32(cnt); }
        w64(pending.size());
        for (auto& j : pending) {
            w32(j.kind); w32(j.pos); w32((int32_t)j.base.size());
            for (int v : j.base) w32(v);
        }
        w64(CKPT_TRAILER);
        f.close();
        if (!f) {  // ENOSPC и т.п.: не подменять хороший чекпоинт обрезанным
            std::cout << "CHECKPOINT ERROR: write failed (disk full?), keeping previous checkpoint" << std::endl;
            std::remove(tmp.c_str());
            return;
        }
        std::rename(tmp.c_str(), P.checkpoint_file.c_str());
        long long ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                           std::chrono::steady_clock::now() - t0).count();
        std::cout << "CHECKPOINT " << wallclock() << ": " << pending.size() << " jobs, "
                  << results_.size() << " result-keys (" << ms << " ms)" << std::endl;
    }

    bool try_load_checkpoint() {
        std::ifstream f(P.checkpoint_file, std::ios::binary);
        if (!f.is_open()) {
            std::cout << "no checkpoint at " << P.checkpoint_file
                      << " — starting fresh" << std::endl;
            return false;
        }
        auto r64 = [&]() { uint64_t v = 0; f.read((char*)&v, 8); return v; };
        auto r32 = [&]() { int32_t v = 0; f.read((char*)&v, 4); return v; };
        if (r64() != CKPT_MAGIC) {
            std::cout << "CHECKPOINT: bad magic, ignoring" << std::endl;
            return false;
        }
        int cn = r32(), ck = r32(), cv = r32(), cend = r32(), cb = r32();
        std::vector<int> cbase(cb > 0 && cb < 1000 ? cb : 0);
        for (int i = 0; i < (int)cbase.size(); i++) cbase[i] = r32();
        if (cn != P.n || ck != P.k2 || cv != (int)V_.size() || cbase != start_) {
            std::cout << "CHECKPOINT: params mismatch (n/k2/|V|/base), ignoring" << std::endl;
            return false;
        }
        if (cend <= 0 || cend > (int)V_.size()) {
            std::cout << "CHECKPOINT: bad chunk_end, ignoring" << std::endl;
            return false;
        }
        chunk_end_ = cend;
        chunk_.assign(V_.begin(), V_.begin() + chunk_end_);
        remaining_.assign(V_.begin() + chunk_end_, V_.end());
        nodes_created_ = (long long)r64();
        nodes_pruned_ = (long long)r64();
        dedup_skipped_ = (long long)r64();
        anomalies_ = (long long)r64();
        results_handled_ = (long long)r64();
        t_offset_s_ = (long long)r64();
        uint64_t nres = r64();
        for (uint64_t i = 0; i < nres && f; i++) {
            int key = r32(); int cnt = r32();
            results_[key] = cnt;
        }
        uint64_t njobs = r64();
        long long dropped_forbidden = 0;
        for (uint64_t i = 0; i < njobs && f; i++) {
            Job j;
            j.kind = r32(); j.pos = r32();
            int bl = r32();
            if (bl < 0 || bl > 100000) { f.setstate(std::ios::failbit); break; }
            j.base.resize(bl);
            for (int b = 0; b < bl; b++) j.base[b] = r32();
            // покрыто ранним типом (v3: ранние рёбра запрещены у любой вершины базы с d нулями)
            if (cnc_base_has_forbidden(j.base) || (g_excl2 && !excl2_base_ok(*g_excl2, j.base, P.n, P.k2))) {
                dropped_forbidden++;
                continue;
            }
            if (j.kind == KIND_A1) lo_.push_back(std::move(j));
            else hi_.push_back(std::move(j));
        }
        bool trailer_ok = f && r64() == CKPT_TRAILER;
        if (!f || !trailer_ok) {
            std::cout << "CHECKPOINT: truncated file, refusing resume" << std::endl;
            hi_.clear(); lo_.clear(); results_.clear();
            nodes_created_ = nodes_pruned_ = dedup_skipped_ = anomalies_ = results_handled_ = 0;
            t_offset_s_ = 0;
            return false;
        }
        std::cout << "RESUMED " << wallclock() << ": chunk=" << chunk_end_
                  << " jobs=" << njobs << " (hi=" << hi_.size() << " lo=" << lo_.size()
                  << " dropped_forbidden=" << dropped_forbidden
                  << ") nodes=" << nodes_created_
                  << " pruned=" << nodes_pruned_
                  << " anomalies=" << anomalies_
                  << " prev_time=" << t_offset_s_ << "s" << std::endl;
        return true;
    }

    void final_report() {
        std::cout << "\n=== FINAL REPORT " << wallclock() << " (t=" << uptime_s() << "s"
                  << (stop_requested_ ? ", STOPPED" : "") << ") ===" << std::endl;
        std::cout << "chunk=" << chunk_end_ << " remaining=" << remaining_.size()
                  << " |stab|=" << ops_.size() << std::endl;
        std::cout << "nodes=" << nodes_created_
                  << " pruned=" << nodes_pruned_
                  << " dedup_skipped=" << dedup_skipped_
                  << " dedup_violations=" << dedup_violations_
                  << " sat_calls=" << sat_calls_total.load() - sat_calls_at_start_
                  << " anomalies=" << anomalies_;
        if (P.ls_ms > 0)
            std::cout << " ls_sat=" << ls_sat_.load() << "/" << ls_calls_.load()
                      << " ls_check_failed=" << ls_check_failed_.load();
        std::cout << std::endl;
        std::cout << "results:" << std::endl;
        for (auto& [key, cnt] : results_) std::cout << key << ": " << cnt << std::endl;
        if (stop_requested_) {
            std::cout << "stopped before completion: no verdict, resume with --resume" << std::endl;
        } else if (anomalies_ == 0) {
            std::cout << "no anomalies: invariant 'base+remaining colors' held everywhere"
                      << std::endl;
        } else {
            std::cout << "KERNEL candidates: " << anomalies_ << " (see anomaly file)" << std::endl;
        }
    }
};
