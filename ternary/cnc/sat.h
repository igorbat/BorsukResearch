#pragma once

#include <atomic>
#include <functional>
#include <string>
#include <vector>

#include "core.h"

// Счётчик реальных вызовов kissat (все треды).
extern std::atomic<long long> sat_calls_total;
// Из них без вердикта (ни SATISFIABLE, ни UNSATISFIABLE: таймаут/сбой) — трактуются как «не красится».
extern std::atomic<long long> sat_unknown_total;
// Запрос остановки: воркер, застрявший в повторах записи CNF (диск полон), бросает исключение.
extern std::atomic<bool> sat_io_give_up;

// Пишет CNF в filename и зовёт kissat командой command.
// Раскраска в ncolors цветов, первые tip вершин получают фиксированные цвета 1..tip.
// Рёбра — пары на dist² ровно k2. Thread-safe при уникальном filename на тред.
bool is_colorable_101(const std::vector<int>& vertices, int tip, int ncolors, int k2, int n,
                      const std::string& filename, const std::string& command);

// Только запись той же CNF (без вызова kissat); число рёбер (пар на dist² == k2) — в edges.
void write_coloring_cnf(const std::vector<int>& vertices, int tip, int ncolors, int k2, int n,
                        const std::string& filename, long long& edges);

// Корневая проба (v2): kissat отдельным процессом, вывод в out_path, лимит tl сек.
// stop_wanted() опрашивается раз в секунду: true → процесс убивается, вердикт INTERRUPTED.
enum class SatVerdict { SAT, UNSAT, UNKNOWN, INTERRUPTED };
SatVerdict run_kissat_to_file(const std::string& kissat, const std::string& cnf, int tl, int seed,
                              const std::string& out_path, const std::function<bool()>& stop_wanted);

// Раскраска из модели kissat (строки "v ..."): цвет вершины i = первый истинный из её ncolors
// переменных (кодировка i*ncolors + c, c = 1..ncolors). false → у какой-то вершины нет цвета.
bool read_coloring_model(const std::string& out_path, int nverts, int ncolors, std::vector<int>& colors);

// Число пар на dist² == k2 с одинаковым цветом (0 = раскраска правильная).
long long coloring_conflicts(const std::vector<int>& vertices, const std::vector<int>& colors, int k2, int n);

// base_v + те из brute_v[from1..] и other_v[from2..], что проходят фильтры относительно base_v
std::vector<int> prepare_to_color_101(
    const std::vector<int>& base_v,
    const std::vector<int>& brute_v, size_t from1,
    const std::vector<int>& other_v, size_t from2,
    int n, int k2, const std::vector<FuncPtr101>& functions, int extra);
