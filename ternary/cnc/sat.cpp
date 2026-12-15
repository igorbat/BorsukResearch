#include "sat.h"

#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <memory>
#include <spawn.h>
#include <sstream>
#include <stdexcept>
#include <sys/wait.h>
#include <thread>

extern char** environ;

std::atomic<long long> sat_calls_total{0};
std::atomic<long long> sat_unknown_total{0};
std::atomic<bool> sat_io_give_up{false};

static bool call_binary(const std::string& command) {
    std::unique_ptr<FILE, decltype(&pclose)> pipe(popen(command.c_str(), "r"), pclose);
    if (!pipe) {
        throw std::runtime_error("failed to call kissat");
    }
    char buffer[128];
    std::string response;
    while (fgets(buffer, sizeof(buffer), pipe.get()) != nullptr) {
        response += buffer;
    }
    sat_calls_total.fetch_add(1, std::memory_order_relaxed);
    bool sat = response.find(" SATISFIABLE") != std::string::npos;
    if (!sat && response.find(" UNSATISFIABLE") == std::string::npos)
        sat_unknown_total.fetch_add(1, std::memory_order_relaxed);
    return sat;
}

static int encode(int v_index, int c, int ncolors) {
    return v_index * ncolors + c;
}

bool is_colorable_101(const std::vector<int>& vertices, int tip, int ncolors, int k2, int n,
                      const std::string& filename, const std::string& command) {
    long long edges = 0;
    write_coloring_cnf(vertices, tip, ncolors, k2, n, filename, edges);
    return call_binary(command);
}

void write_coloring_cnf(const std::vector<int>& vertices, int tip, int ncolors, int k2, int n,
                        const std::string& filename, long long& edges) {
    std::vector<std::vector<int>> clauses;
    int col = 1;
    edges = 0;

    for (int i = 0; i < tip; i++) {
        clauses.push_back({encode(i, col, ncolors)});
        ++col;
    }

    // Рёбра: вершины на dist² == k2 не могут иметь одинаковый цвет
    for (size_t i = 0; i < vertices.size(); ++i) {
        for (size_t j = i + 1; j < vertices.size(); ++j) {
            if (dist2(vertices[i], vertices[j], n) == k2) {
                ++edges;
                for (int c = 1; c <= ncolors; ++c) {
                    clauses.push_back({-encode(i, c, ncolors), -encode(j, c, ncolors)});
                }
            }
        }
    }

    // Каждая вершина — хотя бы один цвет
    for (size_t i = 0; i < vertices.size(); ++i) {
        std::vector<int> clause;
        for (int c = 1; c <= ncolors; ++c) {
            clause.push_back(encode(i, c, ncolors));
        }
        clauses.push_back(clause);
    }

    // Запись CNF с повторами: заполненный диск (2026-11-06) не должен ронять прогон —
    // ждём и пробуем снова до суток; при запросе остановки (sat_io_give_up) сдаёмся.
    int n_vars = vertices.size() * ncolors;
    for (int attempt = 1;; attempt++) {
        std::ofstream out(filename, std::ios::trunc);
        if (out.is_open()) {
            out << "p cnf " << n_vars << " " << clauses.size() << "\n";
            for (const auto& clause : clauses) {
                for (int lit : clause) out << lit << " ";
                out << "0\n";
            }
            out.close();
            if (out) break;  // записано целиком
        }
        if (sat_io_give_up.load() || attempt > 24 * 60) {
            throw std::runtime_error("Cannot write file: " + filename);
        }
        if (attempt == 1 || attempt % 10 == 0) {
            std::cout << "WARNING: cannot write " << filename << " (disk full?), attempt "
                      << attempt << ", retrying every 60s" << std::endl;
        }
        std::this_thread::sleep_for(std::chrono::seconds(60));
    }
}

SatVerdict run_kissat_to_file(const std::string& kissat, const std::string& cnf, int tl, int seed,
                              const std::string& out_path, const std::function<bool()>& stop_wanted) {
    std::string a_time = "--time=" + std::to_string(tl), a_seed = "--seed=" + std::to_string(seed);
    std::vector<char*> argv = {const_cast<char*>(kissat.c_str()), const_cast<char*>("-q"),
                               const_cast<char*>(a_time.c_str()), const_cast<char*>(a_seed.c_str()),
                               const_cast<char*>(cnf.c_str()), nullptr};
    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    posix_spawn_file_actions_addopen(&fa, 1, out_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    posix_spawn_file_actions_adddup2(&fa, 1, 2);
    pid_t pid = 0;
    int rc = posix_spawn(&pid, kissat.c_str(), &fa, nullptr, argv.data(), environ);
    posix_spawn_file_actions_destroy(&fa);
    if (rc != 0) throw std::runtime_error("failed to spawn kissat: " + std::to_string(rc));
    sat_calls_total.fetch_add(1, std::memory_order_relaxed);

    int status = 0;
    bool interrupted = false;
    for (;;) {
        pid_t r = waitpid(pid, &status, WNOHANG);
        if (r == pid || (r < 0 && errno != EINTR)) break;
        if (!interrupted && stop_wanted()) {
            kill(pid, SIGKILL);  // вердикт пробы не нужен; ждём, чтобы не оставить зомби
            interrupted = true;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(interrupted ? 50 : 1000));
    }
    if (interrupted) return SatVerdict::INTERRUPTED;

    std::ifstream in(out_path);
    std::string line;
    while (std::getline(in, line)) {
        if (line == "s SATISFIABLE") return SatVerdict::SAT;
        if (line == "s UNSATISFIABLE") return SatVerdict::UNSAT;
    }
    sat_unknown_total.fetch_add(1, std::memory_order_relaxed);
    return SatVerdict::UNKNOWN;
}

bool read_coloring_model(const std::string& out_path, int nverts, int ncolors, std::vector<int>& colors) {
    colors.assign(nverts, 0);
    std::ifstream in(out_path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] != 'v') continue;
        std::istringstream ss(line.substr(1));
        long long lit;
        while (ss >> lit) {
            if (lit <= 0) continue;
            long long i = (lit - 1) / ncolors;
            int c = (int)((lit - 1) % ncolors) + 1;
            if (i < nverts && colors[i] == 0) colors[i] = c;
        }
    }
    for (int c : colors) if (c == 0) return false;
    return true;
}

long long coloring_conflicts(const std::vector<int>& vertices, const std::vector<int>& colors, int k2, int n) {
    long long bad = 0;
    for (size_t i = 0; i < vertices.size(); ++i)
        for (size_t j = i + 1; j < vertices.size(); ++j)
            if (colors[i] == colors[j] && dist2(vertices[i], vertices[j], n) == k2) ++bad;
    return bad;
}

std::vector<int> prepare_to_color_101(
    const std::vector<int>& base_v,
    const std::vector<int>& brute_v, size_t from1,
    const std::vector<int>& other_v, size_t from2,
    int n, int k2, const std::vector<FuncPtr101>& functions, int extra) {
    std::vector<int> to_color;
    to_color.reserve(base_v.size() + brute_v.size() + other_v.size());
    to_color.insert(to_color.end(), base_v.begin(), base_v.end());
    for (size_t i = from1; i < brute_v.size(); i++) {
        if (is_allowed_101(brute_v[i], base_v, n, k2, functions, extra)) to_color.push_back(brute_v[i]);
    }
    for (size_t i = from2; i < other_v.size(); i++) {
        if (is_allowed_101(other_v[i], base_v, n, k2, functions, extra)) to_color.push_back(other_v[i]);
    }
    return to_color;
}
