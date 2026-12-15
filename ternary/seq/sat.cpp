#include "sat.h"

long long colorings_101 = 0;

bool call_binary_101(std::string command) {
    std::unique_ptr<FILE, decltype(&pclose)> pipe(popen(command.c_str(), "r"), pclose);
    if (!pipe) {
        throw std::runtime_error("failed to call kissat");
    }

    char buffer[128];
    std::string response;
    while (fgets(buffer, sizeof(buffer), pipe.get()) != nullptr) {
        response += buffer;
    }
    colorings_101 += 1;
    if (colorings_101 % 1000 == 0) {
        std::cout << "real colorings happened: " << colorings_101 << std::endl;
    }
    return response.find(" SATISFIABLE") != std::string::npos;
}

int encode_101(int v_index, int c, int ncolors) {
    return v_index * ncolors + c;
}

bool is_colorable_101(const std::vector<int>& vertices, int tip, int ncolors, int k2, int n,
                      std::string filename, std::string command_to_run) {
    std::vector<std::vector<int>> clauses;
    int col = 1;

    for (int i = 0; i < tip; i++) {
        clauses.push_back({encode_101(i, col, ncolors)});
        ++col;
    }

    // Рёбра: вершины на расстоянии k2 не могут иметь одинаковый цвет
    for (size_t i = 0; i < vertices.size(); ++i) {
        for (size_t j = i + 1; j < vertices.size(); ++j) {
            if (dist2(vertices[i], vertices[j], n) == k2) {
                for (int c = 1; c <= ncolors; ++c) {
                    clauses.push_back({-encode_101(i, c, ncolors), -encode_101(j, c, ncolors)});
                }
            }
        }
    }

    // Каждая вершина — хотя бы один цвет
    for (size_t i = 0; i < vertices.size(); ++i) {
        std::vector<int> clause;
        for (int c = 1; c <= ncolors; ++c) {
            clause.push_back(encode_101(i, c, ncolors));
        }
        clauses.push_back(clause);
    }

    std::ofstream out(filename, std::ios::trunc);
    if (!out.is_open()) {
        throw std::runtime_error("Cannot open file: " + filename);
    }

    int n_vars = vertices.size() * ncolors;
    out << "p cnf " << n_vars << " " << clauses.size() << "\n";
    for (const auto& clause : clauses) {
        for (int lit : clause) {
            out << lit << " ";
        }
        out << "0\n";
    }
    out.close();

    return call_binary_101(command_to_run);
}

bool is_colorable_101(const std::vector<int>& vertices, int tip, int ncolors, int k2, int n,
                      const std::string& kissat_path, const std::string& filename, int time_limit) {
    std::string command = kissat_path + " " + filename + " -q --time=" + std::to_string(time_limit);
    return is_colorable_101(vertices, tip, ncolors, k2, n, filename, command);
}

std::vector<int> prepare_to_color_101(
    const std::vector<int>& base_v,
    const std::vector<int>& brute_v,
    size_t from1,
    const std::vector<int>& other_v,
    size_t from2,
    int n, int k2, const std::vector<FuncPtr101>& functions, int extra)
{
    std::vector<int> to_color;
    to_color.reserve(base_v.size() + brute_v.size() + other_v.size());
    to_color.insert(to_color.end(), base_v.begin(), base_v.end());
    for (size_t i = from1; i < brute_v.size(); i++) {
        if (is_allowed_101(brute_v[i], base_v, n, k2, functions, extra)) {
            to_color.push_back(brute_v[i]);
        }
    }
    for (size_t i = from2; i < other_v.size(); i++) {
        if (is_allowed_101(other_v[i], base_v, n, k2, functions, extra)) {
            to_color.push_back(other_v[i]);
        }
    }
    return to_color;
}
