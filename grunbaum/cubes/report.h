#pragma once
#include "gtree.h"

// The mean of the samples, its standard error, the median, and the profile by depth and by kind.
static void report(const std::vector<gt::Solver::Sampled>& x, const std::string& name) {
    const double N = std::max<size_t>(1, x.size());
    double n = 0, c = 0, vn = 0, vc = 0;
    int depth = 0;
    std::map<int, std::pair<double, double>> at;
    std::map<std::string, std::pair<double, double>> kind;
    std::vector<double> q;
    for (auto& s : x) {
        n += s.nodes / N, c += s.cpu / N, depth = std::max(depth, s.depth), q.push_back(s.cpu);
        for (auto& [d, p] : s.at) at[d].first += p.first / N, at[d].second += p.second / N;
        for (auto& [d, p] : s.kind) kind[d].first += p.first / N, kind[d].second += p.second / N;
    }
    for (auto& s : x) vn += (s.nodes - n) * (s.nodes - n), vc += (s.cpu - c) * (s.cpu - c);
    std::sort(q.begin(), q.end());
    const double e = std::sqrt(1 / N / std::max(1.0, N - 1));
    std::printf("SAMPLE %s: %zu samples, nodes %.3g +- %.2g, thread-hours %.3g +- %.2g (median %.3g, from %.3g to %.3g), depth %d\n", name.c_str(), x.size(), n,
                e * std::sqrt(vn), c / 3600, e * std::sqrt(vc) / 3600, q.empty() ? 0 : q[q.size() / 2] / 3600, q.empty() ? 0 : q[0] / 3600, q.empty() ? 0 : q.back() / 3600, depth);
    std::printf("  by depth (nodes / thread-hours):");
    for (auto& [d, p] : at) std::printf(" %d:%.2g/%.2g", d, p.first, p.second / 3600);
    std::printf("\n  by kind:");
    for (auto& [d, p] : kind) std::printf(" %s:%.2g/%.2g", d.c_str(), p.first, p.second / 3600);
    std::printf("\n");
}
