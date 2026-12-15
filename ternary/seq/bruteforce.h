#pragma once

#include <optional>
#include <set>
#include <map>
#include <utility>
#include <cassert>
#include <algorithm>
#include <functional>

#include "core.h"
#include "sat.h"

struct Conf101 {
    std::vector<int> vertexes_in_conf;
    std::vector<int> remaining_vertices;

    Conf101(const std::vector<int>& verts, const std::vector<int>& rem)
        : vertexes_in_conf(verts), remaining_vertices(rem) {}
};

struct ConfQueue101 {
    std::vector<Conf101> queue;
    size_t cur_idx = 0;

    void add(const Conf101& c) {
        queue.push_back(c);
    }
};

class BruteforceSolver101 {
public:
    BruteforceSolver101(
        std::map<int, int>& res,
        ConfQueue101& q,
        const std::vector<FuncPtr101>& filts,
        const std::string& cmd,
        const std::string& fn,
        int nn,
        int kk2,
        size_t ttip,
        int chsz,
        const std::string& reorder_strat = "sum_distance"
    ) : results(res), que(q), filters(filts), command(cmd), filename(fn), n(nn), k2(kk2),
        start_len(ttip), chunk_size(chsz), coloringsb(0), reorder_strategy(reorder_strat), ncolors(nn + 1), extra(0), use_dedup(true), strong_dedup(false) {

            // Вычисляем bits_per_vert для хэширования
            int tmp = POW3[n] - 1;
            bits_per_vert = 0;
            while (tmp > 0) { bits_per_vert++; tmp >>= 1; }

            std::cout << "created a new task: cmd: " << command << "; filename: " << filename << std::endl;
            std::cout << "bits_per_vert=" << bits_per_vert << " max_pack=" << 128 / bits_per_vert << std::endl;
        }

    void run() {
        if (use_dedup) {
            ops = all_perms_101(que.queue[0].vertexes_in_conf, n);
            std::cout << "Automorphisms found: " << ops.size() << std::endl;
        }

        staged_bruteforce();

        std::cout << "results: " << std::endl;
        for (auto& [k, v] : results) {
            std::cout << k << ": " << v << std::endl;
        }

        std::cout << "already seen: (size: count): " << std::endl;
        for (auto& [k, v] : seen_constructions_total) {
            std::cout << k << ": " << v << std::endl;
        }

        std::cout << "queue: " << std::endl;
        for (auto& conf : que.queue) {
            std::cout << "[";
            for (auto v : conf.vertexes_in_conf) {
                std::cout << v << ", ";
            }
            std::cout << "] others_left: ";
            std::cout << conf.remaining_vertices.size();
            std::cout << std::endl;
        }
    }

private:
    // Хэш: пакуем отсортированные вершины в __int128
    // n=9: 15 бит/верш → 8 вершин; n=12: 20 бит/верш → 6 вершин
    std::optional<__int128> Z(const std::vector<int>& add_verts) const {
        size_t num = add_verts.size();
        if (num == 0) return std::nullopt;
        int max_pack = 128 / bits_per_vert;
        if (static_cast<int>(num) > max_pack) return std::nullopt;

        std::vector<int> sorted_add = add_verts;
        std::sort(sorted_add.begin(), sorted_add.end());

        __int128 hash = 0;
        for (size_t i = 0; i < num; ++i) {
            __int128 vert_bits = static_cast<__int128>(sorted_add[i]);
            hash |= (vert_bits << (i * bits_per_vert));
        }
        return hash;
    }

    void staged_bruteforce() {
        while (que.cur_idx < que.queue.size()) {
            auto& current = que.queue[que.cur_idx];
            std::vector<int> real_rem;
            std::copy_if(current.remaining_vertices.begin(), current.remaining_vertices.end(),
                         std::back_inserter(real_rem),
                         [this](int num) {
                             return is_allowed_101(num, que.queue[que.cur_idx].vertexes_in_conf, n, k2, filters, extra);
                         });
            size_t rem_size = real_rem.size();
            if (rem_size == 0) {
                std::cout << "FAILED TO FINISH WITHIN A BLOCK" << std::endl;
                std::cout << "The last construction is: [";
                for (auto v : que.queue[que.cur_idx].vertexes_in_conf) {
                    std::cout << v << ", ";
                }
                std::cout << "]" << std::endl;
                return;
            }

            std::vector<int> reordered;
            if (reorder_strategy == "max_elimination") {
                reordered = reorder_by_max_elimination_101(real_rem, 0, static_cast<int>(rem_size), n, k2);
            } else {
                reordered = reorder_by_sum_distance_101(current.vertexes_in_conf, real_rem, 0, static_cast<int>(rem_size), n);
            }

            size_t work_size = std::min(static_cast<size_t>(chunk_size), rem_size);
            std::vector<int> vertexes_to_work_on(reordered.begin(), reordered.begin() + work_size);
            std::vector<int> after_chunk(reordered.begin() + work_size, reordered.end());

            bruteforce_nolimits(
                current.vertexes_in_conf,
                vertexes_to_work_on,
                0,
                after_chunk
            );
            // Per-queue-entry cache: accumulate stats, then clear
            for (auto& [k, v] : seen_constructions) seen_constructions_total[k] += v;
            seen_constructions.clear();
            seen_configs.clear();
            que.cur_idx += 1;
        }
    }

    void bruteforce_nolimits(
        std::vector<int> base_v,
        const std::vector<int>& vertexes_to_work_on,
        size_t id_in_work,
        const std::vector<int>& remaining_v
    ) {
        bool evil_flag = true;

        if (coloringsb % 1000 == 0) {
            std::cout << "Colored for now bruteforce: " << coloringsb
                      << " queue state: " << que.cur_idx << "/" << que.queue.size() << std::endl;
        }

        // Дедупликация через Z + ops
        if (use_dedup && base_v.size() > static_cast<size_t>(start_len)) {
            std::vector<int> add_verts(base_v.begin() + start_len, base_v.end());
            std::sort(add_verts.begin(), add_verts.end());
            auto maybe_hash = Z(add_verts);
            if (maybe_hash) {
                std::pair<int, __int128> key{static_cast<int>(add_verts.size()), *maybe_hash};
                if (seen_configs.count(key)) {
                    seen_constructions[add_verts.size()]++;
                    return;
                }
                // Добавляем все эквивалентные конфигурации
                for (const auto& op : ops) {
                    const auto& signs = op.first;
                    const auto& perm = op.second;
                    std::vector<int> new_add = add_verts;
                    for (int& vert : new_add) {
                        vert = apply_transform_101(vert, signs, perm, n);
                    }
                    std::sort(new_add.begin(), new_add.end());
                    auto new_hash = Z(new_add);
                    if (new_hash) {
                        std::pair<int, __int128> new_key{static_cast<int>(add_verts.size()), *new_hash};
                        seen_configs.insert(new_key);
                    }
                }
                seen_configs.insert(key);

                // Strong dedup: σ ∈ B_n такие, что σ(b) = a0 для какого-то b ∈ add_verts
                // (case 2: A не сохраняется setwise, но a0 попадает в образ через b)
                if (strong_dedup && start_len == 1) {
                    int a0 = base_v[0];
                    int target_zeros = num_zeros(a0, n);
                    for (int b : add_verts) {
                        if (num_zeros(b, n) != target_zeros) continue;
                        auto maybe = find_sigma_to_target_101(b, a0, n);
                        if (!maybe) continue;
                        const auto& signs_b = maybe->first;
                        const auto& perm_b = maybe->second;
                        int sigma_a0 = apply_transform_101(a0, signs_b, perm_b, n);
                        std::vector<int> sigma_rest;
                        sigma_rest.reserve(add_verts.size() - 1);
                        for (int v : add_verts) {
                            if (v == b) continue;
                            sigma_rest.push_back(apply_transform_101(v, signs_b, perm_b, n));
                        }
                        for (const auto& op : ops) {
                            const auto& signs_t = op.first;
                            const auto& perm_t = op.second;
                            std::vector<int> B_prime;
                            B_prime.reserve(add_verts.size());
                            B_prime.push_back(apply_transform_101(sigma_a0, signs_t, perm_t, n));
                            for (int sv : sigma_rest) {
                                B_prime.push_back(apply_transform_101(sv, signs_t, perm_t, n));
                            }
                            std::sort(B_prime.begin(), B_prime.end());
                            auto h = Z(B_prime);
                            if (h) seen_configs.insert({(int)B_prime.size(), *h});
                        }
                    }
                }
            }
        }

        bool is_c;
        if (id_in_work < vertexes_to_work_on.size()) {
            coloringsb++;
            is_c = is_colorable_101(
                prepare_to_color_101(base_v, vertexes_to_work_on, id_in_work, remaining_v, 0, n, k2, filters, extra),
                start_len,
                ncolors,
                k2, n,
                filename,
                command
            );
            if (is_c) {
                results[1000 + base_v.size()]++;
                return;
            }
        }

        auto verts_no_chunk = prepare_to_color_101(base_v, {}, 0, remaining_v, 0, n, k2, filters, extra);
        coloringsb++;
        is_c = is_colorable_101(verts_no_chunk, start_len, ncolors, k2, n, filename, command);
        bool saved_by_retry = false;
        if (!is_c && retry_enabled) {
            coloringsb++;
            is_c = is_colorable_101(verts_no_chunk, start_len, ncolors, k2, n, filename, retry_command);
            if (is_c) saved_by_retry = true;
        }
        if (is_c) {
            if (saved_by_retry) {
                results[2000 + base_v.size()]++;
            } else {
                results[base_v.size()]++;
            }
        } else {
            Conf101 new_conf(base_v, remaining_v);
            que.queue.push_back(new_conf);
            if (evil_flag) {
                std::cout << "new constr by v: ";
                for (size_t i = start_len; i < base_v.size(); i++) std::cout << base_v[i] << " ";
                std::cout << std::endl;
            }
        }

        std::vector<int> new_base(base_v.begin(), base_v.end());
        new_base.push_back(0);
        for (size_t i = id_in_work; i < vertexes_to_work_on.size(); i++) {
            if (!is_allowed_101(vertexes_to_work_on[i], base_v, n, k2, filters, extra)) {
                continue;
            }
            new_base[new_base.size() - 1] = vertexes_to_work_on[i];

            std::vector<int> sub_reordered;
            if (reorder_strategy == "max_elimination") {
                sub_reordered = reorder_by_max_elimination_101(vertexes_to_work_on, i + 1,
                    static_cast<int>(vertexes_to_work_on.size()), n, k2);
            } else {
                sub_reordered = reorder_by_sum_distance_101(new_base, vertexes_to_work_on, i + 1,
                    static_cast<int>(vertexes_to_work_on.size()), n);
            }

            bruteforce_nolimits(
                new_base,
                sub_reordered,
                0,
                remaining_v
            );
        }
    }

    std::map<int, int>& results;
    std::map<int, int> seen_constructions;
    std::vector<std::pair<std::vector<int>, std::vector<int>>> ops;  // автоморфизмы (signs, perm)
    ConfQueue101& que;
    std::vector<FuncPtr101> filters;
    std::string command;
    std::string filename;
    int n;
    int k2;
    size_t start_len;
    int chunk_size;
    int coloringsb;
    std::string reorder_strategy;
    int ncolors;
    int bits_per_vert;
    std::set<std::pair<int, __int128>> seen_configs;

    int extra;
    bool use_dedup;
    bool strong_dedup;
    std::string retry_command;
    bool retry_enabled = false;
    std::map<int, int> seen_constructions_total;  // accumulated across queue entries

public:
    void set_ncolors(int nc) { ncolors = nc; }
    void set_extra(int e) { extra = e; }
    void set_use_dedup(bool v) { use_dedup = v; }
    void set_strong_dedup(bool v) { strong_dedup = v; if (v) use_dedup = true; }
    void set_retry_command(const std::string& cmd) { retry_command = cmd; retry_enabled = true; }
};
