#pragma once

#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <iostream>
#include <cassert>
#include <functional>
#include <optional>

// Вершины {-1,0,1}^n кодируются как числа 0..3^n-1 в тернарной системе.
// Тритовое значение 0 → координата -1, 1 → 0, 2 → 1.

// Предвычисленные степени тройки (до n=12)
constexpr int POW3[13] = {
    1, 3, 9, 27, 81, 243, 729, 2187, 6561, 19683, 59049, 177147, 531441
};

// Извлечь координату i из вершины v (возвращает -1, 0, 1)
inline int coord(int v, int i) {
    return ((v / POW3[i]) % 3) - 1;
}

// Собрать вершину из вектора координат (-1, 0, 1)
inline int make_vertex(const std::vector<int>& coords) {
    int v = 0;
    for (int i = 0; i < (int)coords.size(); i++) {
        v += (coords[i] + 1) * POW3[i];
    }
    return v;
}

// Вершина "все нули" (координаты 0,0,...,0) = тритовое 1,1,...,1
inline int zero_vertex(int n) {
    int v = 0;
    for (int i = 0; i < n; i++) v += POW3[i];  // каждый трит = 1 (координата 0)
    return v;
}

// Квадрат расстояния между двумя вершинами
inline int dist2(int a, int b, int n) {
    int s = 0;
    for (int i = 0; i < n; i++) {
        int diff = coord(a, i) - coord(b, i);
        s += diff * diff;
    }
    return s;
}

// Количество нулевых координат (степень "неугловатости")
inline int num_zeros(int v, int n) {
    int count = 0;
    for (int i = 0; i < n; i++) if (coord(v, i) == 0) count++;
    return count;
}

using FuncPtr101 = bool (*)(int, const std::vector<int>&, int, int, int);

// Вершина на расстоянии <= k2 от всех base вершин, и != 0
inline bool is_within_101(int vertex, const std::vector<int>& vertexes, int n, int k2, int /*extra*/) {
    for (auto v : vertexes) {
        int d = dist2(v, vertex, n);
        if (d > k2 || d == 0) return false;
    }
    return true;
}

// Запрет треугольника (K3): вершина v не образует K3 с парой из graph_vertexes
inline bool is_not_created_k3_101(int v, const std::vector<int>& graph_vertexes, int n, int k2, int /*extra*/) {
    int ln = graph_vertexes.size();
    for (int i1 = 0; i1 < ln; ++i1) {
        int v1 = graph_vertexes[i1];
        for (int i2 = i1 + 1; i2 < ln; ++i2) {
            int v2 = graph_vertexes[i2];
            if (dist2(v1, v2, n) != k2) continue;
            if (dist2(v, v1, n) == k2 && dist2(v, v2, n) == k2) return false;
        }
    }
    return true;
}

// Запрет K4: вершина v не образует K4 с тройкой из graph_vertexes
inline bool is_not_created_k4_101(int v, const std::vector<int>& graph_vertexes, int n, int k2, int /*extra*/) {
    int ln = graph_vertexes.size();
    for (int i1 = 0; i1 < ln; ++i1) {
        int v1 = graph_vertexes[i1];
        for (int i2 = i1 + 1; i2 < ln; ++i2) {
            int v2 = graph_vertexes[i2];
            if (dist2(v1, v2, n) != k2) continue;
            for (int i3 = i2 + 1; i3 < ln; ++i3) {
                int v3 = graph_vertexes[i3];
                if (dist2(v1, v3, n) != k2 || dist2(v2, v3, n) != k2) continue;
                if (dist2(v, v1, n) == k2 && dist2(v, v2, n) == k2 && dist2(v, v3, n) == k2) return false;
            }
        }
    }
    return true;
}

// Фильтр: num_zeros(v) >= min_zeros (extra parameter)
// Угловая вершина (0 нулей) тянет всех; неугловая — только таких же или более неугловых.
inline bool min_zeros_filter(int v, const std::vector<int>& /*vertexes*/, int n, int /*k2*/, int min_zeros) {
    return num_zeros(v, n) >= min_zeros;
}

// Фильтр чётности нулей (v2, только для чётного k²): dist²(x,y) ≡ num_zeros(x) + num_zeros(y) (mod 2),
// значит при чётном k² диаметральные рёбра не пересекают классы чётности num_zeros. Минимальный
// контрпример (10-критический граф) связен ⇒ целиком лежит в классе старта, а у старта ровно d нулей.
inline bool zero_parity_filter(int v, const std::vector<int>& /*vertexes*/, int n, int /*k2*/, int d) {
    return (num_zeros(v, n) - d) % 2 == 0;
}

// v3: усиленное исключение ранних типов. Типы ребра пары упорядочены (π: τ_0, τ_1, ...), кейс j — ребро
// старта типа τ_j. Лемма: выберем старт среди вершин контрпримера с d нулями так, чтобы π-первый тип его
// диаметральных рёбер был π-минимален; тогда ни у одной вершины контрпримера с d нулями нет диаметральных
// рёбер типов τ_0..τ_{j−1}. Тип ребра считается относительно его конца с d нулями (у второго конца нулей
// не меньше); при равном числе нулей он симметричен. v2 запрещал ранние рёбра только у старта, маской
// вершин; при обмене s↔t (он есть в G_0, когда у t тоже d нулей) маска не инвариантна, и часть орбит
// дедуп не раскрывал (их покрывают ранние типы по индукции по j). Фильтр по базе симметричен и
// B_n-эквивариантен ⇒ G_0-инвариантен. Проверка: experiments/excl2/REPORT.md.
struct Excl2 {
    int j = 0;                       // место кейса в π: запрещены типы с рангом < j
    int d = 0;
    unsigned char rank[13][13][13];  // rank[z1][a0][a1] — место типа в π, 255 — не тип пары
};

// Ребро (u, w) раннего типа? Тип — относительно u, у которого d нулей.
inline bool excl2_early(const Excl2& e, int u, int w, int n) {
    int z1 = 0, a0 = 0, a1 = 0;
    for (int i = 0; i < n; i++) {
        int cu = coord(u, i), cw = coord(w, i);
        if (cu == 0) { if (cw != 0) z1++; }
        else if (cw == 0) a0++;
        else if (cw == -cu) a1++;
    }
    return e.rank[z1][a0][a1] < e.j;
}

// v не образует раннего диаметрального ребра ни с одной вершиной базы.
inline bool excl2_ok(const Excl2& e, int v, const std::vector<int>& base, int n, int k2) {
    if (e.j == 0) return true;
    const bool vd = num_zeros(v, n) == e.d;
    for (int b : base) {
        if (b == v || dist2(b, v, n) != k2) continue;
        if (num_zeros(b, n) == e.d && excl2_early(e, b, v, n)) return false;
        if (vd && excl2_early(e, v, b, n)) return false;
    }
    return true;
}

// Тот же запрет фильтром движка: драйвер ставит g_excl2 на время кейса, воркеры только читают.
inline const Excl2* g_excl2 = nullptr;
inline bool excl2_filter_101(int v, const std::vector<int>& base, int n, int k2, int /*extra*/) {
    return !g_excl2 || excl2_ok(*g_excl2, v, base, n, k2);
}

// В самой базе нет ранних рёбер (для джобов чекпоинта, созданных с более слабым запретом v2).
inline bool excl2_base_ok(const Excl2& e, const std::vector<int>& base, int n, int k2) {
    for (size_t i = 1; i < base.size(); i++)
        if (!excl2_ok(e, base[i], std::vector<int>(base.begin(), base.begin() + i), n, k2)) return false;
    return true;
}

// is_allowed: проверяет все фильтры
inline bool is_allowed_101(int v, const std::vector<int>& graph_vertexes, int n, int k2,
                           const std::vector<FuncPtr101>& functions, int extra = 0) {
    for (auto f : functions) {
        if (!f(v, graph_vertexes, n, k2, extra)) return false;
    }
    return true;
}

// Реордер по числу убиваемых вершин (max_elimination)
inline std::vector<int> reorder_by_max_elimination_101(
    const std::vector<int>& poten_v, int from, int to, int n, int k2)
{
    int sz = to - from;
    std::vector<std::pair<int, int>> vctr(sz);
    for (int i = from; i < to; i++) {
        int candidate = poten_v[i];
        int eliminates = 0;
        for (int j = from; j < to; j++) {
            if (i == j) continue;
            if (dist2(candidate, poten_v[j], n) > k2) {
                eliminates++;
            }
        }
        vctr[i - from] = {-eliminates, candidate};
    }
    std::sort(vctr.begin(), vctr.end());
    std::vector<int> result(sz);
    std::transform(vctr.begin(), vctr.end(), result.begin(),
                   [](const std::pair<int, int>& p) { return p.second; });
    return result;
}

// Реордер по сумме расстояний (sum_distance)
inline std::vector<int> reorder_by_sum_distance_101(
    const std::vector<int>& base_v,
    const std::vector<int>& poten_v, int from, int to, int n)
{
    int sz = to - from;
    std::vector<std::pair<int, int>> vctr(sz);
    for (int i = from; i < to; i++) {
        vctr[i - from].second = poten_v[i];
        for (auto vv : base_v) {
            vctr[i - from].first -= dist2(vv, poten_v[i], n);
        }
    }
    std::sort(vctr.begin(), vctr.end());
    std::vector<int> result(sz);
    std::transform(vctr.begin(), vctr.end(), result.begin(),
                   [](const std::pair<int, int>& p) { return p.second; });
    return result;
}

///////////////////////////////////////////////
// Симметрии {-1,0,1}^n: перестановки координат (S_n) + отражения (x_i → -x_i)
// Группа B_n = S_n ⋉ (Z/2Z)^n, размер n! * 2^n

// Применить (signs, perm) к вершине: coord_new[perm[i]] = signs[i] * coord_old[i]
inline int apply_transform_101(int v, const std::vector<int>& signs, const std::vector<int>& perm, int n) {
    int result = 0;
    for (int i = 0; i < n; i++) {
        int c = coord(v, i) * signs[i];
        result += (c + 1) * POW3[perm[i]];
    }
    return result;
}

// Найти σ = (signs, perm) такое, что apply_transform_101(b, signs, perm, n) == target.
// Возможно только если num_zeros(b) == num_zeros(target).
// Возвращает одно решение (детерминированно).
inline std::optional<std::pair<std::vector<int>, std::vector<int>>>
find_sigma_to_target_101(int b, int target, int n) {
    std::vector<int> b_zero, b_nonzero, t_zero, t_nonzero;
    for (int i = 0; i < n; i++) {
        if (coord(b, i) == 0) b_zero.push_back(i);
        else b_nonzero.push_back(i);
        if (coord(target, i) == 0) t_zero.push_back(i);
        else t_nonzero.push_back(i);
    }
    if (b_zero.size() != t_zero.size()) return std::nullopt;

    std::vector<int> perm(n);
    for (size_t i = 0; i < b_zero.size(); i++) perm[b_zero[i]] = t_zero[i];
    for (size_t i = 0; i < b_nonzero.size(); i++) perm[b_nonzero[i]] = t_nonzero[i];

    std::vector<int> signs(n, 1);
    for (int i : b_nonzero) {
        if (coord(b, i) != coord(target, perm[i])) signs[i] = -1;
    }
    return std::make_pair(signs, perm);
}

// Найти все автоморфизмы множества вершин.
// Возвращает пары (signs, perm), где signs[i] ∈ {-1, +1}, perm[i] = куда идёт координата i.
// Оптимизация: группируем координаты по (abs_sum, |signed_sum|), перебираем только внутри групп.
inline std::vector<std::pair<std::vector<int>, std::vector<int>>> all_perms_101(
    const std::vector<int>& vertexes, int n)
{
    std::vector<std::pair<std::vector<int>, std::vector<int>>> result;

    std::vector<int> sorted_v = vertexes;
    std::sort(sorted_v.begin(), sorted_v.end());

    // Поколонные суммы оригинала
    std::vector<int> abs_sum(n, 0), signed_sum(n, 0);
    for (int v : vertexes) {
        for (int i = 0; i < n; i++) {
            int c = coord(v, i);
            abs_sum[i] += (c != 0) ? 1 : 0;
            signed_sum[i] += c;
        }
    }

    // Целевые профили: координата j имеет профиль (abs_sum[j], signed_sum[j])
    std::map<std::pair<int,int>, std::vector<int>> tgt_groups;
    for (int j = 0; j < n; j++) {
        tgt_groups[{abs_sum[j], signed_sum[j]}].push_back(j);
    }

    std::vector<int> permuted(vertexes.size());
    std::vector<int> perm(n);

    // Перебираем все 2^n комбинаций отражений
    for (int sign_mask = 0; sign_mask < (1 << n); sign_mask++) {
        std::vector<int> signs(n);
        for (int i = 0; i < n; i++) {
            signs[i] = (sign_mask & (1 << i)) ? -1 : 1;
        }

        // Профили источника после отражений: (abs_sum[i], signs[i] * signed_sum[i])
        std::map<std::pair<int,int>, std::vector<int>> src_groups;
        for (int i = 0; i < n; i++) {
            src_groups[{abs_sum[i], signs[i] * signed_sum[i]}].push_back(i);
        }

        // Проверка совместимости
        bool compatible = (src_groups.size() == tgt_groups.size());
        if (compatible) {
            for (auto& [key, src_coords] : src_groups) {
                auto it = tgt_groups.find(key);
                if (it == tgt_groups.end() || it->second.size() != src_coords.size()) {
                    compatible = false;
                    break;
                }
            }
        }
        if (!compatible) continue;

        // Пары (src_coords, tgt_coords) для каждого профиля
        std::vector<std::pair<std::vector<int>, std::vector<int>>> group_pairs;
        for (auto& [key, src_coords] : src_groups) {
            group_pairs.emplace_back(src_coords, tgt_groups[key]);
        }

        // Перебор биекций внутри групп
        std::function<void(int)> enumerate = [&](int g_idx) {
            if (g_idx == (int)group_pairs.size()) {
                for (size_t i = 0; i < vertexes.size(); i++)
                    permuted[i] = apply_transform_101(vertexes[i], signs, perm, n);
                std::sort(permuted.begin(), permuted.end());
                if (permuted == sorted_v)
                    result.emplace_back(signs, perm);
                return;
            }
            auto& [src_coords, tgt_coords] = group_pairs[g_idx];
            std::vector<int> tgt_vals = tgt_coords;
            std::sort(tgt_vals.begin(), tgt_vals.end());
            do {
                for (size_t i = 0; i < src_coords.size(); i++)
                    perm[src_coords[i]] = tgt_vals[i];
                enumerate(g_idx + 1);
            } while (std::next_permutation(tgt_vals.begin(), tgt_vals.end()));
        };

        enumerate(0);
    }

    return result;
}
