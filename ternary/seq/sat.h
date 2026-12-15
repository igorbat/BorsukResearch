#pragma once

#include <vector>
#include <string>
#include <fstream>
#include <memory>
#include <cstdio>
#include <stdexcept>
#include <iostream>

#include "core.h"

extern long long colorings_101;

bool call_binary_101(std::string command);

int encode_101(int v_index, int c, int ncolors);

bool is_colorable_101(const std::vector<int>& vertices, int tip, int ncolors, int k2, int n,
                      std::string filename, std::string command_to_run);

bool is_colorable_101(const std::vector<int>& vertices, int tip, int ncolors, int k2, int n,
                      const std::string& kissat_path, const std::string& filename, int time_limit);

std::vector<int> prepare_to_color_101(
    const std::vector<int>& base_v,
    const std::vector<int>& brute_v,
    size_t from1,
    const std::vector<int>& other_v,
    size_t from2,
    int n, int k2, const std::vector<FuncPtr101>& functions, int extra = 0);
