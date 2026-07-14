#pragma once
#include "dbg.hpp"
#include <vector>
#include <string>
#include <atomic>

extern std::atomic<uint64_t> g_skip_count;
extern std::atomic<uint64_t> g_kmer_count;

std::vector<uint32_t> pseudoalign(const std::string& read, const DBG& g);
