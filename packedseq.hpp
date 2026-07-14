#pragma once
#include "kmer.hpp"
#include <vector>
#include <cstdint>

struct PackedSeq {
    std::vector<uint64_t> words;
    size_t nbases = 0;

    void push_base(uint8_t b) {
        size_t w = nbases >> 5;
        int slot = nbases & 31;
        if (w >= words.size()) words.push_back(0);
        words[w] |= (uint64_t(b & 3) << (2 * (31 - slot)));
        ++nbases;
    }

    Kmer extract(size_t start, int k) const {
        Kmer out = 0;
        for (int i = 0; i < k; ++i) {
            size_t pos = start + (size_t)i;
            uint8_t b = (words[pos >> 5] >> (2 * (31 - (int)(pos & 31)))) & 3;
            out = (out << 2) | b;
        }
        return out;
    }
};
