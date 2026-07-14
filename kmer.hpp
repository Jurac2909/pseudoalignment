#pragma once
#include <cstdint>
#include <string>

using Kmer = uint64_t;

inline uint8_t base_to_bits(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default:            return 255;
    }
}

inline char bits_to_base(uint8_t b) {
    switch (b & 3) {
        case 0: return 'A';
        case 1: return 'C';
        case 2: return 'G';
        default: return 'T';
    }
}

inline uint8_t complement_bits(uint8_t b) {
    switch (b) {
        case 0: return 3;
        case 1: return 2;
        case 2: return 1;
        default: return 0;
    }
}

inline bool encode_kmer(const char* s, int k, Kmer& out) {
    out = 0;
    for (int i = 0; i < k; ++i) {
        uint8_t b = base_to_bits(s[i]);
        if (b == 255) return false;
        out = (out << 2) | b;
    }
    return true;
}

inline std::string decode_kmer(Kmer km, int k) {
    std::string s(k, 'A');
    for (int i = k - 1; i >= 0; --i) {
        s[i] = bits_to_base(km & 3);
        km >>= 2;
    }
    return s;
}

inline Kmer reverse_complement(Kmer km, int k) {
    Kmer x = ~km;
    x = ((x >> 2)  & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2);
    x = ((x >> 4)  & 0x0F0F0F0F0F0F0F0FULL) | ((x & 0x0F0F0F0F0F0F0F0FULL) << 4);
    x = ((x >> 8)  & 0x00FF00FF00FF00FFULL) | ((x & 0x00FF00FF00FF00FFULL) << 8);
    x = ((x >> 16) & 0x0000FFFF0000FFFFULL) | ((x & 0x0000FFFF0000FFFFULL) << 16);
    x = (x >> 32) | (x << 32);
    return x >> (2 * (32 - k));
}

inline Kmer canonical(Kmer km, int k) {
    Kmer rc = reverse_complement(km, k);
    return km < rc ? km : rc;
}

inline bool roll_kmer(Kmer prev, char next_base, int k, Kmer& out) {
    uint8_t b = base_to_bits(next_base);
    if (b == 255) return false;
    Kmer mask = (k < 32) ? ((Kmer(1) << (2 * k)) - 1) : ~Kmer(0);
    out = ((prev << 2) | b) & mask;
    return true;
}

inline uint64_t mm_hash(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    return x;
}

inline uint64_t minimizer_of(Kmer kmer, int k, int m, int& pos_out) {
    const uint64_t mmask = (Kmer(1) << (2 * m)) - 1;
    uint64_t best_h = ~uint64_t(0), best_mm = 0;
    int best_pos = 0;
    for (int i = 0; i <= k - m; ++i) {
        int shift = 2 * (k - m - i);
        uint64_t mm  = (kmer >> shift) & mmask;
        uint64_t cmm = canonical(mm, m);
        uint64_t h   = mm_hash(cmm);
        if (h < best_h) { best_h = h; best_mm = cmm; best_pos = i; }
    }
    pos_out = best_pos;
    return best_mm;
}
