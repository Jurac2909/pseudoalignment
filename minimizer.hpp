#pragma once
#include "kmer.hpp"
#include <cstdint>
#include <functional>
#include <string>

inline int minimizer_len(int k) { return (k > 11) ? (k - 8) : (k + 1) / 2; }

inline uint64_t mmhash(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33; return x;
}

inline uint64_t minimizer_brute(Kmer kmer, int k, int m, int& pos) {
    const uint64_t mmask = (Kmer(1) << (2 * m)) - 1;
    uint64_t best_h = ~uint64_t(0), best_mm = 0; int best_pos = 0;
    for (int i = 0; i <= k - m; ++i) {
        uint64_t mmf = (kmer >> (2 * (k - m - i))) & mmask;
        uint64_t cmm = canonical(mmf, m);
        uint64_t h = mmhash(cmm);
        if (h < best_h) { best_h = h; best_mm = cmm; best_pos = i; }
    }
    pos = best_pos;
    return best_mm;
}

inline void scan_minimizers(const std::string& seq, int k, int m,
    const std::function<void(size_t kpos, uint64_t mm, size_t mpos)>& cb)
{
    int n = (int)seq.size();
    if (n < k) return;
    const uint64_t mmask = (Kmer(1) << (2 * m)) - 1;
    const int rcsh = 2 * (m - 1);
    Kmer fwd = 0, rc = 0;
    int valid = 0;
    struct E { int pos; uint64_t h; uint64_t mm; };
    const int CAP = 64;
    E ring[CAP]; int head = 0, cnt = 0;
    for (int q = 0; q < n; ++q) {
        uint8_t b = base_to_bits(seq[q]);
        if (b == 255) { valid = 0; cnt = 0; fwd = rc = 0; continue; }
        fwd = ((fwd << 2) | b) & mmask;
        rc  = (rc >> 2) | (Kmer(complement_bits(b)) << rcsh);
        ++valid;
        if (valid < m) continue;
        int mpos = q - m + 1;
        uint64_t cmm = (fwd < rc) ? fwd : rc;
        uint64_t h = mmhash(cmm);
        while (cnt > 0 && ring[(head + cnt - 1) % CAP].h > h) --cnt;
        ring[(head + cnt) % CAP] = {mpos, h, cmm}; ++cnt;
        if (q >= k - 1 && valid >= k) {
            int kpos = q - k + 1;
            while (cnt > 0 && ring[head].pos < kpos) { head = (head + 1) % CAP; --cnt; }
            const E& f = ring[head];
            cb((size_t)kpos, f.mm, (size_t)f.pos);
        }
    }
}
