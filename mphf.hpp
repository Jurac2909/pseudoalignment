#pragma once
#include <cstdint>
#include <vector>

struct MPHF {
    struct Level {
        std::vector<uint64_t> bits;
        std::vector<uint64_t> rank;
        uint64_t size = 0;
        uint64_t seed = 0;
        uint64_t base = 0;
    };
    std::vector<Level> levels;
    uint64_t n = 0;

    static uint64_t mix(uint64_t x, uint64_t seed) {
        x ^= seed;
        x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
        x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
        x ^= x >> 33;
        return x;
    }
    static bool getbit(const std::vector<uint64_t>& v, uint64_t i) {
        return (v[i >> 6] >> (i & 63)) & 1ULL;
    }
    static void setbit(std::vector<uint64_t>& v, uint64_t i) {
        v[i >> 6] |= (1ULL << (i & 63));
    }

    void build(std::vector<uint64_t> keys, double gamma = 2.0) {
        n = keys.size();
        levels.clear();
        std::vector<uint64_t> cur = std::move(keys);
        uint64_t seed = 0x9e3779b97f4a7c15ULL;
        while (!cur.empty() && levels.size() < 64) {
            Level lv;
            lv.seed = seed;
            uint64_t m = (uint64_t)(gamma * (double)cur.size()) + 64;
            m = (m + 63) & ~63ULL;
            lv.size = m;
            std::vector<uint64_t> A(m / 64, 0), C(m / 64, 0);
            for (uint64_t key : cur) {
                uint64_t h = mix(key, seed) % m;
                if (getbit(A, h)) setbit(C, h);
                else              setbit(A, h);
            }
            std::vector<uint64_t> next;
            for (uint64_t key : cur) {
                uint64_t h = mix(key, seed) % m;
                if (getbit(C, h)) next.push_back(key);
            }
            for (size_t w = 0; w < A.size(); ++w) A[w] &= ~C[w];
            lv.bits = std::move(A);
            lv.rank.assign(lv.bits.size() + 1, 0);
            for (size_t w = 0; w < lv.bits.size(); ++w)
                lv.rank[w + 1] = lv.rank[w] + (uint64_t)__builtin_popcountll(lv.bits[w]);
            levels.push_back(std::move(lv));
            cur = std::move(next);
            seed = mix(seed, 0xD1B54A32D192ED03ULL);
        }
        uint64_t base = 0;
        for (auto& lv : levels) { lv.base = base; base += lv.rank.back(); }
    }

    uint64_t lookup(uint64_t key) const {
        for (const auto& lv : levels) {
            uint64_t h = mix(key, lv.seed) % lv.size;
            uint64_t w = h >> 6, b = h & 63;
            if ((lv.bits[w] >> b) & 1ULL) {
                uint64_t within = lv.rank[w]
                    + (uint64_t)__builtin_popcountll(lv.bits[w] & ((1ULL << b) - 1ULL));
                return lv.base + within;
            }
        }
        return 0;
    }

    uint64_t size() const { return n; }
    size_t bits_per_key() const {
        size_t b = 0;
        for (const auto& lv : levels) b += lv.size + lv.rank.size() * 64;
        return n ? b / n : 0;
    }
};
