#pragma once
#include "kmer.hpp"
#include <vector>
#include <cstdint>

struct KmerEntry {
    uint32_t contig_id;
    uint32_t offset;
};

struct KmerMap {
    static constexpr Kmer EMPTY = ~Kmer(0);

    struct Slot {
        Kmer key = EMPTY;
        KmerEntry value = {};
    };

    std::vector<Slot> table;
    size_t count = 0;

    KmerMap() = default;

    explicit KmerMap(size_t expected) {
        size_t cap = expected + expected / 4 + 16;
        table.assign(cap, Slot{});
    }

    size_t size() const { return count; }

    KmerEntry* find(Kmer key) {
        if (table.empty()) return nullptr;
        size_t cap = table.size();
        size_t idx = slot_of(key, cap);
        while (table[idx].key != EMPTY) {
            if (table[idx].key == key) return &table[idx].value;
            if (++idx == cap) idx = 0;
        }
        return nullptr;
    }

    const KmerEntry* find(Kmer key) const {
        if (table.empty()) return nullptr;
        size_t cap = table.size();
        size_t idx = slot_of(key, cap);
        while (table[idx].key != EMPTY) {
            if (table[idx].key == key) return &table[idx].value;
            if (++idx == cap) idx = 0;
        }
        return nullptr;
    }

    void insert(Kmer key, const KmerEntry& val) {
        if (table.empty() || (count + 1) * 100 > table.size() * 85) grow();
        size_t cap = table.size();
        size_t idx = slot_of(key, cap);
        while (table[idx].key != EMPTY && table[idx].key != key)
            if (++idx == cap) idx = 0;
        if (table[idx].key == EMPTY) ++count;
        table[idx] = {key, val};
    }

    void grow() {
        size_t new_cap = table.empty() ? 1024 : table.size() + table.size() / 2 + 16;
        std::vector<Slot> bigger(new_cap, Slot{});
        for (const auto& s : table) {
            if (s.key == EMPTY) continue;
            size_t idx = slot_of(s.key, new_cap);
            while (bigger[idx].key != EMPTY)
                if (++idx == new_cap) idx = 0;
            bigger[idx] = s;
        }
        table = std::move(bigger);
    }

    Slot* begin() { return table.data(); }
    Slot* end()   { return table.data() + table.size(); }
    const Slot* begin() const { return table.data(); }
    const Slot* end()   const { return table.data() + table.size(); }

private:
    static size_t mix(Kmer k) {
        k ^= k >> 33;
        k *= 0xff51afd7ed558ccdULL;
        k ^= k >> 33;
        return static_cast<size_t>(k);
    }

    static size_t slot_of(Kmer key, size_t cap) {
        return static_cast<size_t>((static_cast<__uint128_t>(mix(key)) * cap) >> 64);
    }
};
