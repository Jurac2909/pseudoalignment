#include "pseudoalign.hpp"
#include <algorithm>
#include <atomic>
#include <utility>
#include <vector>

std::atomic<uint64_t> g_skip_count{0};
std::atomic<uint64_t> g_kmer_count{0};

std::vector<uint32_t> pseudoalign(const std::string& read, const DBG& g)
{
    const int k = g.k;
    if ((int)read.size() < k) return {};

    thread_local std::vector<uint64_t> tx_support;
    thread_local std::vector<uint32_t> tx_seen;

    thread_local std::vector<std::pair<uint32_t, uint32_t>> ec_seq;
    if (tx_support.size() != g.transcript_names.size())
        tx_support.assign(g.transcript_names.size(), 0);
    ec_seq.clear();

    auto credit = [&](uint32_t ec, uint32_t run) {
        if (!ec_seq.empty() && ec_seq.back().first == ec) ec_seq.back().second += run;
        else ec_seq.push_back({ec, run});
    };

    uint64_t anchors = 0, skipped = 0, n_hit = 0;
    const size_t last = read.size() - (size_t)k;

    size_t i = 0;
    Kmer fwd = 0;
    bool have = false;
    while (i <= last) {
        if (!have) {
            if (!encode_kmer(read.c_str() + i, k, fwd)) { ++i; continue; }
            have = true;
        }
        ++anchors;
        KmerLoc e = g.lookup(fwd);
        if (e.found) {
            const Contig& c = g.contigs[e.contig_id];
            uint32_t run = 1;
            uint32_t remaining = e.fwd_strand ? (c.length - e.offset - 1) : e.offset;
            if (remaining > 0) {
                size_t check = i + remaining;
                if (check > last) check = last;
                if (check > i) {
                    Kmer fwd2;
                    if (encode_kmer(read.c_str() + check, k, fwd2)) {
                        KmerLoc e2 = g.lookup(fwd2);
                        if (e2.found && e2.contig_id == e.contig_id) {
                            skipped += check - i;
                            run += static_cast<uint32_t>(check - i);
                            i = check;
                            fwd = fwd2;
                        }
                    }
                }
            }
            credit(c.ec_id, run);
            n_hit += run;
        }
        ++i;
        if (i <= last && !roll_kmer(fwd, read[i + k - 1], k, fwd)) have = false;
    }

    if (anchors) { g_kmer_count += anchors; g_skip_count += skipped; }
    if (n_hit == 0) return {};

    tx_seen.clear();
    for (const auto& [ec, cnt] : ec_seq)
        for (uint32_t t : g.unitigs[ec].tids) {
            if (tx_support[t] == 0) tx_seen.push_back(t);
            tx_support[t] += cnt;
        }
    uint64_t best = 0;
    for (uint32_t t : tx_seen) best = std::max(best, tx_support[t]);
    for (uint32_t t : tx_seen) tx_support[t] = 0;
    if (best * 2 < n_hit) return {};

    thread_local std::vector<uint32_t> cur, tmp, best_set;
    cur.clear();
    best_set.clear();
    uint64_t cov = 0, best_cov = 0;
    for (const auto& [ec, cnt] : ec_seq) {
        const auto& nx = g.unitigs[ec].tids;
        if (cur.empty()) { cur = nx; cov = cnt; continue; }
        tmp.clear();
        std::set_intersection(cur.begin(), cur.end(), nx.begin(), nx.end(),
                              std::back_inserter(tmp));
        if (!tmp.empty()) {
            cur.swap(tmp);
            cov += cnt;
        } else {
            if (cov > best_cov) { best_cov = cov; best_set = cur; }
            cur = nx;
            cov = cnt;
        }
    }
    if (cov > best_cov) { best_cov = cov; best_set = cur; }
    return best_set;
}
