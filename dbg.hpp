#pragma once
#include "kmer.hpp"
#include "packedseq.hpp"
#include "minimizer.hpp"
#include "mphf.hpp"
#include <vector>
#include <string>
#include <cstdint>

struct Unitig {
    std::vector<uint32_t> tids;
};

struct Contig {
    uint32_t ec_id;
    uint32_t length;
};

struct KmerLoc {
    bool     found = false;
    uint32_t contig_id = 0;
    uint32_t offset = 0;
    bool     fwd_strand = false;
};

struct DBG {
    int      k = 0;
    int      m = 0;
    uint64_t n_kmers = 0;
    uint64_t n_ec = 0;

    std::vector<Unitig> unitigs;
    std::vector<Contig> contigs;

    PackedSeq             cseq;
    std::vector<uint64_t> cseq_off;

    MPHF                  mmphf;
    std::vector<uint64_t> minz_key;
    std::vector<uint32_t> minz_off;
    std::vector<uint64_t> minz_occ;

    std::vector<std::string> transcript_names;
    std::vector<uint32_t>    transcript_lengths;

    std::string ec_spill_path;

    using Transcript = std::pair<std::string, std::string>;

    void build(const std::string& fasta_path, int k);
    void save(const std::string& path) const;
    void load(const std::string& path);
    void print_stats() const;

    KmerLoc lookup(Kmer fwd_kmer) const;
};
