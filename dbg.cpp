#include "dbg.hpp"
#include "hash_map.hpp"
#include "fasta.hpp"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unistd.h>

static std::string clip_polya(const std::string& seq, size_t min_run = 10)
{
    size_t end = seq.size();
    while (end > 0 && (seq[end - 1] == 'A' || seq[end - 1] == 'a')) --end;
    if (seq.size() - end > min_run) return seq.substr(0, end);
    return seq;
}

struct TidSetHash {
    size_t operator()(const std::vector<uint32_t>& v) const {
        size_t h = 0;
        for (uint32_t x : v) h ^= x + 0x9e3779b9 + (h << 6) + (h >> 2);
        return h;
    }
};

#pragma pack(push, 1)
struct KmerEc { Kmer key; uint32_t ec; };
#pragma pack(pop)

static inline void put_varint(std::vector<uint8_t>& out, uint64_t x) {
    while (x >= 0x80) { out.push_back((uint8_t)x | 0x80); x >>= 7; }
    out.push_back((uint8_t)x);
}
static inline uint64_t get_varint(const uint8_t*& p) {
    uint64_t x = 0; int s = 0; uint8_t b;
    do { b = *p++; x |= (uint64_t)(b & 0x7f) << s; s += 7; } while (b & 0x80);
    return x;
}

struct ColorStore {
    static const size_t CH = 64u << 20;
    std::vector<std::vector<uint8_t>> chunks;
    std::vector<uint64_t> locs;
    std::vector<uint8_t>  enc;
    uint64_t nbytes = 0;
    ColorStore() { chunks.emplace_back(); chunks.back().reserve(CH); }
    uint32_t add(const std::vector<uint32_t>& t) {
        enc.clear();
        put_varint(enc, t.size());
        uint32_t prev = 0;
        for (size_t j = 0; j < t.size(); ++j) { put_varint(enc, j == 0 ? t[j] : t[j] - prev); prev = t[j]; }
        if (chunks.back().size() + enc.size() > CH) { chunks.emplace_back(); chunks.back().reserve(CH); }
        auto& c = chunks.back();
        uint64_t loc = ((uint64_t)(chunks.size() - 1) << 40) | (uint64_t)c.size();
        c.insert(c.end(), enc.begin(), enc.end());
        nbytes += enc.size();
        locs.push_back(loc);
        return (uint32_t)(locs.size() - 1);
    }
    void decode(uint32_t id, std::vector<uint32_t>& out) const {
        uint64_t L = locs[id];
        const uint8_t* p = chunks[L >> 40].data() + (L & ((1ull << 40) - 1));
        uint64_t n = get_varint(p);
        out.resize(n);
        uint32_t prev = 0;
        for (uint64_t j = 0; j < n; ++j) {
            prev = (j == 0) ? (uint32_t)get_varint(p) : (uint32_t)(prev + get_varint(p));
            out[j] = prev;
        }
    }
    size_t size() const { return locs.size(); }
    void clear() { std::vector<std::vector<uint8_t>>().swap(chunks);
                   std::vector<uint64_t>().swap(locs);
                   std::vector<uint8_t>().swap(enc); }
};

void DBG::build(const std::string& fasta_path, int ksize)
{
    if (ksize < 1 || ksize > 31) throw std::invalid_argument("k must be 1-31");
    k = ksize;
    m = minimizer_len(k);
    constexpr int B = 4;
    size_t fsize = 0;
    { std::ifstream f(fasta_path, std::ios::ate | std::ios::binary);
      if (f) fsize = (size_t)f.tellg(); }
    size_t est_per_bucket = (fsize / 4) / B + 16;

    ColorStore colors;
    std::unordered_map<uint64_t, std::vector<uint32_t>> fp_to_ids;
    TidSetHash fp_of;
    std::vector<uint32_t> cmp_scratch;

    std::unordered_map<uint64_t, uint32_t> trans;
    auto get_or_create_ec = [&](std::vector<uint32_t> tids) -> uint32_t {
        uint64_t fp = fp_of(tids);
        auto& ids = fp_to_ids[fp];
        for (uint32_t id : ids) { colors.decode(id, cmp_scratch); if (cmp_scratch == tids) return id; }
        uint32_t id = colors.add(tids);
        ids.push_back(id);
        return id;
    };

    const char* td = std::getenv("TMPDIR");
    std::string tmpdir = (td && *td) ? td : "/tmp/";
    if (tmpdir.back() != '/') tmpdir += '/';
    std::string Tpath = tmpdir + "pk_kmer_" + std::to_string((long)getpid()) + ".tmp";
    std::string Upath = tmpdir + "pk_uni_"  + std::to_string((long)getpid()) + ".tmp";

    uint64_t n_written = 0;
    {
        std::ofstream tf(Tpath, std::ios::binary);
        if (!tf) throw std::runtime_error("cannot open build temp: " + Tpath);
        std::vector<KmerEc> wbuf; wbuf.reserve(1u << 20);
        auto flush = [&]() {
            if (wbuf.empty()) return;
            tf.write(reinterpret_cast<const char*>(wbuf.data()),
                     (std::streamsize)wbuf.size() * sizeof(KmerEc));
            n_written += wbuf.size(); wbuf.clear();
        };
        for (int b = 0; b < B; b++) {
            KmerMap bucket(est_per_bucket);
            uint32_t tid = 0;
            bool first = (b == 0);
            parse_fasta(fasta_path, [&](const std::string& name, const std::string& raw) {
                std::string seq = clip_polya(raw);
                if (first) {
                    transcript_names.push_back(name);
                    transcript_lengths.push_back(static_cast<uint32_t>(seq.size()));
                }
                uint32_t mytid = tid++;
                if ((int)seq.size() < k) return;
                std::vector<Kmer> local;
                Kmer km;
                for (size_t i = 0; i + (size_t)k <= seq.size(); i++) {
                    bool ok = (i == 0) ? encode_kmer(seq.c_str(), k, km)
                                       : roll_kmer(km, seq[i + k - 1], k, km);
                    if (!ok) continue;
                    Kmer ck = canonical(km, k);
                    if ((int)(mm_hash(ck) % B) == b) local.push_back(ck);
                }
                std::sort(local.begin(), local.end());
                local.erase(std::unique(local.begin(), local.end()), local.end());
                for (Kmer ck : local) {
                    KmerEntry* e = bucket.find(ck);
                    if (!e) bucket.insert(ck, {get_or_create_ec({mytid}), 0});
                    else {
                        uint64_t tkey = ((uint64_t)e->contig_id << 32) | mytid;
                        auto ti = trans.find(tkey);
                        if (ti != trans.end()) { e->contig_id = ti->second; continue; }
                        std::vector<uint32_t> nt;
                        colors.decode(e->contig_id, nt);
                        nt.push_back(mytid);
                        uint32_t ne = get_or_create_ec(std::move(nt));
                        trans.emplace(tkey, ne);
                        e->contig_id = ne;
                    }
                }
            });
            for (const auto& s : bucket.table)
                if (s.key != KmerMap::EMPTY) {
                    wbuf.push_back({s.key, s.value.contig_id});
                    if (wbuf.size() == wbuf.capacity()) flush();
                }
        }
        flush();
    }
    n_kmers = n_written;
    n_ec = colors.size();
    std::cerr << "\rDone — " << n_kmers << " k-mers, " << n_ec << " ECs\n";
    { decltype(fp_to_ids) t; fp_to_ids.swap(t); }

    {
        std::ofstream uf(Upath, std::ios::binary);
        if (!uf) throw std::runtime_error("cannot open build temp: " + Upath);
        uint32_t nec = (uint32_t)colors.size(); uf.write((char*)&nec, 4);
        uint64_t blob_sz = colors.nbytes;        uf.write((char*)&blob_sz, 8);
        for (const auto& ch : colors.chunks)
            uf.write((const char*)ch.data(), (std::streamsize)ch.size());
    }
    ec_spill_path = Upath;
    colors.clear();

    auto read_pairs = [&](auto&& per_pair) {
        std::ifstream tf(Tpath, std::ios::binary);
        std::vector<KmerEc> buf(1u << 16);
        for (uint64_t left = n_written; left; ) {
            size_t take = (size_t)std::min<uint64_t>(left, buf.size());
            tf.read((char*)buf.data(), (std::streamsize)take * sizeof(KmerEc));
            for (size_t i = 0; i < take; i++) per_pair(buf[i]);
            left -= take;
        }
    };
    MPHF kmer_mphf;
    {
        std::vector<uint64_t> keys; keys.reserve(n_written);
        read_pairs([&](const KmerEc& p) { keys.push_back(p.key); });
        kmer_mphf.build(std::move(keys));
    }
    std::vector<uint32_t> kmer_ec_val(n_written);
    read_pairs([&](const KmerEc& p) { kmer_ec_val[kmer_mphf.lookup(p.key)] = p.ec; });
    std::remove(Tpath.c_str());
    auto ec_index = [&](Kmer ck) -> int64_t { return (int64_t)kmer_mphf.lookup(ck); };

    std::vector<bool> assigned(n_written, false);
    struct MZE { uint64_t mm; uint32_t cid; uint32_t mpos; };
    std::vector<MZE> mz;
    contigs.clear();
    cseq_off.clear();
    {
        std::vector<int64_t> idx;
        parse_fasta(fasta_path, [&](const std::string&, const std::string& raw) {
            std::string seq = clip_polya(raw);
            if ((int)seq.size() < k) return;
            size_t n = seq.size() - k + 1;
            idx.assign(n, -1);
            Kmer km;
            for (size_t i = 0; i < n; i++) {
                bool ok = (i == 0) ? encode_kmer(seq.c_str(), k, km)
                                   : roll_kmer(km, seq[i + k - 1], k, km);
                if (!ok) continue;
                idx[i] = ec_index(canonical(km, k));
            }
            for (size_t j = 0; j < n; ) {
                int64_t ij = idx[j];
                if (ij < 0 || assigned[ij]) { ++j; continue; }
                uint32_t ec = kmer_ec_val[ij];
                size_t end = j;
                while (end + 1 < n && idx[end + 1] >= 0 && !assigned[idx[end + 1]] &&
                       kmer_ec_val[idx[end + 1]] == ec)
                    ++end;
                uint32_t len = static_cast<uint32_t>(end - j + 1);
                uint32_t cid = static_cast<uint32_t>(contigs.size());
                contigs.push_back({ec, len});
                cseq_off.push_back(cseq.nbases);
                std::string sub = seq.substr(j, (size_t)len + k - 1);
                for (char c : sub) cseq.push_base(base_to_bits(c));
                for (size_t p = j; p <= end; p++) assigned[idx[p]] = true;
                uint64_t last_mm = ~uint64_t(0); uint32_t last_pos = ~0u;
                scan_minimizers(sub, k, m, [&](size_t, uint64_t mm, size_t mpos) {
                    if (mm == last_mm && (uint32_t)mpos == last_pos) return;
                    mz.push_back({mm, cid, (uint32_t)mpos});
                    last_mm = mm; last_pos = (uint32_t)mpos;
                });
                j = end + 1;
            }
        });
    }
    { std::vector<uint32_t> t; kmer_ec_val.swap(t); }
    { MPHF t; std::swap(kmer_mphf, t); }

    std::vector<uint64_t> distinct;
    distinct.reserve(mz.size());
    for (const auto& e : mz) distinct.push_back(e.mm);
    std::sort(distinct.begin(), distinct.end());
    distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
    mmphf.build(distinct);
    uint64_t nslots = distinct.size();
    minz_key.assign(nslots, 0);
    for (uint64_t mmv : distinct) minz_key[mmphf.lookup(mmv)] = mmv;
    { std::vector<uint64_t> t; distinct.swap(t); }

    minz_off.assign(nslots + 1, 0);
    for (const auto& e : mz) minz_off[mmphf.lookup(e.mm) + 1]++;
    for (uint64_t s = 0; s < nslots; ++s) minz_off[s + 1] += minz_off[s];
    minz_occ.resize(mz.size());
    {
        std::vector<uint32_t> cur(minz_off.begin(), minz_off.end() - 1);
        for (const auto& e : mz)
            minz_occ[cur[mmphf.lookup(e.mm)]++] =
                ((uint64_t)e.cid << 32) | (uint64_t)e.mpos;
    }

}

KmerLoc DBG::lookup(Kmer fwd) const
{
    if (minz_key.empty()) return {};
    int qp;
    uint64_t mm = minimizer_brute(fwd, k, m, qp);
    uint64_t slot = mmphf.lookup(mm);
    if (slot >= minz_key.size() || minz_key[slot] != mm) return {};
    Kmer ck = canonical(fwd, k);
    int km = k - m;
    for (uint32_t e = minz_off[slot]; e < minz_off[slot + 1]; ++e) {
        uint64_t occ  = minz_occ[e];
        uint32_t cid  = (uint32_t)(occ >> 32);
        uint32_t mpos = (uint32_t)(occ & 0xffffffffu);
        int64_t maxs = (int64_t)contigs[cid].length - 1;
        int64_t s0 = (int64_t)mpos - km; if (s0 < 0) s0 = 0;
        int64_t s1 = (int64_t)mpos;      if (s1 > maxs) s1 = maxs;
        for (int64_t s = s0; s <= s1; ++s) {
            Kmer ext = cseq.extract(cseq_off[cid] + (size_t)s, k);
            if (canonical(ext, k) == ck)
                return {true, cid, (uint32_t)s, (ext == fwd)};
        }
    }
    return {};
}

static const uint32_t MAGIC_V10 = 0x58494B41;
static const uint32_t MAGIC     = 0x58494B42;

void DBG::save(const std::string& path) const
{
    std::ofstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open index file for writing: " + path);
    auto wr = [&](const void* p, size_t n) { f.write(reinterpret_cast<const char*>(p), n); };

    wr(&MAGIC, 4);
    int32_t kk = k, mm = m; wr(&kk, 4); wr(&mm, 4);
    wr(&n_kmers, 8);

    uint32_t nt = (uint32_t)transcript_names.size(); wr(&nt, 4);
    for (uint32_t i = 0; i < nt; i++) {
        uint32_t len = (uint32_t)transcript_names[i].size();
        wr(&len, 4); wr(transcript_names[i].data(), len); wr(&transcript_lengths[i], 4);
    }
    if (!ec_spill_path.empty()) {
        std::ifstream ef(ec_spill_path, std::ios::binary);
        if (!ef) throw std::runtime_error("cannot reopen EC spill: " + ec_spill_path);
        std::vector<char> buf(1u << 20);
        while (ef.read(buf.data(), buf.size()) || ef.gcount())
            wr(buf.data(), (size_t)ef.gcount());
    } else {
        uint32_t nec = (uint32_t)unitigs.size(); wr(&nec, 4);
        std::vector<uint8_t> blob;
        for (const auto& u : unitigs) {
            put_varint(blob, u.tids.size());
            uint32_t prev = 0;
            for (size_t j = 0; j < u.tids.size(); ++j) {
                put_varint(blob, (j == 0) ? u.tids[j] : (u.tids[j] - prev));
                prev = u.tids[j];
            }
        }
        uint64_t blob_sz = blob.size(); wr(&blob_sz, 8);
        wr(blob.data(), blob_sz);
    }
    uint32_t nc = (uint32_t)contigs.size(); wr(&nc, 4);
    wr(contigs.data(), nc * sizeof(Contig));
    wr(cseq_off.data(), nc * 8);
    uint64_t nb = cseq.nbases, nw = cseq.words.size(); wr(&nb, 8); wr(&nw, 8);
    wr(cseq.words.data(), nw * 8);

    uint64_t mn = mmphf.n, nl = mmphf.levels.size(); wr(&mn, 8); wr(&nl, 8);
    for (const auto& lv : mmphf.levels) {
        wr(&lv.size, 8); wr(&lv.seed, 8); wr(&lv.base, 8);
        uint64_t nbw = lv.bits.size(), nrw = lv.rank.size(); wr(&nbw, 8); wr(&nrw, 8);
        wr(lv.bits.data(), nbw * 8); wr(lv.rank.data(), nrw * 8);
    }
    uint64_t nk = minz_key.size(); wr(&nk, 8);
    wr(minz_key.data(), nk * 8);
    wr(minz_off.data(), (nk + 1) * 4);
    uint64_t no = minz_occ.size(); wr(&no, 8);
    wr(minz_occ.data(), no * 8);
}

void DBG::load(const std::string& path)
{
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open index file: " + path);
    auto rd = [&](void* p, size_t n) { f.read(reinterpret_cast<char*>(p), n); };

    uint32_t magic; rd(&magic, 4);
    if (magic != MAGIC && magic != MAGIC_V10)
        throw std::runtime_error("bad/old index file magic (rebuild the index)");
    bool is_v11 = (magic == MAGIC);
    int32_t kk, mm; rd(&kk, 4); rd(&mm, 4); k = kk; m = mm;
    rd(&n_kmers, 8);

    uint32_t nt; rd(&nt, 4);
    transcript_names.resize(nt); transcript_lengths.resize(nt);
    for (uint32_t i = 0; i < nt; i++) {
        uint32_t len; rd(&len, 4);
        transcript_names[i].resize(len); rd(transcript_names[i].data(), len);
        rd(&transcript_lengths[i], 4);
    }
    uint32_t nec; rd(&nec, 4);
    n_ec = nec;
    unitigs.resize(nec);
    if (is_v11) {
        uint64_t blob_sz; rd(&blob_sz, 8);
        const size_t BUF = 1u << 20;
        std::vector<uint8_t> buf(BUF);
        size_t blen = 0, bpos = 0; uint64_t left_in_file = blob_sz;
        auto refill = [&]() {
            std::copy(buf.begin() + bpos, buf.begin() + blen, buf.begin());
            blen -= bpos; bpos = 0;
            size_t want = std::min(BUF - blen, (size_t)left_in_file);
            f.read(reinterpret_cast<char*>(buf.data() + blen), want);
            blen += want; left_in_file -= want;
        };
        auto next = [&]() -> uint64_t {
            if (blen - bpos < 10) refill();
            uint64_t x = 0; int s = 0; uint8_t b;
            do { b = buf[bpos++]; x |= (uint64_t)(b & 0x7f) << s; s += 7; } while (b & 0x80);
            return x;
        };
        for (uint32_t i = 0; i < nec; i++) {
            uint64_t nti = next();
            unitigs[i].tids.resize(nti);
            uint32_t prev = 0;
            for (uint64_t j = 0; j < nti; j++) {
                prev = (j == 0) ? (uint32_t)next() : (uint32_t)(prev + next());
                unitigs[i].tids[j] = prev;
            }
        }
    } else {
        for (uint32_t i = 0; i < nec; i++) {
            uint32_t nti; rd(&nti, 4); unitigs[i].tids.resize(nti); rd(unitigs[i].tids.data(), nti * 4);
        }
    }
    uint32_t nc; rd(&nc, 4);
    contigs.resize(nc); rd(contigs.data(), nc * sizeof(Contig));
    cseq_off.resize(nc); rd(cseq_off.data(), nc * 8);
    uint64_t nb, nw; rd(&nb, 8); rd(&nw, 8);
    cseq.nbases = nb; cseq.words.resize(nw); rd(cseq.words.data(), nw * 8);

    uint64_t mn, nl; rd(&mn, 8); rd(&nl, 8);
    mmphf.n = mn; mmphf.levels.resize(nl);
    for (auto& lv : mmphf.levels) {
        rd(&lv.size, 8); rd(&lv.seed, 8); rd(&lv.base, 8);
        uint64_t nbw, nrw; rd(&nbw, 8); rd(&nrw, 8);
        lv.bits.resize(nbw); rd(lv.bits.data(), nbw * 8);
        lv.rank.resize(nrw); rd(lv.rank.data(), nrw * 8);
    }
    uint64_t nk; rd(&nk, 8);
    minz_key.resize(nk); rd(minz_key.data(), nk * 8);
    minz_off.resize(nk + 1); rd(minz_off.data(), (nk + 1) * 4);
    uint64_t no; rd(&no, 8);
    minz_occ.resize(no); rd(minz_occ.data(), no * 8);
}

void DBG::print_stats() const
{
    std::cout << "k                  : " << k << "\n";
    std::cout << "minimizer (m)      : " << m << "\n";
    std::cout << "Transcripts        : " << transcript_names.size() << "\n";
    std::cout << "Distinct k-mers    : " << n_kmers << "\n";
    std::cout << "Equivalence classes: " << (unitigs.empty() ? n_ec : unitigs.size()) << "\n";
    std::cout << "Contigs            : " << contigs.size() << "\n";
    std::cout << "Minimizers (MPHF)  : " << minz_key.size()
              << "  occ=" << minz_occ.size() << "  " << mmphf.bits_per_key() << " bits/minz\n";
}
