#include "core.hpp"

#include <fstream>

namespace alder {

Reference::Reference(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open reference " + path);
    std::string line;
    while (std::getline(input, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (!contigs.empty()) {
                contigs.back().end = int(bases.size());
                bases.append(32, 'N');
            }
            size_t end = line.find_first_of(" \t", 1);
            contigs.push_back({line.substr(1, end == std::string::npos ? end : end - 1),
                               int(bases.size()), 0});
        } else {
            if (contigs.empty()) throw std::runtime_error("missing FASTA header");
            for (char& base : line) base = "ACGTN"[base_codes[uint8_t(base)]];
            bases += line;
        }
        if (bases.size() >= (1ULL << 30)) throw std::runtime_error("reference exceeds 1 GiB");
    }
    if (contigs.empty() || bases.empty()) throw std::runtime_error("empty reference");
    contigs.back().end = int(bases.size());
    int contig = 0;
    for (int pos = 0; pos < int(bases.size()); pos += 512) {
        while (contig + 1 < int(contigs.size()) && pos >= contigs[contig + 1].begin) ++contig;
        blocks.push_back(contig);
    }
}

SeedIndex::SeedIndex(const Reference& ref, int kmer, int w, int threads)
    : buckets(bucket_count), k(kmer), window(w) {
    const int length = int(ref.bases.size());
    std::vector<Part> parts(threads);
    parallel_for(threads, [&](int worker) {
        auto& local = parts[worker];
        local.resize(bucket_count);
        const int first = int(int64_t(length) * worker / threads);
        const int last = int(int64_t(length) * (worker + 1) / threads);
        scan_seeds(ref.bases.data(), std::max(0, first - k - window),
                   std::min(length, last + k + window), k, window, [&](Seed seed) {
            if (seed.pos < first || seed.pos >= last) return;
            const auto packed = (seed.key >> bucket_bits) << 32
                              | uint32_t(2 * seed.pos + seed.reverse);
            local[seed.key & bucket_mask].push_back(packed);
        });
    });

    finish(parts, threads);
}

SeedIndex::SeedIndex(const Reference& ref, const SeedIndex& primary, int threads)
    : buckets(bucket_count), k(31), window(1) {
    const int length = int(ref.bases.size());
    std::vector<Part> parts(threads);
    parallel_for(threads, [&](int worker) {
        auto& local = parts[worker];
        local.resize(bucket_count);
        const int first = int(int64_t(length) * worker / threads);
        const int last = int(int64_t(length) * (worker + 1) / threads);
        uint64_t previous = UINT64_MAX;
        bool frequent = false;
        scan_contexts(ref.bases.data(), std::max(0, first - 30),
                      std::min(length, last + 30), primary.k,
                      [&](uint64_t code, int position, bool reverse, Seed pivot) {
            if (position < first || position >= last) return true;
            if (pivot.key != previous) {
                previous = pivot.key;
                frequent = primary.find(pivot.key).count > repeat_context_cutoff;
            }
            if (!frequent) return true;
            const uint64_t key = context_key(code);
            local[key & bucket_mask].push_back((key >> bucket_bits) << 32 |
                                               uint32_t(2 * position + reverse));
            return true;
        });
    });
    finish(parts, threads);
}

void SeedIndex::finish(std::vector<Part>& parts, int threads) {
    std::atomic<int> next{0};
    std::vector<size_t> repeats(threads);
    parallel_for(threads, [&](int worker) {
        std::vector<uint64_t> records;
        for (;;) {
            int i = next.fetch_add(1, std::memory_order_relaxed);
            if (i >= bucket_count) break;
            records.clear();
            size_t total = 0;
            for (auto& part : parts) total += part[i].size();
            if (!total) continue;
            records.reserve(total);
            for (auto& part : parts) {
                records.insert(records.end(), part[i].begin(), part[i].end());
                std::vector<uint64_t>().swap(part[i]);
            }
            std::sort(records.begin(), records.end());
            auto& bucket = buckets[i];
            unsigned keys = 1;
            for (size_t j = 1; j < records.size(); ++j) {
                keys += (records[j] >> 32) != (records[j - 1] >> 32);
            }
            bucket.table.resize(std::bit_ceil((keys * 5 + 2) / 4));
            bucket.positions.reserve(total + total / overflow);
            for (size_t first = 0, last = 0; first < records.size(); first = last) {
                const auto id = uint32_t(records[first] >> 32);
                for (last = first + 1; last < records.size() && (records[last] >> 32) == id; ++last) {}
                const unsigned count = unsigned(last - first);
                if (count > repeat_context_cutoff) repeats[worker] += count;
                const unsigned tag = std::min(count, overflow);
                const uint64_t entry = (uint64_t(tag) << (32 + key_bits))
                                     | (uint64_t(id) << 32) | bucket.positions.size();
                const size_t mask = bucket.table.size() - 1;
                size_t slot = id & mask;
                while (bucket.table[slot]) slot = (slot + 1) & mask;
                bucket.table[slot] = entry;
                if (tag == overflow) bucket.positions.push_back(count);
                for (size_t j = first; j < last; ++j) bucket.positions.push_back(uint32_t(records[j]));
            }
        }
    });
    for (const size_t count : repeats) repeat_locations += count;
}

}  // namespace alder
