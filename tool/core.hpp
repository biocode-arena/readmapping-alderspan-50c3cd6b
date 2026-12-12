#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

namespace alder {

inline constexpr auto base_codes = [] {
    std::array<uint8_t, 256> out{};
    out.fill(4);
    out['A'] = out['a'] = 0; out['C'] = out['c'] = 1;
    out['G'] = out['g'] = 2; out['T'] = out['t'] = 3;
    return out;
}();

inline void reverse_complement_into(std::string& out, std::string_view query) {
    out.resize(query.size());
    for (size_t i = 0; i < query.size(); ++i) {
        out[query.size() - 1 - i] = "TGCAN"[base_codes[uint8_t(query[i])]];
    }
}

inline std::string reverse_complement(std::string_view query) {
    std::string out;
    reverse_complement_into(out, query);
    return out;
}

struct Contig {
    std::string name;
    int begin;
    int end;
};

struct Reference {
    std::string bases;
    std::vector<Contig> contigs;
    std::vector<int> blocks;
    explicit Reference(const std::string& path);
    int contig_at(int pos) const {
        if (pos < 0 || pos >= int(bases.size())) return -1;
        int c = blocks[unsigned(pos) >> 9];
        while (c + 1 < int(contigs.size()) && pos >= contigs[c + 1].begin) ++c;
        return pos >= contigs[c].begin && pos < contigs[c].end ? c : -1;
    }
};

struct Read {
    std::string name;
    std::string bases;
    std::string quality;
};

class Cigar {
    using Op = std::pair<int, char>;
    std::array<Op, 4> small;
    size_t used = 0;
    std::vector<Op> large;
public:
    std::span<const Op> operations() const {
        return large.empty() ? std::span(small.data(), used) : std::span(large);
    }
    void add(int count, char op) {
        if (count <= 0) return;
        if (!large.empty()) {
            if (large.back().second == op) large.back().first += count;
            else large.emplace_back(count, op);
        } else if (used > 0 && small[used - 1].second == op) {
            small[used - 1].first += count;
        } else if (used < small.size()) {
            small[used++] = {count, op};
        } else {
            large.assign(small.begin(), small.end());
            large.emplace_back(count, op);
        }
    }
    void append(const Cigar& other) {
        for (auto [length, op] : other.operations()) add(length, op);
    }
    void clear() {
        used = 0;
        large.clear();
    }
    void reverse() {
        if (large.empty()) std::reverse(small.begin(), small.begin() + used);
        else std::reverse(large.begin(), large.end());
    }
};

struct Alignment {
    int contig = -1;
    int begin = 0;
    int end = 0;
    int mapq = 0;
    bool reverse = false;
    Cigar cigar;
    bool valid() const { return contig >= 0; }
};

template<class Function>
void parallel_for(int workers, Function function) {
    std::vector<std::thread> threads;
    threads.reserve(workers - 1);
    for (int i = 1; i < workers; ++i) threads.emplace_back(function, i);
    function(0);
    for (auto& thread : threads) thread.join();
}

// Reference and query use the same permutation of canonical k-mer codes.
inline uint64_t seed_rank(uint64_t code, uint64_t mask) {
    code ^= code >> 17;
    code = (code * 0x2c1b3c6d1ULL) & mask;
    code ^= code >> 13;
    code = (code * 0x297a2d39bULL) & mask;
    return code ^ (code >> 16);
}

struct Seed {
    uint64_t key;
    int pos;
    bool reverse;
};

// A new minimum is immediate. Expiration scans the few seeds in the buffer.
template<int Window, class Report>
void scan_minima(const char* bases, int first, int last, int k, Report report) {
    static constexpr int ring = 15;
    std::array<Seed, ring + 1> recent;
    const uint64_t mask = (1ULL << (2 * k)) - 1;
    const int shift = 2 * k - 2;
    uint64_t f = 0, r = 0;
    int run = 0, previous = -1;
    Seed minimum{UINT64_MAX, -Window, false};
    for (int i = first; i < last; ++i) {
        const uint64_t base = base_codes[uint8_t(bases[i])];
        if (base > 3) {
            run = 0;
            continue;
        }
        f = ((f << 2) | base) & mask;
        r = (r >> 2) | ((base ^ 3) << shift);
        if (++run < k) continue;
        const bool reverse = r < f;
        const uint64_t key = seed_rank(reverse ? r : f, mask);
        const int pos = i - k + 1;
        const Seed seed{key, pos, reverse};
        recent[pos & ring] = seed;
        if (run < k + Window - 1) continue;
        if (minimum.pos <= pos - Window || run == k + Window - 1) {
            minimum = recent[(pos - Window + 1) & ring];
            bool tied = false;
            for (int j = Window - 2; j >= 0; --j) {
                const Seed other = recent[(pos - j) & ring];
                if (other.key <= minimum.key) {
                    tied = other.key == minimum.key;
                    minimum = other;
                }
            }
            if (tied) {
                for (int j = Window - 1; j >= 0; --j) {
                    const Seed other = recent[(pos - j) & ring];
                    if (other.key == minimum.key && other.pos > previous) report(other);
                }
            } else if (minimum.pos > previous) {
                report(minimum);
            }
            previous = std::max(previous, minimum.pos);
        } else if (key <= minimum.key) {
            minimum = seed;
            report(seed);
            previous = pos;
        }
    }
}

template<class Report>
void scan_seeds(const char* bases, int first, int last, int k, int window, Report report) {
    if (window == 7) scan_minima<7>(bases, first, last, k, report);
    else scan_minima<9>(bases, first, last, k, report);
}

inline constexpr int repeat_context_cutoff = 40;
inline constexpr uint64_t context_mask = (1ULL << 38) - 1;

// A 31-base word is assigned to its lowest-ranked short seed, in either orientation.
template<class Report>
void scan_contexts(const char* bases, int first, int last, int k, Report report) {
    constexpr uint64_t word_mask = (1ULL << 62) - 1;
    const uint64_t short_mask = (1ULL << (2 * k)) - 1;
    const int shift = 2 * (31 - k);
    uint64_t f = 0, r = 0;
    std::array<Seed, 32> queue;
    unsigned head = 0, tail = 0;
    int run = 0;
    for (int i = first; i < last; ++i) {
        const uint64_t base = base_codes[uint8_t(bases[i])];
        if (base > 3) {
            run = 0;
            head = tail = 0;
            continue;
        }
        f = ((f << 2) | base) & word_mask;
        r = (r >> 2) | ((base ^ 3) << 60);
        if (++run < k) continue;
        const uint64_t a = f & short_mask, b = r >> shift;
        const uint64_t key = seed_rank(std::min(a, b), short_mask);
        const int pos = i - k + 1;
        if (head != tail && queue[head & 31].pos < i - 30) ++head;
        while (head != tail && key < queue[(tail - 1) & 31].key) --tail;
        queue[tail++ & 31] = {key, pos, b < a};
        if (run >= 31 && !report(std::min(f, r), i - 30, r < f, queue[head & 31])) break;
    }
}

inline uint64_t context_key(uint64_t code) {
    return seed_rank(code, (1ULL << 62) - 1) & context_mask;
}

struct Occurrences {
    const uint32_t* data = nullptr;
    int count = 0;
    const uint32_t* begin() const { return data; }
    const uint32_t* end() const { return data + count; }
};

class SeedIndex {
    static constexpr int bucket_bits = 11;
    static constexpr int bucket_count = 1 << bucket_bits;
    static constexpr int bucket_mask = bucket_count - 1;
    static constexpr unsigned key_bits = 27;
    static constexpr uint64_t key_mask = (1ULL << key_bits) - 1;
    static constexpr unsigned overflow = 31;

    struct Bucket {
        std::vector<uint64_t> table;
        std::vector<uint32_t> positions;
    };
    using Part = std::vector<std::vector<uint64_t>>;
    std::vector<Bucket> buckets;
    size_t repeat_locations = 0;
    void finish(std::vector<Part>& parts, int threads);
public:
    const int k;
    const int window;
    SeedIndex(const Reference& ref, int kmer, int w, int threads);
    SeedIndex(const Reference& ref, const SeedIndex& primary, int threads);
    bool needs_context(size_t reference_length) const {
        return repeat_locations >= std::max(size_t(25000), reference_length / 1600);
    }

    void prefetch(uint64_t key) const {
        const Bucket& bucket = buckets[key & bucket_mask];
        if (!bucket.table.empty()) {
            const size_t slot = (key >> bucket_bits) & (bucket.table.size() - 1);
            __builtin_prefetch(bucket.table.data() + slot, 0, 1);
        }
    }

    Occurrences find(uint64_t key) const {
        const Bucket& bucket = buckets[key & bucket_mask];
        if (bucket.table.empty()) return {};
        const size_t mask = bucket.table.size() - 1;
        const auto id = uint32_t(key >> bucket_bits);
        size_t slot = id & mask;
        for (;;) {
            const uint64_t entry = bucket.table[slot];
            if (!entry) return {};
            if (((entry >> 32) & key_mask) == id) {
                const uint32_t* pos = bucket.positions.data() + uint32_t(entry);
                const unsigned count = unsigned(entry >> (32 + key_bits));
                if (count < overflow) return {pos, int(count)};
                return {pos + 1, int(*pos)};
            }
            slot = (slot + 1) & mask;
        }
    }
};

inline void number(std::string& out, int value) {
    char digits[16];
    const auto end = std::to_chars(digits, digits + sizeof digits, value).ptr;
    out.append(digits, end);
}

}  // namespace alder
