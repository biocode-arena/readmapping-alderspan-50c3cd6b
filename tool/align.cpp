#include "align.hpp"

#include <cstring>
#if defined(__SSE2__)
#include <immintrin.h>
#endif

namespace alder {

int mismatches(const char* a, const char* b, int length) {
    int errors = 0;
    int i = 0;
#if defined(__AVX2__)
    for (; i + 32 <= length; i += 32) {
        const auto va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + i));
        const auto vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + i));
        const auto equal = unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(va, vb)));
        errors += 32 - std::popcount(equal);
    }
    if (i != length && length >= 32) {
        const auto va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + length - 32));
        const auto vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + length - 32));
        const auto equal = unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(va, vb)));
        return errors + std::popcount((~equal) >> (32 - (length - i)));
    }
#elif defined(__SSE2__)
    for (; i + 16 <= length; i += 16) {
        const auto va = _mm_loadu_si128(reinterpret_cast<const __m128i*>(a + i));
        const auto vb = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b + i));
        const auto equal = unsigned(_mm_movemask_epi8(_mm_cmpeq_epi8(va, vb)));
        errors += 16 - std::popcount(equal);
    }
#endif
    for (; i < length; ++i) errors += a[i] != b[i] || a[i] == 'N';
    return errors;
}

EditQuery::EditQuery(std::string_view q, bool reverse_text) : query(q), reversed(reverse_text) {
    if (q.size() > words * 64) return;
    for (size_t i = 0; i < q.size(); ++i) {
        const unsigned base = base_codes[uint8_t(q[reverse_text ? q.size() - i - 1 : i])];
        if (base < 4) pattern[base][i / 64] |= 1ULL << (i % 64);
    }
}

template<class Word, bool ReverseText>
Endpoint EditQuery::endpoint_single(const char* text, int length, int expected, bool free_prefix) const {
    Word plus = Word(-1), minus = 0;
    int score = int(query.size());
    const Word last_bit = Word(1) << (score - 1);
    Endpoint best{0, score};
    for (int i = 0; i < length; ++i) {
        const auto& eqs = pattern[base_codes[uint8_t(text[ReverseText ? length - i - 1 : i])]];
        Word equal = eqs[0];
        if constexpr (sizeof(Word) > sizeof(uint64_t)) equal |= Word(eqs[1]) << 64;
        const Word x = equal | minus;
        const Word horizontal = (((equal & plus) + plus) ^ plus) | equal;
        const Word ph = minus | ~(horizontal | plus);
        const Word mh = plus & horizontal;
        score += int((ph & last_bit) != 0) - int((mh & last_bit) != 0);
        const Word shifted_p = (ph << 1) | !free_prefix;
        const Word shifted_m = mh << 1;
        plus = shifted_m | ~(x | shifted_p);
        minus = shifted_p & x;
        if (score < best.edits ||
            (score == best.edits && std::abs(i + 1 - expected) < std::abs(best.consumed - expected))) {
            best = {i + 1, score};
        }
    }
    return best;
}

template<int Words, bool ReverseText>
Endpoint EditQuery::endpoint_words(const char* text, int length, int expected, bool free_prefix) const {
    std::array<uint64_t, Words> plus, minus;
    plus.fill(~0ULL);
    minus.fill(0);
    int score = int(query.size());
    const uint64_t last_bit = 1ULL << ((score - 1) % 64);
    Endpoint best{0, score};
    for (int i = 0; i < length; ++i) {
        const auto& eqs = pattern[base_codes[uint8_t(text[ReverseText ? length - i - 1 : i])]];
        uint64_t addition = 0, high_plus = !free_prefix, high_minus = 0;
        for (int w = 0; w < Words; ++w) {
            const uint64_t p = plus[w], m = minus[w], eq = eqs[w];
            const uint64_t eqp = eq & p;
            const uint64_t partial = eqp + p;
            const uint64_t sum = partial + addition;
            addition = (partial < eqp) | (sum < partial);
            const uint64_t horizontal = ((sum ^ p) | eq);
            const uint64_t ph = m | ~(horizontal | p);
            const uint64_t mh = p & horizontal;
            if (w == Words - 1) {
                score += int((ph & last_bit) != 0) - int((mh & last_bit) != 0);
            }
            const uint64_t x = eq | m;
            const uint64_t shifted_p = (ph << 1) | high_plus;
            const uint64_t shifted_m = (mh << 1) | high_minus;
            plus[w] = shifted_m | ~(x | shifted_p);
            minus[w] = shifted_p & x;
            high_plus = ph >> 63;
            high_minus = mh >> 63;
        }
        if (score < best.edits ||
            (score == best.edits && std::abs(i + 1 - expected) < std::abs(best.consumed - expected))) {
            best = {i + 1, score};
        }
    }
    return best;
}

Endpoint EditQuery::endpoint(const char* text, int length, int expected, bool free_prefix) const {
    const int size = int(query.size());
    if (size == 0) return {};
    if (size <= words * 64) {
        const auto run = [&]<bool ReverseText>() {
            if (size <= 64) return endpoint_single<uint64_t, ReverseText>(text, length, expected, free_prefix);
            if (size <= 128) return endpoint_single<__uint128_t, ReverseText>(text, length, expected, free_prefix);
            if (size <= 192) return endpoint_words<3, ReverseText>(text, length, expected, free_prefix);
            return endpoint_words<4, ReverseText>(text, length, expected, free_prefix);
        };
        return reversed ? run.template operator()<true>() : run.template operator()<false>();
    }
    std::vector<int> row(size + 1);
    for (int j = 0; j <= size; ++j) row[j] = j;
    Endpoint best{0, size};
    for (int i = 0; i < length; ++i) {
        int northwest = row[0];
        row[0] = free_prefix ? 0 : i + 1;
        char t = text[reversed ? length - i - 1 : i];
        for (int j = 1; j <= size; ++j) {
            const char q = query[reversed ? size - j : j - 1];
            const int here = std::min({row[j - 1] + 1, row[j] + 1, northwest + (q != t || q == 'N')});
            northwest = row[j];
            row[j] = here;
        }
        if (row.back() < best.edits ||
            (row.back() == best.edits && std::abs(i + 1 - expected) < std::abs(best.consumed - expected))) {
            best = {i + 1, row.back()};
        }
    }
    return best;
}

namespace {

struct Cell {
    int x = -1;
    char previous = 0;
};

}  // namespace

WaveResult wave_align(std::string_view query, std::string_view target, int limit,
                      bool free_end, bool reversed, bool clip) {
    const int qlen = int(query.size()), tlen = int(target.size());
    auto query_base = [&](int i) { return query[reversed ? qlen - i - 1 : i]; };
    auto target_base = [&](int i) { return target[reversed ? tlen - i - 1 : i]; };
    auto match = [&](int x, int y) {
        if (reversed) {
            while (x + 8 <= qlen && y + 8 <= tlen &&
                   std::memcmp(query.data() + qlen - x - 8, target.data() + tlen - y - 8, 8) == 0) {
                x += 8;
                y += 8;
            }
        } else {
            while (x + 8 <= qlen && y + 8 <= tlen &&
                   std::memcmp(query.data() + x, target.data() + y, 8) == 0) {
                x += 8;
                y += 8;
            }
        }
        while (x < qlen && y < tlen && query_base(x) == target_base(y)) {
            ++x;
            ++y;
        }
        return x;
    };
    if (!free_end && (qlen == 0 || tlen == 0)) {
        WaveResult edge;
        edge.cigar.add(qlen, 'I');
        edge.cigar.add(tlen, 'D');
        edge.query = qlen;
        edge.target = tlen;
        edge.edits = qlen + tlen;
        edge.complete = true;
        return edge;
    }

    // Layer d contains diagonals [-d, d], with y = x + diagonal in each cell.
    thread_local std::vector<Cell> cells;
    cells.clear();
    const int initial = match(0, 0);
    cells.push_back({initial, 0});
    int d_best = 0, k_best = 0, x_best = initial;
    bool complete = initial == qlen && (free_end || initial == tlen);
    int best_bonus = 2 * initial;
    for (int d = 1; d <= limit && !complete; ++d) {
        const int offset = d * d;
        const int previous = (d - 1) * (d - 1);
        cells.resize(offset + 2 * d + 1);
        int k_finish = std::numeric_limits<int>::max();
        int x_finish = -1;
        for (int k = -d; k <= d; ++k) {
            int x = -1;
            char op = 0;
            if (k > -d && k < d) {
                const int from = cells[previous + k + d - 1].x;
                if (from >= 0 && from < qlen && from + k < tlen) {
                    x = from + 1;
                    op = 'M';
                }
            }
            if (k <= d - 2) {
                const int from = cells[previous + k + d].x;
                if (from >= 0 && from < qlen && from + 1 > x) {
                    x = from + 1;
                    op = 'I';
                }
            }
            if (k >= 2 - d) {
                const int from = cells[previous + k + d - 2].x;
                if (from >= 0 && from + k - 1 < tlen && from > x) {
                    x = from;
                    op = 'D';
                }
            }
            if (x < 0) continue;
            x = match(x, x + k);
            cells[offset + k + d] = {x, op};
            if (x == qlen && (free_end || x + k == tlen) && std::abs(k) < std::abs(k_finish)) {
                k_finish = k;
                x_finish = x;
            }
            const int bonus = 2 * x - 7 * d;
            if (clip && bonus > best_bonus) {
                d_best = d;
                k_best = k;
                x_best = x;
                best_bonus = bonus;
            }
        }
        if (x_finish >= 0) {
            complete = true;
            if (!clip || 2 * x_finish - 7 * d >= best_bonus - 10) {
                d_best = d;
                k_best = k_finish;
                x_best = x_finish;
            }
        }
    }
    if (!complete && !clip) return {};
    WaveResult result;
    result.query = x_best;
    result.target = x_best + k_best;
    result.complete = complete && x_best == qlen;
    result.edits = d_best;
    int x = x_best, k = k_best;
    for (int d = d_best; d > 0; --d) {
        const char op = cells[d * d + k + d].previous;
        const int from_k = k + (op == 'I') - (op == 'D');
        const int from_x = cells[(d - 1) * (d - 1) + from_k + d - 1].x;
        result.cigar.add(x - from_x - (op != 'D'), 'M');
        result.cigar.add(1, op);
        x = from_x;
        k = from_k;
    }
    result.cigar.add(initial, 'M');
    // Traceback visits the end first. Reversed inputs already yield forward CIGAR order.
    if (!reversed) result.cigar.reverse();
    return result;
}

}  // namespace alder
