#pragma once

#include "core.hpp"

namespace alder {

int mismatches(const char* a, const char* b, int length);

struct Endpoint {
    int consumed = 0;
    int edits = 0;
};

// The query is global. The reference may have a free prefix, and its end is chosen.
class EditQuery {
    static constexpr int words = 4;
    std::array<std::array<uint64_t, words>, 5> pattern{};
    std::string_view query;
    bool reversed;
public:
    explicit EditQuery(std::string_view q, bool reverse_text = false);
    Endpoint endpoint(const char* text, int length, int expected, bool free_prefix) const;
private:
    template<class Word, bool ReverseText>
    Endpoint endpoint_single(const char* text, int length, int expected, bool free_prefix) const;
    template<int Words, bool ReverseText>
    Endpoint endpoint_words(const char* text, int length, int expected, bool free_prefix) const;
};

struct WaveResult {
    Cigar cigar;
    int query = 0;
    int target = 0;
    int edits = 0;
    bool complete = false;
};

// Align from an anchored start. A free end chooses the consumed target prefix.
// Allowing clipping returns the best supported prefix if the full query is weak.
WaveResult wave_align(std::string_view query, std::string_view target, int limit,
                      bool free_end = false, bool reversed = false, bool clip = false);

}  // namespace alder
