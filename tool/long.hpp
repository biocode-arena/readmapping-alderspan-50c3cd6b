#pragma once

#include "align.hpp"

namespace alder {

class LongMapper {
    struct Anchor {
        int target;
        int query;
        int group;
        int copies;
    };
    struct Link {
        int score;
        int previous;
        int root;
    };
    struct Block {
        int t_begin;
        int t_end;
        int q_begin;
        int q_end;
    };
    struct Extended {
        Alignment alignment;
        int fit = 0;
    };
    const Reference& ref;
    const SeedIndex& index;
    const bool hifi;
    std::vector<Anchor> anchors;
    std::vector<Link> links;
    std::vector<Block> blocks;
    std::vector<int> path;

    void seed(std::string_view query);
    int chain();
    bool different_locus(int a, int b, int qlen) const;
    Extended extend(std::string_view query, int last, int mapq);

public:
    LongMapper(const Reference& ref, const SeedIndex& index, bool hifi)
        : ref(ref), index(index), hifi(hifi) {}
    Alignment map(const Read& read);
};

}  // namespace alder
