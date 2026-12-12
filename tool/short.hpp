#pragma once

#include "align.hpp"

#include <optional>

namespace alder {

struct InsertModel {
    int center = 380;
    int spread = 85;
    int min_length = 65;
    int max_length = 950;
    static InsertModel fit(std::vector<int> distances);
    int penalty(int length) const;
};

struct PairAlignment {
    std::array<Alignment, 2> mates;
    bool proper = false;
};

class ShortSearch {
    struct QuerySeed {
        Seed seed;
        Occurrences occurrences;
    };
    struct Hit {
        int position;
        uint16_t id;
        bool reverse;
    };
    struct Cluster {
        int position;
        int contig;
        int radius;
        int support;
        int rare;
        int span;
        bool reverse;
    };
public:
    struct Placement {
        int contig;
        int position;
        int end;
        int edits;
        int support;
        bool reverse;
        bool gapped;
        int certificates = 0;
        int quality_credit = 0;
    };

private:
    const Reference& ref;
    const SeedIndex& index;
    const SeedIndex* contexts;
    std::vector<Seed> query_seeds;
    std::vector<QuerySeed> seeds;
    std::vector<Hit> hits;
    std::vector<Cluster> clusters;
    std::array<std::string_view, 2> sequence;
    std::string reverse_sequence;
    std::string_view quality;
    std::array<std::optional<EditQuery>, 2> profiles;
    bool probe();
    void vote();
    void recover_contexts();
    Placement evaluate(const Cluster& cluster, bool solitary = false);
    void keep(Placement placement);
    void ensure_profile(bool reverse);
    void rank_quality();
    bool unique_run(bool reverse, int from, int to, int ref_from, int& budget) const;

public:
    std::vector<Placement> candidates;
    ShortSearch(const Reference& reference, const SeedIndex& seeds, const SeedIndex* repeat_contexts)
        : ref(reference), index(seeds), contexts(repeat_contexts) {}
    void search(const Read& read);
    void rescue(const Placement& anchor, const InsertModel& model);
    Alignment trace(const Placement& placement, int mapq) const;
    bool unique31(const Alignment& alignment) const;
};

class PairMapper {
    const InsertModel& model;
    std::array<ShortSearch, 2> search;
public:
    PairMapper(const Reference& ref, const SeedIndex& index, const SeedIndex* contexts,
               const InsertModel& model)
        : model(model), search{ShortSearch(ref, index, contexts), ShortSearch(ref, index, contexts)} {}
    PairAlignment map(const Read& one, const Read& two);
};

}  // namespace alder
