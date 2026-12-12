#include "short.hpp"

#include <cstring>
#include <numeric>
#include <tuple>

namespace alder {

namespace {

constexpr int no_cost = 100000;
constexpr int max_global_occurrences = 72;
constexpr int candidate_limit = 44;

int fragment_length(const ShortSearch::Placement& a, const ShortSearch::Placement& b) {
    if (a.contig != b.contig || a.reverse == b.reverse) return 0;
    const auto& forward = a.reverse ? b : a;
    const auto& reverse = a.reverse ? a : b;
    if (forward.position > reverse.position + 10) return 0;
    return reverse.end - forward.position;
}

bool same_locus(const ShortSearch::Placement& a, const ShortSearch::Placement& b) {
    return a.contig == b.contig && a.reverse == b.reverse && std::abs(a.position - b.position) <= 10;
}

int placement_cost(const ShortSearch::Placement& a) {
    return 4 * a.edits - 2 * (a.certificates > 0) - a.quality_credit;
}

int solo_gap(const std::vector<ShortSearch::Placement>& list, int chosen = 0) {
    if (list.empty()) return 0;
    const auto& best = list[chosen];
    for (const auto& other : list) {
        if (!same_locus(best, other)) return placement_cost(other) - placement_cost(best);
    }
    return 36;
}

bool placement_order(const ShortSearch::Placement& a, const ShortSearch::Placement& b) {
    return std::tuple(placement_cost(a), -a.support, -a.certificates, a.gapped, a.position, a.reverse)
         < std::tuple(placement_cost(b), -b.support, -b.certificates, b.gapped, b.position, b.reverse);
}

}  // namespace

InsertModel InsertModel::fit(std::vector<int> distances) {
    InsertModel model;
    if (distances.size() < 30) return model;
    const auto median = distances.begin() + distances.size() / 2;
    std::nth_element(distances.begin(), median, distances.end());
    model.center = *median;
    for (int& distance : distances) distance = std::abs(distance - model.center);
    std::nth_element(distances.begin(), median, distances.end());
    model.spread = std::clamp(int(1.48 * *median + 0.5), 12, 250);
    const int radius = std::max(80, 6 * model.spread);
    model.min_length = std::max(40, model.center - radius);
    model.max_length = model.center + radius;
    return model;
}

int InsertModel::penalty(int length) const {
    if (length < min_length || length > max_length) return no_cost;
    const int dev = length - center;
    const int variance = spread * spread;
    return std::min(20, (3 * dev * dev + 2 * variance) / (4 * variance));
}

void ShortSearch::ensure_profile(bool reverse) {
    if (!profiles[reverse]) profiles[reverse].emplace(sequence[reverse]);
}

void ShortSearch::search(const Read& read) {
    const std::string_view bases = read.bases;
    quality = read.quality;
    reverse_complement_into(reverse_sequence, bases);
    sequence = {bases, reverse_sequence};
    profiles = {};
    seeds.clear();
    query_seeds.clear();
    candidates.clear();
    hits.clear();
    clusters.clear();
    if (probe()) return;
    scan_seeds(bases.data(), 0, int(bases.size()), index.k, index.window, [&](Seed seed) {
        index.prefetch(seed.key);
        query_seeds.push_back(seed);
    });
    for (const auto& seed : query_seeds) {
        const auto occurrences = index.find(seed.key);
        if (occurrences.count) {
            __builtin_prefetch(occurrences.data, 0, 1);
            seeds.push_back({seed, occurrences});
        }
    }

    const int n = int(bases.size());
    int limit = max_global_occurrences;
    int estimated = 0;
    for (const auto& seed : seeds) {
        if (seed.occurrences.count <= limit) estimated += seed.occurrences.count;
    }
    if (estimated > 1200) limit = 38;
    for (size_t i = 0; i < seeds.size(); ++i) {
        const auto& [seed, occurrences] = seeds[i];
        if (occurrences.count > limit) continue;
        for (uint32_t packed : occurrences) {
            const bool reverse = bool(packed & 1U) != seed.reverse;
            const int offset = reverse ? n - seed.pos - index.k : seed.pos;
            hits.push_back({int(packed >> 1) - offset, uint16_t(i), reverse});
        }
    }
    if (hits.empty()) {
        // Repetitive mates can still anchor a pair when their least frequent seeds agree.
        auto rarest = std::min_element(seeds.begin(), seeds.end(), [](const auto& a, const auto& b) {
            return a.occurrences.count < b.occurrences.count;
        });
        if (rarest != seeds.end() && rarest->occurrences.count <= 300) {
            const int cutoff = std::min(300, 2 * rarest->occurrences.count);
            int used = 0;
            for (size_t i = 0; i < seeds.size() && used < 2300; ++i) {
                const auto& [seed, occurrences] = seeds[i];
                if (occurrences.count > cutoff) continue;
                for (uint32_t packed : occurrences) {
                    const bool reverse = bool(packed & 1U) != seed.reverse;
                    const int offset = reverse ? n - seed.pos - index.k : seed.pos;
                    hits.push_back({int(packed >> 1) - offset, uint16_t(i), reverse});
                }
                used += occurrences.count;
            }
        }
    }
    if (hits.empty()) {
        recover_contexts();
        rank_quality();
        std::sort(candidates.begin(), candidates.end(), placement_order);
        return;
    }
    vote();
    const bool simple = clusters.size() == 1;
    if (!simple) {
        const auto order = [](const Cluster& a, const Cluster& b) {
            return std::tuple(3 * a.support + a.rare, a.span, -a.radius)
                 > std::tuple(3 * b.support + b.rare, b.span, -b.radius);
        };
        const size_t limit = std::min(size_t(candidate_limit), clusters.size());
        std::partial_sort(clusters.begin(), clusters.begin() + limit, clusters.end(), order);
        clusters.resize(limit);
    }
    const int top_support = clusters.front().support;
    int best_edit = n;
    for (const auto& cluster : clusters) {
        if (cluster.support < 2 && top_support >= 6 && best_edit <= 5 && cluster.rare == 0) continue;
        auto placement = evaluate(cluster, simple);
        if (placement.edits <= std::max(12, n / 5)) {
            best_edit = std::min(best_edit, placement.edits);
            keep(placement);
        }
    }
    std::sort(candidates.begin(), candidates.end(), placement_order);
    if (candidates.empty() || (candidates.front().edits > 6 && candidates.front().support < 5) ||
        (candidates.size() > 1 && solo_gap(candidates) <= 8)) {
        recover_contexts();
    }
    rank_quality();
    std::sort(candidates.begin(), candidates.end(), placement_order);
}

bool ShortSearch::probe() {
    const int n = int(sequence[0].size());
    const int span = index.k + index.window - 1;
    const int blocks = n / span;
    if (blocks < 2 || blocks > 8) return false;
    const uint64_t mask = (1ULL << (2 * index.k)) - 1;
    const int shift = 2 * (index.k - 1);
    const auto bases = sequence[0];
    auto sample = [&](int block) -> QuerySeed {
        const int first = block * span;
        uint64_t forward = 0, reverse = 0;
        Seed best{UINT64_MAX, 0, false};
        for (int i = first; i < first + span; ++i) {
            const uint64_t base = base_codes[uint8_t(bases[i])];
            if (base > 3) return {};
            forward = ((forward << 2) | base) & mask;
            reverse = (reverse >> 2) | ((base ^ 3) << shift);
            if (i < first + index.k - 1) continue;
            const uint64_t key = seed_rank(std::min(forward, reverse), mask);
            if (key < best.key) best = {key, i - index.k + 1, reverse < forward};
        }
        return {best, index.find(best.key)};
    };
    auto diagonal = [&](const QuerySeed& hit) {
        const auto packed = *hit.occurrences.data;
        const bool rev = bool(packed & 1U) != hit.seed.reverse;
        const int query = rev ? n - index.k - hit.seed.pos : hit.seed.pos;
        return std::pair(int(packed >> 1) - query, rev);
    };

    for (int first = 0; first < 2; ++first) {
        const auto initial = sample(first);
        if (initial.occurrences.count != 1) continue;
        const auto [start, rev] = diagonal(initial);
        const auto contig = ref.contig_at(start);
        if (contig < 0 || start + n > ref.contigs[contig].end) return false;
        const int edits = mismatches(sequence[rev].data(), ref.bases.data() + start, n);
        if (edits > 2 || edits >= blocks) return false;

        // Each disjoint window supplies a distinct obstacle to an alternative
        // alignment. More unique witnesses than edits rules out an equal-cost
        // full-length placement at a different locus.
        std::array<QuerySeed, 3> witnesses;
        int count = 1;
        witnesses[0] = initial;
        for (int b = 0; b < blocks && count <= edits; ++b) {
            if (b == first || (b == 0 && first == 1)) continue;
            const auto next = sample(b);
            if (next.occurrences.count == 1 && diagonal(next) == std::pair(start, rev)) {
                witnesses[count++] = next;
            }
        }
        if (count <= edits) return false;
        seeds.insert(seeds.end(), witnesses.begin(), witnesses.begin() + count);
        candidates.push_back({contig, start, start + n, edits, count, rev, false});
        return true;
    }
    return false;
}

void ShortSearch::rank_quality() {
    if (candidates.size() < 2 || quality.empty()) return;
    const auto best = std::min_element(candidates.begin(), candidates.end(), placement_order)->edits;
    for (auto& candidate : candidates) {
        if (candidate.gapped || candidate.edits == 0 || candidate.edits > best + 1) continue;
        const auto query = sequence[candidate.reverse];
        const char* text = ref.bases.data() + candidate.position;
        const int n = int(query.size());
        int credit = 0;
        for (int i = 0; i < n && credit < 3; ++i) {
            if (query[i] == text[i]) continue;
            const int phred = int(quality[candidate.reverse ? n - 1 - i : i]) - 33;
            credit += (phred < 26) + (phred < 18);
        }
        candidate.quality_credit = std::min(credit, 3);
    }
}

void ShortSearch::recover_contexts() {
    if (seeds.empty() || std::none_of(seeds.begin(), seeds.end(), [](const auto& s) {
            return s.occurrences.count > 1;
        })) return;
    // A candidate from the full word can survive even if its short seed was
    // suppressed, or the correct diagonal ranked below the global shortlist.
    struct Evidence {
        int position;
        int contig;
        bool reverse;
        int count;
    };
    std::array<Evidence, 16> evidence;
    size_t used = 0;
    const int n = int(sequence[0].size());
    int budget = candidates.empty() ? 7000 : 2500;
    uint64_t last_pivot = UINT64_MAX;
    Occurrences pivot_locations;
    scan_contexts(sequence[0].data(), 0, n, index.k,
                  [&](uint64_t word, int from, bool word_reverse, Seed pivot) {
        if (budget <= 0) return false;
        if (pivot.key != last_pivot) {
            last_pivot = pivot.key;
            pivot_locations = index.find(pivot.key);
        }
        const bool use_context = contexts && pivot_locations.count > repeat_context_cutoff;
        const auto locations = use_context ? contexts->find(context_key(word)) : pivot_locations;
        uint32_t unique = 0;
        bool found = false;
        bool orientation = false;
        for (uint32_t packed : locations) {
            if (--budget <= 0) return false;
            const bool reverse = bool(packed & 1U) != (use_context ? word_reverse : pivot.reverse);
            const int offset = pivot.pos - from;
            const int position = int(packed >> 1) -
                (use_context ? 0 : (reverse ? 31 - index.k - offset : offset));
            if (position < 0 || position + 31 > int(ref.bases.size())) continue;
            const char* q = reverse ? sequence[1].data() + n - from - 31 : sequence[0].data() + from;
            if (std::memcmp(q, ref.bases.data() + position, 31) != 0) continue;
            if (found) return true;
            found = true;
            unique = uint32_t(position);
            orientation = reverse;
        }
        if (!found) return true;
        const int pos = int(unique) - (orientation ? n - from - 31 : from);
        for (size_t i = 0; i < used; ++i) {
            if (evidence[i].reverse == orientation && std::abs(evidence[i].position - pos) <= 5) {
                ++evidence[i].count;
                return true;
            }
        }
        const int cid = ref.contig_at(int(unique));
        if (used < evidence.size() && cid >= 0) evidence[used++] = {pos, cid, orientation, 1};
        return true;
    });
    for (size_t i = 0; i < used; ++i) {
        const auto& [pos, cid, reverse, count] = evidence[i];
        auto placement = evaluate({pos, cid, 0, 1, 1, 30, reverse});
        if (placement.edits > std::max(12, n / 5)) continue;
        placement.certificates = count;
        keep(placement);
    }
}

void ShortSearch::vote() {
    const auto& front = hits.front();
    const int qlen = int(sequence[0].size());
    if (std::all_of(hits.begin() + 1, hits.end(), [&](const auto& h) {
            return h.position == front.position && h.reverse == front.reverse;
        })) {
        const int first_q = seeds[front.id].seed.pos;
        const int last_q = seeds[hits.back().id].seed.pos;
        const int anchor = front.position + (front.reverse ? qlen - index.k - first_q : first_q);
        const int contig = ref.contig_at(anchor);
        if (contig >= 0) {
            clusters.push_back({front.position, contig, 0, int(hits.size()), 0,
                                last_q - first_q, front.reverse});
        }
        return;
    }
    const auto order = [](const Hit& a, const Hit& b) {
        return std::tie(a.reverse, a.position) < std::tie(b.reverse, b.position);
    };
    std::sort(hits.begin(), hits.end(), order);
    for (size_t from = 0, to = 0; from < hits.size(); from = to) {
        const auto& first = hits[from];
        to = from + 1;
        while (to < hits.size() && hits[to].reverse == first.reverse &&
               hits[to].position <= first.position + 7) ++to;
        int peak = first.position, largest = 0, same = 0, diagonal = first.position;
        int min_q = qlen, max_q = 0, rare = 0, support = 0;
        uint64_t seen = 0;
        for (size_t i = from; i < to; ++i) {
            const auto& hit = hits[i];
            const auto& seed = seeds[hit.id];
            const uint64_t bit = 1ULL << (hit.id & 63);
            if (!(seen & bit)) {
                seen |= bit;
                rare += seed.occurrences.count <= 4;
                ++support;
                min_q = std::min(min_q, seed.seed.pos);
                max_q = std::max(max_q, seed.seed.pos);
            }
            if (hit.position != diagonal) {
                same = 0;
                diagonal = hit.position;
            }
            if (++same > largest) {
                largest = same;
                peak = diagonal;
            }
        }
        const int qpos = seeds[first.id].seed.pos;
        const int anchor = first.position + (first.reverse ? qlen - index.k - qpos : qpos);
        const int contig = ref.contig_at(anchor);
        if (contig >= 0) {
            clusters.push_back({peak, contig, hits[to - 1].position - first.position,
                                support, rare, max_q - min_q, first.reverse});
        }
    }
}

ShortSearch::Placement ShortSearch::evaluate(const Cluster& cluster, bool solitary) {
    const auto& [position, contig, radius, support, rare, span, reverse] = cluster;
    const int n = int(sequence[reverse].size());
    const auto& c = ref.contigs[contig];
    const int pos = std::clamp(position, c.begin, c.end);
    int errors = n;
    if (pos + n <= c.end) {
        errors = mismatches(sequence[reverse].data(), ref.bases.data() + pos, n);
        const int ungapped = solitary && support >= 3 && 3 * (span + index.k) >= 2 * n ? 7 : 4;
        if (errors <= ungapped && radius == 0) {
            return {contig, pos, pos + n, errors, support, reverse, false};
        }
    }
    const int flank = 6 + radius;
    const int low = std::max(c.begin, pos - flank);
    const int high = std::min(c.end, pos + n + flank);
    ensure_profile(reverse);
    const auto end = profiles[reverse]->endpoint(ref.bases.data() + low, high - low, pos + n - low, true);
    if (errors == end.edits && pos + n <= c.end) {
        return {contig, pos, pos + n, errors, support, reverse, false};
    }
    const int endpoint = low + end.consumed;
    const int begin = std::max(c.begin, endpoint - n);
    return {contig, begin, endpoint, end.edits, support, reverse, true};
}

void ShortSearch::keep(Placement placement) {
    for (auto& old : candidates) {
        if (same_locus(old, placement)) {
            const int support = std::max(old.support, placement.support);
            const int certificates = std::max(old.certificates, placement.certificates);
            if (placement_order(placement, old)) old = placement;
            old.support = support;
            old.certificates = certificates;
            return;
        }
    }
    candidates.push_back(placement);
}

void ShortSearch::rescue(const Placement& anchor, const InsertModel& model) {
    const bool reverse = !anchor.reverse;
    const auto& c = ref.contigs[anchor.contig];
    const int n = int(sequence[reverse].size());
    const int expected = anchor.reverse ? anchor.end - model.center : anchor.position + model.center - n;
    const int sweep = std::min(450, std::max(80, 4 * model.spread));
    const int low = std::max(c.begin, expected - sweep);
    const int high = std::min(c.end, expected + sweep);
    if (low >= high) return;
    hits.clear();
    clusters.clear();
    for (size_t i = 0; i < seeds.size(); ++i) {
        const auto& [seed, occ] = seeds[i];
        const int offset = reverse ? n - seed.pos - index.k : seed.pos;
        const bool ref_reverse = seed.reverse != reverse;
        const uint32_t key = uint32_t(2 * (low + offset));
        for (auto at = std::lower_bound(occ.begin(), occ.end(), key);
             at != occ.end() && int(*at >> 1) <= high + offset; ++at) {
            if (bool(*at & 1U) == ref_reverse && int(*at >> 1) < c.end) {
                hits.push_back({int(*at >> 1) - offset, uint16_t(i), reverse});
            }
        }
    }
    int best = n;
    if (!hits.empty()) {
        vote();
        const size_t limit = std::min(size_t(12), clusters.size());
        std::partial_sort(clusters.begin(), clusters.begin() + limit, clusters.end(),
                          [](const auto& a, const auto& b) { return a.support > b.support; });
        for (size_t i = 0; i < limit; ++i) {
            auto candidate = evaluate(clusters[i]);
            best = std::min(best, candidate.edits);
            if (candidate.edits <= std::max(12, n / 5)) keep(candidate);
        }
    }
    if (best > std::max(5, n / 12)) {
        ensure_profile(reverse);
        const int end_window = std::min(c.end, high + n);
        const auto end = profiles[reverse]->endpoint(ref.bases.data() + low, end_window - low,
                                                     expected + n - low, true);
        if (end.edits <= std::max(12, n / 5)) {
            const int endpoint = low + end.consumed;
            keep({anchor.contig, std::max(c.begin, endpoint - n), endpoint, end.edits, 0, reverse, true});
        }
    }
    rank_quality();
    std::sort(candidates.begin(), candidates.end(), placement_order);
}

Alignment ShortSearch::trace(const Placement& placement, int mapq) const {
    Alignment out;
    const auto& contig = ref.contigs[placement.contig];
    const auto q = sequence[placement.reverse];
    out.contig = placement.contig;
    out.begin = placement.position;
    out.end = placement.end;
    out.reverse = placement.reverse;
    out.mapq = mapq;
    if (placement.gapped) {
        const EditQuery profile(q, true);
        const int available = std::min(out.end - contig.begin, int(q.size()) + placement.edits + 5);
        const auto endpoint = profile.endpoint(ref.bases.data() + out.end - available,
                                               available, int(q.size()), false);
        if (endpoint.consumed > 0) {
            out.begin = out.end - endpoint.consumed;
            const std::string_view target(ref.bases.data() + out.begin, endpoint.consumed);
            auto wave = wave_align(q, target, std::max(placement.edits, endpoint.edits) + 3);
            if (wave.complete) {
                out.cigar = std::move(wave.cigar);
                return out;
            }
        }
        out.begin = placement.position;
        out.end = std::min(contig.end, out.begin + int(q.size()));
    }
    const int span = out.end - out.begin;
    if (span <= 0) return {};
    out.cigar.add(span, 'M');
    out.cigar.add(int(q.size()) - span, 'S');
    return out;
}

bool ShortSearch::unique_run(bool reverse, int from, int to, int ref_from, int& budget) const {
    const auto query = sequence[reverse];
    const int qlen = int(query.size());
    const int safety = index.window - 1;
    const int raw_from = reverse ? qlen - to : from;
    const int raw_to = reverse ? qlen - from : to;
    for (const auto& s : seeds) {
        const int start = s.seed.pos;
        if (s.occurrences.count == 1 && start >= raw_from + safety &&
            start + index.k + safety <= raw_to) return true;
    }
    bool proven = false;
    uint64_t last_pivot = UINT64_MAX;
    Occurrences pivot_locations;
    scan_contexts(query.data(), from, to, index.k,
                  [&](uint64_t word, int left, bool word_reverse, Seed pivot) {
        if (budget <= 0) return false;
        if (pivot.key != last_pivot) {
            last_pivot = pivot.key;
            pivot_locations = index.find(pivot.key);
        }
        const bool use_context = contexts && pivot_locations.count > repeat_context_cutoff;
        const auto occurrences = use_context ? contexts->find(context_key(word)) : pivot_locations;
        if (occurrences.count == 1) {
            proven = true;
            return false;
        }
        const int expected_pos = ref_from + left - from;
        const int offset = pivot.pos - left;
        for (uint32_t packed : occurrences) {
            const bool opposite = bool(packed & 1U) != (use_context ? word_reverse : pivot.reverse);
            const int start_on_ref = int(packed >> 1) -
                (use_context ? 0 : (opposite ? 31 - index.k - offset : offset));
            if (start_on_ref == expected_pos && !opposite) continue;
            if (--budget <= 0) return false;
            if (start_on_ref < 0 || start_on_ref + 31 > int(ref.bases.size())) continue;
            const char* text = ref.bases.data() + start_on_ref;
            const char* query_word = (opposite ? sequence[!reverse].data() + qlen - left - 31
                                               : query.data() + left);
            if (std::memcmp(query_word, text, 31) == 0) return true;
        }
        proven = occurrences.count > 0;
        return !proven;
    });
    return proven;
}

bool ShortSearch::unique31(const Alignment& alignment) const {
    if (!alignment.valid()) return false;
    const auto q = sequence[alignment.reverse];
    int qp = 0, rp = alignment.begin, budget = 6000;
    for (auto [len, op] : alignment.cigar.operations()) {
        if (op == 'M') {
            for (int first = 0, last = 0; first + 31 <= len && budget > 0; first = last + 1) {
                last = first;
                while (last < len && q[qp + last] == ref.bases[rp + last] &&
                       base_codes[uint8_t(q[qp + last])] < 4) ++last;
                if (last - first >= 31 &&
                    unique_run(alignment.reverse, qp + first, qp + last, rp + first, budget)) return true;
            }
            qp += len;
            rp += len;
        } else if (op == 'I' || op == 'S') {
            qp += len;
        } else if (op == 'D') {
            rp += len;
        }
    }
    return false;
}

PairAlignment PairMapper::map(const Read& one, const Read& two) {
    search[0].search(one);
    search[1].search(two);
    auto& left = search[0].candidates;
    auto& right = search[1].candidates;

    struct Pair {
        int a = 0;
        int b = 0;
        int cost = no_cost;
        int support = -1;
    };
    auto winning_pair = [&]() {
        Pair best;
        for (size_t i = 0; i < left.size(); ++i) {
            const auto& a = left[i];
            for (size_t j = 0; j < right.size(); ++j) {
                const auto& b = right[j];
                const int base = placement_cost(a) + placement_cost(b);
                if (base > best.cost) break;
                const int penalty = model.penalty(fragment_length(a, b));
                const int cost = base + penalty;
                const int support = a.support + b.support;
                if (penalty != no_cost && std::tuple(cost, -support) < std::tuple(best.cost, -best.support)) {
                    best = {int(i), int(j), cost, support};
                }
            }
        }
        return best;
    };
    auto best = winning_pair();
    const int individual_cost = left.empty() || right.empty() ? no_cost :
                                placement_cost(left.front()) + placement_cost(right.front());
    if (best.cost == no_cost || best.cost > individual_cost + 8 ||
        (best.cost > 44 && (best.a > 0 || best.b > 0 || left[best.a].edits > 7 || right[best.b].edits > 7))) {
        std::array<std::array<ShortSearch::Placement, 3>, 2> anchors;
        std::array<int, 2> counts{};
        for (int i = 0; i < 2; ++i) {
            const auto& options = search[i].candidates;
            if (options.empty()) continue;
            const auto& top = options.front();
            if (solo_gap(options) < 4 && top.edits > 4) continue;
            const size_t maximum = best.cost == no_cost ? anchors[i].size() : 1;
            for (size_t j = 0; j < std::min(maximum, options.size()); ++j) {
                if (placement_cost(options[j]) > placement_cost(top) + 8) break;
                anchors[i][counts[i]++] = options[j];
            }
        }
        for (int i = 0; i < 2; ++i) {
            for (int j = 0; j < counts[i]; ++j) search[1 - i].rescue(anchors[i][j], model);
        }
        best = winning_pair();
    }

    PairAlignment result;
    int best_single[2] = {0, 0};
    int margin[2] = {0, 0};
    result.proper = best.cost < no_cost &&
                    best.cost <= placement_cost(left.front()) + placement_cost(right.front()) + 24;
    if (result.proper) {
        best_single[0] = best.a;
        best_single[1] = best.b;
        margin[0] = margin[1] = 44;
        const auto& a = left[best.a];
        const auto& b = right[best.b];
        for (const auto& ai : left) {
            const bool other_a = !same_locus(a, ai);
            for (const auto& bi : right) {
                const int base = placement_cost(ai) + placement_cost(bi);
                if (base >= best.cost + std::max(margin[0], margin[1])) break;
                const bool other_b = !same_locus(b, bi);
                if (!other_a && !other_b) continue;
                const int penalty = model.penalty(fragment_length(ai, bi));
                if (penalty == no_cost) continue;
                const int gap = base + penalty - best.cost;
                if (other_a) margin[0] = std::min(margin[0], gap);
                if (other_b) margin[1] = std::min(margin[1], gap);
            }
        }
        // Discordant hypotheses compete when their separate alignments are appreciably better.
        const int separate = placement_cost(left.front()) + placement_cost(right.front()) + 26;
        if (!same_locus(left.front(), a)) margin[0] = std::min(margin[0], separate - best.cost);
        if (!same_locus(right.front(), b)) margin[1] = std::min(margin[1], separate - best.cost);
    } else {
        if (!left.empty()) margin[0] = solo_gap(left);
        if (!right.empty()) margin[1] = solo_gap(right);
    }
    for (int i = 0; i < 2; ++i) {
        auto& work = search[i];
        if (work.candidates.empty()) continue;
        const auto& choice = work.candidates[best_single[i]];
        const int mapq = std::clamp(2 * margin[i] - std::max(0, choice.edits - 4) +
                                  std::min(8, choice.support), 0, 60);
        result.mates[i] = work.trace(choice, mapq);
    }
    if (!result.mates[0].valid() || !result.mates[1].valid()) result.proper = false;
    auto confidence = [&](int i, bool proven) {
        auto& mate = result.mates[i];
        if (!mate.valid()) return;
        if (!proven) {
            mate.mapq = std::min(mate.mapq, 19);
        } else if (margin[i] >= 2 && mate.mapq >= 9 &&
                   search[i].candidates[best_single[i]].edits <= int((i ? two : one).bases.size()) / 9) {
            mate.mapq = std::max(mate.mapq, 20);
        }
    };
    if (result.proper) {
        if (std::max(result.mates[0].mapq, result.mates[1].mapq) >= 9) {
            const bool proven = search[0].unique31(result.mates[0]) || search[1].unique31(result.mates[1]);
            confidence(0, proven);
            confidence(1, proven);
        }
    } else {
        for (int i = 0; i < 2; ++i) {
            if (result.mates[i].mapq >= 9) confidence(i, search[i].unique31(result.mates[i]));
        }
    }
    return result;
}

}  // namespace alder
