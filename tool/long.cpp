#include "long.hpp"

#include <tuple>

namespace alder {

void LongMapper::seed(std::string_view query) {
    anchors.clear();
    const int length = int(query.size());
    auto collect = [&](int cutoff) {
        scan_seeds(query.data(), 0, length, index.k, index.window, [&](Seed seed) {
            const auto occ = index.find(seed.key);
            if (occ.count > cutoff) return;
            for (uint32_t loc : occ) {
                const int target = int(loc >> 1);
                const bool reverse = bool(loc & 1U) != seed.reverse;
                const int contig = ref.contig_at(target);
                if (contig < 0) continue;
                const int q = reverse ? length - index.k - seed.pos : seed.pos;
                anchors.push_back({target, q, 2 * contig + reverse, occ.count});
            }
        });
    };
    collect(hifi ? 28 : 36);
    if (anchors.size() < size_t(std::max(10, length / 240))) {
        anchors.clear();
        collect(160);
    }
    std::sort(anchors.begin(), anchors.end(), [](const auto& a, const auto& b) {
        return std::tie(a.group, a.target, a.query) < std::tie(b.group, b.target, b.query);
    });
}

int LongMapper::chain() {
    const int k = index.k;
    links.resize(anchors.size());
    int best = -1;
    int first = 0;
    for (int i = 0; i < int(anchors.size()); ++i) {
        const auto& here = anchors[i];
        if (i > 0 && here.group != anchors[i - 1].group) first = i;
        Link link{k, -1, i};
        int useful = 0, stale = 0;
        for (int j = i - 1; j >= first && j >= i - 96; --j) {
            const auto& prev = anchors[j];
            const int dt = here.target - prev.target;
            if (dt > 18000) break;
            const int dq = here.query - prev.query;
            if (dq <= 0 || dt <= 0 || dq > 18000) continue;
            const int gap = std::max(dq, dt);
            const int drift = std::abs(dq - dt);
            if (drift > 15 + gap / 9) continue;
            const int reward = std::min(k, std::min(dq, dt));
            const int charge = (3 * drift + 3) / 5 + std::bit_width(unsigned(drift)) + gap / 700;
            const int new_score = links[j].score + reward - charge;
            if (new_score > link.score) {
                link = {new_score, j, links[j].root};
                stale = 0;
            } else if (++stale > 15 && useful > 20) {
                break;
            }
            ++useful;
        }
        links[i] = link;
        if (best < 0 || links[best].score < link.score ||
            (links[best].score == link.score && anchors[best].copies > here.copies)) {
            best = i;
        }
    }
    return best;
}

bool LongMapper::different_locus(int a, int b, int qlen) const {
    if (anchors[a].group != anchors[b].group) return true;
    const auto& x = anchors[links[a].root];
    const auto& y = anchors[links[b].root];
    const int drift = std::max(70, qlen / 20);
    const int da = anchors[a].target - anchors[a].query;
    const int db = anchors[b].target - anchors[b].query;
    return std::abs((x.target - x.query) - (y.target - y.query)) > drift &&
           std::abs(da - db) > drift;
}

LongMapper::Extended LongMapper::extend(std::string_view input, int last, int mapq) {
    path.clear();
    for (int i = last; i >= 0; i = links[i].previous) path.push_back(i);
    const bool reverse = bool(anchors[last].group & 1);
    const int cid = anchors[last].group >> 1;
    const auto& contig = ref.contigs[cid];
    const std::string reverse_bases = reverse ? reverse_complement(input) : std::string();
    const std::string_view q = reverse ? std::string_view(reverse_bases) : input;
    blocks.clear();
    const int k = index.k;
    for (auto it = path.rbegin(); it != path.rend(); ++it) {
        const auto& a = anchors[*it];
        if (!blocks.empty()) {
            auto& prev = blocks.back();
            if (a.target - prev.t_end == a.query - prev.q_end && a.query <= prev.q_end) {
                prev.t_end = a.target + k;
                prev.q_end = a.query + k;
                continue;
            }
            if (a.target < prev.t_end || a.query < prev.q_end) continue;
        }
        blocks.push_back({a.target, a.target + k, a.query, a.query + k});
    }

    struct Segment {
        Block span{};
        Cigar cigar;
        int evidence = 0;
        int edits = 0;
    };
    Segment segment, best;
    auto start = [&](const Block& a) {
        segment.span = a;
        segment.cigar.clear();
        segment.cigar.add(a.q_end - a.q_begin, 'M');
        segment.evidence = a.q_end - a.q_begin;
        segment.edits = 0;
    };
    auto save = [&] {
        if (segment.evidence > best.evidence) best = segment;
    };
    start(blocks.front());
    for (size_t i = 1; i < blocks.size(); ++i) {
        const auto& a = blocks[i];
        const int t_gap = a.t_begin - segment.span.t_end;
        const int q_gap = a.q_begin - segment.span.q_end;
        const int delta = std::abs(t_gap - q_gap);
        const int cap = std::min(260, 10 + delta + std::max(q_gap, t_gap) / (hifi ? 22 : 8));
        const std::string_view target(ref.bases.data() + segment.span.t_end, t_gap);
        auto gap = wave_align(q.substr(segment.span.q_end, q_gap), target, cap);
        if (!gap.complete) {
            save();
            start(a);
            continue;
        }
        segment.cigar.append(gap.cigar);
        segment.cigar.add(a.q_end - a.q_begin, 'M');
        segment.evidence += a.q_end - a.q_begin + q_gap - 2 * gap.edits;
        segment.edits += gap.edits;
        segment.span.t_end = a.t_end;
        segment.span.q_end = a.q_end;
    }
    save();
    auto& [tb, te, qb, qe] = best.span;
    Cigar cigar;
    if (qb > 0) {
        const int cap = std::min(320, 12 + qb / (hifi ? 18 : 8));
        const int available = std::min(tb - contig.begin, qb + cap);
        std::string_view target(ref.bases.data() + tb - available, available);
        auto front = wave_align(q.substr(0, qb), target, cap, true, true, true);
        best.edits += front.edits;
        qb -= front.query;
        tb -= front.target;
        cigar.add(qb, 'S');
        cigar.append(front.cigar);
    }
    cigar.append(best.cigar);
    if (qe < int(q.size())) {
        const int remain = int(q.size()) - qe;
        const int cap = std::min(320, 12 + remain / (hifi ? 18 : 8));
        const int available = std::min(contig.end - te, remain + cap);
        std::string_view target(ref.bases.data() + te, available);
        auto back = wave_align(q.substr(qe), target, cap, true, false, true);
        best.edits += back.edits;
        qe += back.query;
        te += back.target;
        cigar.append(back.cigar);
        cigar.add(int(q.size()) - qe, 'S');
    }
    if (qe - qb < std::max(60, int(q.size()) / 4)) return {};
    mapq = std::min(mapq, 15 + 45 * (qe - qb) / int(q.size()));
    return {{cid, tb, te, mapq, reverse, std::move(cigar)}, 2 * (qe - qb) - 6 * best.edits};
}

Alignment LongMapper::map(const Read& read) {
    seed(read.bases);
    if (anchors.empty()) return {};
    const int best = chain();
    const int length = int(read.bases.size());
    const int span = anchors[best].query - anchors[links[best].root].query + index.k;
    if (links[best].score < 36 || span < std::max(55, length / 8)) return {};
    int rival = -1;
    for (int i = 0; i < int(anchors.size()); ++i) {
        if ((rival < 0 || links[i].score > links[rival].score) &&
            different_locus(best, i, length)) {
            rival = i;
        }
    }
    const int best_score = links[best].score;
    const int alternate_score = rival < 0 ? 0 : links[rival].score;
    const int gap = best_score - alternate_score;
    const int mapq = std::clamp(90 * gap / best_score + 4 * gap / std::max(80, length) -
                               std::max(0, 25 - 30 * span / length), 0, 60);
    auto first = extend(read.bases, best, mapq);
    if (rival < 0 || (first.alignment.valid() && 6 * gap > best_score)) {
        return std::move(first.alignment);
    }

    // Similar chains can have different full-length fits, especially where
    // some copies of a repeat lost more seeds to sequencing errors.
    auto second = extend(read.bases, rival, mapq);
    if (!second.alignment.valid()) return std::move(first.alignment);
    if (!first.alignment.valid()) {
        second.alignment.mapq = std::min(second.alignment.mapq, 15);
        return std::move(second.alignment);
    }
    const int separation = std::abs(first.fit - second.fit);
    auto& chosen = second.fit > first.fit ? second.alignment : first.alignment;
    chosen.mapq = std::min(50, 700 * separation / length);
    return std::move(chosen);
}

}  // namespace alder
