#include "core/minimizer_index.hpp"

#include "minimizers.hpp"

#include <algorithm>
#include <tuple>
#include <vector>

namespace core {

namespace {

void collect_positions(const std::vector<MinimizerOccurrence>& occurrences,
                       std::vector<unsigned int>& forward,
                       std::vector<unsigned int>& reverse) {
    forward.clear();
    reverse.clear();
    for (const auto& occ : occurrences) {
        if (occ.forward) {
            forward.push_back(occ.position);
        } else {
            reverse.push_back(occ.position);
        }
    }
    std::sort(forward.begin(), forward.end());
    std::sort(reverse.begin(), reverse.end());
}

void append_strand_matches(const std::vector<unsigned int>& frag_positions,
                           const std::vector<unsigned int>& ref_positions,
                           std::vector<std::pair<unsigned int, unsigned int>>& matches) {
    if (frag_positions.empty() || ref_positions.empty()) {
        return;
    }

    const std::size_t pair_count = frag_positions.size() * ref_positions.size();
    if (pair_count > MAX_MINIMIZER_PAIRS_PER_HASH) {
        return;
    }

    for (unsigned int query_pos : frag_positions) {
        for (unsigned int target_pos : ref_positions) {
            if (matches.size() >= MAX_MINIMIZER_MATCHES_PER_READ) {
                return;
            }
            matches.emplace_back(query_pos, target_pos);
        }
    }
}

bool chain_gaps_are_valid(
    const std::vector<std::pair<unsigned int, unsigned int>>& matches,
    const std::vector<int>& chain_indices) {
    for (std::size_t i = 1; i < chain_indices.size(); ++i) {
        const auto& prev = matches[static_cast<std::size_t>(chain_indices[i - 1])];
        const auto& curr = matches[static_cast<std::size_t>(chain_indices[i])];
        if (curr.first < prev.first || curr.second < prev.second) {
            return false;
        }
        if (curr.first - prev.first > MAX_CHAIN_SEED_GAP ||
            curr.second - prev.second > MAX_CHAIN_SEED_GAP) {
            return false;
        }
    }
    return true;
}

}  // namespace

void add_minimizer_hits(
    MinimizerIndex& index,
    const std::vector<std::tuple<unsigned int, unsigned int, bool>>& hits) {
    for (const auto& hit : hits) {
        index[static_cast<std::uint32_t>(std::get<0>(hit))].push_back(
            MinimizerOccurrence{std::get<1>(hit), std::get<2>(hit)});
    }
}

void add_sequence_minimizers(MinimizerIndex& index,
                             const char* sequence,
                             unsigned int sequence_len,
                             unsigned int kmer_len,
                             unsigned int window_len) {
    add_minimizer_hits(index,
                       minimizers::Minimize(sequence, sequence_len, kmer_len, window_len));
}

std::map<std::uint32_t, int> minimizer_frequencies(const MinimizerIndex& index) {
    std::map<std::uint32_t, int> frequencies;
    for (const auto& entry : index) {
        frequencies[entry.first] = static_cast<int>(entry.second.size());
    }
    return frequencies;
}

void remove_top_frequent_minimizers(MinimizerIndex& index, double top_fraction) {
    if (index.empty() || top_fraction <= 0.0) {
        return;
    }

    std::vector<std::pair<int, std::uint32_t>> ranked;
    ranked.reserve(index.size());
    for (const auto& entry : index) {
        ranked.emplace_back(static_cast<int>(entry.second.size()), entry.first);
    }
    std::sort(ranked.begin(), ranked.end());

    const std::size_t remove_count =
        static_cast<std::size_t>(ranked.size() * top_fraction);
    const std::size_t first_remove =
        ranked.size() > remove_count ? ranked.size() - remove_count : 0;
    for (std::size_t i = first_remove; i < ranked.size(); ++i) {
        index.erase(ranked[i].second);
    }
}

std::vector<std::pair<unsigned int, unsigned int>> match_minimizers(
    const MinimizerIndex& reference,
    const MinimizerIndex& fragment) {
    std::vector<std::pair<unsigned int, unsigned int>> matches;
    matches.reserve(std::min<std::size_t>(fragment.size() * 4, MAX_MINIMIZER_MATCHES_PER_READ));

    std::vector<unsigned int> frag_forward;
    std::vector<unsigned int> frag_reverse;
    std::vector<unsigned int> ref_forward;
    std::vector<unsigned int> ref_reverse;

    for (const auto& frag_entry : fragment) {
        if (matches.size() >= MAX_MINIMIZER_MATCHES_PER_READ) {
            break;
        }

        const auto ref_it = reference.find(frag_entry.first);
        if (ref_it == reference.end()) {
            continue;
        }

        collect_positions(frag_entry.second, frag_forward, frag_reverse);
        collect_positions(ref_it->second, ref_forward, ref_reverse);

        append_strand_matches(frag_forward, ref_forward, matches);
        append_strand_matches(frag_reverse, ref_reverse, matches);
    }

    std::sort(matches.begin(), matches.end());
    return matches;
}

ChainRegion longest_increasing_chain(
    const std::vector<std::pair<unsigned int, unsigned int>>& matches,
    unsigned int kmer_len) {
    ChainRegion region;
    if (matches.empty()) {
        return region;
    }

    const int n = static_cast<int>(matches.size());
    std::vector<int> parent(n, -1);
    std::vector<int> tails;

    for (int i = 0; i < n; ++i) {
        const unsigned int ref_pos = matches[static_cast<std::size_t>(i)].second;
        auto it = std::lower_bound(
            tails.begin(), tails.end(), ref_pos,
            [&](int tail_index, unsigned int value) {
                return matches[static_cast<std::size_t>(tail_index)].second < value;
            });

        int best_parent = -1;
        if (it != tails.begin()) {
            best_parent = *std::prev(it);
            if (best_parent >= 0) {
                const auto& prev = matches[static_cast<std::size_t>(best_parent)];
                const auto& curr = matches[static_cast<std::size_t>(i)];
                if (curr.first < prev.first ||
                    curr.first - prev.first > MAX_CHAIN_SEED_GAP ||
                    curr.second - prev.second > MAX_CHAIN_SEED_GAP) {
                    best_parent = -1;
                }
            }
        }

        const int pos = static_cast<int>(it - tails.begin());
        parent[i] = best_parent;
        if (pos == static_cast<int>(tails.size())) {
            tails.push_back(i);
        } else {
            tails[static_cast<std::size_t>(pos)] = i;
        }
    }

    if (tails.empty()) {
        return region;
    }

    std::vector<int> chain;
    for (int k = tails.back(); k >= 0; k = parent[k]) {
        chain.push_back(k);
    }
    std::reverse(chain.begin(), chain.end());

    if (!chain_gaps_are_valid(matches, chain)) {
        return region;
    }

    region.valid = true;
    region.seed_count = static_cast<unsigned int>(chain.size());
    region.query_begin = matches[static_cast<std::size_t>(chain.front())].first;
    region.query_end =
        matches[static_cast<std::size_t>(chain.back())].first + kmer_len;
    region.target_begin = matches[static_cast<std::size_t>(chain.front())].second;
    region.target_end =
        matches[static_cast<std::size_t>(chain.back())].second + kmer_len;
    return region;
}

bool is_valid_chain_region(const ChainRegion& region,
                           unsigned int query_length,
                           unsigned int target_length) {
    if (!region.valid || region.seed_count < MIN_CHAIN_SEEDS) {
        return false;
    }
    if (region.query_end <= region.query_begin ||
        region.target_end <= region.target_begin) {
        return false;
    }
    if (region.query_end > query_length || region.target_end > target_length) {
        return false;
    }

    const unsigned int query_span = region.query_end - region.query_begin;
    const unsigned int target_span = region.target_end - region.target_begin;
    if (query_span > MAX_CHAIN_QUERY_SPAN || target_span > MAX_CHAIN_TARGET_SPAN) {
        return false;
    }
    if (target_span > query_span * 3 || query_span > target_span * 3) {
        return false;
    }
    return true;
}

}  // namespace core
