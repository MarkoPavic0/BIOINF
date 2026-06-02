#pragma once

#include <cstdint>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace core {

struct MinimizerOccurrence {
    unsigned int position = 0;
    bool forward = true;
};

using MinimizerIndex = std::map<std::uint32_t, std::vector<MinimizerOccurrence>>;

// Limits to avoid cartesian explosions on repetitive genomes.
constexpr std::size_t MAX_MINIMIZER_PAIRS_PER_HASH = 256;
constexpr std::size_t MAX_MINIMIZER_MATCHES_PER_READ = 32768;
constexpr unsigned int MAX_CHAIN_SEED_GAP = 20000;
constexpr unsigned int MAX_CHAIN_QUERY_SPAN = 50000;
constexpr unsigned int MAX_CHAIN_TARGET_SPAN = 50000;
constexpr unsigned int MAX_ALIGNMENT_LENGTH = 5000;
constexpr unsigned int MIN_CHAIN_SEEDS = 2;

void add_sequence_minimizers(MinimizerIndex& index,
                             const char* sequence,
                             unsigned int sequence_len,
                             unsigned int kmer_len,
                             unsigned int window_len);

void add_minimizer_hits(
    MinimizerIndex& index,
    const std::vector<std::tuple<unsigned int, unsigned int, bool>>& hits);

std::map<std::uint32_t, int> minimizer_frequencies(const MinimizerIndex& index);

void remove_top_frequent_minimizers(MinimizerIndex& index, double top_fraction);

std::vector<std::pair<unsigned int, unsigned int>> match_minimizers(
    const MinimizerIndex& reference,
    const MinimizerIndex& fragment);

struct ChainRegion {
    bool valid = false;
    unsigned int query_begin = 0;
    unsigned int query_end = 0;
    unsigned int target_begin = 0;
    unsigned int target_end = 0;
    unsigned int seed_count = 0;
};

ChainRegion longest_increasing_chain(
    const std::vector<std::pair<unsigned int, unsigned int>>& matches,
    unsigned int kmer_len);

bool is_valid_chain_region(const ChainRegion& region,
                           unsigned int query_length,
                           unsigned int target_length);

}  // namespace core
