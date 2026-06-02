#pragma once

#include <cstddef>
#include <cstdint>
#include <iosfwd>
#include <map>
#include <memory>
#include <unordered_map>
#include <vector>

#include "core/sequence.hpp"

namespace core {

struct FragmentStats {
    std::size_t num_sequences = 0;
    std::size_t total_length = 0;
    double average_length = 0.0;
    std::size_t n50 = 0;
    std::size_t min_length = 0;
    std::size_t max_length = 0;
};

struct MinimizerSummary {
    std::size_t distinct = 0;
    double singleton_fraction = 0.0;
    int max_frequency_excluding_top = 0;
};

FragmentStats compute_fragment_stats(
    const std::vector<std::unique_ptr<Sequence>>& sequences);

void print_reference_stats(std::ostream& out,
                           const std::vector<std::unique_ptr<Sequence>>& reference);

void print_fragment_stats(std::ostream& out, const FragmentStats& stats);

MinimizerSummary summarize_minimizer_frequencies(
    const std::map<std::uint32_t, int>& frequencies,
    double top_fraction);

MinimizerSummary summarize_minimizer_frequencies(
    const std::unordered_map<std::uint32_t, int>& frequencies,
    double top_fraction);

void print_minimizer_stats(std::ostream& out,
                           const char* label,
                           const MinimizerSummary& summary);

std::size_t peak_resident_set_size_kb();

void print_memory_stats(std::ostream& out);

}  // namespace core
