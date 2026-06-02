#include "core/stats.hpp"

#include <algorithm>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#include <unistd.h>
#endif

namespace core {

FragmentStats compute_fragment_stats(
    const std::vector<std::unique_ptr<Sequence>>& sequences) {
    FragmentStats stats;
    stats.num_sequences = sequences.size();
    if (sequences.empty()) {
        return stats;
    }

    std::vector<std::size_t> lengths;
    lengths.reserve(sequences.size());
    for (const auto& seq : sequences) {
        lengths.push_back(seq->data.size());
    }

    stats.total_length = std::accumulate(lengths.begin(), lengths.end(), std::size_t{0});
    stats.average_length = static_cast<double>(stats.total_length) / sequences.size();
    stats.min_length = *std::min_element(lengths.begin(), lengths.end());
    stats.max_length = *std::max_element(lengths.begin(), lengths.end());

    std::vector<std::size_t> sorted = lengths;
    std::sort(sorted.begin(), sorted.end(), std::greater<std::size_t>());
    const std::size_t half = stats.total_length / 2;
    std::size_t cumulative = 0;
    for (std::size_t len : sorted) {
        cumulative += len;
        if (cumulative >= half) {
            stats.n50 = len;
            break;
        }
    }
    return stats;
}

void print_reference_stats(std::ostream& out,
                           const std::vector<std::unique_ptr<Sequence>>& reference) {
    out << "Reference sequences:\n";
    for (const auto& seq : reference) {
        out << "    " << seq->name << " " << seq->data.size() << '\n';
    }
    out << "\n";
}

void print_fragment_stats(std::ostream& out, const FragmentStats& stats) {
    out << "Fragments statistics:\n";
    out << "    Number of sequences: " << stats.num_sequences << '\n';
    out << "    Average length: " << stats.average_length << '\n';
    out << "    N50: " << stats.n50 << '\n';
    out << "    Min length: " << stats.min_length << '\n';
    out << "    Max length: " << stats.max_length << '\n';
    out << "\n";
}

namespace {

MinimizerSummary summarize_counts(const std::vector<int>& counts, double top_fraction) {
    MinimizerSummary summary;
    summary.distinct = counts.size();
    if (counts.empty()) {
        return summary;
    }

    int singletons = 0;
    for (int count : counts) {
        if (count == 1) {
            ++singletons;
        }
    }

    summary.singleton_fraction =
        static_cast<double>(singletons) / static_cast<double>(counts.size());

    std::vector<int> sorted = counts;
    std::sort(sorted.begin(), sorted.end());
    const std::size_t ignore = static_cast<std::size_t>(sorted.size() * top_fraction);
    if (sorted.size() > ignore) {
        summary.max_frequency_excluding_top = sorted[sorted.size() - 1 - ignore];
    } else {
        summary.max_frequency_excluding_top = sorted.front();
    }
    return summary;
}

}  // namespace

MinimizerSummary summarize_minimizer_frequencies(
    const std::map<std::uint32_t, int>& frequencies,
    double top_fraction) {
    std::vector<int> counts;
    counts.reserve(frequencies.size());
    for (const auto& entry : frequencies) {
        counts.push_back(entry.second);
    }
    return summarize_counts(counts, top_fraction);
}

MinimizerSummary summarize_minimizer_frequencies(
    const std::unordered_map<std::uint32_t, int>& frequencies,
    double top_fraction) {
    std::vector<int> counts;
    counts.reserve(frequencies.size());
    for (const auto& entry : frequencies) {
        counts.push_back(entry.second);
    }
    return summarize_counts(counts, top_fraction);
}

void print_minimizer_stats(std::ostream& out,
                           const char* label,
                           const MinimizerSummary& summary) {
    out << label << '\n';
    out << "    Number of distinct minimizers: " << summary.distinct << '\n';
    out << "    Fraction of singletons: " << summary.singleton_fraction << '\n';
    out << "    Number of occurrences of the most frequent minimizer: "
        << summary.max_frequency_excluding_top << '\n';
    out << "\n";
}

std::size_t peak_resident_set_size_kb() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS counters{};
    if (!GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof(counters))) {
        return 0;
    }
    return counters.PeakWorkingSetSize / 1024;
#else
    struct rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) != 0) {
        return 0;
    }
    return static_cast<std::size_t>(usage.ru_maxrss);
#endif
}

void print_memory_stats(std::ostream& out) {
    const std::size_t peak_rss_kb = peak_resident_set_size_kb();
    out << "Peak RSS: " << peak_rss_kb << " kB\n";
}

}  // namespace core
