#include <algorithm>
#include <chrono>
#include <ctime>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "alignment.hpp"
#include "core/cigar.hpp"
#include "core/minimizer_index.hpp"
#include "core/parse.hpp"
#include "core/stats.hpp"
#include "minimizers.hpp"

namespace {

void log_status_line(const std::string& stage, const std::string& message) {
    std::cerr << '[' << stage << "] " << message << '\n';
}

void show_usage(const char* argv0) {
    std::cout << "Map fragments to a reference and print PAF alignments (stdout).\n"
              << "\n"
              << "Usage: " << argv0 << " [options] <reference.fasta> <fragments.fasta|fastq>\n"
              << "\n"
              << "Arguments:\n"
              << "  reference.fasta         Reference genome (FASTA)\n"
              << "  fragments.fasta|fastq   Query reads (FASTA or FASTQ)\n"
              << "\n"
              << "General:\n"
              << "  -h, --help              Print this help and exit\n"
              << "  --version               Print version and exit\n"
              << "\n"
              << "Alignment:\n"
              << "  -a <type>               global | local | semi_global  (default: global)\n"
              << "  -m <score>              Match score                     (default: 1)\n"
              << "  -n <score>              Mismatch score                  (default: -1)\n"
              << "  -g <score>              Gap (indel) score               (default: -1)\n"
              << "\n"
              << "Minimizers:\n"
              << "  -k <len>                k-mer length                    (default: 15)\n"
              << "  -w <len>                Window length                   (default: 5)\n"
              << "  -f <frac>               Frequency cutoff                (default: 0.001)\n"
              << "\n"
              << "Output:\n"
              << "  -c                      Add cg:Z:<CIGAR> to the PAF optional fields\n"
              << "\n"
              << "Stdout receives at most one PAF line per fragment (best chain on the\n"
              << "first reference sequence). The same lines are written to\n"
              << "data/<fragments_stem>_paf.txt. Unmapped fragments produce no line.\n"
              << "Each mapped fragment is aligned on its chained region; PAF columns\n"
              << "10-11 are matching bases and block length; column 12 is the DP\n"
              << "alignment score (same role as SAM AS:i).\n";
}

}  // namespace

int main(int argc, char* argv[]) {
    // Defaults
    const std::string version = "v0.1.0";
    alignment::AlignmentType atype = alignment::AlignmentType::global;
    int match_score = 1;
    int mismatch_score = -1;
    int gap_score = -1;
    unsigned int k_len = 15;
    unsigned int w_len = 5;
    double freq_cutoff = 0.001;
    bool print_cigar = false;

    // Parse command-line options
    std::vector<std::string> inputs;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "-h" || arg == "--help") {
            show_usage(argv[0]);
            return 0;
        }
        if (arg == "--version") {
            std::cout << version << std::endl;
            return 0;
        }
        if (arg == "-a") {
            if (i + 1 >= argc) {
                std::cerr << "Missing argument for -a" << std::endl;
                return 1;
            }
            const std::string mode = argv[++i];
            if (mode == "global") {
                atype = alignment::AlignmentType::global;
            } else if (mode == "local") {
                atype = alignment::AlignmentType::local;
            } else if (mode == "semi_global") {
                atype = alignment::AlignmentType::semi_global;
            } else {
                std::cerr << "Invalid alignment type" << std::endl;
                return 1;
            }
            continue;
        }
        if (arg == "-m") {
            if (i + 1 >= argc) {
                std::cerr << "Missing argument for -m" << std::endl;
                return 1;
            }
            match_score = std::stoi(argv[++i]);
            continue;
        }
        if (arg == "-n") {
            if (i + 1 >= argc) {
                std::cerr << "Missing argument for -n" << std::endl;
                return 1;
            }
            mismatch_score = std::stoi(argv[++i]);
            continue;
        }
        if (arg == "-g") {
            if (i + 1 >= argc) {
                std::cerr << "Missing argument for -g" << std::endl;
                return 1;
            }
            gap_score = std::stoi(argv[++i]);
            continue;
        }
        if (arg == "-k") {
            if (i + 1 >= argc) {
                std::cerr << "Missing argument for -k" << std::endl;
                return 1;
            }
            k_len = static_cast<unsigned int>(std::stoul(argv[++i]));
            continue;
        }
        if (arg == "-w") {
            if (i + 1 >= argc) {
                std::cerr << "Missing argument for -w" << std::endl;
                return 1;
            }
            w_len = static_cast<unsigned int>(std::stoul(argv[++i]));
            continue;
        }
        if (arg == "-f") {
            if (i + 1 >= argc) {
                std::cerr << "Missing argument for -f" << std::endl;
                return 1;
            }
            freq_cutoff = std::stod(argv[++i]);
            continue;
        }
        if (arg == "-c") {
            print_cigar = true;
            continue;
        }
        inputs.push_back(arg);
    }

    if (inputs.size() != 2) {
        std::cerr << "Error: Exactly two files required." << std::endl;
        show_usage(argv[0]);
        return 1;
    }

    // Load reference and fragments
    std::vector<std::unique_ptr<core::Sequence>> reference;
    std::vector<std::unique_ptr<core::Sequence>> fragments;
    try {
        reference = core::parse_fasta(inputs[0]);
        fragments = core::parse_fragments(inputs[1]);
    } catch (const std::exception& ex) {
        std::cerr << ex.what() << std::endl;
        return 1;
    }

    if (reference.empty()) {
        std::cerr << "Reference file contains no sequences." << std::endl;
        return 1;
    }

    if (fragments.empty()) {
        std::cerr << "No sequences in fragments file." << std::endl;
        return 1;
    }

    // Open PAF copy under output/ with a timestamp prefix
    const std::filesystem::path frag_path(inputs[1]);

    // generate timestamp
    const auto now = std::chrono::system_clock::now();
    const std::time_t now_c = std::chrono::system_clock::to_time_t(now);
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &now_c);
#else
    localtime_r(&now_c, &tm);
#endif
    std::ostringstream tsoss;
    tsoss << std::put_time(&tm, "%Y%m%dT%H%M%S") << '_';
    const std::string timestamp = tsoss.str();

    const std::filesystem::path out_dir("output");
    const std::string out_name = timestamp + frag_path.stem().string() + ".paf";
    const std::filesystem::path paf_path = out_dir / out_name;

    std::error_code ec;
    std::filesystem::create_directories(paf_path.parent_path(), ec);
    std::ofstream paf_file(paf_path.string());
    if (!paf_file) {
        std::cerr << "Error: Could not open PAF output file: " << paf_path << std::endl;
        return 1;
    }
    std::cerr << "Saving PAF copy to " << paf_path << std::endl;

    // Save results to a timestamped results file
    const std::string results_name = timestamp + frag_path.stem().string() + "-results.txt";
    const std::filesystem::path results_path = out_dir / results_name;
    std::ofstream results_file(results_path.string());
    if (!results_file) {
        std::cerr << "Warning: Could not open results output file: " << results_path << std::endl;
        // continue without results file
    } else {
        std::cerr << "Saving summary results to " << results_path << std::endl;
    }

    // Separator
    std::cerr << "\n";

    // Input file statistics
    core::print_reference_stats(std::cerr, reference);
    if (results_file) core::print_reference_stats(results_file, reference);
    const core::FragmentStats fragment_stats = core::compute_fragment_stats(fragments);
    core::print_fragment_stats(std::cerr, fragment_stats);
    if (results_file) core::print_fragment_stats(results_file, fragment_stats);

    // Random pair alignment demo
    // {
    //     constexpr unsigned int kMaxDemoLength = core::MAX_ALIGNMENT_LENGTH;

    //     std::vector<std::size_t> eligible;
    //     eligible.reserve(fragments.size());
    //     for (std::size_t i = 0; i < fragments.size(); ++i) {
    //         if (fragments[i]->data.size() <= kMaxDemoLength) {
    //             eligible.push_back(i);
    //         }
    //     }

    //     if (eligible.size() < 2) {
    //         std::cerr << "Random alignment demo: need at least two fragments with length <= "
    //                   << kMaxDemoLength << " (found " << eligible.size() << ").\n";
    //     } else {
    //         std::random_device rd;
    //         std::mt19937 rng(rd());
    //         std::uniform_int_distribution<std::size_t> pick(0, eligible.size() - 1);

    //         const std::size_t first_slot = pick(rng);
    //         std::size_t second_slot = pick(rng);
    //         while (second_slot == first_slot) {
    //             second_slot = pick(rng);
    //         }

    //         const core::Sequence& demo_query = *fragments[eligible[first_slot]];
    //         const core::Sequence& demo_target = *fragments[eligible[second_slot]];
    //         const unsigned int demo_query_len =
    //             static_cast<unsigned int>(demo_query.data.size());
    //         const unsigned int demo_target_len =
    //             static_cast<unsigned int>(demo_target.data.size());

    //         std::string demo_cigar;
    //         unsigned int demo_target_begin = 0;
    //         const int demo_score = alignment::Align(demo_query.data.c_str(),
    //                                                 demo_query_len,
    //                                                 demo_target.data.c_str(),
    //                                                 demo_target_len,
    //                                                 atype,
    //                                                 match_score,
    //                                                 mismatch_score,
    //                                                 gap_score,
    //                                                 &demo_cigar,
    //                                                 &demo_target_begin);

    //         const char* align_mode_label = "unknown";
    //         switch (atype) {
    //             case alignment::AlignmentType::global:
    //                 align_mode_label = "global";
    //                 break;
    //             case alignment::AlignmentType::local:
    //                 align_mode_label = "local";
    //                 break;
    //             case alignment::AlignmentType::semi_global:
    //                 align_mode_label = "semi_global";
    //                 break;
    //         }

    //         std::cerr << "Random alignment demo (" << align_mode_label << "):\n"
    //                   << "  query:  " << demo_query.name << " (length " << demo_query_len
    //                   << ")\n"
    //                   << "  target: " << demo_target.name << " (length " << demo_target_len
    //                   << ")\n"
    //                   << "  score: " << demo_score << '\n'
    //                   << "  target_begin: " << demo_target_begin << '\n'
    //                   << "  cigar: " << (demo_cigar.empty() ? "(empty)" : demo_cigar) << '\n';
    //     }
    // }

    if (reference.size() > 1) {
        std::cerr << "Note: mapping uses the first reference sequence only ("
                  << reference[0]->name << ").\n";
    }

    const core::Sequence& ref_seq = *reference[0];

    const auto mapping_start = std::chrono::steady_clock::now();

    // Index reference minimizers and drop overly frequent ones
    std::cerr << "Indexing reference...\n" << std::endl;
    core::MinimizerIndex reference_index;
    for (const auto& ref_entry : reference) {
        core::add_sequence_minimizers(reference_index,
                                      ref_entry->data.c_str(),
                                      static_cast<unsigned int>(ref_entry->data.size()),
                                      k_len,
                                      w_len);
    }
    core::print_minimizer_stats(
        std::cerr,
        "Reference minimizers:",
        core::summarize_minimizer_frequencies(core::minimizer_frequencies(reference_index),
                                              freq_cutoff));
    if (results_file) core::print_minimizer_stats(
        results_file,
        "Reference minimizers:",
        core::summarize_minimizer_frequencies(core::minimizer_frequencies(reference_index),
                                              freq_cutoff));
    core::remove_top_frequent_minimizers(reference_index, freq_cutoff);

    // Map fragments: chain, align region, print PAF
    std::cerr << "Mapping " << fragments.size()
              << " fragments (one PAF line per mapped fragment)..." << std::endl;

    std::unordered_map<std::uint32_t, int> fragment_minimizer_counts;
    std::size_t mapped = 0;

    for (std::size_t i = 0; i < fragments.size(); ++i) {
        const auto& fragment = fragments[i];
        if ((i + 1) % 1000 == 0 || i + 1 == fragments.size()) {
            std::cerr << "  processed " << (i + 1) << " / " << fragments.size() << " fragments ("
                      << mapped << " mapped)" << std::endl;
        }

        const auto hits = minimizers::Minimize(fragment->data.c_str(),
                                               static_cast<unsigned int>(fragment->data.size()),
                                               k_len,
                                               w_len);
        for (const auto& hit : hits) {
            ++fragment_minimizer_counts[static_cast<std::uint32_t>(std::get<0>(hit))];
        }

        core::MinimizerIndex fragment_index;
        core::add_minimizer_hits(fragment_index, hits);

        const auto matches = core::match_minimizers(reference_index, fragment_index);
        core::ChainRegion region = core::longest_increasing_chain(matches, k_len);

        const unsigned int query_length =
            static_cast<unsigned int>(fragment->data.size());
        const unsigned int target_length =
            static_cast<unsigned int>(ref_seq.data.size());
        if (region.query_end > query_length) {
            region.query_end = query_length;
        }
        if (region.target_end > target_length) {
            region.target_end = target_length;
        }

        if (!core::is_valid_chain_region(region, query_length, target_length)) {
            continue;
        }

        unsigned int query_begin = region.query_begin;
        unsigned int query_end = region.query_end;
        unsigned int target_begin = region.target_begin;
        unsigned int target_end = region.target_end;

        unsigned int query_span = query_end - query_begin;
        unsigned int target_span = target_end - target_begin;
        if (query_span == 0 || target_span == 0) {
            continue;
        }

        if (query_span > core::MAX_ALIGNMENT_LENGTH ||
            target_span > core::MAX_ALIGNMENT_LENGTH) {
            query_end = std::min(query_begin + core::MAX_ALIGNMENT_LENGTH, query_end);
            target_end = std::min(target_begin + core::MAX_ALIGNMENT_LENGTH, target_end);
            query_span = query_end - query_begin;
            target_span = target_end - target_begin;
        }

        const unsigned int target_slice_begin = target_begin;
        unsigned int align_target_begin = 0;
        std::string cigar;

        const int alignment_score = alignment::Align(fragment->data.c_str() + query_begin,
                                                     query_span,
                                                     ref_seq.data.c_str() + target_slice_begin,
                                                     target_span,
                                                     atype,
                                                     match_score,
                                                     mismatch_score,
                                                     gap_score,
                                                     &cigar,
                                                     &align_target_begin);

        target_begin = target_slice_begin + align_target_begin;
        const core::CigarMetrics metrics = core::decode_cigar(
            cigar, fragment->data, ref_seq.data, query_begin, target_begin);
        const int equal_bases = metrics.equal_bases;
        const int block_length = metrics.block_length > 0
                                     ? metrics.block_length
                                     : static_cast<int>(query_span);
        target_end = target_begin + static_cast<unsigned int>(metrics.target_span);
        if (target_end > target_length) {
            target_end = target_length;
        }
        query_end = query_begin + static_cast<unsigned int>(metrics.query_consumed);
        if (query_end > query_length) {
            query_end = query_length;
        }

        std::ostringstream line;
        line << fragment->name << '\t'
             << fragment->data.size() << '\t'
             << query_begin << '\t'
             << query_end << '\t'
             << '+' << '\t'
             << ref_seq.name << '\t'
             << ref_seq.data.size() << '\t'
             << target_begin << '\t'
             << target_end << '\t'
             << equal_bases << '\t'
             << block_length << '\t'
             << alignment_score;
        if (print_cigar && !cigar.empty()) {
            line << "\tcg:Z:" << cigar;
        }

        const std::string paf_line = line.str();
        std::cout << paf_line << '\n';
        paf_file << paf_line << '\n';
        ++mapped;
    }

    // Fragment minimizer stats and timing/memory summary
    core::print_minimizer_stats(
        std::cerr,
        "\nFragments minimizers:",
        core::summarize_minimizer_frequencies(fragment_minimizer_counts, freq_cutoff));

    const double elapsed_sec = std::chrono::duration<double>(
                                     std::chrono::steady_clock::now() - mapping_start)
                                     .count();

    std::cerr << "Mapped " << mapped << " / " << fragments.size() << " fragments.\n";
    if (results_file) results_file << "Mapped " << mapped << " / " << fragments.size() << " fragments.\n";

    std::cerr << std::fixed << std::setprecision(3) << "Real time: " << elapsed_sec << " sec\n";
    if (results_file) results_file << std::fixed << std::setprecision(3) << "Real time: " << elapsed_sec << " sec\n";

    core::print_memory_stats(std::cerr);
    if (results_file) core::print_memory_stats(results_file);
    return 0;
}
