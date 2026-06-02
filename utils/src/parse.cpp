#include "core/parse.hpp"

#include "bioparser/fasta_parser.hpp"
#include "bioparser/fastq_parser.hpp"

#include <algorithm>
#include <cctype>

namespace core {

namespace {

bool ends_with_ignore_case(const std::string& path, const std::string& suffix) {
    if (path.size() < suffix.size()) {
        return false;
    }
    const std::size_t start = path.size() - suffix.size();
    for (std::size_t i = 0; i < suffix.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(path[start + i])) !=
            std::tolower(static_cast<unsigned char>(suffix[i]))) {
            return false;
        }
    }
    return true;
}

bool is_fastq_path(const std::string& path) {
    return ends_with_ignore_case(path, ".fastq") ||
           ends_with_ignore_case(path, ".fq") ||
           ends_with_ignore_case(path, ".fastq.gz") ||
           ends_with_ignore_case(path, ".fq.gz");
}

std::vector<std::unique_ptr<Sequence>> parse_whole(
    std::unique_ptr<bioparser::Parser<Sequence>> parser) {
    return parser->Parse(static_cast<std::uint64_t>(-1));
}

}  // namespace

std::vector<std::unique_ptr<Sequence>> parse_fasta(const std::string& path) {
    auto parser = bioparser::Parser<Sequence>::Create<bioparser::FastaParser>(path);
    return parse_whole(std::move(parser));
}

std::vector<std::unique_ptr<Sequence>> parse_fragments(const std::string& path) {
    if (is_fastq_path(path)) {
        auto parser = bioparser::Parser<Sequence>::Create<bioparser::FastqParser>(path);
        return parse_whole(std::move(parser));
    }
    return parse_fasta(path);
}

}  // namespace core
