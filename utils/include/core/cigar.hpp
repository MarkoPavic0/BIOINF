#pragma once

#include <string>

namespace core {

struct CigarMetrics {
    int query_consumed = 0;
    int target_span = 0;
    int equal_bases = 0;
    int block_length = 0;
};

CigarMetrics decode_cigar(const std::string& cigar,
                          const std::string& query,
                          const std::string& target,
                          unsigned int query_offset,
                          unsigned int target_offset);

}  // namespace core
