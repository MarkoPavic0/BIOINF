#include "core/cigar.hpp"

#include <cctype>

namespace core {

CigarMetrics decode_cigar(const std::string& cigar,
                          const std::string& query,
                          const std::string& target,
                          unsigned int query_offset,
                          unsigned int target_offset) {
    CigarMetrics m;
    unsigned int q = query_offset;
    unsigned int t = target_offset;

    for (size_t i = 0; i < cigar.size();) {
        unsigned int run = 0;
        while (i < cigar.size() && std::isdigit(static_cast<unsigned char>(cigar[i]))) {
            run = run * 10 + static_cast<unsigned int>(cigar[i] - '0');
            ++i;
        }
        if (i >= cigar.size()) {
            break;
        }
        const char op = cigar[i++];

        if (op == 'M') {
            for (unsigned int k = 0; k < run; ++k) {
                if (q < query.size() && t < target.size() && query[q] == target[t]) {
                    ++m.equal_bases;
                }
                ++q;
                ++t;
            }
            m.block_length += static_cast<int>(run);
        } else if (op == 'I') {
            q += run;
            m.block_length += static_cast<int>(run);
        } else if (op == 'D') {
            t += run;
            m.block_length += static_cast<int>(run);
        }
    }

    m.query_consumed = static_cast<int>(q - query_offset);
    m.target_span = static_cast<int>(t - target_offset);
    return m;
}

}  // namespace core
