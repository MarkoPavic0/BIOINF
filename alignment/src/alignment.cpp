#include "alignment.hpp"

#include <algorithm>
#include <limits>
#include <string>
#include <vector>

namespace alignment {

namespace {

enum class Step : unsigned char { Stop = 0, MatchGap = 1, Insert = 2, Delete = 3 };

unsigned int cell(unsigned int row, unsigned int col, unsigned int width) {
    return row * width + col;
}

std::string run_length_encode(const std::string& raw_ops) {
    if (raw_ops.empty()) {
        return {};
    }
    std::string packed;
    char op = raw_ops.front();
    unsigned int n = 1;
    for (size_t i = 1; i < raw_ops.size(); ++i) {
        if (raw_ops[i] == op) {
            ++n;
        } else {
            packed += std::to_string(n);
            packed.push_back(op);
            op = raw_ops[i];
            n = 1;
        }
    }
    packed += std::to_string(n);
    packed.push_back(op);
    return packed;
}

}  // namespace

int Align(const char* query, unsigned int query_len,
          const char* target, unsigned int target_len,
          AlignmentType type,
          int match,
          int mismatch,
          int gap,
          std::string* cigar,
          unsigned int* target_begin) {

    // Allocate score and trace matrices
    const unsigned int rows = query_len + 1;
    const unsigned int cols = target_len + 1;
    const unsigned int width = cols;
    const unsigned int total = rows * width;

    std::vector<int> scores(total, 0);
    std::vector<unsigned char> trace(total, static_cast<unsigned char>(Step::Stop));

    const bool is_global = (type == AlignmentType::global);
    const bool is_local = (type == AlignmentType::local);

    // Initialize first row and column
    for (unsigned int i = 1; i <= query_len; ++i) {
        scores[cell(i, 0, width)] = is_global ? scores[cell(i - 1, 0, width)] + gap : 0;
        trace[cell(i, 0, width)] = static_cast<unsigned char>(Step::Insert);
    }
    for (unsigned int j = 1; j <= target_len; ++j) {
        scores[cell(0, j, width)] = is_global ? scores[cell(0, j - 1, width)] + gap : 0;
        trace[cell(0, j, width)] = static_cast<unsigned char>(Step::Delete);
    }

    int best_score = std::numeric_limits<int>::min();
    unsigned int best_i = 0;
    unsigned int best_j = 0;
    if (is_local) {
        best_score = 0;
    }

    // Fill DP matrix
    for (unsigned int i = 1; i <= query_len; ++i) {
        for (unsigned int j = 1; j <= target_len; ++j) {
            const int via_diag = scores[cell(i - 1, j - 1, width)]
                + ((query[i - 1] == target[j - 1]) ? match : mismatch);
            int score = via_diag;
            Step dir = Step::MatchGap;

            const int via_up = scores[cell(i - 1, j, width)] + gap;
            if (via_up > score) {
                score = via_up;
                dir = Step::Insert;
            }
            const int via_left = scores[cell(i, j - 1, width)] + gap;
            if (via_left > score) {
                score = via_left;
                dir = Step::Delete;
            }
            if (is_local && score < 0) {
                score = 0;
                dir = Step::Stop;
            }

            scores[cell(i, j, width)] = score;
            trace[cell(i, j, width)] = static_cast<unsigned char>(dir);

            if (is_local && score > best_score) {
                best_score = score;
                best_i = i;
                best_j = j;
            }
        }
    }

    // Select best endpoint by alignment type
    if (type == AlignmentType::semi_global) {
        best_score = std::numeric_limits<int>::min();
        best_i = 0;
        best_j = 0;
        for (unsigned int j = 0; j <= target_len; ++j) {
            const int score = scores[cell(query_len, j, width)];
            if (score > best_score) {
                best_score = score;
                best_i = query_len;
                best_j = j;
            }
        }
        for (unsigned int i = 0; i <= query_len; ++i) {
            const int score = scores[cell(i, target_len, width)];
            if (score > best_score) {
                best_score = score;
                best_i = i;
                best_j = target_len;
            }
        }
    } else if (is_global) {
        best_score = scores[cell(query_len, target_len, width)];
        best_i = query_len;
        best_j = target_len;
    }

    if (is_local && best_score == 0) {
        if (cigar) {
            cigar->clear();
        }
        if (target_begin) {
            *target_begin = 0;
        }
        return 0;
    }

    // Backtrack from best cell to alignment start
    unsigned int i = best_i;
    unsigned int j = best_j;
    std::string ops;
    ops.reserve(i + j);

    while (i > 0 || j > 0) {
        if (is_local && scores[cell(i, j, width)] == 0) {
            break;
        }
        const auto dir = static_cast<Step>(trace[cell(i, j, width)]);
        if (dir == Step::MatchGap) {
            ops.push_back('M');
            --i;
            --j;
        } else if (dir == Step::Insert) {
            ops.push_back('I');
            --i;
        } else if (dir == Step::Delete) {
            ops.push_back('D');
            --j;
        } else {
            break;
        }
    }

    // Pad prefix gaps for global and semi-global
    if (is_global || type == AlignmentType::semi_global) {
        while (i > 0) {
            ops.push_back('I');
            --i;
        }
        while (j > 0) {
            ops.push_back('D');
            --j;
        }
    }

    // Optional CIGAR and target_begin
    if (target_begin) {
        *target_begin = j;
    }
    if (cigar) {
        std::reverse(ops.begin(), ops.end());
        *cigar = run_length_encode(ops);
    }
    return best_score;
}

}  // namespace alignment
