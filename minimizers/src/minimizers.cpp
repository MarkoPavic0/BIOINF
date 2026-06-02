#include "minimizers.hpp"

#include <functional>
#include <string>
#include <tuple>
#include <set>
#include <algorithm>
#include <functional>
#include <iostream>

#include <deque>

namespace minimizers
{
    inline unsigned int lexicographical_hash(unsigned int kmer, unsigned int mask)
    {
        return kmer & mask;
    }

    inline unsigned int encode_base(char base)
    {
        if (base == 'A')
            return 0U;
        if (base == 'C')
            return 1U;
        if (base == 'G')
            return 2U;
        if (base == 'T')
            return 3U;
        return 0U;
    }

    inline unsigned int kmer_mask(unsigned int kmer_len)
    {
        if (kmer_len >= 16U)
            return 0xFFFFFFFFU;
        return (1U << (2U * kmer_len)) - 1U;
    }

    inline unsigned int hash32(unsigned int key, unsigned int mask)
    {
        // Force the unused upper bits of the 32-bit int to 0
        key &= mask;

        // Thomas Wang's 32-bit mix logic
        key = (key ^ 61) ^ (key >> 16);
        key = key + (key << 3);
        key = key ^ (key >> 4);
        key = key * 0x27d4eb2d;
        key = key ^ (key >> 15);

        // Mask one final time to keep the hash within your k-mer space bounds
        return key & mask;
    }

    inline unsigned int reverse_complement_32bit(unsigned int kmer, unsigned int k)
    {
        // 1. Invert all bits (A becomes T, C becomes G)
        unsigned int rc = ~kmer;

        // 2. Swap adjacent 2-bit pairs, 4-bit pairs, 8-bit pairs, 16-bit pairs
        rc = ((rc & 0x33333333U) << 2) | ((rc & 0xCCCCCCCCU) >> 2);
        rc = ((rc & 0x0F0F0F0FU) << 4) | ((rc & 0xF0F0F0F0U) >> 4);
        rc = ((rc & 0x00FF00FFU) << 8) | ((rc & 0xFF00FF00U) >> 8);
        rc = ((rc & 0x0000FFFFU) << 16) | ((rc & 0xFFFF0000U) >> 16);

        // 3. Shift it back down to align with the forward k-mer size
        return rc >> (32 - (2 * k));
    }

    std::tuple<unsigned int, bool> get_canonical(unsigned int kmer, unsigned int k)
    {
        unsigned int rc = reverse_complement_32bit(kmer, k);
        if (kmer <= rc)
            return {kmer, true};
        return {rc, false};
    }

    // Calculate kmer as unsigned int
    unsigned int kmer_to_int(const std::string &seq, unsigned int start, unsigned int kmer_len)
    {
        unsigned int hash = 0;
        for (unsigned int i = 0; i < kmer_len; ++i)
        {
            hash <<= 2; // Shift left by 2 bits to make room for the next base
            hash |= encode_base(seq[start + i]);
        }
        return hash;
    }

    // kmer_len <= 16, bcs unsigned int can hold up to 32 bits, and we need 2 bits per base
    std::vector<std::tuple<unsigned int, unsigned int, bool>> Minimize(
        const char *sequence, unsigned int sequence_len,
        unsigned int kmer_len,
        unsigned int window_len)
    {
        std::vector<std::tuple<unsigned int, unsigned int, bool>> result;
        std::deque<std::tuple<unsigned int, unsigned int, bool>> window_minimizers; // (kmer_hash, position, is_reversed)
        const unsigned int progress_step = 1000U;
        const unsigned int mask = kmer_mask(kmer_len);
        const unsigned int total_kmer_positions = sequence_len >= kmer_len ? sequence_len - kmer_len + 1U : 0U;

        unsigned int rolling_kmer = 0U;
        for (unsigned int i = 0; i < kmer_len; ++i) {
            rolling_kmer = (rolling_kmer << 2U) | encode_base(sequence[i]);
        }

        // First iteration, right values are prioritized
        for (unsigned int kmer_pos = 0; kmer_pos < window_len; ++kmer_pos)
        {
            bool new_kmer_is_reversed;
            unsigned int new_kmer_pos = kmer_pos;
            unsigned int new_kmer = rolling_kmer;
            std::tie(new_kmer, new_kmer_is_reversed) = get_canonical(new_kmer, kmer_len);
            unsigned int new_kmer_hash = lexicographical_hash(new_kmer, mask);

            // Remove kmers with smaller hash value then new kmer,
            // because they can't be minimizers in the future windows
            while (window_minimizers.empty() == false)
            {
                if (std::get<0>(window_minimizers.back()) <= new_kmer_hash)
                    break;
                window_minimizers.pop_back();
            }

            // Add new kmer to the window minimizers
            window_minimizers.push_back(std::make_tuple(new_kmer_hash, new_kmer_pos, new_kmer_is_reversed));

            if (kmer_pos + 1U < total_kmer_positions) {
                unsigned int next_base = encode_base(sequence[kmer_pos + kmer_len]);
                rolling_kmer = ((rolling_kmer << 2U) | next_base) & mask;
            }
        }
        result.push_back(std::make_tuple(std::get<0>(window_minimizers.front()),
                                         std::get<1>(window_minimizers.front()),
                                         std::get<2>(window_minimizers.front())));

        // Other Windows iteration
        for (unsigned int curr_win_pos = 1; curr_win_pos + window_len <= total_kmer_positions; ++curr_win_pos)
        {

            bool new_kmer_is_reversed;
            unsigned int new_kmer_pos = curr_win_pos + window_len - 1;
            unsigned int new_kmer = rolling_kmer;
            std::tie(new_kmer, new_kmer_is_reversed) = get_canonical(new_kmer, kmer_len);
            unsigned int new_kmer_hash = lexicographical_hash(new_kmer, mask);

            // 2. Clean step: Remove kmers with LARGER hash values than the new kmer
            while (!window_minimizers.empty() && std::get<0>(window_minimizers.back()) > new_kmer_hash)
            {
                window_minimizers.pop_back();
            }

            // 3. Add step: Add the new kmer to the back of the deque
            window_minimizers.push_back(std::make_tuple(new_kmer_hash, new_kmer_pos, new_kmer_is_reversed));

            // 4. Expiry step: If the front minimizer is out of the current window, pop it
            if (std::get<1>(window_minimizers.front()) < curr_win_pos)
            {
                window_minimizers.pop_front();
            }

            // 5. Record step: The front of the deque is guaranteed to be the current window's minimizer.
            if (std::get<1>(window_minimizers.front()) != std::get<1>(result.back()))
            {
                result.push_back(window_minimizers.front());
            }

            if (new_kmer_pos + 1U < total_kmer_positions) {
                unsigned int next_base = encode_base(sequence[new_kmer_pos + kmer_len]);
                rolling_kmer = ((rolling_kmer << 2U) | next_base) & mask;
            }
        }

    return result;
}

}  // namespace minimizers
