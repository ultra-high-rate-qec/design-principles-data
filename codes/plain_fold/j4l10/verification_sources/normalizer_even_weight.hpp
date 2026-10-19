#pragma once

#include <cstdint>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

// An all-ones word in the row space of a binary check matrix proves that
// every word in its kernel has even Hamming weight.  This helper constructs
// an explicit row combination, rather than relying on a column-degree
// shortcut that can miss valid certificates (for example, dense J=4 CPM
// lifts).
namespace normalizer_even_weight {

using Word = std::uint64_t;

struct AllOnesRowCombination {
    std::vector<int> row_indices;
};

namespace detail {

struct BasisRow {
    bool present = false;
    std::vector<Word> vector;
    std::vector<Word> combination;
};

inline void xor_words(
    std::vector<Word>& left,
    const std::vector<Word>& right
) {
    for (std::size_t index = 0; index < left.size(); ++index) {
        left[index] ^= right[index];
    }
}

inline int highest_bit(const std::vector<Word>& words) {
    for (int index = static_cast<int>(words.size()) - 1; index >= 0; --index) {
        if (words[static_cast<std::size_t>(index)] != 0) {
            return 64 * index + 63 - __builtin_clzll(
                words[static_cast<std::size_t>(index)]
            );
        }
    }
    return -1;
}

}  // namespace detail

inline std::optional<AllOnesRowCombination>
find_all_ones_row_combination(
    const std::vector<std::vector<int>>& rows,
    int column_count
) {
    if (column_count <= 0) {
        throw std::invalid_argument("column count must be positive");
    }

    const std::size_t vector_word_count =
        static_cast<std::size_t>((column_count + 63) / 64);
    const std::size_t combination_word_count =
        (rows.size() + 63) / 64;
    std::vector<detail::BasisRow> basis(
        static_cast<std::size_t>(column_count)
    );

    for (std::size_t row_index = 0; row_index < rows.size(); ++row_index) {
        std::vector<Word> vector(vector_word_count, 0);
        for (int column : rows[row_index]) {
            if (column < 0 || column >= column_count) {
                throw std::out_of_range(
                    "check-row coordinate outside the column range"
                );
            }
            vector[static_cast<std::size_t>(column >> 6)] ^=
                Word{1} << (column & 63);
        }
        std::vector<Word> combination(combination_word_count, 0);
        combination[row_index >> 6] |= Word{1} << (row_index & 63);

        while (true) {
            const int pivot = detail::highest_bit(vector);
            if (pivot < 0) {
                break;
            }
            detail::BasisRow& basis_row = basis[static_cast<std::size_t>(pivot)];
            if (!basis_row.present) {
                basis_row.present = true;
                basis_row.vector = std::move(vector);
                basis_row.combination = std::move(combination);
                break;
            }
            detail::xor_words(vector, basis_row.vector);
            detail::xor_words(combination, basis_row.combination);
        }
    }

    std::vector<Word> target(vector_word_count, ~Word{0});
    const int final_bits = column_count & 63;
    if (final_bits != 0) {
        target.back() = (Word{1} << final_bits) - 1;
    }
    std::vector<Word> combination(combination_word_count, 0);
    while (true) {
        const int pivot = detail::highest_bit(target);
        if (pivot < 0) {
            break;
        }
        const detail::BasisRow& basis_row =
            basis[static_cast<std::size_t>(pivot)];
        if (!basis_row.present) {
            return std::nullopt;
        }
        detail::xor_words(target, basis_row.vector);
        detail::xor_words(combination, basis_row.combination);
    }

    AllOnesRowCombination certificate;
    for (std::size_t word_index = 0;
         word_index < combination.size();
         ++word_index) {
        Word active = combination[word_index];
        while (active != 0) {
            const int bit = __builtin_ctzll(active);
            active &= active - 1;
            certificate.row_indices.push_back(
                static_cast<int>(64 * word_index + bit)
            );
        }
    }
    return certificate;
}

inline bool verifies_all_ones_row_combination(
    const std::vector<std::vector<int>>& rows,
    int column_count,
    const AllOnesRowCombination& certificate
) {
    if (column_count <= 0) {
        return false;
    }
    std::vector<unsigned char> parity(
        static_cast<std::size_t>(column_count),
        0
    );
    for (int row_index : certificate.row_indices) {
        if (row_index < 0 || row_index >= static_cast<int>(rows.size())) {
            return false;
        }
        for (int column : rows[static_cast<std::size_t>(row_index)]) {
            if (column < 0 || column >= column_count) {
                return false;
            }
            parity[static_cast<std::size_t>(column)] ^= 1;
        }
    }
    for (unsigned char value : parity) {
        if (value != 1) {
            return false;
        }
    }
    return true;
}

}  // namespace normalizer_even_weight
