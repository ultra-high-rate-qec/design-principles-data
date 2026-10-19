// Solver core used by the J4L10 exclusion runs.
//
// Source file SHA-256:
//   bc31a6849e13b11f788635f3534490e879f29cffad2ec2fd297803ea1d53ae89
// Extracted-prefix SHA-256:
//   ddc050e38cc7c0ce4ea0fee6ec7d45acc30cee7e948d75f2b438f880c4621001

#pragma once

// Compact bounded-distance verifier for sparse CPM CSS codes.
//
// The search strategy follows the public MIT-licensed cpm_distance verifier
// released with Okada and Kasai's pair-partition paper, but this file is a
// separate research-prototype implementation. See THIRD_PARTY_NOTICES.md.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "exact_packing_bound.hpp"

#ifndef PAIRPARTITION_EXACT_PACKING_COMPONENT_LIMIT
#define PAIRPARTITION_EXACT_PACKING_COMPONENT_LIMIT 12
#endif

static_assert(
    PAIRPARTITION_EXACT_PACKING_COMPONENT_LIMIT >= 0 &&
        PAIRPARTITION_EXACT_PACKING_COMPONENT_LIMIT <= 63,
    "exact packing component limit must be in [0,63]"
);

namespace {

using Word = std::uint64_t;

constexpr int exact_packing_component_limit =
    PAIRPARTITION_EXACT_PACKING_COMPONENT_LIMIT;

struct BitVec {
    std::vector<Word> words;

    BitVec() = default;
    explicit BitVec(int bit_count) : words((bit_count + 63) / 64, 0) {}

    bool test(int index) const {
        return (words[index >> 6] >> (index & 63)) & 1ULL;
    }

    void set(int index) {
        words[index >> 6] |= 1ULL << (index & 63);
    }

    void xor_with(const BitVec& other) {
        for (std::size_t i = 0; i < words.size(); ++i) {
            words[i] ^= other.words[i];
        }
    }

    bool zero() const {
        for (Word word : words) {
            if (word != 0) {
                return false;
            }
        }
        return true;
    }

    int popcount() const {
        int total = 0;
        for (Word word : words) {
            total += __builtin_popcountll(word);
        }
        return total;
    }

    int highest() const {
        for (int i = static_cast<int>(words.size()) - 1; i >= 0; --i) {
            if (words[i] != 0) {
                return 64 * i + 63 - __builtin_clzll(words[i]);
            }
        }
        return -1;
    }
};

struct Instance {
    std::string name;
    int p = 0;
    int l = 0;
    int jx = 0;
    int jz = 0;
    std::vector<std::vector<int>> ex;
    std::vector<std::vector<int>> ez;
};

struct Options {
    std::string input;
    std::string output;
    std::string mode = "css";
    std::string side = "X";
    int max_weight = -1;
    int threads = 1;
    int root_start = 0;
    int root_end = -1;
    bool qc_reduce = true;
    bool stop_on_witness = true;
    bool quiet = false;
};

struct Stats {
    std::uint64_t states = 0;
    std::uint64_t branches = 0;
    std::uint64_t weight_prunes = 0;
    std::uint64_t lower_prunes = 0;
    std::uint64_t infeasible_prunes = 0;
    std::uint64_t kernel_circuits = 0;
    std::uint64_t stabilizer_circuits = 0;
    std::uint64_t exact_packing_attempts = 0;
    std::uint64_t exact_packing_prunes = 0;

    Stats& operator+=(const Stats& other) {
        states += other.states;
        branches += other.branches;
        weight_prunes += other.weight_prunes;
        lower_prunes += other.lower_prunes;
        infeasible_prunes += other.infeasible_prunes;
        kernel_circuits += other.kernel_circuits;
        stabilizer_circuits += other.stabilizer_circuits;
        exact_packing_attempts += other.exact_packing_attempts;
        exact_packing_prunes += other.exact_packing_prunes;
        return *this;
    }
};

struct Result {
    int root = -1;
    bool found = false;
    BitVec witness;
    int witness_weight = 0;
    Stats stats;
    double elapsed_sec = 0.0;
};

bool qc_root_reduction_supported(
    int p,
    int effective_max_weight,
    bool kernel_even_weight
) {
    (void)effective_max_weight;
    (void)kernel_even_weight;

    // Anchor-normalization theorem (no primality hypothesis).  Write a lifted
    // coordinate in sheet-major form as (t,l), with t in Z_P and 0<=l<L.
    // A simultaneous cyclic translation of all CPM blocks preserves the
    // normalizer kernel and the stabilizer row space.  Given any nonempty
    // logical support S, choose (t,l) in S and translate by -t.  The translated
    // support contains (0,l), hence its least sheet-major coordinate is among
    // the first L variables.  Searching roots 0,...,L-1 therefore meets every
    // translation orbit, even when an orbit has a nontrivial stabilizer and
    // even when P is composite.  Freeness is needed for orbit *counting*, not
    // for this exhaustive anchor cover.
    return p > 0;
}

Instance read_instance(const std::string& path) {
    std::ifstream stream(path);
    if (!stream) {
        throw std::runtime_error("cannot open input: " + path);
    }

    std::string magic;
    stream >> magic;
    if (magic != "CPM_CSS_V1" && magic != "SPARSE_CPM_CSS_V1") {
        throw std::runtime_error("expected CPM_CSS_V1 or SPARSE_CPM_CSS_V1");
    }

    Instance instance;
    stream >> instance.name >> instance.p >> instance.l >> instance.jx >> instance.jz;
    if (!stream || instance.p <= 0 || instance.l <= 0 || instance.jx < 0 || instance.jz < 0) {
        throw std::runtime_error("invalid CPM header");
    }

    instance.ex.assign(instance.jx, std::vector<int>(instance.l));
    instance.ez.assign(instance.jz, std::vector<int>(instance.l));
    for (auto& row : instance.ex) {
        for (int& value : row) {
            stream >> value;
        }
    }
    for (auto& row : instance.ez) {
        for (int& value : row) {
            stream >> value;
        }
    }
    if (!stream) {
        throw std::runtime_error("truncated CPM input");
    }

    for (const auto& row : instance.ex) {
        for (int value : row) {
            if (value < -1 || value >= instance.p) {
                throw std::runtime_error("X exponent outside {-1} union [0,P)");
            }
        }
    }
    for (const auto& row : instance.ez) {
        for (int value : row) {
            if (value < -1 || value >= instance.p) {
                throw std::runtime_error("Z exponent outside {-1} union [0,P)");
            }
        }
    }
    return instance;
}

std::vector<std::vector<int>> lifted_rows(
    const std::vector<std::vector<int>>& exponents,
    int p,
    int l
) {
    std::vector<std::vector<int>> rows;
    rows.reserve(exponents.size() * static_cast<std::size_t>(p));
    for (const auto& block_row : exponents) {
        for (int shift = 0; shift < p; ++shift) {
            std::vector<int> row;
            row.reserve(l);
            for (int column = 0; column < l; ++column) {
                if (block_row[column] < 0) {
                    continue;
                }
                int orbit = (shift - block_row[column]) % p;
                if (orbit < 0) {
                    orbit += p;
                }
                row.push_back(l * orbit + column);
            }
            rows.push_back(std::move(row));
        }
    }
    return rows;
}

class SearchEngine {
public:
    SearchEngine(
        int n,
        const std::vector<std::vector<int>>& checks,
        const std::vector<std::vector<int>>& stabilizers,
        int max_weight,
        std::atomic<bool>& global_stop
    )
        : n_(n),
          m_(static_cast<int>(checks.size())),
          max_weight_(max_weight),
          checks_(checks),
          column_masks_(n, BitVec(m_)),
          stabilizer_basis_(n, BitVec(n)),
          has_pivot_(n, 0),
          global_stop_(global_stop) {
        std::vector<int> degree(n, 0);
        for (int row = 0; row < m_; ++row) {
            for (int variable : checks_[row]) {
                column_masks_[variable].set(row);
                ++degree[variable];
            }
        }
        for (int value : degree) {
            max_column_degree_ = std::max(max_column_degree_, value);
        }
        build_stabilizer_basis(stabilizers);
    }

    Result run_root(int root) {
        Result result;
        result.root = root;
        result.witness = BitVec(n_);
        current_ = &result;

        const auto started = std::chrono::steady_clock::now();
        BitVec support(n_);
        BitVec forbidden(n_);
        BitVec syndrome = column_masks_[root];
        support.set(root);
        dfs(root, support, forbidden, syndrome, 1);
        result.elapsed_sec = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - started
        ).count();

        current_ = nullptr;
        return result;
    }

private:
    struct Bound {
        bool feasible = true;
        int lower = 0;
        std::vector<int> branch_variables;
    };

    int n_ = 0;
    int m_ = 0;
    int max_weight_ = 0;
    int max_column_degree_ = 0;
    const std::vector<std::vector<int>>& checks_;
    std::vector<BitVec> column_masks_;
    std::vector<BitVec> stabilizer_basis_;
    std::vector<unsigned char> has_pivot_;
    std::atomic<bool>& global_stop_;
    Result* current_ = nullptr;

    void build_stabilizer_basis(const std::vector<std::vector<int>>& stabilizers) {
        for (const auto& row : stabilizers) {
            BitVec vector(n_);
            for (int variable : row) {
                vector.set(variable);
            }
            while (!vector.zero()) {
                const int pivot = vector.highest();
                if (has_pivot_[pivot]) {
                    vector.xor_with(stabilizer_basis_[pivot]);
                } else {
                    stabilizer_basis_[pivot] = vector;
                    has_pivot_[pivot] = 1;
                    break;
                }
            }
        }
    }

    bool in_stabilizer_span(BitVec vector) const {
        while (!vector.zero()) {
            const int pivot = vector.highest();
            if (!has_pivot_[pivot]) {
                return false;
            }
            vector.xor_with(stabilizer_basis_[pivot]);
        }
        return true;
    }

    Bound analyze(
        int root,
        const BitVec& support,
        const BitVec& forbidden,
        const BitVec& syndrome,
        int remaining
    ) const {
        Bound bound;
        const int unsatisfied = syndrome.popcount();
        if (unsatisfied == 0) {
            return bound;
        }

        const int degree = std::max(1, max_column_degree_);
        bound.lower = (unsatisfied + degree - 1) / degree;

        std::vector<std::vector<int>> candidate_sets;
        candidate_sets.reserve(unsatisfied);
        for (int word_index = 0; word_index < static_cast<int>(syndrome.words.size()); ++word_index) {
            Word active = syndrome.words[word_index];
            while (active != 0) {
                const int bit = __builtin_ctzll(active);
                active &= active - 1;
                const int check = 64 * word_index + bit;
                if (check >= m_) {
                    continue;
                }

                std::vector<int> available;
                for (int variable : checks_[check]) {
                    if (variable > root && !support.test(variable) && !forbidden.test(variable)) {
                        available.push_back(variable);
                    }
                }
                if (available.empty()) {
                    bound.feasible = false;
                    return bound;
                }
                if (
                    bound.branch_variables.empty() ||
                    available.size() < bound.branch_variables.size()
                ) {
                    bound.branch_variables = available;
                }
                candidate_sets.push_back(std::move(available));
            }
        }

        std::sort(
            candidate_sets.begin(),
            candidate_sets.end(),
            [](const auto& left, const auto& right) {
                return left.size() < right.size();
            }
        );
        BitVec used(n_);
        int packing = 0;
        for (const auto& set : candidate_sets) {
            bool disjoint = true;
            for (int variable : set) {
                if (used.test(variable)) {
                    disjoint = false;
                    break;
                }
            }
            if (disjoint) {
                ++packing;
                for (int variable : set) {
                    used.set(variable);
                }
            }
        }
        bound.lower = std::max(bound.lower, packing);
        const bool exact_packing_eligible =
            exact_packing_component_limit > 0 &&
            bound.lower <= remaining &&
            remaining >= 0 &&
            !candidate_sets.empty() &&
            candidate_sets.size() >
                static_cast<std::size_t>(remaining);
        const exact_packing_bound::StrengthenResult strengthened =
            exact_packing_eligible
            ? exact_packing_bound::strengthen_with_details(
                candidate_sets,
                static_cast<std::size_t>(n_),
                bound.lower,
                remaining,
                exact_packing_component_limit
            )
            : exact_packing_bound::StrengthenResult{bound.lower, 0};
        if (strengthened.exact_components > 0) {
            ++current_->stats.exact_packing_attempts;
        }
        if (strengthened.lower > bound.lower) {
            ++current_->stats.exact_packing_prunes;
            bound.lower = strengthened.lower;
        }

        std::sort(
            bound.branch_variables.begin(),
            bound.branch_variables.end(),
            [&](int left, int right) {
                int left_score = 0;
                int right_score = 0;
                for (std::size_t i = 0; i < syndrome.words.size(); ++i) {
                    left_score += __builtin_popcountll(
                        column_masks_[left].words[i] & syndrome.words[i]
                    );
                    right_score += __builtin_popcountll(
                        column_masks_[right].words[i] & syndrome.words[i]
                    );
                }
                return left_score != right_score ? left_score > right_score : left < right;
            }
        );
        return bound;
    }

    void dfs(
        int root,
        BitVec support,
        BitVec forbidden,
        BitVec syndrome,
        int weight
    ) {
        if (global_stop_.load(std::memory_order_relaxed)) {
            return;
        }
        ++current_->stats.states;

        if (syndrome.zero()) {
            ++current_->stats.kernel_circuits;
            if (!in_stabilizer_span(support)) {
                current_->found = true;
                current_->witness = support;
                current_->witness_weight = weight;
                global_stop_.store(true, std::memory_order_relaxed);
            } else {
                ++current_->stats.stabilizer_circuits;
            }
            return;
        }

        if (weight >= max_weight_) {
            ++current_->stats.weight_prunes;
            return;
        }

        const Bound bound = analyze(
            root,
            support,
            forbidden,
            syndrome,
            max_weight_ - weight
        );
        if (!bound.feasible) {
            ++current_->stats.infeasible_prunes;
            return;
        }
        if (weight + bound.lower > max_weight_) {
            ++current_->stats.lower_prunes;
            return;
        }

        BitVec local_forbidden = forbidden;
        for (int variable : bound.branch_variables) {
            if (global_stop_.load(std::memory_order_relaxed)) {
                return;
            }
            ++current_->stats.branches;
            BitVec child_support = support;
            child_support.set(variable);
            BitVec child_syndrome = syndrome;
            child_syndrome.xor_with(column_masks_[variable]);
            dfs(root, child_support, local_forbidden, child_syndrome, weight + 1);
            local_forbidden.set(variable);
        }
    }
};

Options parse_options(int argc, char** argv) {
    Options options;
    auto value = [&](int& index) -> std::string {
        if (++index >= argc) {
            throw std::runtime_error("missing option value");
        }
        return argv[index];
    };

    for (int index = 1; index < argc; ++index) {
        const std::string argument = argv[index];
        if (argument == "--input") {
            options.input = value(index);
        } else if (argument == "--output") {
            options.output = value(index);
        } else if (argument == "--mode") {
            options.mode = value(index);
        } else if (argument == "--side") {
            options.side = value(index);
        } else if (argument == "--max-weight") {
            options.max_weight = std::stoi(value(index));
        } else if (argument == "--threads") {
            options.threads = std::stoi(value(index));
        } else if (argument == "--root-start") {
            options.root_start = std::stoi(value(index));
        } else if (argument == "--root-end") {
            options.root_end = std::stoi(value(index));
        } else if (argument == "--no-qc-reduce") {
            options.qc_reduce = false;
        } else if (argument == "--no-stop") {
            options.stop_on_witness = false;
        } else if (argument == "--quiet") {
            options.quiet = true;
        } else if (argument == "--help") {
            std::cout
                << "Usage: cpm_distance --input FILE --mode css|classical "
                << "--side X|Z --max-weight W [--threads T] "
                << "[--root-start A --root-end B] [--no-qc-reduce] "
                << "[--no-stop] [--quiet] [--output FILE]\n";
            std::exit(0);
        } else {
            throw std::runtime_error("unknown option: " + argument);
        }
    }

    if (options.input.empty() || options.max_weight < 1) {
        throw std::runtime_error("--input and --max-weight are required");
    }
    if (options.mode != "css" && options.mode != "classical") {
        throw std::runtime_error("--mode must be css or classical");
    }
    if (options.side != "X" && options.side != "Z") {
        throw std::runtime_error("--side must be X or Z");
    }
    options.threads = std::max(1, options.threads);
    return options;
}

std::vector<int> support_list(const BitVec& support, int n) {
    std::vector<int> result;
    for (int index = 0; index < n; ++index) {
        if (support.test(index)) {
            result.push_back(index);
        }
    }
    return result;
}

void print_array(std::ostream& stream, const std::vector<int>& values) {
    stream << '[';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i != 0) {
            stream << ',';
        }
        stream << values[i];
    }
    stream << ']';
}

}  // namespace
