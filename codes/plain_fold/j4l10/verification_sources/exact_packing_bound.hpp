#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

// Exact packing helper for the sparse-syndrome lower bound.
//
// Each candidate set contains the still-available variables that can toggle
// one currently unsatisfied check.  A pairwise-disjoint subfamily requires at
// least one distinct future variable per member.  Thus the maximum packing is
// an admissible lower bound on the number of variables still required.
namespace exact_packing_bound {

using Mask = std::uint64_t;
using CandidateSets = std::vector<std::vector<int>>;

inline int bit_count(Mask value) {
    return __builtin_popcountll(value);
}

inline int first_bit(Mask value) {
    return __builtin_ctzll(value);
}

// Build the candidate-set intersection graph.  owner_masks[variable] records
// every earlier candidate set containing that variable.  Connecting a new set
// to every bit in that mask is essential: one variable shared by three sets
// must induce a triangle, not merely a star.
inline std::vector<Mask> conflict_masks(
    const CandidateSets& candidate_sets,
    std::size_t variable_count
) {
    const std::size_t set_count = candidate_sets.size();
    if (set_count > 63) {
        throw std::invalid_argument(
            "exact packing conflict graph supports at most 63 sets"
        );
    }

    std::vector<Mask> adjacency(set_count, 0);
    std::vector<Mask> owner_masks(variable_count, 0);
    for (std::size_t set_index = 0; set_index < set_count; ++set_index) {
        const Mask self = Mask{1} << set_index;
        for (int variable : candidate_sets[set_index]) {
            if (
                variable < 0 ||
                static_cast<std::size_t>(variable) >= variable_count
            ) {
                throw std::out_of_range(
                    "candidate variable outside exact-packing universe"
                );
            }

            // Strip self so a duplicate entry inside one candidate set does
            // not create a self-loop.
            Mask prior = owner_masks[static_cast<std::size_t>(variable)] &
                ~self;
            adjacency[set_index] |= prior;
            while (prior != 0) {
                const int other = first_bit(prior);
                prior &= prior - 1;
                adjacency[static_cast<std::size_t>(other)] |= self;
            }
            owner_masks[static_cast<std::size_t>(variable)] |= self;
        }
    }
    return adjacency;
}

inline std::vector<Mask> connected_components(
    const std::vector<Mask>& adjacency
) {
    const std::size_t vertex_count = adjacency.size();
    if (vertex_count > 63) {
        throw std::invalid_argument(
            "exact packing component decomposition supports at most 63 sets"
        );
    }

    const Mask all = vertex_count == 0
        ? Mask{0}
        : (Mask{1} << vertex_count) - 1;
    Mask unseen = all;
    std::vector<Mask> components;
    while (unseen != 0) {
        const Mask seed = unseen & (~unseen + 1);
        unseen &= ~seed;
        Mask component = 0;
        Mask frontier = seed;
        while (frontier != 0) {
            const int vertex = first_bit(frontier);
            const Mask vertex_bit = Mask{1} << vertex;
            frontier &= ~vertex_bit;
            component |= vertex_bit;

            const Mask discovered =
                adjacency[static_cast<std::size_t>(vertex)] & unseen;
            unseen &= ~discovered;
            frontier |= discovered;
        }
        components.push_back(component);
    }
    return components;
}

class ComponentMisSolver {
public:
    ComponentMisSolver(
        const std::vector<Mask>& adjacency,
        Mask component
    )
        : adjacency_(adjacency),
          best_(greedy_independent_set(component)) {}

    int solve(Mask component) {
        search(component, 0);
        return best_;
    }

private:
    const std::vector<Mask>& adjacency_;
    int best_ = 0;

    int induced_degree(int vertex, Mask remaining) const {
        return bit_count(
            adjacency_[static_cast<std::size_t>(vertex)] & remaining
        );
    }

    int choose_minimum_degree(Mask remaining) const {
        int chosen = -1;
        int chosen_degree = 0;
        Mask scan = remaining;
        while (scan != 0) {
            const int vertex = first_bit(scan);
            scan &= scan - 1;
            const int degree = induced_degree(vertex, remaining);
            if (
                chosen < 0 ||
                degree < chosen_degree ||
                (degree == chosen_degree && vertex < chosen)
            ) {
                chosen = vertex;
                chosen_degree = degree;
            }
        }
        return chosen;
    }

    int choose_maximum_degree(Mask remaining) const {
        int chosen = -1;
        int chosen_degree = -1;
        Mask scan = remaining;
        while (scan != 0) {
            const int vertex = first_bit(scan);
            scan &= scan - 1;
            const int degree = induced_degree(vertex, remaining);
            if (
                degree > chosen_degree ||
                (degree == chosen_degree && (chosen < 0 || vertex < chosen))
            ) {
                chosen = vertex;
                chosen_degree = degree;
            }
        }
        return chosen;
    }

    int greedy_independent_set(Mask remaining) const {
        int size = 0;
        while (remaining != 0) {
            const int vertex = choose_minimum_degree(remaining);
            const Mask closed_neighborhood =
                adjacency_[static_cast<std::size_t>(vertex)] |
                (Mask{1} << vertex);
            remaining &= ~closed_neighborhood;
            ++size;
        }
        return size;
    }

    void search(Mask remaining, int selected) {
        if (remaining == 0) {
            best_ = std::max(best_, selected);
            return;
        }

        // Even selecting every remaining vertex cannot improve the incumbent.
        if (selected + bit_count(remaining) <= best_) {
            return;
        }

        // A deterministic greedy completion supplies a valid incumbent, never
        // an upper bound.
        best_ = std::max(
            best_,
            selected + greedy_independent_set(remaining)
        );
        if (selected + bit_count(remaining) <= best_) {
            return;
        }

        const int vertex = choose_maximum_degree(remaining);
        const Mask vertex_bit = Mask{1} << vertex;
        const Mask closed_neighborhood =
            adjacency_[static_cast<std::size_t>(vertex)] | vertex_bit;

        // Deterministic include-first, then exclude.
        search(remaining & ~closed_neighborhood, selected + 1);
        search(remaining & ~vertex_bit, selected);
    }
};

inline int exact_maximum_packing_from_conflicts(
    const std::vector<Mask>& adjacency
) {
    int packing = 0;
    for (Mask component : connected_components(adjacency)) {
        ComponentMisSolver solver(adjacency, component);
        packing += solver.solve(component);
    }
    return packing;
}

inline int greedy_packing_from_conflicts(
    const std::vector<Mask>& adjacency,
    Mask component
) {
    int packing = 0;
    while (component != 0) {
        const int vertex = first_bit(component);
        const Mask selected = Mask{1} << vertex;
        component &= ~(
            adjacency[static_cast<std::size_t>(vertex)] | selected
        );
        ++packing;
    }
    return packing;
}

inline int exact_maximum_packing(
    const CandidateSets& candidate_sets,
    std::size_t variable_count
) {
    return exact_maximum_packing_from_conflicts(
        conflict_masks(candidate_sets, variable_count)
    );
}

class DisjointSet {
public:
    explicit DisjointSet(std::size_t size)
        : parent_(size),
          rank_(size, 0) {
        for (std::size_t index = 0; index < size; ++index) {
            parent_[index] = index;
        }
    }

    std::size_t find(std::size_t value) {
        std::size_t root = value;
        while (parent_[root] != root) {
            root = parent_[root];
        }
        while (parent_[value] != value) {
            const std::size_t next = parent_[value];
            parent_[value] = root;
            value = next;
        }
        return root;
    }

    void unite(std::size_t left, std::size_t right) {
        left = find(left);
        right = find(right);
        if (left == right) {
            return;
        }
        if (rank_[left] < rank_[right]) {
            std::swap(left, right);
        }
        parent_[right] = left;
        if (rank_[left] == rank_[right]) {
            ++rank_[left];
        }
    }

private:
    std::vector<std::size_t> parent_;
    std::vector<unsigned char> rank_;
};

// Partition an arbitrarily large candidate family into intersection-graph
// components without first representing the whole graph in one uint64 mask.
inline std::vector<std::vector<std::size_t>> candidate_components(
    const CandidateSets& candidate_sets,
    std::size_t variable_count
) {
    const std::size_t set_count = candidate_sets.size();
    DisjointSet disjoint_set(set_count);
    std::vector<std::size_t> first_owner(variable_count, set_count);

    for (std::size_t set_index = 0; set_index < set_count; ++set_index) {
        for (int variable : candidate_sets[set_index]) {
            if (
                variable < 0 ||
                static_cast<std::size_t>(variable) >= variable_count
            ) {
                throw std::out_of_range(
                    "candidate variable outside exact-packing universe"
                );
            }
            const std::size_t variable_index =
                static_cast<std::size_t>(variable);
            if (first_owner[variable_index] == set_count) {
                first_owner[variable_index] = set_index;
            } else {
                disjoint_set.unite(
                    set_index,
                    first_owner[variable_index]
                );
            }
        }
    }

    std::vector<std::size_t> component_slot(set_count, set_count);
    std::vector<std::vector<std::size_t>> components;
    for (std::size_t set_index = 0; set_index < set_count; ++set_index) {
        const std::size_t root = disjoint_set.find(set_index);
        if (component_slot[root] == set_count) {
            component_slot[root] = components.size();
            components.emplace_back();
        }
        components[component_slot[root]].push_back(set_index);
    }
    return components;
}

inline std::vector<Mask> component_conflict_masks(
    const CandidateSets& candidate_sets,
    const std::vector<std::size_t>& component,
    std::size_t variable_count
) {
    if (component.size() > 63) {
        throw std::invalid_argument(
            "exact packing component supports at most 63 sets"
        );
    }

    std::vector<Mask> adjacency(component.size(), 0);
    std::vector<Mask> owner_masks(variable_count, 0);
    for (
        std::size_t local_index = 0;
        local_index < component.size();
        ++local_index
    ) {
        const Mask self = Mask{1} << local_index;
        for (int variable : candidate_sets[component[local_index]]) {
            const std::size_t variable_index =
                static_cast<std::size_t>(variable);
            Mask prior = owner_masks[variable_index] & ~self;
            adjacency[local_index] |= prior;
            while (prior != 0) {
                const int other = first_bit(prior);
                prior &= prior - 1;
                adjacency[static_cast<std::size_t>(other)] |= self;
            }
            owner_masks[variable_index] |= self;
        }
    }
    return adjacency;
}

inline int greedy_component_packing(
    const CandidateSets& candidate_sets,
    const std::vector<std::size_t>& component,
    std::size_t variable_count
) {
    std::vector<std::size_t> ordered = component;
    std::stable_sort(
        ordered.begin(),
        ordered.end(),
        [&](std::size_t left, std::size_t right) {
            return candidate_sets[left].size() <
                candidate_sets[right].size();
        }
    );

    std::vector<unsigned char> used(variable_count, 0);
    int packing = 0;
    for (std::size_t set_index : ordered) {
        bool disjoint = true;
        for (int variable : candidate_sets[set_index]) {
            if (used[static_cast<std::size_t>(variable)] != 0) {
                disjoint = false;
                break;
            }
        }
        if (!disjoint) {
            continue;
        }
        ++packing;
        for (int variable : candidate_sets[set_index]) {
            used[static_cast<std::size_t>(variable)] = 1;
        }
    }
    return packing;
}

struct StrengthenResult {
    int lower = 0;
    std::size_t exact_components = 0;
};

// Strengthen only when the exact result proves a prune that old_lower did not
// already prove.  Returning remaining + 1 is sufficient for the caller's
// weight test and avoids changing non-pruning branch behavior.
//
// Each intersection-graph component at or below component_limit is solved
// exactly.  Larger components retain a greedy admissible contribution.  This
// makes the gate truly component-local and allows total families above 63 sets.
inline StrengthenResult strengthen_with_details(
    const CandidateSets& candidate_sets,
    std::size_t variable_count,
    int old_lower,
    int remaining,
    int component_limit
) {
    if (old_lower > remaining || remaining < 0) {
        return {old_lower, 0};
    }
    if (component_limit < 1) {
        return {old_lower, 0};
    }

    const std::size_t set_count = candidate_sets.size();
    const std::size_t exact_limit = std::min<std::size_t>(
        static_cast<std::size_t>(component_limit),
        63
    );
    if (set_count == 0) {
        return {old_lower, 0};
    }

    // No packing can exceed the number of candidate sets.
    if (set_count <= static_cast<std::size_t>(remaining)) {
        return {old_lower, 0};
    }

    // The common solver path has at most 63 residual checks.  Build its graph
    // once, then gate each connected component.  This retains the original
    // low-allocation fast path while applying the cutoff per component.
    if (set_count <= 63) {
        const std::vector<Mask> adjacency = conflict_masks(
            candidate_sets,
            variable_count
        );
        int packing = 0;
        std::size_t exact_components = 0;
        for (Mask component : connected_components(adjacency)) {
            if (
                bit_count(component) <=
                static_cast<int>(exact_limit)
            ) {
                ComponentMisSolver solver(adjacency, component);
                packing += solver.solve(component);
                ++exact_components;
            } else {
                packing += greedy_packing_from_conflicts(
                    adjacency,
                    component
                );
            }
            if (packing > remaining) {
                return {remaining + 1, exact_components};
            }
        }
        return {old_lower, exact_components};
    }

    // Families above the mask capacity use a sparse union-find partition.
    // Each resulting small component is remapped to its own local mask.
    const std::vector<std::vector<std::size_t>> components =
        candidate_components(
            candidate_sets,
            variable_count
        );
    int packing = 0;
    std::size_t exact_components = 0;
    for (const auto& component : components) {
        if (component.size() <= exact_limit) {
            packing += exact_maximum_packing_from_conflicts(
                component_conflict_masks(
                    candidate_sets,
                    component,
                    variable_count
                )
            );
            ++exact_components;
        } else {
            packing += greedy_component_packing(
                candidate_sets,
                component,
                variable_count
            );
        }
        if (packing > remaining) {
            return {remaining + 1, exact_components};
        }
    }
    return {old_lower, exact_components};
}

inline int strengthen(
    const CandidateSets& candidate_sets,
    std::size_t variable_count,
    int old_lower,
    int remaining,
    int component_limit
) {
    return strengthen_with_details(
        candidate_sets,
        variable_count,
        old_lower,
        remaining,
        component_limit
    ).lower;
}

}  // namespace exact_packing_bound
