// Enumerate intersections of two order-12 Hadamard row sets, identifying antipodes.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace {
constexpr int width = 12;
constexpr int types = 1 << (width-1);
using Basis = std::array<int, width>;
using Histogram = std::array<std::int64_t, width+1>;
using Neighbors = std::bitset<200>;

int canonical(int signs) {
    return (signs & types) ? (signs ^ (2*types-1)) : signs;
}

bool orthogonal(int left, int right) {
    return std::popcount(static_cast<unsigned int>(left ^ right)) == width/2;
}

std::int64_t cliques(Neighbors available, int needed, const std::vector<Neighbors>& later) {
    if (needed == 1) return available.count();
    std::int64_t count = 0;
    for (std::size_t i = 0; i < later.size(); ++i) {
        if (!available.test(i)) continue;
        available.reset(i);
        if (available.count() < static_cast<std::size_t>(needed-1)) break;
        count += cliques(available & later[i], needed-1, later);
    }
    return count;
}

std::int64_t bases_through_pair() {
    // Fix the all-positive row and the row with six leading minus signs.
    std::vector<int> compatible;
    for (int x = 0; x < types; ++x) {
        if (orthogonal(x, 0) && orthogonal(x, 63)) compatible.push_back(x);
    }
    Neighbors all;
    if (compatible.size() != all.size()) throw std::logic_error("unexpected candidate count");
    std::vector<Neighbors> later(compatible.size());
    for (std::size_t i = 0; i < compatible.size(); ++i) {
        for (std::size_t j = i+1; j < compatible.size(); ++j) {
            if (orthogonal(compatible[i], compatible[j])) later[i].set(j);
        }
    }
    all.set();
    return cliques(all, width-2, later);
}

Basis paley_basis() {
    // Dephased Paley H12 has an all-positive border and core chi(i-j)-I over F11.
    std::array<bool, 11> nonzero_square{};
    for (int i = 1; i < 11; ++i) nonzero_square[i*i % 11] = true;
    Basis basis{};
    for (int i = 1; i < width; ++i) {
        for (int j = 1; j < width; ++j) {
            if (!nonzero_square[(i-j+11) % 11]) basis[i] |= 1 << j;
        }
        basis[i] = canonical(basis[i]);
        for (int j = 0; j < i; ++j) {
            if (!orthogonal(basis[i], basis[j])) throw std::logic_error("invalid Paley basis");
        }
    }
    std::sort(basis.begin(), basis.end());
    return basis;
}

struct BasisHash {
    std::size_t operator()(const Basis& basis) const {
        std::size_t value = 0;
        for (int x : basis) value = (value*1000003) ^ static_cast<std::size_t>(x);
        return value;
    }
};

std::vector<Basis> containing_zero(const Basis& seed) {
    // In a translate containing zero, some row of the original basis maps to zero.
    std::unordered_set<Basis, BasisHash> visited;
    std::vector<Basis> work;
    auto add = [&](Basis basis) {
        std::sort(basis.begin(), basis.end());
        if (visited.insert(basis).second) work.push_back(basis);
    };
    for (int anchor : seed) {
        Basis shifted = seed;
        for (int& x : shifted) x ^= anchor;
        add(shifted);
    }
    std::array<std::array<int, types>, width-1> swap{};
    for (int i = 0; i < width-1; ++i) {
        for (int x = 0; x < types; ++x) {
            const bool different = ((x >> i) ^ (x >> (i+1))) & 1;
            swap[i][x] = canonical(different ? x ^ (3 << i) : x);
        }
    }
    for (std::size_t step = 0; step < work.size(); ++step) {
        const Basis current = work[step];
        for (const auto& perm : swap) {
            Basis next = current;
            for (int& x : next) x = perm[x];
            add(next);
        }
    }
    return work;
}

Histogram overlap_counts(const Basis& seed, const std::vector<Basis>& anchored) {
    Histogram counts{};
    for (const Basis& basis : anchored) {
        std::array<unsigned char, types> intersection{};
        for (int x : seed) {
            for (int y : basis) ++intersection[x ^ y];
        }
        for (auto number : intersection) ++counts[number];
    }
    for (auto& count : counts) {
        if (count % width) throw std::logic_error("inconsistent translation multiplicity");
        count /= width;
    }
    return counts;
}
} // namespace

int main() {
    const Basis seed = paley_basis();
    const auto anchored = containing_zero(seed);
    const auto counts = overlap_counts(seed, anchored);
    const auto total = std::accumulate(counts.begin(), counts.end(), std::int64_t{0});
    const auto pair_extensions = bases_through_pair();
    int second_choices = 0;
    for (int x = 0; x < types; ++x) second_choices += orthogonal(x, 0);
    if (total * width * (width-1) != types * second_choices * pair_extensions ||
        total * width != static_cast<std::int64_t>(anchored.size()) * types || counts[width] != 1)
        throw std::logic_error("the orbit missed bases or miscounted intersections");
    std::cout << "{\n  \"types\": " << types << ",\n  \"second_choices\": " << second_choices
        << ",\n  \"pair_extensions\": " << pair_extensions << ",\n  \"anchored_bases\": "
        << anchored.size() << ",\n  \"total_bases\": " << total << ",\n  \"overlaps\": [";
    for (int j = 0; j <= width; ++j) std::cout << (j ? ", " : "") << counts[j];
    std::cout << "]\n}\n";
}
