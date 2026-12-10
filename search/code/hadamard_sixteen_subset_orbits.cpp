// Enumerate signed-coordinate equivalence classes of row subsets of the five order-16 matrices.
// Requires nauty. Usage: hadamard_sixteen_subset_orbits mckay-hadamard-order16.txt > inventory.json
#include <nauty/nauty.h>
#include <nauty/naugroup.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {
constexpr int width = 16;
constexpr int all_rows = (1 << width) - 1;
using Matrix = std::array<int, width>;
using Generator = std::array<int, 2 * width>;
std::vector<Generator> generators;

void record_full_generator(int count, int* perm, int* orbits, int orbits_count, int fixed, int vertices) {
    groupautomproc(count, perm, orbits, orbits_count, fixed, vertices);
    Generator signed_images{};
    for (int i = 0; i < 2 * width; ++i) {
        int image = perm[2 * i];
        if (perm[2 * i + 1] != (image ^ 1) || (image < 2 * width) != (i < width))
            throw std::runtime_error("an automorphism failed to preserve the bipartition or an antipodal pair");
        int absolute = (image / 2) % width + 1;
        signed_images[i] = (image % 2) ? -absolute : absolute;
    }
    generators.push_back(signed_images);
}

struct Canonical {
    std::vector<setword> adjacency;
    std::uint64_t stabilizer;
};

Canonical canonical(const Matrix& rows, int mask, bool save_generators = false) {
    int selected = std::popcount(static_cast<unsigned>(mask));
    int n = 2 * (selected + width);
    int m = SETWORDSNEEDED(n);
    std::vector<graph> g(n * m), canonical_graph(n * m);
    std::vector<int> lab(n), partition(n, 1), orbits(n);
    std::iota(lab.begin(), lab.end(), 0);
    // The first colour is for signed rows and the second for signed coordinates.
    partition[2 * selected - 1] = partition.back() = 0;
    for (int i = 0; i < n; i += 2) ADDONEEDGE(g.data(), i, i + 1, m);
    int row_vertex = 0;
    for (int i = 0; i < width; ++i) {
        if (!(mask & (1 << i))) continue;
        for (int j = 0; j < width; ++j) {
            int entry = (rows[i] >> j) & 1;
            int column_vertex = 2 * (selected + j);
            ADDONEEDGE(g.data(), row_vertex, column_vertex + entry, m);
            ADDONEEDGE(g.data(), row_vertex + 1, column_vertex + (1 - entry), m);
        }
        row_vertex += 2;
    }
    DEFAULTOPTIONS_GRAPH(options);
    statsblk stats;
    options.defaultptn = FALSE;
    options.getcanon = TRUE;
    options.userautomproc = save_generators ? record_full_generator : groupautomproc;
    options.userlevelproc = grouplevelproc;
    densenauty(g.data(), lab.data(), partition.data(), orbits.data(), &options, &stats, m, n, canonical_graph.data());
    if (stats.errstatus) throw std::runtime_error("nauty failed");
    // Multiply the integer orbit indices of the stabilizer chain, avoiding floating-point group orders.
    const grouprec* group = groupptr(FALSE);
    std::uint64_t order = 1;
    for (int i = 0; i < group->depth; ++i) order *= group->levelinfo[i].orbitsize;
    return {canonical_graph, order};
}

int mark_subset_orbit(int mask, std::vector<bool>& seen) {
    std::vector<int> orbit{mask};
    seen[mask] = true;
    for (std::size_t i = 0; i < orbit.size(); ++i) {
        for (const auto& generator : generators) {
            int image = 0;
            for (unsigned points = orbit[i]; points; points &= points - 1)
                image |= 1 << (std::abs(generator[std::countr_zero(points)]) - 1);
            if (!seen[image]) {
                seen[image] = true;
                orbit.push_back(image);
            }
        }
    }
    return static_cast<int>(orbit.size());
}

struct PartialClass {
    int size;
    std::uint64_t stabilizer;
    std::array<int, 5> counts{};
    std::vector<std::array<int, 2>> representatives;
};

template<typename Range> void print_numbers(const Range& range) {
    std::cout << '[';
    bool first = true;
    for (auto value : range) {
        if (!first) std::cout << ',';
        std::cout << value;
        first = false;
    }
    std::cout << ']';
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1]);
    if (!input) return 2;
    nauty_check(WORDSIZE, SETWORDSNEEDED(64), 64, NAUTYVERSIONID);
    std::map<std::vector<setword>, std::size_t> classes;
    std::vector<PartialClass> partials;
    std::cout << "{\n  \"schema\":\"order-sixteen-subset-orbits-v1\",\n  \"full_generators\":[\n";
    for (int i = 0; i < 5; ++i) {
        Matrix rows{};
        for (int& row : rows) if (!(input >> std::hex >> row)) return 2;
        generators.clear();
        canonical(rows, all_rows, true);
        if (i) std::cout << ",\n";
        std::cout << "    [";
        for (std::size_t k = 0; k < generators.size(); ++k) {
            if (k) std::cout << ',';
            print_numbers(generators[k]);
        }
        std::cout << ']';
        std::vector<bool> seen(1 << width);
        for (int mask = 1; mask <= all_rows; ++mask) {
            if (seen[mask]) continue;
            int count = mark_subset_orbit(mask, seen);
            auto form = canonical(rows, mask);
            auto [entry, is_new] = classes.try_emplace(form.adjacency, partials.size());
            if (is_new) partials.push_back({std::popcount(static_cast<unsigned>(mask)), form.stabilizer, {}, {}});
            auto& partial = partials[entry->second];
            if (partial.stabilizer != form.stabilizer) throw std::runtime_error("inconsistent stabilizer");
            partial.counts[i] += count;
            partial.representatives.push_back({i, mask});
        }
    }
    std::cout << "\n  ],\n  \"classes\":[\n";
    for (std::size_t i = 0; i < partials.size(); ++i) {
        const auto& entry = partials[i];
        if (i) std::cout << ",\n";
        std::cout << "    {\"size\":" << entry.size << ",\"stabilizer\":" << entry.stabilizer << ",\"incidence\":";
        print_numbers(entry.counts);
        std::cout << ",\"representatives\":[";
        for (std::size_t k = 0; k < entry.representatives.size(); ++k) {
            if (k) std::cout << ',';
            print_numbers(entry.representatives[k]);
        }
        std::cout << "]}";
    }
    std::cout << "\n  ]\n}\n";
}
