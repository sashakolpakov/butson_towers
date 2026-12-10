// Count signed-coordinate isomorphisms between two partial real 16-column Hadamard matrices.
// Input per line: size, then the hexadecimal row masks of the source and target.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <vector>

namespace {
constexpr int width = 16;
constexpr unsigned all = (1U << width) - 1;
using Blocks = std::array<unsigned, width>;
using Count = std::uint64_t;
using Row = unsigned;

struct Layer {
    Blocks source{};
    Blocks sizes{};
    int count = 0;
};

class Matcher {
    // Row signs are free. Fix one distinguished source row, making it all positive by column flips.
    std::vector<Layer> layers;
    std::vector<unsigned> patterns;
    std::array<unsigned, width> target{};
    std::array<bool, all + 1> target_type{};
    Count twin_permutations = 1;
    int size;

    Count visit(int depth, unsigned used, const Blocks& buckets, bool one) {
        const Layer& layer = layers[depth];
        if (depth + 1 == static_cast<int>(layers.size())) {
            // Each remaining source row is constant on each bucket. Thus every
            // bijection between paired buckets has the same row-set image.
            for (unsigned pattern : patterns) {
                unsigned row = 0;
                for (unsigned s = pattern; s; s &= s - 1) row |= buckets[std::countr_zero(s)];
                if (!target_type[row]) return 0;
            }
            return twin_permutations;
        }
        Count count = 0;
        for (unsigned candidates = ((1U << size) - 1) ^ used; candidates; candidates &= candidates - 1) {
            int j = std::countr_zero(candidates);
            for (int flip = 0; flip < 2; ++flip) {
                unsigned row = target[j] ^ (flip ? all : 0);
                Blocks next{};
                int n = 0;
                bool compatible = true;
                for (int b = 0; b < layer.count; ++b) {
                    unsigned ones = buckets[b] & row;
                    if (static_cast<unsigned>(std::popcount(ones)) != layer.sizes[b]) {
                        compatible = false;
                        break;
                    }
                    if (ones) next[n++] = ones;
                    if (buckets[b] ^ ones) next[n++] = buckets[b] ^ ones;
                }
                if (compatible) count += visit(depth+1, used | (1U << j), next, one);
                if (one && count) return count;
            }
        }
        return count;
    }

public:
    explicit Matcher(const std::vector<Row>& rows) : size(static_cast<int>(rows.size())) {
        std::vector<unsigned> source;
        for (unsigned row : rows) source.push_back(row ^ rows[0]);
        Layer layer;
        layer.count = 1;
        layer.source[0] = all;
        while (true) {
            int best_count = layer.count;
            Layer best;
            unsigned chosen = 0;
            for (unsigned row : source) {
                Layer next;
                for (int b = 0; b < layer.count; ++b) {
                    unsigned ones = layer.source[b] & row;
                    unsigned zeros = layer.source[b] ^ ones;
                    if (ones) next.source[next.count++] = ones;
                    if (zeros) next.source[next.count++] = zeros;
                }
                if (next.count > best_count) {
                    best_count = next.count;
                    best = next;
                    chosen = row;
                }
            }
            if (best_count == layer.count) break;
            for (int b = 0; b < layer.count; ++b) layer.sizes[b] = std::popcount(layer.source[b] & chosen);
            layers.push_back(layer);
            layer = best;
        }
        for (int b = 0; b < layer.count; ++b) {
            int multiplicity = std::popcount(layer.source[b]);
            for (int k = 2; k <= multiplicity; ++k) twin_permutations *= k;
        }
        for (unsigned row : source) {
            unsigned pattern = 0;
            for (int b = 0; b < layer.count; ++b)
                if ((row & layer.source[b]) == layer.source[b]) pattern |= 1U << b;
            patterns.push_back(pattern);
        }
        layers.push_back(layer);
    }

    Count count(const std::vector<Row>& rows, bool one) {
        Blocks initial{};
        initial[0] = all;
        Count result = 0;
        for (int anchor = 0; anchor < size; ++anchor) {
            for (int i = 0; i < size; ++i) {
                target[i] = rows[anchor] ^ rows[i];
                target_type[target[i]] = target_type[target[i]^all] = true;
            }
            // The image of the anchor may have either sign in the signed-coordinate group.
            result += 2 * visit(0, 1U << anchor, initial, one);
            for (int i = 0; i < size; ++i) target_type[target[i]] = target_type[target[i]^all] = false;
            if (one && result) break;
        }
        return result;
    }
};
}

int main() {
    int size, one;
    while (std::cin >> std::dec >> size >> one) {
        if (size < 1 || size > width) return 2;
        std::vector<unsigned> source(size), target(size);
        for (auto& x : source) if (!(std::cin >> std::hex >> x) || x > all) return 2;
        for (auto& x : target) if (!(std::cin >> std::hex >> x) || x > all) return 2;
        std::cout << Matcher(source).count(target, one != 0) << '\n';
    }
}
