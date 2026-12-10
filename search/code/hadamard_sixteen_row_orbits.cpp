// Count the signed column permutations preserving each projective row basis.
// Run from the repository root, or pass the path to McKay's representative file.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
constexpr int width = 16;
constexpr unsigned int full = 0xffff;
using Matrix = std::array<unsigned int, width>;
using Frame = std::array<int, 5>;

// Number each column by its four signs relative to the first row of the frame.
// If all signatures are different this numbers the columns from 0 to 15.
bool label_columns(const Matrix& rows, const Frame& frame, std::array<int, width>& labels) {
    unsigned int seen = 0;
    for (int col = 0; col < width; ++col) {
        int label = 0;
        for (int j = 1; j <= 4; ++j) {
            const unsigned int relative = rows[frame[j]] ^ rows[frame[0]];
            label |= ((relative >> col) & 1u) << (j-1);
        }
        if (seen & (1u << label)) return false;
        labels[col] = label;
        seen |= 1u << label;
    }
    return true;
}

Matrix relative_rows(const Matrix& rows, int anchor, const std::array<int, width>& labels) {
    Matrix result{};
    for (int r = 0; r < width; ++r) {
        const unsigned int difference = rows[r] ^ rows[anchor];
        for (int col = 0; col < width; ++col)
            result[r] |= ((difference >> col) & 1u) << labels[col];
    }
    return result;
}

std::array<bool, 1 << width> source_basis(const Matrix& rows) {
    // An anchor at row zero suffices for each of the five supplied matrices.
    std::array<int, width> labels{};
    for (int a = 1; a < width; ++a)
        for (int b = a+1; b < width; ++b)
            for (int c = b+1; c < width; ++c)
                for (int d = c+1; d < width; ++d) {
                    if (!label_columns(rows, {0,a,b,c,d}, labels)) continue;
                    std::array<bool, 1 << width> basis{};
                    for (auto row : relative_rows(rows, 0, labels)) {
                        basis[row] = true;
                        basis[row ^ full] = true;
                    }
                    return basis;
                }
    throw std::runtime_error("no separating frame anchored on the first row");
}

// Translating a four-bit label by offset toggles some of its bits.
// Each toggle swaps the two corresponding halves of the 16-bit truth table.
unsigned int translate_labels(unsigned int row, int offset) {
    if (offset & 1) row = ((row & 0x5555) << 1) | ((row >> 1) & 0x5555);
    if (offset & 2) row = ((row & 0x3333) << 2) | ((row >> 2) & 0x3333);
    if (offset & 4) row = ((row & 0x0f0f) << 4) | ((row >> 4) & 0x0f0f);
    if (offset & 8) row = ((row & 0x00ff) << 8) | (row >> 8);
    return row;
}

std::uint64_t stabilizer_order(const Matrix& rows) {
    for (int i = 0; i < width; ++i)
        for (int j = 0; j < i; ++j)
            if (std::popcount(rows[i] ^ rows[j]) != 8)
                throw std::runtime_error("representative is not Hadamard");
    const auto source = source_basis(rows);
    std::uint64_t count = 0;
    Frame image{};
    const auto visit = [&](auto&& self, int depth, unsigned int used) -> void {
        if (depth < 5) {
            for (int r = 0; r < width; ++r) {
                if (used & (1u << r)) continue;
                image[depth] = r;
                self(self, depth+1, used | (1u << r));
            }
            return;
        }
        std::array<int, width> labels{};
        if (!label_columns(rows, image, labels)) return;
        const Matrix image_rows = relative_rows(rows, image[0], labels);
        for (int offset = 0; offset < width; ++offset) {
            // The four relative signs determine the label translation. The
            // anchor's sign forces every column sign and has two choices.
            const bool preserves_basis = std::all_of(image_rows.begin(), image_rows.end(),
                [&](unsigned int row) { return source[translate_labels(row, offset)]; });
            if (preserves_basis) count += 2;
        }
    };
    visit(visit, 0, 0);
    return count;
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc > 2) throw std::runtime_error("usage: program [representatives.txt]");
        std::ifstream input(argc == 2 ? argv[1] : "search/data/mckay-hadamard-order16.txt");
        if (!input) throw std::runtime_error("cannot open representatives");
        std::uint64_t group = 1u << width;
        for (int j = 2; j <= width; ++j) group *= j;
        constexpr std::array<std::uint64_t, 5> expected{10321920, 294912, 49152, 86016, 86016};
        std::uint64_t total = 0;
        for (std::size_t i = 0; i < expected.size(); ++i) {
            Matrix rows{};
            for (auto& row : rows)
                if (!(input >> std::hex >> row) || row > full)
                    throw std::runtime_error("bad representative data");
            const auto order = stabilizer_order(rows);
            if (order != expected[i] || group % order)
                throw std::runtime_error("stabilizer check failed");
            const auto orbit = group / order;
            std::cout << "class " << i+1 << "  stabilizer " << order << "  bases " << orbit << '\n';
            total += orbit;
        }
        std::string trailing;
        if (input >> trailing) throw std::runtime_error("unexpected extra representative");
        std::cout << "total bases " << total << '\n';
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
