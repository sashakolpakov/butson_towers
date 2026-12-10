// Match a representative of the unique order-12 real Hadamard class.
// Build with c++ -std=c++20 -O3. Infinity is represented by the modulus.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
constexpr int order = 12;
using Bits = std::uint64_t;
using Masks = std::array<Bits, order>;

int character(int x, int p) {
    x = (x % p + p) % p;
    if (x == 0) return 0;
    for (int y = 1; y < p; ++y) {
        if (y*y % p == x) return 1;
    }
    return -1;
}

class Matcher {
    int p;
    std::array<std::array<int, order>, order> target{};
    std::array<std::array<int, order>, order+1> demand{};
    std::array<std::array<Bits, 2>, 64> signs{};
    std::array<int, order> rows{}, columns{};
    std::array<Bits, order+1> nodes{};

    bool extend(int depth, Bits used_rows, const Masks& available) {
        ++nodes[depth];
        if (depth == order) {
            // Full target columns have distinct signatures. Their buckets are disjoint.
            for (int j = 0; j < order; ++j) columns[j] = std::countr_zero(available[j]);
            return true;
        }
        const bool fixed = depth == 1 || depth == 2;
        const int first = fixed ? depth-1 : 0;
        const int end = fixed ? first+1 : p;
        for (int row = first; row < end; ++row) {
            if (used_rows & (Bits{1} << row)) continue;
            rows[depth] = row;
            for (int flip = 0; flip < 2; ++flip) {
                Masks next{};
                bool enough_columns = true;
                for (int j = 0; j < order; ++j) {
                    const int negative = flip ^ (target[depth][j] < 0);
                    next[j] = available[j] & signs[row][negative];
                    if (demand[depth+1][j] > std::popcount(next[j])) {
                        enough_columns = false;
                        break;
                    }
                }
                if (enough_columns && extend(depth+1, used_rows | (Bits{1} << row), next)) return true;
            }
        }
        return false;
    }

public:
    explicit Matcher(int size, std::istream* field_table = nullptr) : p(size) {
        if (p < 23 || p > 61) throw std::invalid_argument("expected a field size between 23 and 61");
        if (!field_table) {
            for (int i = 2; i*i <= p; ++i) {
                if (p % i == 0) throw std::invalid_argument("expected a prime modulus");
            }
        }
        // Paley's order-12 matrix, dephased in its first row and column.
        for (int i = 0; i < order; ++i) {
            for (int j = 0; j < order; ++j) {
                target[i][j] = (i == 0 || j == 0) ? 1 : (i == j ? -1 : character(i-j, 11));
            }
        }
        // Record the multiplicity of each prefix at its first column.
        for (int depth = 1; depth <= order; ++depth) {
            std::array<int, 1 << order> first_column;
            first_column.fill(-1);
            for (int j = 0; j < order; ++j) {
                int prefix = 0;
                for (int i = 0; i < depth; ++i) prefix = 2*prefix + (target[i][j] < 0);
                if (first_column[prefix] == -1) first_column[prefix] = j;
                ++demand[depth][first_column[prefix]];
            }
        }
        // A zero is in neither sign mask. Selected rows cannot be selected columns.
        for (int row = 0; row < p; ++row) {
            for (int x = 0; x < p; ++x) {
                int sign;
                if (field_table) {
                    if (!(*field_table >> sign) || sign < -1 || sign > 1 || (sign == 0) != (x == row))
                        throw std::invalid_argument("invalid field character table");
                } else {
                    sign = character(row-x, p);
                }
                if (sign) signs[row][sign < 0] |= Bits{1} << x;
            }
        }
    }

    void run() {
        Masks initial;
        initial.fill((Bits{1} << p)-1);
        rows[0] = p;
        const bool found = extend(1, 0, initial);
        std::cout << p << (found ? " found" : " empty") << " nodes";
        for (auto count : nodes) std::cout << ' ' << count;
        if (found) {
            std::cout << " rows";
            for (int x : rows) std::cout << ' ' << x;
            std::cout << " cols";
            for (int x : columns) std::cout << ' ' << x;
        }
        std::cout << '\n';
    }
};
}

int main(int argc, char** argv) {
    try {
        if (argc == 1) {
            for (int p : {23, 29, 31, 37, 41, 43, 47}) Matcher(p).run();
        } else if (argc == 3 && std::string(argv[1]) == "--sign-table") {
            // Row-major chi(x-y) in polynomial-basis coordinates; 0 and 1 label the additive and multiplicative identities.
            Matcher(std::stoi(argv[2]), &std::cin).run();
        } else {
            for (int i = 1; i < argc; ++i) Matcher(std::stoi(argv[i])).run();
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
