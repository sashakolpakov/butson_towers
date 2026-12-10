// Discover affine witnesses on larger primes. Each output row is p, twelve rows, twelve columns.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int width = 12;
constexpr int patterns_count = 1 << (width-1);
using Points = std::array<int, width>;

bool prime(int n) {
    if (n < 2) return false;
    for (int d = 2; d*d <= n; ++d) if (n % d == 0) return false;
    return true;
}

std::vector<Points> templates() {
    // Each column records its signs in the eleven finite rows of the dephased Paley H12.
    // The omitted row is all positive. S[0] = 0 in every template.
    std::vector<Points> result;
    std::mt19937 random(457033);
    std::array<int, 11> row_order{};
    std::iota(row_order.begin(), row_order.end(), 0);
    std::array<bool, 11> square{};
    for (int x = 1; x < 11; ++x) square[x*x % 11] = true;
    for (int i = 0; i < 4096; ++i) {
        Points signature{};
        for (int col = 1; col < width; ++col) {
            for (int j = 0; j < width-1; ++j) {
                if (!square[(row_order[j] + 1 - col + 11) % 11]) signature[col] |= 1 << j;
            }
        }
        result.push_back(signature);
        std::shuffle(row_order.begin(), row_order.end(), random);
    }
    return result;
}

bool find_section(int p, const std::vector<Points>& targets, int attempts, Points& rows, Points& columns) {
    std::vector<unsigned char> residue(2*p);
    for (int x = 1; x < p; ++x) residue[x*x % p] = 1;
    std::copy_n(residue.begin(), p, residue.begin()+p);
    std::mt19937 random(577*p);
    for (int trial = 0; trial < attempts; ++trial) {
        if (!trial) {
            std::iota(rows.begin(), rows.end(), 0);
        } else {
            for (int i = 0; i < width; ++i) {
                int x;
                do { x = random() % p; } while (std::find(rows.begin(), rows.begin()+i, x) != rows.begin()+i);
                rows[i] = x;
            }
        }

        std::array<int, patterns_count> representative;
        representative.fill(-1);
        std::vector<int> available;
        for (int y = 0; y < p; ++y) {
            if (std::find(rows.begin(), rows.end(), y) != rows.end()) continue;
            const int leading = residue[p+rows[0]-y];
            int pattern = 0;
            for (int i = 1; i < width; ++i) {
                pattern |= (leading ^ residue[p+rows[i]-y]) << (i-1);
            }
            if (representative[pattern] == -1) {
                representative[pattern] = y;
                available.push_back(pattern);
            }
        }

        // Dephasing columns made row zero positive. Flipping the remaining eleven
        // rows translates every pattern by the same eleven-bit word.
        for (const Points& target : targets) {
            for (int translation : available) {
                int col = 1;
                while (col < width && representative[translation ^ target[col]] >= 0) ++col;
                if (col == width) {
                    for (int j = 0; j < width; ++j) columns[j] = representative[translation ^ target[j]];
                    return true;
                }
            }
        }
    }
    return false;
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: find_paley_twelve_interval FIRST LAST ROW_TRIALS\n";
        return 2;
    }
    const int first = std::stoi(argv[1]), last = std::stoi(argv[2]), attempts = std::stoi(argv[3]);
    if (first < 47 || first > last || last > 25999 || attempts < 1) return 2;
    const auto targets = templates();
    bool complete = true;
    for (int p = first; p <= last; ++p) {
        if (!prime(p)) continue;
        Points rows{}, columns{};
        if (!find_section(p, targets, attempts, rows, columns)) {
            std::cerr << "No witness found at " << p << " in " << attempts << " row trials\n";
            complete = false;
            continue;
        }
        std::cout << p;
        for (int x : rows) std::cout << ',' << x;
        for (int x : columns) std::cout << ',' << x;
        std::cout << '\n';
    }
    return complete ? 0 : 1;
}
