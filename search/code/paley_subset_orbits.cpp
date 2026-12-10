// Exhaustive search for a Hadamard submatrix of a small projective Paley table.
// Usage: c++ -O3 -std=c++17 paley_subset_orbits.cpp -o checker; ./checker 43 12
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Mask = std::uint64_t;
constexpr int max_points = 56;
constexpr int max_size = 12;
constexpr int chunks = (max_points + 7) / 8;
using Action = std::array<Mask, max_points>;

int q, h, n;
Mask binomial[max_points + 1][max_size + 1]{};
Mask rank_chunk[chunks][max_size + 1][256]{};
Action positive_rows{}, graph{};
std::array<int, max_points> inverse{};
int action_index[max_points][max_points][max_points]{};
std::vector<Action> actions;
std::array<int, max_size> selected_columns{};

int first(Mask bits) { return __builtin_ctzll(bits); }
int size(Mask bits) { return __builtin_popcountll(bits); }
Mask bit(int index) { return Mask{1} << index; }

// A set {s_1 < ... < s_k} has colexicographic rank sum_i binom(s_i, i).
// The byte lookups below avoid unpacking nine elements in every image.
void prepare_ranks() {
    for (int j = 0; j <= n; ++j) {
        binomial[j][0] = 1;
        for (int k = 1; k <= std::min(j, h); ++k)
            binomial[j][k] = binomial[j-1][k] + binomial[j-1][k-1];
    }
    for (int chunk = 0; chunk < chunks; ++chunk) {
        for (int byte = 0; byte < 256; ++byte) {
            for (int before = 0; before <= h-3; ++before) {
                int i = before;
                for (int b = 0; b < 8; ++b) {
                    if ((byte & (1 << b)) && ++i <= h-3)
                        rank_chunk[chunk][before][byte] += binomial[8*chunk+b][i];
                }
            }
        }
    }
}

Mask subset_rank(Mask bits) {
    Mask rank = 0;
    int before = 0;
    for (int j = 0; bits; ++j, bits >>= 8) {
        int byte = bits & 255;
        rank += rank_chunk[j][before][byte];
        before += size(byte);
    }
    return rank;
}

// Field labels are base-characteristic coefficient vectors in the power basis.
int characteristic, degree;
std::array<int, 4> modulus{};
int difference[max_points][max_points]{};
int product[max_points][max_points]{};

void prepare_field() {
    switch (q) {
    case 25: characteristic = 5; degree = 2; modulus = {2,0,1,0}; break;
    case 27: characteristic = 3; degree = 3; modulus = {1,2,0,1}; break;
    case 49: characteristic = 7; degree = 2; modulus = {1,0,1,0}; break;
    default: characteristic = q; degree = 1; modulus = {0,1,0,0};
    }
    std::array<std::array<int,3>, max_points> digits{};
    for (int x = 0; x < q; ++x) {
        int value = x;
        for (int i = 0; i < degree; ++i) {
            digits[x][i] = value % characteristic;
            value /= characteristic;
        }
    }
    for (int x = 0; x < q; ++x) for (int y = 0; y < q; ++y) {
        std::array<int,5> coefficients{};
        for (int i = 0; i < degree; ++i)
            for (int j = 0; j < degree; ++j)
                coefficients[i+j] += digits[x][i] * digits[y][j];
        for (int k = 2*degree-2; k >= degree; --k)
            for (int j = 0; j < degree; ++j)
                coefficients[k-degree+j] -= coefficients[k] * modulus[j];
        for (int i = degree-1; i >= 0; --i) {
            int d = (digits[x][i] - digits[y][i] + characteristic) % characteristic;
            int c = (coefficients[i] % characteristic + characteristic) % characteristic;
            difference[x][y] = difference[x][y] * characteristic + d;
            product[x][y] = product[x][y] * characteristic + c;
        }
    }
    for (int x = 1; x < q; ++x) {
        for (int i = 1; i < q; ++i) if (product[x][i] == 1) inverse[x] = i;
        if (!inverse[x]) throw std::logic_error("missing inverse");
    }
    for (int a = 0; a < q; ++a) for (int b = 0; b < q; ++b) for (int c = 0; c < q; ++c) {
        if (product[a][difference[b][c]] != difference[product[a][b]][product[a][c]])
            throw std::logic_error("field distributive law failed");
    }
}

// Finite points have coordinates (x,1); infinity, labelled q, has (-1,0).
int determinant(int x, int y) {
    if (x == y) return 0;
    if (x == q) return difference[0][1];
    if (y == q) return 1;
    return difference[x][y];
}

void prepare_projective_line() {
    prepare_field();
    std::array<bool, max_points> square{};
    for (int a = 1; a < q; ++a) square[product[a][a]] = true;
    if (std::count(square.begin(), square.end(), true) != (q-1)/2)
        throw std::logic_error("wrong number of squares");
    for (int c = 0; c < n; ++c)
        for (int r = 0; r < n; ++r)
            if (square[determinant(r,c)]) positive_rows[c] |= bit(r);

    // There is exactly one projectivity sending (a,b,c) to (infinity,0,1).
    // Store just the image outside these three anchors, shifted down by two.
    actions.reserve(n * (n-1) * (n-2));
    for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) for (int c = 0; c < n; ++c) {
        if (a == b || b == c || a == c) continue;
        action_index[a][b][c] = static_cast<int>(actions.size());
        Action image{};
        int scale = product[determinant(c,a)][inverse[determinant(c,b)]];
        Mask permutation = 0;
        for (int x = 0; x < n; ++x) {
            if (x == a) continue;
            int y = product[product[scale][determinant(x,b)]][inverse[determinant(x,a)]];
            if ((x == b) != (y == 0) || (x == c) != (y == 1) || (permutation & bit(y)))
                throw std::logic_error("invalid projectivity");
            permutation |= bit(y);
            if (y >= 2) image[x] = bit(y-2);
        }
        actions.push_back(image);
    }
}

int mark_orbit(Mask rows, Mask original_tail, std::vector<Mask>& seen) {
    std::array<int, max_size> r{};
    int next = 0;
    for (Mask t = rows; t; t &= t-1) r[next++] = first(t);
    int stabilizer = 0;
    for (int i = 0; i < h; ++i) for (int j = 0; j < h; ++j) for (int k = 0; k < h; ++k) {
        if (i == j || j == k || i == k) continue;
        const auto& action = actions[action_index[r[i]][r[j]][r[k]]];
        Mask tail = 0;
        for (int t = 0; t < h; ++t) tail |= action[r[t]];
        stabilizer += (tail == original_tail);
        Mask rank = subset_rank(tail);
        seen[rank / 64] |= bit(rank % 64);
    }
    return stabilizer;
}

bool clique(Mask candidates, int needed) {
    while (size(candidates) >= needed) {
        int c = first(candidates);
        candidates &= candidates-1;
        selected_columns[needed-1] = c;
        if (needed == 1 || clique(candidates & graph[c], needed-1)) return true;
    }
    return false;
}

bool has_columns(Mask rows) {
    Mask outside = (bit(n)-1) ^ rows;
    for (Mask t = outside; t; t &= t-1) {
        int c = first(t);
        graph[c] = 0;
        for (Mask u = outside; u; u &= u-1) {
            int d = first(u);
            if (2*size(rows & (positive_rows[c] ^ positive_rows[d])) == h) graph[c] |= bit(d);
        }
    }
    return clique(outside, h);
}

void enumerate() {
    prepare_ranks();
    prepare_projective_line();
    const char* size_label = degree == 1 ? "p=" : "q=";
    Mask anchored = binomial[q-2][h-3];
    std::vector<Mask> seen((anchored+63)/64);
    Mask orbits = 0, covered = 0, tail = bit(h-3)-1;
    for (Mask rank = 0; rank < anchored; ++rank) {
        if ((seen[rank/64] & bit(rank%64)) == 0) {
            Mask rows = (tail << 2) | bit(q) | 3;
            ++orbits;
            if (has_columns(rows)) {
                std::cout << "section at " << size_label << q << ", h=" << h << "\nrows";
                for (Mask t = rows; t; t &= t-1) std::cout << ' ' << first(t);
                std::cout << "\ncolumns";
                for (int i = 0; i < h; ++i) std::cout << ' ' << selected_columns[i];
                std::cout << '\n';
                return;
            }
            int stabilizer = mark_orbit(rows, tail, seen);
            if (!stabilizer || actions.size() % stabilizer) throw std::logic_error("bad stabilizer");
            covered += actions.size() / stabilizer;
        }
        // Next fixed-weight bit mask in increasing (colexicographic) order.
        Mask low = tail & -tail, rise = tail + low;
        tail = rise | ((tail ^ rise)/(4*low));
    }
    if (covered != binomial[n][h]) throw std::logic_error("incomplete orbit mass");
    std::cout << "no section at " << size_label << q << ", h=" << h << ", " << orbits << " orbits, "
              << anchored << " anchored sets, " << covered << " row sets\n";
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    q = std::atoi(argv[1]); h = std::atoi(argv[2]); n = q+1;
    if (q < 3 || q >= max_points || h < 4 || h > max_size || h%4 || 2*h > n) return 2;

    if (q != 25 && q != 27 && q != 49) {
        for (int d = 2; d*d <= q; ++d) if (q % d == 0) return 2;
    }
    enumerate();
}
