// Exhaust the Walsh half of each possible projective Paley section of order 16.
// Compile with a C++20 compiler supporting unsigned __int128 (Clang or GCC).
#include "paley_walsh_field_table.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Mask = unsigned __int128;
using Buckets = std::array<Mask, 8>;
Mask point(int index) { return Mask{1} << index; }
int count(Mask set) {
    return std::popcount(static_cast<std::uint64_t>(set))
         + std::popcount(static_cast<std::uint64_t>(set >> 64));
}
int first(Mask set) {
    auto low = static_cast<std::uint64_t>(set);
    return low ? std::countr_zero(low) : 64 + std::countr_zero(static_cast<std::uint64_t>(set >> 64));
}
bool has_pair(Mask set) { return (set & (set-1)) != 0; }

class Search {
    struct Mate { int row; Mask allowed; };
    int p;
    Mask finite{}, chosen_columns{};
    std::array<int,128> representative{};
    std::array<Mask,128> positive{}, adjacent{};
    std::array<int,16> rows{};
    std::array<std::vector<Mate>,3> mates{};
    std::uint64_t frames=0, pairings=0, clique_calls=0;
    int max_extra=0;

    bool clique(int depth, Mask eligible) {
        if (depth == 16) return true;
        while (count(eligible) >= 16-depth) {
            int row = first(eligible);
            eligible ^= point(row);
            rows[depth] = row;
            if (clique(depth+1, eligible & adjacent[row])) return true;
        }
        return false;
    }

    bool complete(Mask columns) {
        ++pairings;
        Mask eligible=0;
        for (Mask candidates=finite & ~columns; candidates; candidates &= candidates-1) {
            int row=first(candidates);
            Mask plus=positive[row] & columns;
            if (count(plus) != 8) continue;  // Orthogonality to the infinity row.
            bool orthogonal=true;
            for (int i=1; i<8; ++i) {
                if (count((positive[rows[i]] ^ plus) & columns) != 8) {
                    orthogonal=false;
                    break;
                }
            }
            if (orthogonal) eligible |= point(row);
        }
        max_extra=std::max(max_extra,count(eligible));
        if (count(eligible) < 8) return false;
        ++clique_calls;
        for (Mask rest=eligible; rest;) {
            int row=first(rest);
            rest ^= point(row);
            adjacent[row]=0;
            for (Mask others=rest; others; others &= others-1) {
                int other=first(others);
                if (count((positive[row] ^ positive[other]) & columns) == 8) adjacent[row] |= point(other);
            }
        }
        if (!clique(8,eligible)) return false;
        chosen_columns=columns;
        return true;
    }

    bool choose_pairs(int depth, const Buckets& buckets, Mask columns) {
        if (depth == 8) return complete(columns);
        for (Mask remaining=buckets[depth]; remaining;) {
            int x=first(remaining);
            remaining ^= point(x);
            for (Mask seconds=remaining; seconds; seconds &= seconds-1) {
                if (choose_pairs(depth+1,buckets,columns | point(x) | point(first(seconds)))) return true;
            }
        }
        return false;
    }

    bool choose_mates(int depth, const Buckets& buckets, Mask used) {
        if (depth == 3) {
            ++frames;
            return choose_pairs(0,buckets,0);
        }
        for (auto [row,compatible] : mates[depth]) {
            if (used & point(row)) continue;
            Buckets next{};
            bool feasible=true;
            for (int i=0; i<8; ++i) {
                next[i]=buckets[i] & compatible;
                if (!has_pair(next[i])) { feasible=false; break; }
            }
            if (feasible) {
                rows[5+depth]=row;
                if (choose_mates(depth+1,next,used | point(row))) return true;
            }
        }
        return false;
    }

    bool search_coset(int b, Mask plane_rows, Mask plane_domain) {
        rows[4]=b;
        Buckets buckets{};
        for (int j=0; j<8; ++j) {
            buckets[j]=plane_domain & ~point(b)
                & ((j&1) ? positive[0] : ~positive[0])
                & ((j&2) ? positive[1] : ~positive[1])
                & ((j&4) ? positive[b] : ~positive[b]);
            if (!has_pair(buckets[j])) return false;
        }
        std::sort(buckets.begin(),buckets.end(),[](Mask x,Mask y){return count(x)<count(y);});
        // The three mates restrict respectively to b times generator 1,
        // b times generator 2, and b times their product, each up to a sign.
        const std::array<Mask,3> generator={positive[0],positive[1],positive[0]^positive[1]};
        for (int k=0; k<3; ++k) {
            mates[k].clear();
            for (int row=b+1; row<p; ++row) {
                if (plane_rows & point(row)) continue;
                Mask parity=positive[row] ^ positive[b] ^ generator[k];
                for (Mask sign_class : {parity,~parity}) {
                    Mask allowed=sign_class & ~point(row);
                    if (std::all_of(buckets.begin(),buckets.end(),[&](Mask cell){return has_pair(cell & allowed);}))
                        mates[k].push_back({row,allowed});
                }
            }
        }
        return choose_mates(0,buckets,plane_rows | point(b));
    }

public:
    explicit Search(int order, bool read_table=false) : p(order) {
        if (p<31 || p>127) throw std::invalid_argument("expected a field size from 31 through 127");
        finite=point(p)-1;
        if (read_table) {
            read_walsh_field_table(std::cin,p,positive,representative);
        } else {
            for (int d=2;d*d<=p;++d) if (p%d==0) throw std::invalid_argument("expected a prime");
            std::array<int,128> inverse{};
            for (int x=0;x<p;++x) {
                for (int y=1;y<p;++y) {
                    positive[x] |= point((x+p-y*y%p)%p);
                    if (x*y%p==1) inverse[x]=y;
                }
            }
            for (int a=2;a<p;++a) {
                int v=(p+1-a)%p;
                representative[a]=std::min({a,inverse[a],v,inverse[v],(p+1-inverse[a])%p,(p+1-inverse[v])%p});
            }
        }
        rows[0]=p;
        rows[1]=0;
        rows[2]=1;
    }

    bool run() {
        for (int a=2;a<p;++a) {
            // Relabelling the marked plane allows its least cross-ratio representative.
            if (a!=representative[a]) continue;
            rows[3]=a;
            Mask plane_rows=point(0)|point(1)|point(a);
            Mask parity=positive[0]^positive[1]^positive[a];
            for (Mask sign_class : {parity,~parity}) {
                Mask domain=sign_class & finite & ~plane_rows;
                if (count(domain)<16) continue;
                for (int b=2;b<p;++b) {
                    if (!(plane_rows&point(b)) && search_coset(b,plane_rows,domain)) return true;
                }
            }
        }
        return false;
    }

    void report(bool found) const {
        std::cout << p << (found?" found ":" empty ") << frames << ' ' << pairings
                  << ' ' << max_extra << ' ' << clique_calls;
        if (found) {
            std::cout << " rows";
            for (int x:rows) std::cout << ' ' << x;
            std::cout << " columns";
            for (int x=0;x<p;++x) if (chosen_columns & point(x)) std::cout << ' ' << x;
        }
        std::cout << std::endl;
    }
};
}

int main(int argc,char** argv) {
    try {
        if (argc==3 && std::string(argv[1])=="--field-table") {
            Search search(std::stoi(argv[2]),true);
            search.report(search.run());
            return 0;
        }
        std::vector<int> primes={37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127};
        if (argc>1) {
            primes.clear();
            for (int i=1;i<argc;++i) primes.push_back(std::stoi(argv[i]));
        }
        for (int p:primes) {
            Search search(p);
            bool found=search.run();
            search.report(found);
        }
    } catch(const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
