// Independent replay of the order-16 census using Walsh prefixes and opposite column pairs.
#include "paley_walsh_field_table.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using Bits = unsigned __int128;
int size(Bits s) {
    return std::popcount(static_cast<std::uint64_t>(s)) + std::popcount(static_cast<std::uint64_t>(s >> 64));
}
int least(Bits s) {
    auto low=static_cast<std::uint64_t>(s);
    return low ? std::countr_zero(low) : 64+std::countr_zero(static_cast<std::uint64_t>(s >> 64));
}
Bits bit(int x) { return Bits{1} << x; }

class WalshPrefixes {
    int p;
    Bits finite;
    std::array<Bits,128> plus{}, minus{};
    std::array<int,128> representative{};
    std::array<std::array<Bits,8>,9> compatible{};
    std::array<std::array<int,8>,9> demand{};
    std::array<int,8> row{}, left{};
    std::uint64_t frames=0, pairings=0, remaining_cases=0;

    // On opposite column pairs the inner product is twice the inner product
    // of the eight signs at the left endpoints.
    bool extend_eight(Bits pool, const std::array<unsigned,128>& words, int needed) const {
        if (needed==0) return true;
        while (size(pool)>=needed) {
            int x=least(pool);
            pool &= pool-1;
            Bits next=0;
            for (Bits other=pool;other;other &= other-1) {
                int y=least(other);
                if (std::popcount(words[x]^words[y])==4) next |= bit(y);
            }
            if (extend_eight(next,words,needed-1)) return true;
        }
        return false;
    }

    bool pair_columns(int col, Bits eligible) {
        if (size(eligible)<8) return false;
        if (col==8) {
            ++remaining_cases;
            std::array<unsigned,128> words{};
            for (Bits others=eligible;others;others &= others-1) {
                int x=least(others);
                for (int j=0;j<8;++j) if (plus[x] & bit(left[j])) words[x] |= 1U << j;
            }
            return extend_eight(eligible,words,8);
        }
        for (Bits choices=compatible[8][col];choices;) {
            int x=least(choices);
            choices &= choices-1;
            left[col]=x;
            for (Bits seconds=choices;seconds;seconds &= seconds-1) {
                int y=least(seconds);
                // Transposing the Paley table only introduces a common sign
                // off the diagonal, hence this XOR tests opposite signs.
                Bits opposite=(plus[x]^plus[y]) & ~bit(x) & ~bit(y);
                if (pair_columns(col+1,eligible & opposite)) return true;
            }
        }
        return false;
    }

    bool assign_row(int depth, Bits available) {
        if (depth==8) {
            ++frames;
            std::uint64_t choices=1;
            for (Bits bucket:compatible[8]) {
                int n=size(bucket);
                choices *= n*(n-1)/2;
            }
            pairings += choices;
            return pair_columns(0,available);
        }
        int begin=2, end=p;
        if (depth<3) { begin=depth-1; end=depth; }
        if (depth>=5) begin=row[4]+1;
        for (int r=begin;r<end;++r) {
            if (!(available & bit(r))) continue;
            if (depth==3 && r!=representative[r]) continue;
            row[depth]=r;
            // Re-signing a generator changes only the order of the eight
            // Walsh characters. For dependent rows both signs are necessary.
            int options=(depth==1 || depth==2 || depth==4) ? 1 : 2;
            for (int sign=0;sign<options;++sign) {
                bool enough=true;
                for (int col=0;col<8;++col) {
                    bool negative=(std::popcount(static_cast<unsigned>(depth & col))+sign) % 2;
                    Bits bucket=compatible[depth][col] & (negative ? minus[r] : plus[r]);
                    compatible[depth+1][col]=bucket;
                    if (size(bucket)<2*demand[depth+1][col]) { enough=false; break; }
                }
                if (enough && assign_row(depth+1,available & ~bit(r))) return true;
            }
        }
        return false;
    }

public:
    explicit WalshPrefixes(int order, bool read_table=false) : p(order) {
        if (p<31 || p>127) throw std::invalid_argument("expected a field size from 31 through 127");
        finite=bit(p)-1;
        if (read_table) {
            read_walsh_field_table(std::cin,p,plus,representative);
        } else {
            for (int d=2;d*d<=p;++d) if (p%d==0) throw std::invalid_argument("expected a prime");
            std::array<int,128> inverses{};
            Bits squares=0;
            for (int j=1;j<p;++j) squares |= bit(j*j % p);
            for (int i=0;i<p;++i) {
                for (int j=0;j<p;++j) {
                    if (squares & bit((i-j+p)%p)) plus[i] |= bit(j);
                    if (i*j%p==1) inverses[i]=j;
                }
            }
            for (int a=2;a<p;++a) {
                int v=(p+1-a)%p;
                representative[a]=std::min({a,inverses[a],v,inverses[v],(p+1-inverses[a])%p,(p+1-inverses[v])%p});
            }
        }
        for (int i=0;i<p;++i) minus[i]=finite & ~bit(i) & ~plus[i];
        for (int depth=1;depth<=8;++depth) {
            std::array<int,256> leaders{};
            leaders.fill(-1);
            for (int col=0;col<8;++col) {
                int key=0;
                for (int r=0;r<depth;++r) key=2*key+(std::popcount(static_cast<unsigned>(col&r)) % 2);
                if (leaders[key]<0) leaders[key]=col;
                ++demand[depth][leaders[key]];
            }
        }
        compatible[1].fill(finite);
        row[0]=p;
    }

    void run() {
        bool found=assign_row(1,finite);
        std::cout << p << (found ? " found " : " empty ") << frames << ' ' << pairings << ' ' << remaining_cases << std::endl;
    }
};
}

int main(int argc,char** argv) {
    try {
        if (argc==3 && std::string(argv[1])=="--field-table") {
            WalshPrefixes search(std::stoi(argv[2]),true);
            search.run();
            return 0;
        }
        if (argc>1) {
            for (int j=1;j<argc;++j) WalshPrefixes(std::stoi(argv[j])).run();
        } else {
            for (int p:{37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127}) WalshPrefixes(p).run();
        }
    } catch(const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
