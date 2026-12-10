// One input row per finite point: least anharmonic cross-ratio label,
// then the quadratic characters of its differences with all finite points.
#pragma once
#include <array>
#include <istream>
#include <stdexcept>

inline void read_walsh_field_table(
    std::istream& input, int size, std::array<unsigned __int128,128>& positive,
    std::array<int,128>& representative) {
    for (int x=0; x<size; ++x) {
        if (!(input >> representative[x]) || representative[x]<0 || representative[x]>x)
            throw std::invalid_argument("invalid cross-ratio representative");
        int squares=0;
        for (int y=0; y<size; ++y) {
            int sign;
            if (!(input >> sign) || sign < -1 || sign > 1 || (sign==0)!=(x==y))
                throw std::invalid_argument("invalid field character");
            if (sign==1) {
                positive[x] |= static_cast<unsigned __int128>(1) << y;
                ++squares;
            }
        }
        if (2*squares!=size-1) throw std::invalid_argument("wrong number of quadratic residues");
    }
}
