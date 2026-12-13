#ifndef SRC_UTILS_HISTOGRAM_MATH_H_
#define SRC_UTILS_HISTOGRAM_MATH_H_

#include <cmath>

namespace histogram_interpolation {

// Bin widths and bin counts are positive.
inline unsigned int clamped_bin(double value, double min, double bin_width, unsigned int bins) {
    const double bin = std::floor((value - min) / bin_width);
    if (bin <= 0.0) {
        return 0;
    }
    return bin < bins ? static_cast<unsigned int>(bin) : bins - 1;
}

inline int wrap_index(int index, int bins) {
    const int remainder = index % bins;
    return remainder < 0 ? remainder + bins : remainder;
}

} // namespace histogram_interpolation

#endif
