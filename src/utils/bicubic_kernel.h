// Bicubic coefficients and evaluation derived from James MacDonald's 2016 implementation.
#ifndef SRC_UTILS_BICUBIC_KERNEL_H_
#define SRC_UTILS_BICUBIC_KERNEL_H_

namespace histogram_interpolation {

// Corner order is lower-left, lower-right, upper-right, upper-left.
template <typename corners_, typename matrix_>
inline void set_bicubic_coefficients(const corners_& values, const corners_& slopes_x,
                                     const corners_& slopes_y, const corners_& slopes_xy,
                                     double width_x, double width_y, matrix_& coefficients) {
    static constexpr int inverse[16 * 16] =
        {1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0,
        -3, 0, 0, 3, 0, 0, 0, 0,-2, 0, 0,-1, 0, 0, 0, 0,
        2, 0, 0,-2, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0, 0,
        0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0,
        0, 0, 0, 0,-3, 0, 0, 3, 0, 0, 0, 0,-2, 0, 0,-1,
        0, 0, 0, 0, 2, 0, 0,-2, 0, 0, 0, 0, 1, 0, 0, 1,
        -3, 3, 0, 0,-2,-1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0,-3, 3, 0, 0,-2,-1, 0, 0,
        9,-9, 9,-9, 6, 3,-3,-6, 6,-6,-3, 3, 4, 2, 1, 2,
        -6, 6,-6, 6,-4,-2, 2, 4,-3, 3, 3,-3,-2,-1,-1,-2,
        2,-2, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 2,-2, 0, 0, 1, 1, 0, 0,
        -6, 6,-6, 6,-3,-3, 3, 3,-4, 4, 2,-2,-2,-2,-1,-1,
        4,-4, 4,-4, 2, 2,-2,-2, 2,-2,-2, 2, 1, 1, 1, 1};
    const double area = width_x * width_y;
    double scaled[16];
    for (int i = 0; i < 4; ++i) {
        scaled[i] = values[i];
        scaled[i + 4] = slopes_x[i] * width_x;
        scaled[i + 8] = slopes_y[i] * width_y;
        scaled[i + 12] = slopes_xy[i] * area;
    }
    for (int i = 0; i < 16; ++i) {
        double coefficient = 0.0;
        for (int k = 0; k < 16; ++k) coefficient += inverse[16 * i + k] * scaled[k];
        coefficients[i / 4][i % 4] = coefficient;
    }
}

template <typename matrix_>
inline double evaluate_bicubic(const matrix_& c, double t, double u, double width_x, double width_y,
                               double& derivative_x, double& derivative_y) {
    double value = 0.0;
    derivative_y = derivative_x = 0.0;
    for (int i = 3; i >= 0; --i) {
        value = t * value + ((c[i][3] * u + c[i][2]) * u + c[i][1]) * u + c[i][0];
        derivative_y = t * derivative_y + (3.0 * c[i][3] * u + 2.0 * c[i][2]) * u + c[i][1];
        derivative_x = u * derivative_x + (3.0 * c[3][i] * t + 2.0 * c[2][i]) * t + c[1][i];
    }
    derivative_x /= width_x;
    derivative_y /= width_y;
    return value;
}

// Read neighbouring heights through the histogram's own boundary policy.
template <typename sample_>
inline void sample_bicubic_grid(const sample_& sample, int i, int j, double bin_width_x, double bin_width_y,
                                double& value, double& slope_x, double& slope_y, double& slope_xy) {
    value = sample(i, j);
    const double right = sample(i + 1, j);
    const double left = sample(i - 1, j);
    const double top = sample(i, j + 1);
    const double bottom = sample(i, j - 1);
    const double top_right = sample(i + 1, j + 1);
    const double bottom_right = sample(i + 1, j - 1);
    const double top_left = sample(i - 1, j + 1);
    const double bottom_left = sample(i - 1, j - 1);
    const double dx = 2.0 * bin_width_x;
    const double dy = 2.0 * bin_width_y;
    slope_x = (right - left) / dx;
    slope_y = (top - bottom) / dy;
    slope_xy = (top_right - bottom_right - top_left + bottom_left) / (dx * dy);
}

} // namespace histogram_interpolation

#endif
