#ifndef SRC_UTILS_CUBIC_HERMITE_H_
#define SRC_UTILS_CUBIC_HERMITE_H_

namespace histogram_interpolation {


// Slopes and the returned derivative are in the units of the physical x axis.
inline double evaluate_cubic_hermite(double t, double width, double left_value, double right_value,
                                    double left_slope, double right_slope, double& derivative) {
    // Avoid cancellation in the polynomial at the knots.
    if (t == 0.0) {
        derivative = left_slope;
        return left_value;
    }
    if (t == 1.0) {
        derivative = right_slope;
        return right_value;
    }

    const double difference = right_value - left_value;
    const double linear = width * left_slope;
    const double quadratic = 3.0 * difference - width * (2.0 * left_slope + right_slope);
    const double cubic = -2.0 * difference + width * (left_slope + right_slope);
    derivative = (linear + t * (2.0 * quadratic + t * 3.0 * cubic)) / width;
    return left_value + t * (linear + t * (quadratic + t * cubic));
}

} // namespace histogram_interpolation

#endif
