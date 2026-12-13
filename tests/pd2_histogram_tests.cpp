#include "catch_amalgamated.hpp"

#include <array>
#include <cmath>

#include "utils/cubic_hermite.h"
#include "utils/hist2d_interp.h"

TEST_CASE("Hermite interpolation preserves both values and derivatives exactly at the knots", "[scientific][histogram]") {
    using histogram_interpolation::evaluate_cubic_hermite;
    double derivative = 0.0;
    CHECK(evaluate_cubic_hermite(0, 2, 1e16, 1, 3, 1, derivative) == 1e16);
    CHECK(derivative == 3);
    CHECK(evaluate_cubic_hermite(1, 2, 1e16, 1, 3, 1, derivative) == 1);
    CHECK(derivative == 1);
}

TEST_CASE("Histogram bins clamp to the endpoints", "[unit][histogram]") {
    const hist_binner binner(4, -2.0, 2.0);
    CHECK(binner.get_bin(-100.0) == 0);
    CHECK(binner.get_bin(-2.0) == 0);
    CHECK(binner.get_bin(-1.0) == 1);
    CHECK(binner.get_bin(2.0) == 3);
    CHECK(binner.get_bin(100.0) == 3);
}

TEST_CASE("Rectangular bicubic caches cover each axis independently", "[scientific][histogram]") {
    for (const hist2d_interp::uint_array_type& bins : {hist2d_interp::uint_array_type{2, 5}, {5, 2}}) {
        CAPTURE(bins[0], bins[1]);
        hist2d_interp hist(bins, {0.0, 0.0}, {2.0, 5.0}, 1.0, 0.0, false, false);
        for (unsigned int i = 0; i < bins[0]; ++i) {
            for (unsigned int j = 0; j < bins[1]; ++j) {
                const double x = 2.0 * (i + 0.5) / bins[0];
                const double y = 5.0 * (j + 0.5) / bins[1];
                hist.set_count({i, j}, 2.0 * x + 3.0 * y + 1.0);
            }
        }
        hist.precal_bicubic_arr();
        constexpr double x = 1.8;
        constexpr double y = 4.7;
        double expected_dx, expected_dy;
        const auto boundary_cell = hist.make_interp_obj(hist.get_bicubic_indicies(x, y));
        const double expected = boundary_cell.get_interp_val(x, y, expected_dx, expected_dy);
        double dx, dy;
        CHECK(hist.get_interp_val_no_recalc(x, y, dx, dy) == expected);
        CHECK(dx == expected_dx);
        CHECK(dy == expected_dy);
    }
}

TEST_CASE("A nonperiodic singleton axis has zero slope", "[scientific][histogram]") {
    hist2d_interp hist({1, 3}, {0.0, 0.0}, {1.0, 3.0}, 1.0, 0.0, false, false);
    for (unsigned int j = 0; j < 3; ++j) {
        hist.set_count({0, j}, 2.0 * (j + 0.5));
    }
    hist.precal_bicubic_arr();
    for (double x : {0.1, 0.9}) {
        double dx, dy;
        CHECK_THAT(hist.get_interp_val_no_recalc(x, 2.2, dx, dy), Catch::Matchers::WithinAbs(4.4, 1e-12));
        CHECK_THAT(dx, Catch::Matchers::WithinAbs(0.0, 1e-12));
        CHECK_THAT(dy, Catch::Matchers::WithinAbs(2.0, 1e-12));
    }
}

TEST_CASE("The periodic phi psi grid shares values and both slopes at the angular seams", "[scientific][histogram]") {
    const double pi = std::acos(-1.0);
    const unsigned int bins = 20;
    hist2d_interp hist({bins, bins}, {-pi, -pi}, {pi, pi}, 1.0, 0.0, true, false);
    for (unsigned int i = 0; i < bins; ++i) {
        for (unsigned int j = 0; j < bins; ++j) {
            const double phi = -pi + 2 * pi * (i + 0.5) / bins;
            const double psi = -pi + 2 * pi * (j + 0.5) / bins;
            hist.set_count({i, j}, std::sin(phi) * std::cos(psi));
        }
    }
    hist.precal_bicubic_arr();
    for (bool phi_axis : {true, false}) {
        const auto evaluate = [&](double angle) {
            std::array<double, 3> result;
            result[0] = hist.get_interp_val_no_recalc(phi_axis ? angle : 0.7, phi_axis ? 0.7 : angle,
                                                     result[1], result[2]);
            return result;
        };
        const auto left = evaluate(-pi);
        const auto right = evaluate(pi);
        for (unsigned int i = 0; i < left.size(); ++i) {
            CHECK_THAT(left[i], Catch::Matchers::WithinAbs(right[i], 1e-12));
        }
    }
}
