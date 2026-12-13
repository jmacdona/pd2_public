#include <array>
#include <cmath>

#include "catch_amalgamated.hpp"
#include "pose_utils/qcprot.h"

namespace {

using Catch::Matchers::WithinAbs;

using qcp_coordinates = std::array<std::array<double, 4>, 3>;

constexpr qcp_coordinates tetrahedron{{
    {{-1.0, 2.0, 0.0, -1.0}},
    {{-2.0, 1.0, -1.0, 2.0}},
    {{-3.0, 0.0, 3.0, 0.0}},
}};

double align(qcp_coordinates reference, qcp_coordinates moving, std::array<double, 9>& rotation) {
    double* reference_rows[] = {reference[0].data(), reference[1].data(), reference[2].data()};
    double* moving_rows[] = {moving[0].data(), moving[1].data(), moving[2].data()};
    return PRODART::POSE_UTILS::CalcRMSDRotationalMatrix(
        reference_rows, moving_rows, reference[0].size(), rotation.data(), nullptr);
}

}  // namespace

TEST_CASE("QCP inner product writes exactly one 3 by 3 covariance matrix", "[qcp][scientific]") {
    double reference_x[] = {1.0, -1.0};
    double reference_y[] = {2.0, -2.0};
    double reference_z[] = {3.0, -3.0};
    double moving_x[] = {4.0, -4.0};
    double moving_y[] = {-5.0, 5.0};
    double moving_z[] = {6.0, -6.0};
    double* reference[] = {reference_x, reference_y, reference_z};
    double* moving[] = {moving_x, moving_y, moving_z};
    constexpr std::array<double, 9> outer_product{{4, -5, 6, 8, -10, 12, 12, -15, 18}};
    constexpr double weights[] = {0.5, 1.0};
    constexpr double guard = 123.0;

    for (const double* weight : {static_cast<const double*>(nullptr), weights}) {
        CAPTURE(weight != nullptr);
        std::array<double, 11> covariance;
        covariance.fill(guard);
        const double score = PRODART::POSE_UTILS::InnerProduct(covariance.data() + 1, reference,
                                                                moving, 2, weight);
        const double mass = weight ? weights[0] + weights[1] : 2.0;
        CHECK(covariance.front() == guard);
        CHECK(covariance.back() == guard);
        for (std::size_t i = 0; i < outer_product.size(); ++i) {
            CAPTURE(i);
            CHECK(covariance[i + 1] == mass * outer_product[i]);
        }
        CHECK(score == mass * (14.0 + 77.0) / 2.0);
    }
}

TEST_CASE("QCP recovers the inverse of a rigid rotation and translation", "[qcp][scientific]") {
    qcp_coordinates moving = tetrahedron;
    for (std::size_t i = 0; i < moving[0].size(); ++i) {
        moving[0][i] = -tetrahedron[1][i] + 8.0;
        moving[1][i] = tetrahedron[0][i] - 3.0;
        moving[2][i] = tetrahedron[2][i] + 5.0;
    }

    std::array<double, 9> rotation{};
    CHECK_THAT(align(tetrahedron, moving, rotation), WithinAbs(0.0, 1e-6));
    constexpr std::array<double, 9> inverse{{0, 1, 0, -1, 0, 0, 0, 0, 1}};
    for (std::size_t i = 0; i < rotation.size(); ++i) {
        CAPTURE(i);
        CHECK_THAT(rotation[i], WithinAbs(inverse[i], 1e-8));
    }
}

TEST_CASE("QCP leaves the expected RMSD when the trace is scaled", "[qcp][scientific]") {
    qcp_coordinates moving = tetrahedron;
    for (auto& axis : moving) {
        for (double& coord : axis) {
            coord *= 1.25;
        }
    }

    std::array<double, 9> rotation{};
    // The centred reference has a mean squared radius of 8.5.
    CHECK_THAT(align(tetrahedron, moving, rotation), WithinAbs(0.25 * std::sqrt(8.5), 1e-8));
}
