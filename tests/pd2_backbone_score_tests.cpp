#include "catch_amalgamated.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>

#include "potentials/bb_potentials/bb_old_hbond.h"
#include "potentials/bb_potentials/bb_pp_bias_correction.h"
#include "test_environment.h"

namespace {

using namespace PRODART::POSE;
using namespace PRODART::POSE::META;
using namespace PRODART::POSE::POTENTIALS;
using PRODART::UTILS::vector3d;

pose_shared_ptr make_ca_trace(std::initializer_list<vector3d> points) {
    pd2_test::require_environment();
    const auto protein = new_pose();
    protein->add_new_chain('A');
    int residue_index = 0;
    for (const auto& point : points) {
        protein->append_residue(residue_type("ALA"), 'A');
        protein->add_new_atom(point, atom_type("CA"), residue_index++);
    }
    protein->index();
    return protein;
}

potentials_energies_map make_scores(const potential_interface& potential, double weight) {
    potentials_energies_map scores;
    for (const auto& term : potential.provides()) {
        scores.emplace(term, potentials_store(weight, 0.0));
    }
    return scores;
}

}

TEST_CASE("Backbone phi psi Cartesian derivatives use the energy weight", "[scientific][backbone]") {
    const auto protein = make_ca_trace({{1.4, 0.4, -0.3}, {4.3, 1.9, 0.8}, {7.5, 0.8, 0.9}});
    protein->add_new_atom({2.4, 1.3, -0.6}, atom_type("C"), 0);
    protein->add_new_atom({3.1, 1.2, 0.5}, atom_type("N"), 1);
    protein->add_new_atom({5.1, 0.7, 1.3}, atom_type("C"), 1);
    protein->add_new_atom({6.4, 0.9, 1.1}, atom_type("N"), 2);
    protein->index();
    const auto atom = protein->get_bb_atom(CA, 1);
    const auto meta = new_bb_pose_meta(protein);
    const auto potential = BB::new_bb_pp_bias_correction();
    REQUIRE(potential->init());
    const double original = atom->get_coords().x;
    constexpr double step = 1e-5;
    const auto score_at = [&](double x, double weight) {
        atom->set_x(x);
        meta->recalc_pair_lists_dists();
        auto scores = make_scores(*potential, weight);
        return potential->get_energy(meta, scores);
    };
    for (double weight : {1.0, 0.2, 0.0}) {
        CAPTURE(weight);
        const double plus = score_at(original + step, weight);
        const double minus = score_at(original - step, weight);
        const double numerical = (plus - minus) / (2 * step);
        if (weight == 1.0) {
            REQUIRE(std::abs(numerical) > 1e-3);
        }
        atom->set_x(original);
        meta->recalc_pair_lists_dists();
        auto& gradient = meta->get_gradient();
        std::fill(gradient.begin(), gradient.end(), vector3d());
        auto scores = make_scores(*potential, weight);
        potential->get_energy_with_gradient(meta, scores);
        CHECK_THAT(gradient.at(atom->get_seq_num()).x, Catch::Matchers::WithinAbs(numerical, 1e-6));
    }
}

TEST_CASE("Smoothed backbone hydrogen bonds preserve table samples and have continuous Cartesian derivatives",
          "[scientific][backbone]") {
    const auto protein = make_ca_trace({{1, 1, 1}, {4, 2, 2}, {8, 2, 2}, {12, 3, 2}, {16, 2, 2}});
    protein->add_new_atom({0, 0, 0}, atom_type("O"), 0);
    protein->add_new_atom({0, 1, 0}, atom_type("C"), 0);
    protein->add_new_atom({2, 0, 0}, atom_type("H"), 4);
    protein->add_new_atom({3, 1, 0}, atom_type("N"), 4);
    protein->index();
    const auto meta = new_bb_pose_meta(protein);
    const std::array<atom_shared_ptr, 5> atoms{protein->get_bb_atom(N, 4), protein->get_bb_atom(H, 4),
        protein->get_bb_atom(CA, 0), protein->get_bb_atom(C, 0), protein->get_bb_atom(O, 0)};
    for (const auto& atom : atoms) {
        REQUIRE(atom->isActiveAndSet());
    }
    auto& classes = meta->get_conf_class();
    std::fill(classes.begin(), classes.end(), ss4_OTHER);

    nb_pair_element pair;
    pair.atom1_ptr = atoms[1];
    pair.atom2_ptr = atoms[4];
    pair.atom1 = pair.atom1_ptr->get_seq_num();
    pair.atom2 = pair.atom2_ptr->get_seq_num();
    pair.atype1 = bb_pose_meta::bb_aty_H();
    pair.atype2 = bb_pose_meta::bb_aty_O();
    pair.res_num1 = 4;
    pair.res_num2 = 0;
    pair.seq_sep = 4;
    meta->get_H_O_pair_list() = {pair};

    const auto smooth = BB::new_bb_smooth_hbond();
    const auto legacy = BB::new_bb_old_hbond();
    REQUIRE(smooth->init());
    REQUIRE(legacy->init());
    constexpr double weight = 0.35;
    const double radians = std::acos(-1.0) / 180;
    // The default angles are centres of bins in the published hydrogen-bond table.
    const auto set_geometry = [&](double distance, double torsion = 32.5,
                                  double omega_degrees = 147.5, double psi_degrees = 117.5) {
        const double omega = omega_degrees * radians;
        const double psi = psi_degrees * radians;
        const double tau = torsion * radians;
        const vector3d carbon{std::cos(psi), std::sin(psi), 0};
        atoms[0]->set_coords({distance - std::cos(omega), std::sin(omega), 0});
        atoms[1]->set_coords({distance, 0, 0});
        atoms[2]->set_coords(carbon + vector3d{std::sin(psi) * std::cos(tau),
                                             -std::cos(psi) * std::cos(tau), -std::sin(tau)});
        atoms[3]->set_coords(carbon);
    };
    const auto evaluate = [&](const potential_interface& potential, bool with_gradient = false) {
        auto& current_pair = meta->get_H_O_pair_list().front();
        current_pair.dist_sq = (atoms[1]->get_coords() - atoms[4]->get_coords()).mod_sq();
        current_pair.dist = std::sqrt(current_pair.dist_sq);
        auto scores = make_scores(potential, weight);
        if (!with_gradient) return potential.get_energy(meta, scores);
        auto& gradient = meta->get_gradient();
        std::fill(gradient.begin(), gradient.end(), vector3d());
        return potential.get_energy_with_gradient(meta, scores);
    };
    const auto& gradient = meta->get_gradient();
    const auto x_gradient = [&](const atom_shared_ptr& atom) { return gradient.at(atom->get_seq_num()).x; };
    const auto radial_gradient = [&](double distance) {
        set_geometry(distance);
        evaluate(*smooth, true);
        return x_gradient(atoms[0]) + x_gradient(atoms[1]);
    };
    for (auto classification : {ss4_OTHER, ss4_HELIX, ss4_STRAND}) {
        CAPTURE(classification);
        std::fill(classes.begin(), classes.end(), classification);
        set_geometry(1.975);
        const double legacy_score = evaluate(*legacy);
        CHECK(std::abs(legacy_score) > 1e-3);
        CHECK_THAT(evaluate(*smooth), Catch::Matchers::WithinAbs(legacy_score, 1e-11));
    }

    std::fill(classes.begin(), classes.end(), ss4_OTHER);
    constexpr double step = 1e-6;
    set_geometry(1.94, 33.0, 147.2, 117.1);
    const double score = evaluate(*smooth);
    CHECK_THAT(evaluate(*smooth, true), Catch::Matchers::WithinAbs(score, 1e-12));
    for (const auto& atom : atoms) {
        for (int axis = 0; axis < 3; ++axis) {
            CAPTURE(atom->get_type().get_trimmed_label(), axis);
            const auto original = atom->get_coords();
            auto perturbed = original;
            perturbed[axis] += step;
            atom->set_coords(perturbed);
            const double plus = evaluate(*smooth);
            perturbed[axis] -= 2 * step;
            atom->set_coords(perturbed);
            const double minus = evaluate(*smooth);
            atom->set_coords(original);
            CHECK_THAT(gradient.at(atom->get_seq_num())[axis],
                       Catch::Matchers::WithinAbs((plus - minus) / (2 * step), 1e-6));
        }
    }
    for (double join : {1.975, 2.2, 2.575, 4.0}) {
        CAPTURE(join);
        const double below = radial_gradient(join - step);
        const double above = radial_gradient(join + step);
        CHECK_THAT(below, Catch::Matchers::WithinAbs(above, 5e-4));
    }
    set_geometry(1.94, -180.0);
    const double seam_energy = evaluate(*smooth, true);
    const vector3d seam_gradient = gradient.at(atoms[2]->get_seq_num());
    set_geometry(1.94, 180.0);
    CHECK_THAT(evaluate(*smooth, true), Catch::Matchers::WithinAbs(seam_energy, 1e-10));
    CHECK_THAT((gradient.at(atoms[2]->get_seq_num()) - seam_gradient).mod(),
               Catch::Matchers::WithinAbs(0.0, 1e-10));
}
