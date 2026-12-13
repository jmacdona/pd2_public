#include <catch_amalgamated.hpp>

#include <algorithm>
#include <fstream>
#include <limits>
#include <utility>
#include <vector>

#include "test_environment.h"
#include "pose_meta/ca_pose_meta.h"
#include "potentials/bond_potential.h"
#include "potentials/potentials_factory.h"
#include "simulation/minimiser.h"

namespace {
using namespace PRODART::POSE;
using namespace PRODART::POSE::META;
using Catch::Matchers::WithinAbs;
using PRODART::UTILS::vector3d;

class ca_trial_meta final : public ca_pose_meta {
public:
    static boost::shared_ptr<ca_trial_meta> create(const pose_shared_ptr& protein) {
        const auto metadata = boost::shared_ptr<ca_trial_meta>(new ca_trial_meta(protein));
        metadata->_this_ca_pose_meta = metadata;
        metadata->init();
        return metadata;
    }

    std::size_t rebuilds = 0;

protected:
    void update_pair_lists() override {
        ++rebuilds;
        ca_pose_meta::update_pair_lists();
    }

private:
    explicit ca_trial_meta(const pose_shared_ptr& protein) : ca_pose_meta(protein) {}
};

std::vector<std::pair<int, int>> scored_pair_ids(const nb_ele_vector& pairs, double cutoff, bool pseudo_NO) {
    std::vector<std::pair<int, int>> ids;
    for (const auto& pair : pairs) {
        if (pair.dist < cutoff && (!pseudo_NO || (pair.atype1 != pair.atype2 && pair.seq_sep >= 3))) {
            ids.emplace_back(std::minmax(pair.atom1, pair.atom2));
        }
    }
    std::sort(ids.begin(), ids.end());
    return ids;
}

// Added after the actual score terms, so both the accumulated score and gradient are available.
class ca_trial_checker final : public POTENTIALS::potential_interface {
public:
    ca_trial_checker(POTENTIALS::potentials_container_shared_ptr reference_scores, ca_pose_meta_shared_ptr reference)
        : reference_scores_(std::move(reference_scores)), reference_(std::move(reference)) {
        name_vector.emplace_back("ca_trial_checker");
    }

    double get_energy(pose_meta_shared_ptr, POTENTIALS::potentials_energies_map&) const override {
        return 0.0;
    }

    double get_energy_with_gradient(pose_meta_shared_ptr trial,
                                    POTENTIALS::potentials_energies_map& energies) const override {
        const auto meta = boost::static_pointer_cast<ca_pose_meta>(trial);
        const auto pose = trial->get_pose();
        const auto reference_pose = reference_->get_pose();
        ++evaluations;
        CAPTURE(evaluations);
        REQUIRE(reference_pose->get_all_atom_count() == pose->get_all_atom_count());
        for (int i = 0; i < pose->get_all_atom_count(); i++) {
            reference_pose->get_atom(i)->set_coords(pose->get_atom(i)->get_coords());
        }
        reference_->set_update_pair_lists_flag();
        reference_->recalc_pair_lists_dists();

        CHECK(scored_pair_ids(meta->get_ca_pair_list(), 12.0, false) ==
              scored_pair_ids(reference_->get_ca_pair_list(), 12.0, false));
        const auto NO_pairs = scored_pair_ids(meta->get_NO_pair_list(), 4.5, true);
        CHECK(NO_pairs == scored_pair_ids(reference_->get_NO_pair_list(), 4.5, true));
        CHECK(meta->get_sec_struct() == reference_->get_sec_struct());
        saw_NO_contact = saw_NO_contact || !NO_pairs.empty();

        auto reference_energies = reference_scores_->get_default_energies_map();
        const double reference_score = reference_scores_->get_energy_with_gradient(reference_, reference_energies);
        CHECK_THAT(energies.total_energy, WithinAbs(reference_score, 1e-8));
        for (const auto& [name, term] : reference_energies) {
            CAPTURE(name.get_label());
            CHECK_THAT(energies.at(name).energy, WithinAbs(term.energy, 1e-8));
        }
        const auto& gradient = meta->get_gradient();
        const auto& reference_gradient = reference_->get_gradient();
        REQUIRE(gradient.size() == reference_gradient.size());
        for (std::size_t i = 0; i < gradient.size(); i++) {
            CAPTURE(i);
            CHECK_THAT(gradient[i].dist(reference_gradient[i]), WithinAbs(0.0, 1e-7));
        }
        saw_clash = saw_clash || energies.at(POTENTIALS::potentials_name("ca_bump")).energy > 0.0;
        return 0.0;
    }

    bool init() override { return true; }

    mutable std::size_t evaluations = 0;
    mutable bool saw_NO_contact = false;
    mutable bool saw_clash = false;

private:
    const POTENTIALS::potentials_container_shared_ptr reference_scores_;
    const ca_pose_meta_shared_ptr reference_;
};

struct scoped_ca_cutoff {
    explicit scoped_ca_cutoff(double cutoff)
        : original(PRODART::ENV::get_option_value<double>("sim:ca:ca_nb_cutoff")) {
        PRODART::ENV::set_option_value("sim:ca:ca_nb_cutoff", cutoff);
    }

    ~scoped_ca_cutoff() { PRODART::ENV::set_option_value("sim:ca:ca_nb_cutoff", original); }

    const double original;
};

pose_shared_ptr two_ca_pose(double separation) {
    const auto protein = new_pose();
    protein->add_new_chain('A');
    REQUIRE(protein->append_residue(residue_type("ALA"), 'A'));
    protein->add_new_chain('B');
    REQUIRE(protein->append_residue(residue_type("ALA"), 'B'));
    protein->add_new_atom({0.0, 0.0, 0.0}, atom_type("CA"), 0);
    protein->add_new_atom({separation, 0.0, 0.0}, atom_type("CA"), 1);
    return protein;
}

class nonfinite_trial_term final : public POTENTIALS::potential_interface {
public:
    nonfinite_trial_term(int index, const vector3d& start, bool fail_gradient)
        : index_(index), start_(start), fail_gradient_(fail_gradient) {
        name_vector.emplace_back("nonfinite_trial");
    }

    double get_energy(pose_meta_shared_ptr, POTENTIALS::potentials_energies_map&) const override {
        return 0.0;
    }

    double get_energy_with_gradient(pose_meta_shared_ptr meta,
                                    POTENTIALS::potentials_energies_map& energies) const override {
        if (meta->get_pose()->get_atom(index_)->get_coords() != start_) {
            saw_trial = true;
            const double nan = std::numeric_limits<double>::quiet_NaN();
            if (fail_gradient_) {
                meta->get_gradient().at(index_).x = nan;
            } else {
                energies.total_energy = nan;
            }
        }
        return 0.0;
    }

    bool init() override { return true; }
    mutable bool saw_trial = false;

private:
    const int index_;
    const vector3d start_;
    const bool fail_gradient_;
};
}

TEST_CASE("C-alpha LBFGS reuses default pair lists and matches forced trial scoring", "[minimiser][pair_lists]") {
    pd2_test::require_environment();
    std::ifstream pdb("test_cases/3CHY_CA.pdb");
    REQUIRE(pdb);
    const auto protein = new_pose();
    protein->loadPdb(pdb);
    const auto reference = new_ca_pose_meta(protein->clone(), false);
    const auto meta = ca_trial_meta::create(protein);
    const auto atom = protein->get_atom(atom_type("CA"), "61", 'A');
    REQUIRE(atom);
    REQUIRE(meta->can_reuse_pair_lists());

    const int index = atom->get_seq_num();
    const vector3d start = atom->get_coords();
    const auto target = start + vector3d(0.35, -0.20, 0.15);
    meta->add_harmonic_coord_restraint(index, target, 100.0);
    reference->add_harmonic_coord_restraint(index, target, 100.0);

    auto* factory = POTENTIALS::potentials_factory::Instance();
    const auto scores = factory->make_preset_potentials_container("ca_default");
    const auto reference_scores = factory->make_preset_potentials_container("ca_default");
    REQUIRE(scores);
    REQUIRE(reference_scores);
    const auto trial_checker = boost::shared_ptr<ca_trial_checker>(new ca_trial_checker(reference_scores, reference));
    scores->add_potential(trial_checker, 0.0);

    SIM::bool_vector selection(protein->get_all_atom_count(), false);
    selection.at(index) = true;
    const auto minimiser = SIM::new_minimiser(scores, selection);
    minimiser->set_steps(25);
    const auto original_rebuilds = meta->rebuilds;

    REQUIRE(minimiser->make_move(meta));
    REQUIRE(trial_checker->evaluations > 2);
    CHECK(trial_checker->saw_NO_contact);
    CHECK(atom->get_coords().dist(start) > 1e-5);
    CHECK(meta->rebuilds - original_rebuilds >= 2);
    CHECK(meta->rebuilds - original_rebuilds < trial_checker->evaluations);
}

TEST_CASE("C-alpha LBFGS rebuilds a short pair list before scoring a new clash", "[minimiser][pair_lists]") {
    pd2_test::require_environment();
    const scoped_ca_cutoff cutoff(5.0);
    const auto protein = two_ca_pose(5.5);
    const auto reference = new_ca_pose_meta(protein->clone(), false);
    const auto meta = ca_trial_meta::create(protein);
    const auto first = protein->get_bb_atom(CA, 0);
    const auto second = protein->get_bb_atom(CA, 1);
    REQUIRE(meta->get_ca_pair_list().empty());
    REQUIRE_FALSE(meta->can_reuse_pair_lists());
    for (const auto& metadata : {ca_pose_meta_shared_ptr(meta), reference}) {
        metadata->add_harmonic_coord_restraint(first->get_seq_num(), {1, 0, 0}, 10.0);
        metadata->add_harmonic_coord_restraint(second->get_seq_num(), {4.5, 0, 0}, 10.0);
    }

    const POTENTIALS::potentials_name_double_map weights{{POTENTIALS::potentials_name("ca_bump"), 1.0},
        {POTENTIALS::potentials_name("coord_restraint"), 1.0}};
    auto* factory = POTENTIALS::potentials_factory::Instance();
    const auto scores = factory->make_potentials_container(weights);
    const auto reference_scores = factory->make_potentials_container(weights);
    REQUIRE(scores);
    REQUIRE(reference_scores);
    const auto trial_checker = boost::shared_ptr<ca_trial_checker>(new ca_trial_checker(reference_scores, reference));
    scores->add_potential(trial_checker, 0.0);

    const auto minimiser = SIM::new_minimiser(scores);
    minimiser->set_steps(25);
    const auto original_rebuilds = meta->rebuilds;
    REQUIRE(minimiser->make_move(meta));
    REQUIRE(trial_checker->evaluations > 2);
    CHECK(trial_checker->saw_clash);
    CHECK(first->get_coords().dist(second->get_coords()) < 4.0);
    CHECK(meta->rebuilds - original_rebuilds == trial_checker->evaluations);
}

TEST_CASE("LBFGS restores the input pose after a nonfinite trial", "[minimiser]") {
    pd2_test::require_environment();
    const auto protein = two_ca_pose(6.0);
    const auto meta = new_ca_pose_meta(protein, false);
    const auto first = protein->get_bb_atom(CA, 0);
    const auto second = protein->get_bb_atom(CA, 1);
    const int moving_index = second->get_seq_num();
    meta->add_dist_harmonic_restraint(first->get_seq_num(), moving_index, 4.0, 2.0);

    const bool fail_gradient = GENERATE(false, true);
    CAPTURE(fail_gradient);
    const auto boundary = boost::shared_ptr<nonfinite_trial_term>(
        new nonfinite_trial_term(moving_index, second->get_coords(), fail_gradient));
    const auto scores = POTENTIALS::new_potentials_container();
    scores->add_potential(POTENTIALS::new_bond_potential(), 1.5);
    scores->add_potential(boundary, 0.0);
    const auto original_coordinates = protein->get_all_coords();
    meta->get_gradient().at(moving_index) = {1.0, 2.0, 3.0};
    const auto original_gradient = meta->get_gradient();
    SIM::bool_vector selection(protein->get_all_atom_count(), false);
    selection.at(moving_index) = true;

    const auto minimiser = SIM::new_minimiser(scores, selection);
    REQUIRE_FALSE(minimiser->make_move(meta));
    CHECK(boundary->saw_trial);
    CHECK(protein->get_all_coords() == original_coordinates);
    CHECK(meta->get_gradient() == original_gradient);
    auto energies = scores->get_default_energies_map();
    CHECK_THAT(scores->get_energy(meta, energies), WithinAbs(12.0, 1e-12));
}
