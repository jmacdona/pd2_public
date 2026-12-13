#include <catch_amalgamated.hpp>

#include <algorithm>

#include "test_environment.h"
#include "pose_meta/bb_pose_meta.h"
#include "pose_meta/ca_pose_meta.h"
#include "potentials/bb_potentials/bb_bump.h"
#include "simulation/bb_mc_protocols/bb_motif_anneal_protocol.h"
#include "simulation/bb_mc_protocols/fixed_bb_motif_anneal.h"
#include "simulation/bb_mc_protocols/simple_bb_mc_protocol.h"

namespace {
using namespace PRODART::POSE;
using namespace PRODART::POSE::META;
using PRODART::UTILS::vector3d;

class ca_restraint_storage : public ca_pose_meta {
public:
    explicit ca_restraint_storage(const pose_shared_ptr& protein) : ca_pose_meta(protein) {}

    std::size_t restraint_count() const { return ca_GO_restraint_list.size(); }
};

pose_shared_ptr make_two_residue_pose() {
    pd2_test::require_environment();
    const auto protein = new_pose();
    for (const char chain_id : {'A', 'B'}) {
        protein->add_new_chain(chain_id);
        REQUIRE(protein->append_residue(residue_type("ALA"), chain_id));
    }
    protein->add_new_atom({0.0, 0.0, 0.0}, atom_type("CA"), 0);
    protein->add_new_atom({3.5, 0.0, 0.0}, atom_type("CA"), 1);
    return protein;
}

nb_ele_vector::const_iterator find_pair(const nb_ele_vector& pairs,
                                        const const_atom_shared_ptr& first,
                                        const const_atom_shared_ptr& second) {
    return std::find_if(pairs.begin(), pairs.end(), [&](const auto& pair) {
        return (pair.atom1_ptr == first && pair.atom2_ptr == second)
            || (pair.atom1_ptr == second && pair.atom2_ptr == first);
    });
}
}

TEST_CASE("Backbone nonbonded pairs follow stationary atom activity and set state",
          "[pair_lists]") {
    const auto protein = make_two_residue_pose();
    const auto hydrogen = protein->add_new_atom({1.9, 1.0, 0.0}, atom_type("H"), 0);
    const auto oxygen = protein->add_new_atom({0.0, 1.0, 0.0}, atom_type("O"), 1);
    const auto meta = new_bb_pose_meta(protein);
    const auto& bb_pairs = meta->get_all_bb_pair_list();
    const auto& ho_pairs = meta->get_H_O_pair_list();
    const auto first = protein->get_bb_atom(CA, 0);
    const auto second = protein->get_bb_atom(CA, 1);
    const bool change_set = GENERATE(false, true);

    REQUIRE(find_pair(bb_pairs, first, second) != bb_pairs.end());
    REQUIRE(find_pair(ho_pairs, hydrogen, oxygen) != ho_pairs.end());
    for (const bool eligible : {false, true}) {
        CAPTURE(change_set, eligible);
        if (change_set) {
            second->setSet(eligible);
            oxygen->setSet(eligible);
        } else {
            second->setActive(eligible);
            oxygen->setActive(eligible);
        }
        meta->recalc_pair_lists_dists();
        CHECK((find_pair(bb_pairs, first, second) != bb_pairs.end()) == eligible);
        CHECK((find_pair(ho_pairs, hydrogen, oxygen) != ho_pairs.end()) == eligible);
        meta->set_update_pair_lists_flag();
        meta->recalc_pair_lists_dists();
        CHECK((find_pair(bb_pairs, first, second) != bb_pairs.end()) == eligible);
        CHECK((find_pair(ho_pairs, hydrogen, oxygen) != ho_pairs.end()) == eligible);
    }
}

TEST_CASE("Rejected backbone Monte Carlo trials restore accepted pairs and score",
          "[pair_lists][monte_carlo]") {
    using namespace PRODART::POSE::SIM;
    using Catch::Matchers::WithinAbs;

    const auto protein = make_two_residue_pose();
    const auto meta = new_bb_pose_meta(protein);
    const auto first = protein->get_bb_atom(CA, 0);
    const auto second = protein->get_bb_atom(CA, 1);
    const auto& pairs = meta->get_all_bb_pair_list();
    const auto potentials = POTENTIALS::new_potentials_container();
    const auto bump = POTENTIALS::BB::new_bb_bump();
    REQUIRE(bump->init());
    potentials->add_potential(bump, 1.0);
    // The motif handlers schedule this weight even with no motif loaded.
    potentials->get_default_energies_map().emplace(POTENTIALS::potentials_name("as_geom_pot"),
                                                  POTENTIALS::potentials_store());
    const auto movers = MOVERS::new_move_set();
    const auto rng = PRODART::ENV::get_random_num_gen();
    enum class bb_protocol { standard, motif, fixed_motif };
    const auto protocol_kind = GENERATE(bb_protocol::standard, bb_protocol::motif, bb_protocol::fixed_motif);
    CAPTURE(protocol_kind);
    mc_protocol_interface_shared_ptr protocol;
    switch (protocol_kind) {
    case bb_protocol::standard:
        protocol = BB::new_simple_bb_mc_protocol(10, 1.0, rng);
        break;
    case bb_protocol::motif:
        protocol = BB::new_bb_motif_anneal_protocol(2, 2, 2, 1.0, 1.0, rng);
        break;
    case bb_protocol::fixed_motif:
        protocol = BB::new_fixed_bb_motif_anneal(2, 2, 2, 1.0, 1.0, rng);
        break;
    }
    REQUIRE(protocol);
    default_mc_state state;
    REQUIRE(protocol->stage_initialise(state, protein, meta, potentials, movers));
    REQUIRE(state.prev_acc_energy > 0.0);
    const double accepted_energy = state.prev_acc_energy;
    auto accepted_energy_map = potentials->get_default_energies_map();
    REQUIRE_THAT(potentials->get_energy_with_gradient(meta, accepted_energy_map), WithinAbs(accepted_energy, 1e-12));
    const auto accepted_gradient = meta->get_gradient();
    const double trial_x = GENERATE(3.7, 13.0);
    const auto accepted_coords = second->get_coords();

    second->set_x(trial_x);
    meta->recalc_pair_lists_dists();
    auto trial_energy_map = potentials->get_default_energies_map();
    CHECK(potentials->get_energy(meta, trial_energy_map) < accepted_energy);
    REQUIRE(protocol->stage_rejected(state, protein, meta, potentials, movers));
    CHECK(second->get_coords() == accepted_coords);
    CHECK(state.tries == 1);
    const auto pair = find_pair(pairs, first, second);
    REQUIRE(pair != pairs.end());
    CHECK_THAT(pair->dist, WithinAbs(3.5, 1e-12));
    auto rolled_back_energy_map = potentials->get_default_energies_map();
    CHECK_THAT(potentials->get_energy_with_gradient(meta, rolled_back_energy_map), WithinAbs(accepted_energy, 1e-12));
    CHECK(meta->get_gradient() == accepted_gradient);
}

TEST_CASE("C-alpha pseudo-hydrogen-bond pair candidates survive opposing motion",
          "[pair_lists]") {
    pd2_test::require_environment();
    const auto protein = new_pose();
    const vector3d points[] = {{0, 0, 0}, {0, 0, 3.8}, {3.04, 2.28, 3.8}, {3.04, 2.28, 0}};
    for (const char chain_id : {'A', 'B'}) {
        protein->add_new_chain(chain_id);
        for (const auto& point : points) {
            REQUIRE(protein->append_residue(residue_type("ALA"), chain_id));
            const vector3d offset(chain_id == 'A' ? 0.0 : 10.0, 0.0, 0.0);
            protein->add_new_atom(point + offset, atom_type("CA"), protein->get_residue_count() - 1);
        }
    }
    const auto meta = new_ca_pose_meta(protein, false);
    const auto donor = protein->get_atom(ca_pose_meta::pseudo_N(), 1);
    const auto acceptor = protein->get_atom(ca_pose_meta::pseudo_O(), 5);
    REQUIRE(donor);
    REQUIRE(acceptor);
    const auto& pairs = meta->get_NO_pair_list();
    REQUIRE(find_pair(pairs, donor, acceptor) == pairs.end());

    for (int i = 0; i < 8; ++i) {
        const auto ca = protein->get_bb_atom(CA, i);
        ca->set_x(ca->get_x() + (i < 4 ? 2.55 : -2.55));
    }
    meta->recalc_pair_lists_dists();
    REQUIRE(donor->get_coords().dist(acceptor->get_coords()) < 4.5);
    const auto found = find_pair(pairs, donor, acceptor);
    REQUIRE(found != pairs.end());
    CHECK(found->res_num1 != found->res_num2);
}

TEST_CASE("Backbone 1-4 and 1-5 pairs retain their all-pairs order", "[pair_lists]") {
    pd2_test::require_environment();
    const auto protein = new_pose();
    protein->add_new_chain('A');
    protein->add_new_chain('B');
    for (int i = 0; i < 7; i++) {
        REQUIRE(protein->append_residue(residue_type("ALA"), i < 4 ? 'A' : 'B'));
        const vector3d origin(3.8 * i, 0.0, 0.0);
        protein->add_new_atom(origin + vector3d(-1.2, 0.4, 0.0), atom_type("N"), i);
        protein->add_new_atom(origin, atom_type("CA"), i);
        protein->add_new_atom(origin + vector3d(1.4, 0.5, 0.2), atom_type("C"), i);
        if (i != 2) {
            protein->add_new_atom(origin + vector3d(1.5, 1.7, 0.1), atom_type("O"), i);
        }
        protein->add_new_atom(origin + vector3d(0.1, -0.4, 1.4), atom_type("CB"), i);
    }
    protein->get_bb_atom(CB, 1)->setActive(false);
    const auto meta = new_bb_pose_meta(protein);
    const auto map = prot_backbone_map::Instance();
    const int atom_count = protein->get_all_atom_count();
    using pair_id = std::pair<int, int>;
    std::vector<pair_id> expected_14, expected_15;
    for (int i = 0; i < atom_count; i++) {
        const auto first = protein->get_atom(i);
        for (int j = i + 1; j < atom_count; j++) {
            const auto second = protein->get_atom(j);
            if (!first->isActiveAndSet() || !second->isActiveAndSet() ||
                first->get_chain() != second->get_chain()) {
                continue;
            }
            const int seq_sep = std::abs(second->get_residue()->get_internal_residue_index() -
                                         first->get_residue()->get_internal_residue_index());
            const int bond_sep = map->get_bond_sep(seq_sep, first->get_type(), second->get_type());
            if (bond_sep == 3) {
                expected_14.emplace_back(i, j);
            } else if (bond_sep == 4) {
                expected_15.emplace_back(i, j);
            }
        }
    }
    const auto pair_ids = [](const nb_ele_vector& pairs) {
        std::vector<pair_id> result;
        for (const auto& pair : pairs) {
            result.emplace_back(pair.atom1, pair.atom2);
        }
        return result;
    };
    REQUIRE_FALSE(expected_14.empty());
    REQUIRE_FALSE(expected_15.empty());
    CHECK(pair_ids(meta->get_bonded_14_list()) == expected_14);
    CHECK(pair_ids(meta->get_bonded_15_list()) == expected_15);
}

TEST_CASE("Trimmed grid pairs skip the cutoff and keep intercell and intracell order",
          "[pair_lists]") {
    pd2_test::require_environment();
    const auto protein = new_pose();
    protein->add_new_chain('A');
    const double x_coords[] = {1.0, 4.0, 6.0, 8.0};
    for (const double x : x_coords) {
        REQUIRE(protein->append_residue(residue_type("ALA"), 'A'));
        protein->add_new_atom({x, 0.0, 0.0}, atom_type("CA"), protein->get_residue_count() - 1);
    }
    protein->index();
    sim_cell cell;
    cell.set_cutoff(5.0);
    cell.set_x_limits(0.0, 9.0);
    cell.set_y_limits(0.0, 4.0);
    cell.set_z_limits(0.0, 4.0);
    cell.set_num_atoms(protein->get_all_atom_count());
    REQUIRE(cell.create_cells());
    REQUIRE(cell.create_cell_neighbour_vec());
    for (int i = 0; i < protein->get_all_atom_count(); i++) {
        REQUIRE(cell.add_to_cell(protein->get_atom(i)));
    }

    nb_ele_vector pairs(1);
    pairs.front().atom1 = -1;
    cell.updatePairList_trim(pairs, protein);
    const std::pair<int, int> expected[] = {{1, 3}, {1, 2}, {1, 0}, {3, 2}};
    REQUIRE(pairs.size() == 5);
    CHECK(pairs.front().atom1 == -1);
    for (int i = 0; i < 4; i++) {
        const auto& pair = pairs[i + 1];
        CHECK(std::make_pair(pair.atom1, pair.atom2) == expected[i]);
        CHECK(pair.dist == std::abs(x_coords[expected[i].first] - x_coords[expected[i].second]));
    }
}

TEST_CASE("Coordinate snapshots reuse entries and replace keys from another pose",
          "[monte_carlo]") {
    const auto protein = make_two_residue_pose();
    const auto other_protein = make_two_residue_pose();
    protein->index();
    other_protein->index();

    const auto first = protein->get_bb_atom(CA, 0);
    const auto original = protein->get_all_coords();
    auto backup = other_protein->get_all_coords();
    REQUIRE(backup.size() == original.size());
    protein->refresh_coords_backup(backup);
    REQUIRE(backup == original);

    const auto* existing = &backup.at(first);
    const vector3d accepted_position(2.0, 3.0, 4.0);
    first->setActive(false);
    first->set_coords(accepted_position);
    protein->refresh_coords_backup(backup);
    CHECK(&backup.at(first) == existing);
    CHECK(backup.at(first) == accepted_position);
    CHECK(original.at(first) != accepted_position);

    first->set_coords({0.0, 0.0, 0.0});
    REQUIRE(protein->restore_coords(backup));
    CHECK(first->get_coords() == accepted_position);
}

TEST_CASE("C-alpha Go restraint storage is empty until the first contact", "[pair_lists]") {
    const auto protein = make_two_residue_pose();
    ca_restraint_storage meta(protein);
    CHECK(meta.restraint_count() == 0);
    CHECK_FALSE(meta.get_ca_GO_restraint(0, 1).is_valid);

    meta.add_ca_GO_restraint(1, 0, 3.0, 4.0, 2.0);
    CHECK(meta.restraint_count() == 4);
    REQUIRE(meta.are_go_restraints_set());
    const auto restraint = meta.get_ca_GO_restraint(0, 1);
    REQUIRE(restraint.is_valid);
    CHECK(restraint.dist == 3.5);
    CHECK(restraint.equilibrium_dist_upper == 4.0);

    meta.clear_ca_GO_restraints();
    CHECK(meta.restraint_count() == 0);
    CHECK_FALSE(meta.are_go_restraints_set());
    CHECK_FALSE(meta.get_ca_GO_restraint(1, 0).is_valid);
}
