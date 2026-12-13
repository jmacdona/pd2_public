#include "catch_amalgamated.hpp"
#include "test_environment.h"

#include "backbonebuilder/alphabet_bb_builder.h"
#include "pose/pose.h"

#include <limits>
#include <sstream>
#include <string>

namespace {

using namespace PRODART::POSE;

pose_shared_ptr load_pose(const std::string& records) {
    pd2_test::require_environment();
    std::istringstream input(records);
    const auto structure = new_pose();
    structure->loadPdb(input);
    return structure;
}

}

TEST_CASE("PDB reload keeps insertion codes separate from residue numbers", "[pdb]") {
    const auto structure = load_pose(
        "ATOM      1  CA  GLY A1234B      1.000   2.000   3.000  1.00  0.00           C\n");
    const auto residue = structure->get_residue("1234", 'A', 'B');
    REQUIRE(residue);
    CHECK(residue->get_trimmed_pdb_residue_index() == "1234");
    CHECK(residue->get_icode() == 'B');

    std::ostringstream output;
    structure->outputPdb(output);
    REQUIRE(load_pose(output.str())->get_residue("1234", 'A', 'B'));
}

TEST_CASE("PDB keeps consecutive chains with the same residue number", "[pdb]") {
    const std::string first_atom =
        "ATOM      1  CA  GLY A   1       1.000   2.000   3.000  1.00  0.00           C\n";
    std::string second_atom =
        "ATOM      2  CA  GLY B   1       4.000   5.000   6.000  1.00  0.00           C\n";
    const bool same_chain_id = GENERATE(false, true);
    CAPTURE(same_chain_id);
    if (same_chain_id) {
        second_atom[21] = 'A';
    }

    const auto structure = load_pose(first_atom + (same_chain_id ? "TER\n" : "") + second_atom);
    REQUIRE(structure->get_chain_count() == 2);
    REQUIRE(structure->get_residue_count() == 2);
    CHECK(structure->get_residue(0)->get_chain() == structure->get_chain(0));
    CHECK(structure->get_residue(1)->get_chain() == structure->get_chain(1));
    CHECK(structure->get_bb_atom(CA, 1)->get_coords().x == 4.0);
}

TEST_CASE("Backbone reconstruction rejects unavailable fragment fits", "[reconstruction]") {
    const std::string records =
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n"
        "ATOM      2  CA  GLY A   2       4.000   5.000   6.000  1.00  0.00           C\n"
        "ATOM      3  CA  SER A   3       7.000   5.000   2.000  1.00  0.00           C\n";
    const auto structure = load_pose(records);
    const auto builder = BB_BUILDER::new_alphabet_bb_builder();

    SECTION("an empty alphabet is rejected") {
        std::istringstream empty;
        CHECK_FALSE(builder->load_alphabet_pose(empty));
        CHECK(builder->build_backbone(structure).empty());
    }
    SECTION("a fragment requires each C-alpha coordinate") {
        std::istringstream alphabet(records);
        REQUIRE(builder->load_alphabet_pose(alphabet));
        structure->get_bb_atom(CA, 1)->setSet(false);
        CHECK(builder->build_fragment(0, structure).empty());
    }
    SECTION("a fragment cannot include nonfinite C-alpha coordinates") {
        std::istringstream alphabet(records);
        REQUIRE(builder->load_alphabet_pose(alphabet));
        structure->get_bb_atom(CA, 1)->set_coords(
            PRODART::UTILS::vector3d(std::numeric_limits<double>::infinity(), 0, 0));
        CHECK(builder->build_fragment(0, structure).empty());
    }
}
