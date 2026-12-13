"""Exercise the five public PD2 tools with the bundled C-alpha trace."""

import math
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
CA_TRACE = ROOT / "test_cases" / "3CHY_CA.pdb"
FIXED_CA = "--ca2main:new_fixed_ca"
RESIDUE_RANGE = ("--ca2main:chain", "A", "--ca2main:start_resnum", "58")


def read_atoms(path):
    atoms = {}
    for line in path.read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        key = (line[21], line[22:26].strip(), line[26], line[17:20].strip(),
               line[12:16].strip())
        coords = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
        if key in atoms or not all(math.isfinite(coord) for coord in coords):
            raise AssertionError(f"Duplicate atom or nonfinite coordinate in {path.name}: {line}")
        atoms[key] = coords
    return atoms


def ca_atoms(atoms):
    return {key: coords for key, coords in atoms.items() if key[-1] == "CA"}


class PublicCliTests(unittest.TestCase):
    def setUp(self):
        work_dir = tempfile.TemporaryDirectory(prefix="pd2-test-")
        self.addCleanup(work_dir.cleanup)
        self.work_dir = Path(work_dir.name)
        self.original_ca = ca_atoms(read_atoms(CA_TRACE))

    def run_pd2(self, app, *arguments):
        return subprocess.run(
            [str(ROOT / "bin" / app), "--database", str(ROOT / "database"),
             "--random_seed", "1", *map(str, arguments)],
            cwd=self.work_dir,
            timeout=90,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )

    def read_output_model(self, path):
        lines = path.read_text().splitlines()
        self.assertEqual(sum(line.startswith("MODEL ") for line in lines), 1, path.name)
        self.assertEqual(lines.count("ENDMDL"), 1, path.name)
        atoms = read_atoms(path)
        self.assertTrue(atoms, path.name)
        return atoms

    def reconstruct(self, output, *arguments):
        result = self.run_pd2("pd2_ca2main", "-i", CA_TRACE, "-o", output,
                              FIXED_CA, *arguments)
        self.assertEqual(result.returncode, 0, result.stdout[-3000:])
        model = self.read_output_model(output)
        self.assertEqual(len(self.original_ca), 128)
        self.assertEqual(ca_atoms(model), self.original_ca)
        return model

    def assert_backbone(self, model, residues=None):
        for key in self.original_ca:
            if residues is None or int(key[1]) in residues:
                for name in ("N", "C", "O"):
                    self.assertIn((*key[:-1], name), model)

    def assert_reconstruction_failure(self, *arguments):
        output = self.work_dir / "failed.pdb"
        result = self.run_pd2("pd2_ca2main", "-i", CA_TRACE, "-o", output,
                              FIXED_CA, *arguments)
        self.assertGreater(result.returncode, 0, result.stdout[-3000:])
        self.assertFalse(output.exists() and read_atoms(output))
        return result.stdout

    def test_public_binary_help(self):
        options = {
            "pd2_ca2main": FIXED_CA,
            "pd2_loop_model": "--loop_model:fiser_test_protocol_corrected",
            "pd2_minimise": "--minimise:minimise",
            "pd2_train": "--training_list",
            "pdb_utils": "--get_ca_only",
        }
        for app, option in options.items():
            with self.subTest(app=app):
                result = self.run_pd2(app, "--help")
                self.assertEqual(result.returncode, 0, result.stdout[-3000:])
                self.assertIn(f"\t{option}\t|", result.stdout)

    def test_full_reconstruction_preserves_fixed_ca_with_and_without_minimisation(self):
        for mode in ("unminimised", "default"):
            with self.subTest(mode=mode):
                args = ("--ca2main:bb_min_steps", "0") if mode == "unminimised" else ()
                model = self.reconstruct(self.work_dir / f"{mode}.pdb", *args)
                self.assert_backbone(model)

    def test_masked_reconstruction_preserves_fixed_ca(self):
        model = self.reconstruct(self.work_dir / "masked.pdb", *RESIDUE_RANGE,
                                 "--ca2main:end_resnum", "62",
                                 "--ca2main:bb_min_steps", "0")
        self.assert_backbone(model, range(58, 63))

    def test_invalid_range_has_no_model(self):
        output = self.assert_reconstruction_failure(
            *RESIDUE_RANGE, "--ca2main:end_resnum", "99999",
            "--ca2main:bb_min_steps", "0",
        )
        self.assertIn("invalid C-alpha reconstruction residue range", output)

    def test_invalid_minimiser_step_has_no_model(self):
        output = self.assert_reconstruction_failure(
            "--ca2main:bb_min_steps", "4", "--minimiser:step_size", "0",
        )
        self.assertIn("LBFGS", output)

    def test_backbone_minimisation_uses_smooth_hbonds_by_default(self):
        backbone = self.work_dir / "backbone.pdb"
        self.reconstruct(backbone, "--ca2main:bb_min_steps", "0")
        for preset, terms in (("default", "bb_smooth_hb"), ("legacy", "bb_old_hb")):
            with self.subTest(preset=preset):
                output = self.work_dir / f"{preset}.pdb"
                args = ("--minimise:bb_pot", "bb_min_legacy_hbond") if preset == "legacy" else ()
                result = self.run_pd2("pd2_minimise", "-i", backbone, "-o", output,
                                      "--minimise:minimise", "--minimise:steps", "4", *args)
                self.assertEqual(result.returncode, 0, result.stdout[-3000:])
                self.assertEqual(set(ca_atoms(self.read_output_model(output))), set(self.original_ca))
                lines = result.stdout.splitlines()
                expected = {f"{terms}_{name}" for name in ("other", "helix", "strand")}
                scores = []
                for i, line in enumerate(lines):
                    if line.startswith("total_energy\t"):
                        self.assertTrue(expected.issubset(line.split()), line)
                        scores.append(float(lines[i + 1].split()[0]))
                self.assertEqual(len(scores), 2, result.stdout[-3000:])
                self.assertTrue(all(math.isfinite(score) for score in scores), scores)
                # Total energies in command output are rounded.
                self.assertLessEqual(scores[1], scores[0] + 0.002, scores)

    def test_loop_modelling_keeps_residue_ids_and_sequence(self):
        backbone = self.work_dir / "backbone.pdb"
        output = self.work_dir / "loop.pdb"
        self.reconstruct(backbone, "--ca2main:bb_min_steps", "0")
        result = self.run_pd2(
            "pd2_loop_model", "-i", backbone, "-o", output,
            "--loop_model:fiser_test_protocol_corrected", "--loop_model:insert_chain", "A",
            "--loop_model:insert_resnum", "58", "--loop_model:insert_overwrite", "8",
            "--loop_model:num_structs", "1", "--loop_model:filter_loops", "false",
            "--loop_model:bb_min_steps", "4",
        )
        self.assertEqual(result.returncode, 0, result.stdout[-3000:])
        model = self.read_output_model(output)
        self.assertEqual(set(ca_atoms(model)), set(self.original_ca))
        self.assert_backbone(model, range(59, 65))

    def test_pdb_utils_extracts_ca_from_rebuilt_backbone(self):
        backbone = self.work_dir / "backbone.pdb"
        output = self.work_dir / "ca.pdb"
        self.reconstruct(backbone, "--ca2main:bb_min_steps", "0")
        result = self.run_pd2("pdb_utils", "-i", backbone, "-o", output, "--get_ca_only")
        self.assertEqual(result.returncode, 0, result.stdout[-3000:])
        self.assertEqual(self.read_output_model(output), self.original_ca)

    def test_missing_training_list_is_an_error(self):
        result = self.run_pd2("pd2_train", "--potential_to_train", "ca_density",
                              "--training_list", self.work_dir / "missing.txt")
        self.assertGreater(result.returncode, 0, result.stdout[-3000:])
        self.assertIn("can not open training set list", result.stdout)
        self.assertNotRegex(result.stdout, r"(?m)^ca_density\t")


if __name__ == "__main__":
    unittest.main(verbosity=2)
