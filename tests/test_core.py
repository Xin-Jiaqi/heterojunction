from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms
from ase.io import read

from heterojunction_mvp import (
    HeterojunctionError,
    build_candidate,
    build_from_candidate_file,
    read_layer,
    search_candidates,
    write_candidate_search,
)
from heterojunction_mvp.cli import main
import heterojunction_mvp.core as core_module


FIXTURES = Path(__file__).parent / "fixtures"
FILM = FIXTURES / "film.POSCAR"
SUBSTRATE = FIXTURES / "substrate.POSCAR"
BOUNDARY = FIXTURES / "boundary_negative_direct.POSCAR"


def refresh_integrity(payload: dict[str, object]) -> None:
    unsigned = dict(payload)
    unsigned.pop("integrity_sha256", None)
    payload["integrity_sha256"] = core_module._payload_digest(unsigned)


class HeterojunctionTests(unittest.TestCase):
    def test_scaled_cartesian_input_is_interpreted_by_ase(self) -> None:
        film = read_layer(FILM)
        np.testing.assert_allclose(film.cell.lengths(), [2.0, 2.0, 20.0])
        np.testing.assert_allclose(film.positions[0], [0.5, 0.5, 4.0])

    def test_search_retains_multiple_ranked_candidates(self) -> None:
        candidates = search_candidates(
            read_layer(FILM),
            read_layer(SUBSTRATE),
            max_area_multiple=4,
            max_length_strain=0.02,
            max_angle_difference=0.1,
            limit=20,
        )
        self.assertGreater(len(candidates), 1)
        self.assertTrue(
            all(candidate.estimated_total_atoms <= 20_000 for candidate in candidates)
        )
        self.assertEqual(
            list(candidates),
            sorted(
                candidates,
                key=lambda item: (
                    item.score,
                    item.maximum_length_strain,
                    item.angle_difference_degrees,
                    item.film_area_multiple + item.substrate_area_multiple,
                    item.film_matrix,
                    item.substrate_matrix,
                ),
            ),
        )
        self.assertEqual(
            len(
                search_candidates(
                    read_layer(FILM),
                    read_layer(SUBSTRATE),
                    max_area_multiple=4,
                    max_length_strain=0.02,
                    max_angle_difference=0.1,
                    limit=2,
                )
            ),
            2,
        )

    def test_search_is_invariant_to_positive_unimodular_basis_changes(self) -> None:
        base = Atoms(
            "C", scaled_positions=[[0.2, 0.3, 0.5]], cell=[2.0, 3.0, 20.0], pbc=True
        )
        for transform in (
            np.array([[1, 1], [0, 1]]),
            np.array([[0, -1], [1, 0]]),
        ):
            changed = base.copy()
            cell = changed.cell.array.copy()
            cell[:2] = transform @ cell[:2]
            changed.set_cell(cell, scale_atoms=True)
            candidates = search_candidates(
                base,
                changed,
                max_area_multiple=1,
                max_length_strain=0.0,
                max_angle_difference=0.0,
            )
            self.assertEqual(len(candidates), 1)
            self.assertAlmostEqual(candidates[0].maximum_length_strain, 0.0)
            self.assertAlmostEqual(candidates[0].angle_difference_degrees, 0.0)

    def test_build_preserves_motif_under_positive_unimodular_basis_changes(
        self,
    ) -> None:
        cells = (
            np.array([[3.0, 0.0], [0.0, 2.0]]),
            np.array([[2.7, 0.0], [0.8, 2.2]]),
            np.array([[2.0, 0.0], [0.0, 2.0]]),
            np.array([[2.0, 0.0], [1.0, np.sqrt(3.0)]]),
        )
        transforms = (
            -np.eye(2, dtype=int),
            np.array([[0, -1], [1, 0]]),
            np.array([[1, 1], [0, 1]]),
            np.array([[2, 1], [1, 1]]),
        )
        motif = [
            [0.13, 0.18, 0.5],
            [0.47, 0.24, 0.5],
            [0.22, 0.61, 0.5],
            [0.71, 0.73, 0.5],
        ]
        for cell2 in cells:
            base = Atoms(
                ["C", "N", "Si", "O"],
                scaled_positions=motif,
                cell=np.vstack((np.column_stack((cell2, np.zeros(2))), [0, 0, 20])),
                pbc=True,
            )
            for transform in transforms:
                with self.subTest(cell=cell2.tolist(), transform=transform.tolist()):
                    changed = base.copy()
                    changed_cell = changed.cell.array.copy()
                    changed_cell[:2] = transform @ changed_cell[:2]
                    changed.set_cell(changed_cell, scale_atoms=False)
                    candidate = search_candidates(
                        base,
                        changed,
                        max_area_multiple=1,
                        max_length_strain=0.0,
                        max_angle_difference=0.0,
                    )[0]
                    atoms, _ = build_candidate(
                        base,
                        changed,
                        candidate,
                        strain_allocation="split",
                        gap=3.2,
                        vacuum=20.0,
                    )
                    projected = atoms.get_scaled_positions(wrap=True)[:, :2]
                    periodic_delta = (
                        np.mod(projected[:4] - projected[4:] + 0.5, 1.0) - 0.5
                    )
                    np.testing.assert_allclose(periodic_delta, 0.0, atol=1.0e-10)

                    def oriented_area(points: np.ndarray) -> float:
                        first = points[1] - points[0]
                        second = points[2] - points[0]
                        return float(first[0] * second[1] - first[1] * second[0])

                    substrate_area = oriented_area(atoms.positions[:3, :2])
                    film_area = oriented_area(atoms.positions[4:7, :2])
                    self.assertGreater(substrate_area * film_area, 0.0)
                    self.assertAlmostEqual(substrate_area, film_area)

    def test_pair_budget_and_integer_parameters_fail_closed(self) -> None:
        film = read_layer(FILM)
        substrate = read_layer(SUBSTRATE)
        with self.assertRaisesRegex(HeterojunctionError, "max_pair_evaluations"):
            search_candidates(
                film,
                substrate,
                max_area_multiple=8,
                max_pair_evaluations=100,
            )
        with self.assertRaisesRegex(HeterojunctionError, "positive integer"):
            search_candidates(film, substrate, max_area_multiple=1.0)  # type: ignore[arg-type]
        candidate = search_candidates(
            film,
            substrate,
            max_area_multiple=1,
            max_length_strain=0.1,
            max_angle_difference=5.0,
        )[0]
        with self.assertRaisesRegex(HeterojunctionError, "positive integer"):
            build_candidate(
                film,
                substrate,
                candidate,
                strain_allocation="split",
                gap=3.2,
                vacuum=20.0,
                max_total_atoms=10.5,  # type: ignore[arg-type]
            )

    def test_cross_layer_pair_ceiling_precedes_allocation_and_distance_is_blocked(
        self,
    ) -> None:
        film = read_layer(BOUNDARY)
        substrate = read_layer(SUBSTRATE)
        candidate = search_candidates(
            film,
            substrate,
            max_area_multiple=1,
            max_length_strain=0.02,
            max_angle_difference=0.1,
        )[0]
        with patch.object(
            core_module, "make_supercell", side_effect=AssertionError("allocated")
        ) as make_supercell_mock:
            with self.assertRaisesRegex(HeterojunctionError, "max_cross_layer_pairs"):
                build_candidate(
                    film,
                    substrate,
                    candidate,
                    strain_allocation="split",
                    gap=3.2,
                    vacuum=20.0,
                    max_cross_layer_pairs=1,
                )
            make_supercell_mock.assert_not_called()
        real_find_mic = core_module.find_mic
        with (
            patch.object(core_module, "_DISTANCE_BLOCK_PAIRS", 1),
            patch.object(core_module, "find_mic", wraps=real_find_mic) as mic_mock,
        ):
            _, validation = build_candidate(
                film,
                substrate,
                candidate,
                strain_allocation="split",
                gap=3.2,
                vacuum=20.0,
                max_cross_layer_pairs=2,
            )
        self.assertEqual(validation["cross_layer_pair_count"], 2)
        self.assertGreaterEqual(mic_mock.call_count, 2)

        positions = np.zeros((10, 3))
        positions[:, 0] = np.arange(10) * 0.1
        synthetic = Atoms("H10", positions=positions, cell=[20, 20, 20], pbc=True)
        observed_shapes: list[tuple[int, ...]] = []

        def bounded_find_mic(vectors, cell, pbc):
            observed_shapes.append(vectors.shape)
            return vectors, np.linalg.norm(vectors, axis=1)

        with (
            patch.object(core_module, "_DISTANCE_BLOCK_PAIRS", 2),
            patch.object(core_module, "find_mic", side_effect=bounded_find_mic),
        ):
            core_module._minimum_cross_layer_distance(
                synthetic, 3, max_cross_layer_pairs=21
            )
        self.assertGreater(len(observed_shapes), 1)
        self.assertTrue(all(shape[0] <= 2 for shape in observed_shapes))

    def test_no_match_fails_in_file_workflow(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "distorted.POSCAR"
            path.write_text(
                SUBSTRATE.read_text().replace("2.02 0.0 0.0", "3.0 0.0 0.0")
            )
            with self.assertRaisesRegex(HeterojunctionError, "no candidate"):
                write_candidate_search(
                    FILM,
                    path,
                    Path(temporary) / "candidates.json",
                    max_area_multiple=1,
                    max_length_strain=0.001,
                    max_angle_difference=0.1,
                )

    def test_build_explicit_split_candidate_and_atom_counts(self) -> None:
        film = read_layer(FILM)
        substrate = read_layer(SUBSTRATE)
        candidate = search_candidates(
            film,
            substrate,
            max_area_multiple=1,
            max_length_strain=0.02,
            max_angle_difference=0.1,
        )[0]
        atoms, validation = build_candidate(
            film,
            substrate,
            candidate,
            strain_allocation="split",
            gap=3.2,
            vacuum=20.0,
        )
        self.assertEqual(len(atoms), 2)
        self.assertEqual(validation["total_atom_count"], 2)
        np.testing.assert_array_equal(atoms.arrays["layer_id"], [0, 1])
        self.assertGreaterEqual(
            validation["minimum_cross_layer_distance_angstrom"], 3.2 - 1.0e-10
        )
        self.assertTrue(all(value > 0 for value in validation["film_principal_strain"]))
        self.assertTrue(
            all(value < 0 for value in validation["substrate_principal_strain"])
        )
        _, substrate_policy = build_candidate(
            film,
            substrate,
            candidate,
            strain_allocation="substrate",
            gap=3.2,
            vacuum=20.0,
        )
        np.testing.assert_allclose(
            substrate_policy["substrate_principal_strain"], [0.0, 0.0]
        )

    def test_negative_scale_layer_is_unwrapped_across_z_boundary(self) -> None:
        film = read_layer(BOUNDARY)
        substrate = read_layer(SUBSTRATE)
        np.testing.assert_allclose(film.cell.lengths(), [2.0, 2.0, 20.0])
        candidate = search_candidates(
            film,
            substrate,
            max_area_multiple=1,
            max_length_strain=0.02,
            max_angle_difference=0.1,
        )[0]
        atoms, _ = build_candidate(
            film,
            substrate,
            candidate,
            strain_allocation="split",
            gap=3.2,
            vacuum=20.0,
        )
        self.assertAlmostEqual(atoms.cell.lengths()[2], 25.2)

    def test_ambiguous_z_unwrap_fails_closed(self) -> None:
        film = Atoms(
            "CC",
            scaled_positions=[[0.0, 0.0, 0.25], [0.5, 0.5, 0.75]],
            cell=[2.0, 2.0, 20.0],
            pbc=True,
        )
        substrate = Atoms(
            "Si", scaled_positions=[[0.0, 0.0, 0.5]], cell=[2.0, 2.0, 20.0], pbc=True
        )
        candidate = search_candidates(
            film,
            substrate,
            max_area_multiple=1,
            max_length_strain=0.0,
            max_angle_difference=0.0,
        )[0]
        with self.assertRaisesRegex(HeterojunctionError, "cannot uniquely unwrap"):
            build_candidate(
                film,
                substrate,
                candidate,
                strain_allocation="split",
                gap=3.2,
                vacuum=20.0,
            )

    def test_atom_count_guard_applies_to_search_and_build(self) -> None:
        film = read_layer(FILM)
        substrate = read_layer(SUBSTRATE)
        self.assertEqual(
            search_candidates(
                film,
                substrate,
                max_area_multiple=2,
                max_length_strain=0.02,
                max_total_atoms=1,
            ),
            (),
        )
        candidate = search_candidates(
            film,
            substrate,
            max_area_multiple=1,
            max_length_strain=0.02,
        )[0]
        with self.assertRaisesRegex(HeterojunctionError, "above max_total_atoms"):
            build_candidate(
                film,
                substrate,
                candidate,
                strain_allocation="split",
                gap=3.2,
                vacuum=20.0,
                max_total_atoms=1,
            )

    def test_collision_and_sheared_cells_fail_closed(self) -> None:
        film = read_layer(FILM)
        substrate = read_layer(SUBSTRATE)
        candidate = search_candidates(
            film, substrate, max_area_multiple=1, max_length_strain=0.02
        )[0]
        with self.assertRaisesRegex(HeterojunctionError, "minimum cross-layer"):
            build_candidate(
                film,
                substrate,
                candidate,
                strain_allocation="substrate",
                gap=0.2,
                vacuum=10.0,
                minimum_distance=1.0,
            )
        sheared = Atoms(
            "C",
            positions=[[0, 0, 0]],
            cell=[[2, 0, 0], [0, 2, 0], [1, 0, 10]],
            pbc=True,
        )
        with self.assertRaisesRegex(HeterojunctionError, "sheared-vacuum"):
            search_candidates(sheared, substrate)
        film.set_constraint(FixAtoms(indices=[0]))
        with self.assertRaisesRegex(HeterojunctionError, "selective-dynamics"):
            build_candidate(
                film,
                substrate,
                candidate,
                strain_allocation="substrate",
                gap=3.2,
                vacuum=10.0,
            )

    def test_candidate_digest_binding_round_trip_and_overwrite(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            candidates = root / "candidates.json"
            output = root / "POSCAR"
            search = write_candidate_search(
                FILM,
                SUBSTRATE,
                candidates,
                max_area_multiple=2,
                max_length_strain=0.02,
                max_angle_difference=0.1,
            )
            self.assertGreater(search["candidate_count"], 1)
            manifest = build_from_candidate_file(
                FILM,
                SUBSTRATE,
                candidates,
                0,
                output,
                strain_allocation="split",
                gap=3.2,
                vacuum=20.0,
            )
            self.assertEqual(len(read(output, format="vasp")), 2)
            self.assertEqual(len(manifest["validation"]["layer_id_by_output_index"]), 2)
            stored = json.loads((root / "POSCAR.manifest.json").read_text())
            self.assertEqual(stored["output"]["sha256"], manifest["output"]["sha256"])
            with self.assertRaisesRegex(HeterojunctionError, "overwrite"):
                build_from_candidate_file(
                    FILM,
                    SUBSTRATE,
                    candidates,
                    0,
                    output,
                    strain_allocation="split",
                    gap=3.2,
                    vacuum=20.0,
                )

    def test_atomic_candidate_and_build_pair_publish_roll_back(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            candidates = root / "candidates.json"
            write_candidate_search(
                FILM,
                SUBSTRATE,
                candidates,
                max_area_multiple=1,
                max_length_strain=0.02,
            )
            output = root / "POSCAR"
            sidecar = root / "POSCAR.manifest.json"
            build_from_candidate_file(
                FILM,
                SUBSTRATE,
                candidates,
                0,
                output,
                strain_allocation="split",
                gap=3.2,
                vacuum=20.0,
            )
            old_pair = (output.read_bytes(), sidecar.read_bytes())
            real_replace = core_module.os.replace
            failed = False

            def fail_manifest_publish(source, destination):
                nonlocal failed
                if (
                    not failed
                    and Path(destination) == sidecar
                    and ".tmp-" in Path(source).name
                ):
                    failed = True
                    raise OSError("injected second publish failure")
                return real_replace(source, destination)

            with patch.object(
                core_module.os, "replace", side_effect=fail_manifest_publish
            ):
                with self.assertRaisesRegex(OSError, "second publish"):
                    build_from_candidate_file(
                        FILM,
                        SUBSTRATE,
                        candidates,
                        0,
                        output,
                        strain_allocation="split",
                        gap=3.3,
                        vacuum=20.0,
                        force=True,
                    )
            self.assertEqual((output.read_bytes(), sidecar.read_bytes()), old_pair)

            race_output = root / "race.json"
            with patch.object(core_module.os, "link", side_effect=FileExistsError()):
                with self.assertRaisesRegex(HeterojunctionError, "overwrite"):
                    write_candidate_search(
                        FILM,
                        SUBSTRATE,
                        race_output,
                        max_area_multiple=1,
                        max_length_strain=0.02,
                    )
            self.assertFalse(race_output.exists())
            with patch.object(
                core_module,
                "_write_bytes_fsync",
                side_effect=OSError("injected staging failure"),
            ):
                with self.assertRaisesRegex(OSError, "staging failure"):
                    write_candidate_search(
                        FILM,
                        SUBSTRATE,
                        root / "staging.json",
                        max_area_multiple=1,
                        max_length_strain=0.02,
                    )
            self.assertEqual(list(root.glob(".*.tmp-*")), [])
            self.assertEqual(list(root.glob(".*.backup-*")), [])

    def test_tampered_candidate_matrices_metrics_and_integer_types_are_rejected(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            limited_path = root / "limited.json"
            broad_path = root / "broad.json"
            limited = write_candidate_search(
                FILM,
                SUBSTRATE,
                limited_path,
                max_area_multiple=1,
                max_length_strain=0.02,
                max_angle_difference=0.1,
            )
            broad = write_candidate_search(
                FILM,
                SUBSTRATE,
                broad_path,
                max_area_multiple=2,
                max_length_strain=0.02,
                max_angle_difference=0.1,
            )
            determinant_two = next(
                item for item in broad["candidates"] if item["film_area_multiple"] == 2
            )
            limited["candidates"] = [determinant_two]
            limited["candidate_count"] = 1
            refresh_integrity(limited)
            limited_path.write_text(json.dumps(limited))
            with self.assertRaisesRegex(HeterojunctionError, "max_area_multiple"):
                build_from_candidate_file(
                    FILM,
                    SUBSTRATE,
                    limited_path,
                    0,
                    root / "area.POSCAR",
                    strain_allocation="split",
                    gap=3.2,
                    vacuum=20.0,
                )

    def test_candidate_root_config_order_and_path_aliases_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            malformed = root / "malformed.json"
            malformed.write_text("[]")
            with self.assertRaisesRegex(HeterojunctionError, "root must be an object"):
                build_from_candidate_file(
                    FILM,
                    SUBSTRATE,
                    malformed,
                    0,
                    root / "malformed.POSCAR",
                    strain_allocation="split",
                    gap=3.2,
                    vacuum=20.0,
                )

            candidates_path = root / "candidates.json"
            payload = write_candidate_search(
                FILM,
                SUBSTRATE,
                candidates_path,
                max_area_multiple=2,
                max_length_strain=0.02,
                max_angle_difference=0.1,
            )
            for field in ("max_pair_evaluations", "result_limit"):
                tampered = json.loads(json.dumps(payload))
                tampered["search"][field] += 1
                candidates_path.write_text(json.dumps(tampered))
                with self.assertRaisesRegex(HeterojunctionError, "integrity digest"):
                    build_from_candidate_file(
                        FILM,
                        SUBSTRATE,
                        candidates_path,
                        0,
                        root / f"{field}.POSCAR",
                        strain_allocation="split",
                        gap=3.2,
                        vacuum=20.0,
                    )

            reordered = json.loads(json.dumps(payload))
            reordered["candidates"][0], reordered["candidates"][1] = (
                reordered["candidates"][1],
                reordered["candidates"][0],
            )
            refresh_integrity(reordered)
            candidates_path.write_text(json.dumps(reordered))
            with self.assertRaisesRegex(HeterojunctionError, "recomputed"):
                build_from_candidate_file(
                    FILM,
                    SUBSTRATE,
                    candidates_path,
                    0,
                    root / "order.POSCAR",
                    strain_allocation="split",
                    gap=3.2,
                    vacuum=20.0,
                )

            original_film = FILM.read_bytes()
            with self.assertRaisesRegex(HeterojunctionError, "aliases protected"):
                write_candidate_search(FILM, SUBSTRATE, FILM, force=True)
            symlink_output = root / "film-alias.json"
            symlink_output.symlink_to(FILM)
            with self.assertRaisesRegex(HeterojunctionError, "aliases protected"):
                write_candidate_search(FILM, SUBSTRATE, symlink_output, force=True)

            sidecar_candidate = root / "POSCAR.manifest.json"
            write_candidate_search(
                FILM,
                SUBSTRATE,
                sidecar_candidate,
                max_area_multiple=1,
                max_length_strain=0.02,
            )
            with self.assertRaisesRegex(HeterojunctionError, "candidate input"):
                build_from_candidate_file(
                    FILM,
                    SUBSTRATE,
                    sidecar_candidate,
                    0,
                    root / "POSCAR",
                    strain_allocation="split",
                    gap=3.2,
                    vacuum=20.0,
                    force=True,
                )
            output_alias = root / "structure-alias"
            output_alias.symlink_to(FILM)
            with self.assertRaisesRegex(HeterojunctionError, "aliases protected"):
                build_from_candidate_file(
                    FILM,
                    SUBSTRATE,
                    sidecar_candidate,
                    0,
                    output_alias,
                    strain_allocation="split",
                    gap=3.2,
                    vacuum=20.0,
                    force=True,
                )
            self.assertEqual(FILM.read_bytes(), original_film)

            typed = json.loads(json.dumps(payload))
            typed["candidates"][0]["film_matrix"] = [[1.0, 0], [0, 1]]
            refresh_integrity(typed)
            candidates_path.write_text(json.dumps(typed))
            with self.assertRaisesRegex(HeterojunctionError, "JSON integer"):
                build_from_candidate_file(
                    FILM,
                    SUBSTRATE,
                    candidates_path,
                    0,
                    root / "typed.POSCAR",
                    strain_allocation="split",
                    gap=3.2,
                    vacuum=20.0,
                )

            metric = json.loads(json.dumps(payload))
            metric["candidates"][0]["score"] += 0.25
            refresh_integrity(metric)
            candidates_path.write_text(json.dumps(metric))
            with self.assertRaisesRegex(HeterojunctionError, "recomputed score"):
                build_from_candidate_file(
                    FILM,
                    SUBSTRATE,
                    candidates_path,
                    0,
                    root / "metric.POSCAR",
                    strain_allocation="split",
                    gap=3.2,
                    vacuum=20.0,
                )

    def test_cli_returns_nonzero_for_missing_input(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            status = main(
                ["search", "missing", str(SUBSTRATE), str(Path(temporary) / "out.json")]
            )
            self.assertEqual(status, 2)


if __name__ == "__main__":
    unittest.main()
