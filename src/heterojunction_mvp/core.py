"""Candidate search and explicit construction for 2D heterostructures."""

from __future__ import annotations

from bisect import insort
from dataclasses import asdict, dataclass
from hashlib import sha256
from io import StringIO
import json
import os
from pathlib import Path
import tempfile
from typing import Iterator, Literal

import numpy as np
from ase import Atoms
from ase.build import make_supercell
from ase.geometry import find_mic
from ase.io import read, write

SEARCH_SCHEMA = "heterojunction-mvp/candidate-search/v1"
BUILD_MANIFEST_SCHEMA = "heterojunction-mvp/build-manifest/v1"
StrainAllocation = Literal["substrate", "film", "split"]
_TOL = 1.0e-8
_DISTANCE_BLOCK_PAIRS = 65_536


class HeterojunctionError(ValueError):
    """Raised when an input, search, or generated structure is invalid."""


@dataclass(frozen=True)
class MatchCandidate:
    film_matrix: tuple[tuple[int, int], tuple[int, int]]
    substrate_matrix: tuple[tuple[int, int], tuple[int, int]]
    film_area_multiple: int
    substrate_area_multiple: int
    estimated_total_atoms: int
    film_area_angstrom2: float
    substrate_area_angstrom2: float
    maximum_length_strain: float
    angle_difference_degrees: float
    area_relative_mismatch: float
    score: float

    def __post_init__(self) -> None:
        film = _strict_integer_matrix(self.film_matrix, "film matrix")
        substrate = _strict_integer_matrix(self.substrate_matrix, "substrate matrix")
        if film.shape != (2, 2) or substrate.shape != (2, 2):
            raise HeterojunctionError("candidate matrices must be 2 x 2")
        film_det = int(round(np.linalg.det(film)))
        substrate_det = int(round(np.linalg.det(substrate)))
        if film_det <= 0 or substrate_det <= 0:
            raise HeterojunctionError(
                "candidate matrices must have positive determinant"
            )
        if film_det != self.film_area_multiple:
            raise HeterojunctionError("film area multiple does not match its matrix")
        if substrate_det != self.substrate_area_multiple:
            raise HeterojunctionError(
                "substrate area multiple does not match its matrix"
            )
        if (
            isinstance(self.estimated_total_atoms, bool)
            or self.estimated_total_atoms <= 0
        ):
            raise HeterojunctionError("estimated total atom count must be positive")
        numeric = (
            self.film_area_angstrom2,
            self.substrate_area_angstrom2,
            self.maximum_length_strain,
            self.angle_difference_degrees,
            self.area_relative_mismatch,
            self.score,
        )
        if not np.isfinite(numeric).all() or any(value < 0 for value in numeric):
            raise HeterojunctionError(
                "candidate areas and mismatch metrics must be finite and non-negative"
            )

    def to_dict(self) -> dict[str, object]:
        return asdict(self)

    @classmethod
    def from_dict(cls, value: dict[str, object]) -> "MatchCandidate":
        try:
            film_matrix = tuple(
                tuple(_json_integer(v, "film matrix entry") for v in row)
                for row in value["film_matrix"]
            )
            substrate_matrix = tuple(
                tuple(_json_integer(v, "substrate matrix entry") for v in row)
                for row in value["substrate_matrix"]
            )
            if len(film_matrix) != 2 or any(len(row) != 2 for row in film_matrix):
                raise ValueError
            if len(substrate_matrix) != 2 or any(
                len(row) != 2 for row in substrate_matrix
            ):
                raise ValueError
            return cls(
                film_matrix=film_matrix,  # type: ignore[arg-type]
                substrate_matrix=substrate_matrix,  # type: ignore[arg-type]
                film_area_multiple=_json_integer(
                    value["film_area_multiple"], "film area multiple"
                ),
                substrate_area_multiple=_json_integer(
                    value["substrate_area_multiple"], "substrate area multiple"
                ),
                estimated_total_atoms=_json_integer(
                    value["estimated_total_atoms"], "estimated total atoms"
                ),
                film_area_angstrom2=float(value["film_area_angstrom2"]),
                substrate_area_angstrom2=float(value["substrate_area_angstrom2"]),
                maximum_length_strain=float(value["maximum_length_strain"]),
                angle_difference_degrees=float(value["angle_difference_degrees"]),
                area_relative_mismatch=float(value["area_relative_mismatch"]),
                score=float(value["score"]),
            )
        except HeterojunctionError:
            raise
        except (KeyError, TypeError, ValueError) as exc:
            raise HeterojunctionError("candidate record is malformed") from exc


def _positive(value: float, name: str, *, allow_zero: bool = False) -> float:
    parsed = float(value)
    valid = parsed >= 0 if allow_zero else parsed > 0
    if not np.isfinite(parsed) or not valid:
        relation = "non-negative" if allow_zero else "greater than zero"
        raise HeterojunctionError(f"{name} must be finite and {relation}")
    return parsed


def _positive_integer(value: int, name: str, *, maximum: int | None = None) -> int:
    if (
        isinstance(value, bool)
        or not isinstance(value, (int, np.integer))
        or value <= 0
    ):
        raise HeterojunctionError(f"{name} must be a positive integer")
    parsed = int(value)
    if maximum is not None and parsed > maximum:
        raise HeterojunctionError(f"{name} must not exceed {maximum}")
    return parsed


def _json_integer(value: object, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise HeterojunctionError(f"{name} must be a JSON integer")
    return value


def _json_nonnegative_float(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise HeterojunctionError(f"{name} must be a finite JSON number")
    parsed = float(value)
    if not np.isfinite(parsed) or parsed < 0:
        raise HeterojunctionError(f"{name} must be finite and non-negative")
    return parsed


def _strict_integer_matrix(value: object, name: str) -> np.ndarray:
    try:
        rows = tuple(tuple(row) for row in value)  # type: ignore[union-attr]
    except TypeError as exc:
        raise HeterojunctionError(f"{name} must be a 2 x 2 integer matrix") from exc
    if len(rows) != 2 or any(len(row) != 2 for row in rows):
        raise HeterojunctionError(f"{name} must be a 2 x 2 integer matrix")
    for row in rows:
        for entry in row:
            if isinstance(entry, bool) or not isinstance(entry, (int, np.integer)):
                raise HeterojunctionError(f"{name} entries must be exact integers")
    return np.asarray(rows, dtype=int)


def _sha256(path: Path) -> str:
    digest = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _digest_bytes(value: bytes) -> str:
    return sha256(value).hexdigest()


def _payload_digest(value: dict[str, object]) -> str:
    canonical = json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=False
    ).encode("utf-8")
    return _digest_bytes(canonical)


def _resolved_path(path: Path, name: str) -> Path:
    try:
        return path.resolve(strict=False)
    except (OSError, RuntimeError) as exc:
        raise HeterojunctionError(
            f"could not resolve {name} path {path}: {exc}"
        ) from exc


def _paths_alias(left: Path, right: Path) -> bool:
    if _resolved_path(left, "path") == _resolved_path(right, "path"):
        return True
    try:
        return left.exists() and right.exists() and left.samefile(right)
    except OSError as exc:
        raise HeterojunctionError(
            f"could not compare paths {left} and {right}: {exc}"
        ) from exc


def _reject_output_aliases(
    outputs: tuple[tuple[Path, str], ...], protected: tuple[tuple[Path, str], ...]
) -> None:
    for output, output_name in outputs:
        for source, source_name in protected:
            if _paths_alias(output, source):
                raise HeterojunctionError(
                    f"{output_name} path aliases protected {source_name} path: {output}"
                )
    for index, (left, left_name) in enumerate(outputs):
        for right, right_name in outputs[index + 1 :]:
            if _paths_alias(left, right):
                raise HeterojunctionError(
                    f"{left_name} path aliases {right_name} path: {left}"
                )


def _temporary_path(parent: Path, name: str) -> Path:
    descriptor, value = tempfile.mkstemp(prefix=f".{name}.tmp-", dir=parent)
    os.close(descriptor)
    return Path(value)


def _fsync_file(path: Path) -> None:
    with path.open("rb") as stream:
        os.fsync(stream.fileno())


def _write_bytes_fsync(path: Path, value: bytes) -> None:
    with path.open("wb") as stream:
        stream.write(value)
        stream.flush()
        os.fsync(stream.fileno())


def _fsync_directory(path: Path) -> None:
    descriptor = os.open(path, os.O_RDONLY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def _publish_single(temporary: Path, destination: Path, *, force: bool) -> None:
    try:
        if force:
            os.replace(temporary, destination)
        else:
            try:
                os.link(temporary, destination)
            except FileExistsError as exc:
                raise HeterojunctionError(
                    f"refusing to overwrite existing output: {destination}"
                ) from exc
        _fsync_directory(destination.parent)
    finally:
        if os.path.lexists(temporary):
            temporary.unlink()


def _publish_pair(
    temporary_output: Path,
    destination: Path,
    temporary_manifest: Path,
    manifest_path: Path,
    *,
    force: bool,
) -> None:
    targets = (destination, manifest_path)
    temporaries = (temporary_output, temporary_manifest)
    published: list[Path] = []
    backups: dict[Path, Path] = {}
    original_exists = {path: os.path.lexists(path) for path in targets}
    try:
        if not force:
            try:
                for temporary, target in zip(temporaries, targets):
                    os.link(temporary, target)
                    published.append(target)
            except FileExistsError as exc:
                raise HeterojunctionError(
                    f"refusing to overwrite existing output pair: {destination}"
                ) from exc
            _fsync_directory(destination.parent)
            return

        for target in targets:
            if original_exists[target]:
                backup = (
                    target.parent
                    / f".{target.name}.backup-{sha256(os.urandom(16)).hexdigest()}"
                )
                os.replace(target, backup)
                backups[target] = backup
        os.replace(temporary_output, destination)
        os.replace(temporary_manifest, manifest_path)
        _fsync_directory(destination.parent)
    except Exception as publish_error:
        try:
            if not force:
                for target in published:
                    if os.path.lexists(target):
                        target.unlink()
            else:
                for target in targets:
                    backup = backups.get(target)
                    if backup is not None and os.path.lexists(backup):
                        if os.path.lexists(target):
                            target.unlink()
                        os.replace(backup, target)
                    elif not original_exists[target] and os.path.lexists(target):
                        target.unlink()
            _fsync_directory(destination.parent)
        except Exception as rollback_error:
            retained = [str(path) for path in backups.values() if os.path.lexists(path)]
            raise HeterojunctionError(
                "output-pair rollback failed; retained backups: "
                + (", ".join(retained) if retained else "none")
            ) from rollback_error
        raise publish_error
    else:
        for backup in backups.values():
            if os.path.lexists(backup):
                backup.unlink()
        _fsync_directory(destination.parent)
    finally:
        for temporary in temporaries:
            if os.path.lexists(temporary):
                temporary.unlink()


def _stage_and_publish_poscar_pair(
    destination: Path,
    manifest_path: Path,
    atoms: Atoms,
    manifest: dict[str, object],
    *,
    force: bool,
) -> None:
    temporary_output = _temporary_path(destination.parent, destination.name)
    temporary_manifest: Path | None = None
    try:
        temporary_manifest = _temporary_path(destination.parent, manifest_path.name)
        write(
            temporary_output,
            atoms,
            format="vasp",
            direct=True,
            sort=False,
            vasp5=True,
        )
        _fsync_file(temporary_output)
        output_digest = _sha256(temporary_output)
        manifest["output"] = {"path": str(destination), "sha256": output_digest}
        manifest_bytes = (
            json.dumps(manifest, indent=2, sort_keys=True) + "\n"
        ).encode()
        _write_bytes_fsync(temporary_manifest, manifest_bytes)
        parsed_manifest = json.loads(temporary_manifest.read_bytes().decode("utf-8"))
        if parsed_manifest != json.loads(manifest_bytes.decode("utf-8")) or (
            output_digest != _sha256(temporary_output)
        ):
            raise HeterojunctionError(
                "temporary POSCAR/manifest pair failed verification"
            )
        _publish_pair(
            temporary_output,
            destination,
            temporary_manifest,
            manifest_path,
            force=force,
        )
    finally:
        for temporary in (temporary_output, temporary_manifest):
            if temporary is not None and os.path.lexists(temporary):
                temporary.unlink()


def _stable_species_order(atoms: Atoms) -> tuple[Atoms, list[int]]:
    symbols = np.asarray(atoms.get_chemical_symbols(), dtype=str)
    order = np.argsort(symbols, kind="stable")
    ordered = atoms[order]
    return ordered, [int(value) for value in order]


def _surface_frame(atoms: Atoms) -> tuple[np.ndarray, np.ndarray]:
    cell = np.asarray(atoms.cell.array, dtype=float)
    if cell.shape != (3, 3) or not np.isfinite(cell).all():
        raise HeterojunctionError("cell must be a finite 3 x 3 matrix")
    cross = np.cross(cell[0], cell[1])
    area = float(np.linalg.norm(cross))
    if area <= _TOL or abs(float(np.linalg.det(cell))) <= _TOL:
        raise HeterojunctionError(
            "cell must be invertible with a non-zero in-plane area"
        )
    normal = cross / area
    if float(np.dot(cell[2], normal)) < 0:
        normal = -normal
    c_parallel = cell[2] - np.dot(cell[2], normal) * normal
    if np.linalg.norm(c_parallel) > 1.0e-7 * max(np.linalg.norm(cell[2]), 1.0):
        raise HeterojunctionError(
            "the third lattice vector must be parallel to the surface normal; "
            "sheared-vacuum cells are not supported"
        )
    if not np.isfinite(atoms.positions).all() or len(atoms) == 0:
        raise HeterojunctionError("structure must contain finite coordinates and atoms")
    return cell[:2].copy(), normal


def _read_layer_and_digest(path: str | Path) -> tuple[Atoms, str]:
    source = Path(path)
    if not source.is_file():
        raise HeterojunctionError(f"input POSCAR does not exist: {source}")
    try:
        content = source.read_bytes()
        atoms = read(StringIO(content.decode("utf-8")), format="vasp")
    except Exception as exc:
        raise HeterojunctionError(f"could not parse POSCAR {source}: {exc}") from exc
    if not isinstance(atoms, Atoms):
        raise HeterojunctionError("input must contain exactly one structure")
    _surface_frame(atoms)
    atoms.pbc = (True, True, True)
    return atoms, _digest_bytes(content)


def read_layer(path: str | Path) -> Atoms:
    return _read_layer_and_digest(path)[0]


def _hnf_matrices(max_area_multiple: int) -> Iterator[np.ndarray]:
    max_area_multiple = _positive_integer(
        max_area_multiple, "max_area_multiple", maximum=64
    )
    for determinant in range(1, max_area_multiple + 1):
        for a in range(1, determinant + 1):
            if determinant % a:
                continue
            d = determinant // a
            for b in range(d):
                yield np.array([[a, b], [0, d]], dtype=int)


def _reduced_basis(vectors: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    basis = np.asarray(vectors, dtype=float).copy()
    if basis.shape != (2, 3) or not np.isfinite(basis).all():
        raise HeterojunctionError("in-plane lattice must be a finite 2 x 3 matrix")
    transform = np.eye(2, dtype=int)
    for _ in range(128):
        if np.dot(basis[1], basis[1]) + _TOL < np.dot(basis[0], basis[0]):
            # The oriented swap (a, b) -> (b, -a) has determinant +1.
            # A plain row swap would mirror fractional coordinates during build.
            old_basis = basis.copy()
            old_transform = transform.copy()
            basis[0], basis[1] = old_basis[1], -old_basis[0]
            transform[0], transform[1] = old_transform[1], -old_transform[0]
        denominator = float(np.dot(basis[0], basis[0]))
        if denominator <= _TOL:
            raise HeterojunctionError("supercell contains a zero-length vector")
        multiple = int(np.rint(np.dot(basis[0], basis[1]) / denominator))
        if multiple == 0:
            break
        basis[1] -= multiple * basis[0]
        transform[1] -= multiple * transform[0]
    else:
        raise HeterojunctionError("two-dimensional lattice reduction did not converge")
    if round(np.linalg.det(transform)) != 1:
        raise HeterojunctionError(
            "lattice reduction produced a non-orientation-preserving basis"
        )

    # Gauss reduction is not unique: -I, square rotations, and hexagonal
    # automorphisms can leave the Gram matrix unchanged while rotating only one
    # layer's motif. Enumerate the nearby SL(2,Z)-equivalent reduced bases and
    # choose one from its actual Cartesian vectors. The metric part selects a
    # shortest basis; the Cartesian part resolves all remaining automorphisms
    # identically for two representations of the same physical lattice.
    best: tuple[tuple[float, ...], np.ndarray, np.ndarray] | None = None
    for w00 in range(-2, 3):
        for w01 in range(-2, 3):
            for w10 in range(-2, 3):
                for w11 in range(-2, 3):
                    if w00 * w11 - w01 * w10 != 1:
                        continue
                    automorphism = np.array([[w00, w01], [w10, w11]], dtype=int)
                    candidate = automorphism @ basis
                    lengths = np.linalg.norm(candidate, axis=1)
                    if min(lengths) <= _TOL:
                        continue
                    metric_key = (
                        round(float(lengths[0]), 12),
                        round(float(lengths[1]), 12),
                        round(abs(float(np.dot(candidate[0], candidate[1]))), 12),
                    )
                    cartesian_key = tuple(
                        round(float(component), 12)
                        for component in candidate.reshape(-1)
                    )
                    key = metric_key + cartesian_key
                    candidate_transform = automorphism @ transform
                    if best is None or key < best[0]:
                        best = (key, candidate, candidate_transform)
    if best is None or round(np.linalg.det(best[2])) != 1:
        raise HeterojunctionError(
            "lattice reduction could not select an oriented canonical basis"
        )
    return best[1], best[2]


def _canonical_cell_with_transform(
    vectors: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    reduced, transform = _reduced_basis(vectors)
    first, second = reduced
    l1 = float(np.linalg.norm(first))
    l2 = float(np.linalg.norm(second))
    if min(l1, l2) <= _TOL:
        raise HeterojunctionError("supercell contains a zero-length in-plane vector")
    cosine = float(np.clip(np.dot(first, second) / (l1 * l2), -1.0, 1.0))
    angle = float(np.arccos(cosine))
    if abs(np.sin(angle)) <= _TOL:
        raise HeterojunctionError("supercell in-plane vectors are collinear")
    canonical = np.array([[l1, 0.0], [l2 * np.cos(angle), l2 * np.sin(angle)]])
    return canonical, transform


def _canonical_cell(vectors: np.ndarray) -> np.ndarray:
    return _canonical_cell_with_transform(vectors)[0]


def _metrics(cell2: np.ndarray) -> tuple[np.ndarray, float, float]:
    lengths = np.linalg.norm(cell2, axis=1)
    cosine = float(np.clip(np.dot(cell2[0], cell2[1]) / np.prod(lengths), -1.0, 1.0))
    angle = float(np.degrees(np.arccos(cosine)))
    area = abs(float(np.linalg.det(cell2)))
    return lengths, angle, area


def _candidate_rank(candidate: MatchCandidate) -> tuple[object, ...]:
    return (
        candidate.score,
        candidate.maximum_length_strain,
        candidate.angle_difference_degrees,
        candidate.film_area_multiple + candidate.substrate_area_multiple,
        candidate.film_matrix,
        candidate.substrate_matrix,
    )


def _candidate_from_matrices(
    film: Atoms,
    substrate: Atoms,
    film_matrix: np.ndarray,
    substrate_matrix: np.ndarray,
) -> MatchCandidate:
    film_vectors, _ = _surface_frame(film)
    substrate_vectors, _ = _surface_frame(substrate)
    film_cell = _canonical_cell(film_matrix @ film_vectors)
    substrate_cell = _canonical_cell(substrate_matrix @ substrate_vectors)
    film_lengths, film_angle, film_area = _metrics(film_cell)
    substrate_lengths, substrate_angle, substrate_area = _metrics(substrate_cell)
    denominator = (film_lengths + substrate_lengths) / 2.0
    length_strain = float(
        np.max(np.abs(film_lengths - substrate_lengths) / denominator)
    )
    angle_difference = abs(film_angle - substrate_angle)
    area_mismatch = abs(film_area - substrate_area) / (
        (film_area + substrate_area) / 2.0
    )
    film_det = int(round(np.linalg.det(film_matrix)))
    substrate_det = int(round(np.linalg.det(substrate_matrix)))
    estimated_atoms = film_det * len(film) + substrate_det * len(substrate)
    score = (
        length_strain
        + angle_difference / 180.0
        + area_mismatch
        + 1.0e-6 * (film_det + substrate_det)
    )
    return MatchCandidate(
        film_matrix=tuple(tuple(int(v) for v in row) for row in film_matrix),  # type: ignore[arg-type]
        substrate_matrix=tuple(tuple(int(v) for v in row) for row in substrate_matrix),  # type: ignore[arg-type]
        film_area_multiple=film_det,
        substrate_area_multiple=substrate_det,
        estimated_total_atoms=estimated_atoms,
        film_area_angstrom2=film_area,
        substrate_area_angstrom2=substrate_area,
        maximum_length_strain=length_strain,
        angle_difference_degrees=angle_difference,
        area_relative_mismatch=area_mismatch,
        score=score,
    )


def _precomputed_matrix_entries(
    atoms: Atoms, matrices: tuple[np.ndarray, ...], max_total_atoms: int
) -> list[tuple[np.ndarray, int, np.ndarray, float, float]]:
    vectors, _ = _surface_frame(atoms)
    entries: list[tuple[np.ndarray, int, np.ndarray, float, float]] = []
    for matrix in matrices:
        determinant = int(round(np.linalg.det(matrix)))
        if determinant * len(atoms) > max_total_atoms:
            continue
        lengths, angle, area = _metrics(_canonical_cell(matrix @ vectors))
        entries.append((matrix, determinant, lengths, angle, area))
    return entries


def _candidate_from_entries(
    film: Atoms,
    substrate: Atoms,
    film_entry: tuple[np.ndarray, int, np.ndarray, float, float],
    substrate_entry: tuple[np.ndarray, int, np.ndarray, float, float],
) -> MatchCandidate:
    film_matrix, film_det, film_lengths, film_angle, film_area = film_entry
    (
        substrate_matrix,
        substrate_det,
        substrate_lengths,
        substrate_angle,
        substrate_area,
    ) = substrate_entry
    denominator = (film_lengths + substrate_lengths) / 2.0
    length_strain = float(
        np.max(np.abs(film_lengths - substrate_lengths) / denominator)
    )
    angle_difference = abs(film_angle - substrate_angle)
    area_mismatch = abs(film_area - substrate_area) / (
        (film_area + substrate_area) / 2.0
    )
    estimated_atoms = film_det * len(film) + substrate_det * len(substrate)
    score = (
        length_strain
        + angle_difference / 180.0
        + area_mismatch
        + 1.0e-6 * (film_det + substrate_det)
    )
    return MatchCandidate(
        film_matrix=tuple(tuple(int(v) for v in row) for row in film_matrix),  # type: ignore[arg-type]
        substrate_matrix=tuple(tuple(int(v) for v in row) for row in substrate_matrix),  # type: ignore[arg-type]
        film_area_multiple=film_det,
        substrate_area_multiple=substrate_det,
        estimated_total_atoms=estimated_atoms,
        film_area_angstrom2=film_area,
        substrate_area_angstrom2=substrate_area,
        maximum_length_strain=length_strain,
        angle_difference_degrees=angle_difference,
        area_relative_mismatch=area_mismatch,
        score=score,
    )


def search_candidates(
    film: Atoms,
    substrate: Atoms,
    *,
    max_area_multiple: int = 8,
    max_length_strain: float = 0.03,
    max_angle_difference: float = 1.0,
    max_total_atoms: int = 20_000,
    max_pair_evaluations: int = 250_000,
    max_cross_layer_pairs: int = 4_000_000,
    limit: int = 50,
) -> tuple[MatchCandidate, ...]:
    """Enumerate and rank all HNF pairs within the supplied geometric limits."""
    length_limit = _positive(max_length_strain, "max_length_strain", allow_zero=True)
    angle_limit = _positive(
        max_angle_difference, "max_angle_difference", allow_zero=True
    )
    limit = _positive_integer(limit, "limit")
    max_total_atoms = _positive_integer(max_total_atoms, "max_total_atoms")
    max_pair_evaluations = _positive_integer(
        max_pair_evaluations, "max_pair_evaluations"
    )
    max_cross_layer_pairs = _positive_integer(
        max_cross_layer_pairs, "max_cross_layer_pairs"
    )
    matrices = tuple(_hnf_matrices(max_area_multiple))
    film_entries = _precomputed_matrix_entries(film, matrices, max_total_atoms)
    substrate_entries = _precomputed_matrix_entries(
        substrate, matrices, max_total_atoms
    )
    pair_count = len(film_entries) * len(substrate_entries)
    if pair_count > max_pair_evaluations:
        raise HeterojunctionError(
            f"search requires {pair_count} pair evaluations, above "
            f"max_pair_evaluations={max_pair_evaluations}"
        )

    ranked: list[tuple[tuple[object, ...], int, MatchCandidate]] = []
    sequence = 0
    for film_entry in film_entries:
        for substrate_entry in substrate_entries:
            candidate = _candidate_from_entries(
                film, substrate, film_entry, substrate_entry
            )
            if candidate.estimated_total_atoms > max_total_atoms:
                continue
            cross_layer_pairs = (
                candidate.film_area_multiple
                * len(film)
                * candidate.substrate_area_multiple
                * len(substrate)
            )
            if cross_layer_pairs > max_cross_layer_pairs:
                continue
            if candidate.maximum_length_strain > length_limit + _TOL:
                continue
            if candidate.angle_difference_degrees > angle_limit + _TOL:
                continue
            insort(ranked, (_candidate_rank(candidate), sequence, candidate))
            sequence += 1
            if len(ranked) > limit:
                ranked.pop()
    return tuple(item[2] for item in ranked)


def write_candidate_search(
    film_path: str | Path,
    substrate_path: str | Path,
    output_path: str | Path,
    *,
    max_area_multiple: int = 8,
    max_length_strain: float = 0.03,
    max_angle_difference: float = 1.0,
    max_total_atoms: int = 20_000,
    max_pair_evaluations: int = 250_000,
    max_cross_layer_pairs: int = 4_000_000,
    limit: int = 50,
    force: bool = False,
) -> dict[str, object]:
    film_source, substrate_source, destination = (
        Path(film_path),
        Path(substrate_path),
        Path(output_path),
    )
    _reject_output_aliases(
        ((destination, "candidate output"),),
        ((film_source, "film input"), (substrate_source, "substrate input")),
    )
    if not force and os.path.lexists(destination):
        raise HeterojunctionError(
            f"refusing to overwrite existing output: {destination}"
        )
    film, film_digest = _read_layer_and_digest(film_source)
    substrate, substrate_digest = _read_layer_and_digest(substrate_source)
    candidates = search_candidates(
        film,
        substrate,
        max_area_multiple=max_area_multiple,
        max_length_strain=max_length_strain,
        max_angle_difference=max_angle_difference,
        max_total_atoms=max_total_atoms,
        max_pair_evaluations=max_pair_evaluations,
        max_cross_layer_pairs=max_cross_layer_pairs,
        limit=limit,
    )
    if not candidates:
        raise HeterojunctionError("no candidate passes the requested mismatch limits")
    payload: dict[str, object] = {
        "schema": SEARCH_SCHEMA,
        "film": {"path": str(film_source), "sha256": film_digest},
        "substrate": {
            "path": str(substrate_source),
            "sha256": substrate_digest,
        },
        "search": {
            "max_area_multiple": max_area_multiple,
            "max_length_strain": max_length_strain,
            "max_angle_difference_degrees": max_angle_difference,
            "max_total_atoms": max_total_atoms,
            "max_pair_evaluations": max_pair_evaluations,
            "max_cross_layer_pairs": max_cross_layer_pairs,
            "result_limit": limit,
            "method": "positive-orientation-2d-HNF-reduced-basis",
        },
        "candidate_count": len(candidates),
        "candidates": [candidate.to_dict() for candidate in candidates],
    }
    payload["integrity_sha256"] = _payload_digest(payload)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = _temporary_path(destination.parent, destination.name)
    payload_bytes = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode()
    try:
        _write_bytes_fsync(temporary, payload_bytes)
        if json.loads(temporary.read_bytes().decode("utf-8")) != json.loads(
            payload_bytes.decode("utf-8")
        ):
            raise HeterojunctionError("temporary candidate output failed verification")
        _publish_single(temporary, destination, force=force)
    finally:
        if os.path.lexists(temporary):
            temporary.unlink()
    return payload


def _matrix3(matrix2: tuple[tuple[int, int], tuple[int, int]]) -> np.ndarray:
    matrix = _strict_integer_matrix(matrix2, "candidate matrix")
    if matrix.shape != (2, 2) or int(round(np.linalg.det(matrix))) <= 0:
        raise HeterojunctionError("candidate matrices must have positive determinant")
    result = np.eye(3, dtype=int)
    result[:2, :2] = matrix
    return result


def _assert_candidate_matches(
    recorded: MatchCandidate, recomputed: MatchCandidate
) -> None:
    exact_fields = (
        "film_matrix",
        "substrate_matrix",
        "film_area_multiple",
        "substrate_area_multiple",
        "estimated_total_atoms",
    )
    for field in exact_fields:
        if getattr(recorded, field) != getattr(recomputed, field):
            raise HeterojunctionError(
                f"candidate record does not match recomputed {field}"
            )
    float_fields = (
        "film_area_angstrom2",
        "substrate_area_angstrom2",
        "maximum_length_strain",
        "angle_difference_degrees",
        "area_relative_mismatch",
        "score",
    )
    for field in float_fields:
        if not np.isclose(
            getattr(recorded, field),
            getattr(recomputed, field),
            rtol=1.0e-11,
            atol=1.0e-12,
        ):
            raise HeterojunctionError(
                f"candidate record does not match recomputed {field}"
            )


def _principal_strain(source: np.ndarray, target: np.ndarray) -> list[float]:
    deformation = np.linalg.solve(source, target)
    singular = np.linalg.svd(deformation, compute_uv=False)
    return [float(value - 1.0) for value in singular]


def _unwrapped_normal_heights(atoms: Atoms, normal: np.ndarray) -> np.ndarray:
    if len(atoms) == 1:
        return np.zeros(1, dtype=float)
    fractional_z = np.mod(atoms.get_scaled_positions(wrap=False)[:, 2], 1.0)
    order = np.argsort(fractional_z, kind="stable")
    sorted_z = fractional_z[order]
    gaps = np.diff(np.concatenate((sorted_z, [sorted_z[0] + 1.0])))
    largest = float(np.max(gaps))
    winners = np.flatnonzero(np.isclose(gaps, largest, rtol=0.0, atol=1.0e-10))
    if len(winners) != 1 or largest <= _TOL:
        raise HeterojunctionError(
            "cannot uniquely unwrap the layer along z: the largest vacuum gap "
            "is absent or tied"
        )
    start = sorted_z[(int(winners[0]) + 1) % len(sorted_z)]
    normal_length = float(np.dot(atoms.cell.array[2], normal))
    if normal_length <= _TOL:
        raise HeterojunctionError("third lattice vector has no positive normal length")
    return np.mod(fractional_z - start, 1.0) * normal_length


def _layer_positions(
    atoms: Atoms, target_cell: np.ndarray, basis_transform: np.ndarray
) -> tuple[np.ndarray, np.ndarray, float]:
    _, normal = _surface_frame(atoms)
    fractional = atoms.get_scaled_positions(wrap=False)
    reduced_fractional = fractional[:, :2] @ np.linalg.inv(basis_transform)
    in_plane = np.outer(
        np.mod(reduced_fractional[:, 0], 1.0), target_cell[0]
    ) + np.outer(np.mod(reduced_fractional[:, 1], 1.0), target_cell[1])
    heights = _unwrapped_normal_heights(atoms, normal)
    return in_plane, heights, float(np.ptp(heights))


def _minimum_cross_layer_distance(
    atoms: Atoms, split: int, *, max_cross_layer_pairs: int
) -> float:
    max_cross_layer_pairs = _positive_integer(
        max_cross_layer_pairs, "max_cross_layer_pairs"
    )
    bottom = atoms.positions[:split]
    top = atoms.positions[split:]
    pair_count = len(bottom) * len(top)
    if pair_count > max_cross_layer_pairs:
        raise HeterojunctionError(
            f"cross-layer distance check requires {pair_count} pairs, above "
            f"max_cross_layer_pairs={max_cross_layer_pairs}"
        )
    if pair_count == 0:
        raise HeterojunctionError("could not compute finite cross-layer distances")
    top_block_size = min(len(top), _DISTANCE_BLOCK_PAIRS)
    bottom_block_size = max(1, _DISTANCE_BLOCK_PAIRS // top_block_size)
    minimum = np.inf
    for bottom_start in range(0, len(bottom), bottom_block_size):
        bottom_block = bottom[bottom_start : bottom_start + bottom_block_size]
        for top_start in range(0, len(top), top_block_size):
            top_block = top[top_start : top_start + top_block_size]
            vectors = top_block[None, :, :] - bottom_block[:, None, :]
            _, distances = find_mic(
                vectors.reshape((-1, 3)), atoms.cell.array, pbc=(True, True, True)
            )
            if distances.size == 0 or not np.isfinite(distances).all():
                raise HeterojunctionError(
                    "could not compute finite cross-layer distances"
                )
            minimum = min(minimum, float(np.min(distances)))
    return float(minimum)


def build_candidate(
    film: Atoms,
    substrate: Atoms,
    candidate: MatchCandidate,
    *,
    strain_allocation: StrainAllocation,
    gap: float,
    vacuum: float,
    minimum_distance: float = 1.0,
    max_total_atoms: int = 20_000,
    max_cross_layer_pairs: int = 4_000_000,
) -> tuple[Atoms, dict[str, object]]:
    gap = _positive(gap, "gap")
    vacuum = _positive(vacuum, "vacuum")
    minimum_distance = _positive(minimum_distance, "minimum_distance")
    max_total_atoms = _positive_integer(max_total_atoms, "max_total_atoms")
    max_cross_layer_pairs = _positive_integer(
        max_cross_layer_pairs, "max_cross_layer_pairs"
    )
    if strain_allocation not in ("substrate", "film", "split"):
        raise HeterojunctionError(
            "strain_allocation must be one of: substrate, film, split"
        )
    if film.constraints or substrate.constraints:
        raise HeterojunctionError(
            "selective-dynamics constraints are not yet supported during supercell "
            "construction; remove them explicitly or use unconstrained monolayer inputs"
        )
    recomputed = _candidate_from_matrices(
        film,
        substrate,
        _strict_integer_matrix(candidate.film_matrix, "film matrix"),
        _strict_integer_matrix(candidate.substrate_matrix, "substrate matrix"),
    )
    _assert_candidate_matches(candidate, recomputed)
    candidate = recomputed
    expected_atoms = candidate.film_area_multiple * len(
        film
    ) + candidate.substrate_area_multiple * len(substrate)
    if expected_atoms != candidate.estimated_total_atoms:
        raise HeterojunctionError(
            "candidate atom-count estimate does not match the current inputs"
        )
    if expected_atoms > max_total_atoms:
        raise HeterojunctionError(
            f"candidate would create {expected_atoms} atoms, above max_total_atoms="
            f"{max_total_atoms}"
        )
    substrate_atoms = candidate.substrate_area_multiple * len(substrate)
    film_atoms = candidate.film_area_multiple * len(film)
    cross_layer_pairs = substrate_atoms * film_atoms
    if cross_layer_pairs > max_cross_layer_pairs:
        raise HeterojunctionError(
            f"cross-layer distance check requires {cross_layer_pairs} pairs, above "
            f"max_cross_layer_pairs={max_cross_layer_pairs}"
        )
    film_supercell = make_supercell(film, _matrix3(candidate.film_matrix))
    substrate_supercell = make_supercell(
        substrate, _matrix3(candidate.substrate_matrix)
    )
    film_source, film_basis_transform = _canonical_cell_with_transform(
        np.asarray(film_supercell.cell.array[:2])
    )
    substrate_source, substrate_basis_transform = _canonical_cell_with_transform(
        np.asarray(substrate_supercell.cell.array[:2])
    )
    if strain_allocation == "substrate":
        target2 = substrate_source
    elif strain_allocation == "film":
        target2 = film_source
    else:
        target2 = (film_source + substrate_source) / 2.0
    target3 = np.column_stack((target2, np.zeros(2)))
    substrate_inplane, substrate_heights, substrate_thickness = _layer_positions(
        substrate_supercell, target3, substrate_basis_transform
    )
    film_inplane, film_heights, film_thickness = _layer_positions(
        film_supercell, target3, film_basis_transform
    )
    normal = np.array([0.0, 0.0, 1.0])
    substrate_floor = vacuum / 2.0
    film_floor = substrate_floor + substrate_thickness + gap
    substrate_positions = substrate_inplane + np.outer(
        substrate_floor + substrate_heights, normal
    )
    film_positions = film_inplane + np.outer(film_floor + film_heights, normal)
    height = vacuum + substrate_thickness + film_thickness + gap
    result = Atoms(
        symbols=substrate_supercell.get_chemical_symbols()
        + film_supercell.get_chemical_symbols(),
        positions=np.vstack((substrate_positions, film_positions)),
        cell=np.vstack((target3, normal * height)),
        pbc=(True, True, True),
    )
    split = len(substrate_supercell)
    result.new_array(
        "layer_id",
        np.concatenate(
            (np.zeros(split, dtype=int), np.ones(len(film_supercell), dtype=int))
        ),
    )
    distance = _minimum_cross_layer_distance(
        result, split, max_cross_layer_pairs=max_cross_layer_pairs
    )
    if distance + 1.0e-10 < minimum_distance:
        raise HeterojunctionError(
            f"minimum cross-layer distance {distance:.6f} A is below the "
            f"configured limit {minimum_distance:.6f} A"
        )
    validation: dict[str, object] = {
        "candidate": candidate.to_dict(),
        "strain_allocation": strain_allocation,
        "film_principal_strain": _principal_strain(film_source, target2),
        "substrate_principal_strain": _principal_strain(substrate_source, target2),
        "gap_angstrom": gap,
        "vacuum_angstrom": vacuum,
        "minimum_cross_layer_distance_angstrom": distance,
        "minimum_distance_limit_angstrom": minimum_distance,
        "max_cross_layer_pairs": max_cross_layer_pairs,
        "cross_layer_pair_count": cross_layer_pairs,
        "film_atom_count": len(film_supercell),
        "substrate_atom_count": len(substrate_supercell),
        "total_atom_count": len(result),
        "target_in_plane_cell_angstrom": target2.tolist(),
    }
    return result, validation


def build_from_candidate_file(
    film_path: str | Path,
    substrate_path: str | Path,
    candidate_path: str | Path,
    candidate_index: int,
    output_path: str | Path,
    *,
    strain_allocation: StrainAllocation,
    gap: float,
    vacuum: float,
    minimum_distance: float = 1.0,
    max_total_atoms: int = 20_000,
    max_cross_layer_pairs: int = 4_000_000,
    force: bool = False,
) -> dict[str, object]:
    film_source = Path(film_path)
    substrate_source = Path(substrate_path)
    candidate_source = Path(candidate_path)
    destination = Path(output_path)
    manifest_path = destination.with_name(destination.name + ".manifest.json")
    _reject_output_aliases(
        ((destination, "structure output"), (manifest_path, "build manifest")),
        (
            (film_source, "film input"),
            (substrate_source, "substrate input"),
            (candidate_source, "candidate input"),
        ),
    )
    if not force and (destination.exists() or manifest_path.exists()):
        raise HeterojunctionError(
            f"refusing to overwrite existing output: {destination}"
        )
    try:
        candidate_bytes = candidate_source.read_bytes()
        search = json.loads(candidate_bytes.decode("utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise HeterojunctionError(f"could not read candidate file: {exc}") from exc
    if not isinstance(search, dict):
        raise HeterojunctionError("candidate JSON root must be an object")
    expected_root_fields = {
        "schema",
        "film",
        "substrate",
        "search",
        "candidate_count",
        "candidates",
        "integrity_sha256",
    }
    if set(search) != expected_root_fields:
        raise HeterojunctionError(
            "candidate file root fields are incomplete or unsupported"
        )
    integrity_digest = search.get("integrity_sha256")
    if not isinstance(integrity_digest, str):
        raise HeterojunctionError("candidate integrity digest is missing")
    unsigned_search = dict(search)
    del unsigned_search["integrity_sha256"]
    if _payload_digest(unsigned_search) != integrity_digest:
        raise HeterojunctionError(
            "candidate file integrity digest does not match its content"
        )
    if search.get("schema") != SEARCH_SCHEMA:
        raise HeterojunctionError("candidate file has an unsupported schema")
    film_record = search.get("film")
    substrate_record = search.get("substrate")
    if not isinstance(film_record, dict) or not isinstance(substrate_record, dict):
        raise HeterojunctionError("candidate input records are malformed")
    search_config = search.get("search")
    if not isinstance(search_config, dict):
        raise HeterojunctionError("candidate search configuration is missing")
    expected_search_fields = {
        "max_area_multiple",
        "max_length_strain",
        "max_angle_difference_degrees",
        "max_total_atoms",
        "max_pair_evaluations",
        "max_cross_layer_pairs",
        "result_limit",
        "method",
    }
    if set(search_config) != expected_search_fields:
        raise HeterojunctionError(
            "candidate search configuration fields are incomplete or unsupported"
        )
    max_area_multiple = _json_integer(
        search_config.get("max_area_multiple"), "max_area_multiple"
    )
    _positive_integer(max_area_multiple, "max_area_multiple", maximum=64)
    length_limit = _json_nonnegative_float(
        search_config.get("max_length_strain"), "max_length_strain"
    )
    angle_limit = _json_nonnegative_float(
        search_config.get("max_angle_difference_degrees"),
        "max_angle_difference_degrees",
    )
    search_max_atoms = _json_integer(
        search_config.get("max_total_atoms"), "max_total_atoms"
    )
    _positive_integer(search_max_atoms, "max_total_atoms")
    pair_limit = _json_integer(
        search_config.get("max_pair_evaluations"), "max_pair_evaluations"
    )
    _positive_integer(pair_limit, "max_pair_evaluations")
    search_cross_pair_limit = _json_integer(
        search_config.get("max_cross_layer_pairs"), "max_cross_layer_pairs"
    )
    _positive_integer(search_cross_pair_limit, "max_cross_layer_pairs")
    result_limit = _json_integer(search_config.get("result_limit"), "result_limit")
    _positive_integer(result_limit, "result_limit")
    if search_config.get("method") != "positive-orientation-2d-HNF-reduced-basis":
        raise HeterojunctionError("candidate search method is unsupported")
    candidates = search.get("candidates")
    if (
        isinstance(candidate_index, bool)
        or not isinstance(candidate_index, (int, np.integer))
        or candidate_index < 0
        or not isinstance(candidates, list)
    ):
        raise HeterojunctionError("candidate index or candidate list is invalid")
    if candidate_index < 0 or candidate_index >= len(candidates):
        raise HeterojunctionError("candidate index is out of range")
    if _json_integer(search.get("candidate_count"), "candidate_count") != len(
        candidates
    ):
        raise HeterojunctionError("candidate_count does not match candidate list")
    recorded_candidates = tuple(MatchCandidate.from_dict(value) for value in candidates)
    if any(
        max(item.film_area_multiple, item.substrate_area_multiple) > max_area_multiple
        for item in recorded_candidates
    ):
        raise HeterojunctionError("candidate matrix exceeds search max_area_multiple")

    # Expensive input parsing and search recomputation happen only after all
    # path, schema, integrity, type, and resource-limit checks above pass.
    film, film_digest = _read_layer_and_digest(film_source)
    substrate, substrate_digest = _read_layer_and_digest(substrate_source)
    if film_record.get("sha256") != film_digest:
        raise HeterojunctionError(
            "film input does not match the candidate search digest"
        )
    if substrate_record.get("sha256") != substrate_digest:
        raise HeterojunctionError(
            "substrate input does not match the candidate search digest"
        )
    recomputed_candidates = search_candidates(
        film,
        substrate,
        max_area_multiple=max_area_multiple,
        max_length_strain=length_limit,
        max_angle_difference=angle_limit,
        max_total_atoms=search_max_atoms,
        max_pair_evaluations=pair_limit,
        max_cross_layer_pairs=search_cross_pair_limit,
        limit=result_limit,
    )
    if len(recorded_candidates) != len(recomputed_candidates):
        raise HeterojunctionError("candidate list does not match a recomputed search")
    for recorded, recomputed in zip(recorded_candidates, recomputed_candidates):
        _assert_candidate_matches(recorded, recomputed)
    candidate = recomputed_candidates[candidate_index]
    atoms, validation = build_candidate(
        film,
        substrate,
        candidate,
        strain_allocation=strain_allocation,
        gap=gap,
        vacuum=vacuum,
        minimum_distance=minimum_distance,
        max_total_atoms=max_total_atoms,
        max_cross_layer_pairs=max_cross_layer_pairs,
    )
    destination.parent.mkdir(parents=True, exist_ok=True)
    output_atoms, source_indices = _stable_species_order(atoms)
    validation["source_index_by_output_index"] = source_indices
    validation["layer_id_by_output_index"] = [
        int(value) for value in output_atoms.arrays["layer_id"]
    ]
    manifest: dict[str, object] = {
        "schema": BUILD_MANIFEST_SCHEMA,
        "candidate_source": {
            "path": str(candidate_source),
            "sha256": _digest_bytes(candidate_bytes),
            "index": candidate_index,
        },
        "film": {"path": str(film_source), "sha256": film_digest},
        "substrate": {
            "path": str(substrate_source),
            "sha256": substrate_digest,
        },
        "validation": validation,
    }
    _stage_and_publish_poscar_pair(
        destination,
        manifest_path,
        output_atoms,
        manifest,
        force=force,
    )
    return manifest
