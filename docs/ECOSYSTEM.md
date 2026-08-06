# Ecosystem comparison and applications

## Prior and adjacent tools

- [ASE VASP I/O and structure tools](https://wiki.fysik.dtu.dk/ase/ase/io/formatoptions.html#vasp) provide the maintained file parser/writer and supercell primitives used here.
- [pymatgen interface analysis](https://pymatgen.org/pymatgen.analysis.interfaces.html) implements the Zur--McGill lattice-matching method and coherent interface builders with termination handling. It is broader than this repository and should be preferred for general crystalline film/substrate interfaces.
- [Twister](https://arxiv.org/abs/2102.07884) uses coincidence lattices to construct commensurate moire superlattices and provides relaxation interfaces. This MVP does not reproduce its twist-angle or relaxation capabilities.
- [atomate2](https://materialsproject.github.io/atomate2/user/index.html) provides composable, provenance-rich first-principles workflows and high-throughput execution. It is a downstream orchestration target, not a lattice matcher.

## Current differentiator

The engineering alpha is intentionally narrow: a transparent HNF candidate list, explicit strain allocation, digest-bound selection, geometric construction, and machine-readable validation. That makes candidate decisions reviewable and prevents the historical behavior of silently using the first numerical match.

## Candidate applications

The output can seed independently validated workflows for lattice-matched van der Waals heterostructures, screening of strain/area tradeoffs, interface electronic calculations, and comparison of multiple commensurate candidates. Future work may add twist enumeration, symmetry-based deduplication, elasticity-aware ranking, registry enumeration, and workflow-engine adapters. Those capabilities require dedicated reference datasets and should not be inferred from the current engineering alpha.
