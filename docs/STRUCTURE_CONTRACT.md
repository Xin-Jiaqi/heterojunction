# Structure contract and interoperability

The runtime adapter is ASE `Atoms`. The public boundary is:

- all lengths use angstrom;
- lattice vectors are rows of a 3 x 3 matrix;
- fractional positions obey `fractional @ lattice`;
- input and output cells have two periodic in-plane vectors and a surface-normal third vector;
- supercells are generated only by explicit positive-determinant integer matrices;
- in-plane comparison enumerates nearby orientation-preserving reduced bases and selects a unique Cartesian representative, so positive-determinant unimodular changes do not rotate or mirror one layer's motif independently;
- output POSCAR files use Direct coordinates and grouped species;
- every build is bound to the exact candidate file and exact source-file SHA-256 digests.

Before allocation, build validates path separation, schema, exact configuration fields, integer types, integrity digest, and resource limits. It then replays the complete search from the parsed input bytes and requires every candidate and its order to agree. Cross-layer distance evaluation rejects more than `max_cross_layer_pairs` pairs before allocating vectors and processes accepted pairs in blocks of at most 65,536. Candidate and build manifests record the configured ceiling and actual pair count.

Output and derived manifest paths may not alias film, substrate, or candidate inputs through spelling, symbolic links, or existing hard links. Candidate JSON uses same-directory staged fsync and atomic publish. POSCAR/manifest pairs are staged, fsynced, verified, and rolled back together on Python exceptions. The content digest detects edits but is not a cryptographic signature or authorization mechanism.

These invariants align with `materials-structure-core`, but this repository does not copy that package's immutable model or canonical hash implementation. A future adapter should accept verified `StructureRecord` inputs and add their identities to the build manifest. The current file digests establish byte integrity only.
