# Legacy heterojunction scripts

The original Python 2 heterostructure generator and ad-hoc POSCAR concatenator are retained here as historical evidence. They are not installed by `heterojunction-mvp`.

The old path assumes fixed POSCAR line layouts, often reads only one species count, takes the first exact lattice match, uses Python 2 print and `rU` syntax, creates temporary files in the working directory, and has no robust scale-factor, strain, gap, vacuum, collision, composition, or provenance validation. The concatenation script can combine coordinates expressed against different cells without proving that they share a basis.

Do not treat output from these files as validated. Any historical result should be reconstructed from its original inputs and compared with independently reviewed software and relaxed reference structures.

`requirements.txt` documents the unpinned NumPy dependency used by the historical generator. It is intentionally separate from the modern package dependency set.

Unrelated electronic-structure notes, personal workstation paths, and a third-party C2DB example without a repository-compatible license are intentionally excluded from this release branch. They are not needed to inspect or validate the heterojunction workflow.
