# Third-party material

* `nativefoam/data/mechanisms/NH3-33/` (species / reactions / thermo) and `tests/reference/*` are copied from the
  tutorial `1D_NH3_O2_cracking_0.3_detonation` of **detonationFoam** (J. Sun, Y. Wang, B. Tian, Z. Chen,
  https://github.com/JieSun-pku/detonationFoam, GPL-3.0). If you use detonationFoam please cite: J. Sun et al.,
  *detonationFoam: An open-source solver for simulation of gaseous detonation based on OpenFOAM*,
  Computer Physics Communications 292 (2023) 108859. Please also check the original sources of the chemical
  mechanism named by the detonationFoam authors.
* The dictionary layouts follow OpenFOAM-8 tutorials (OpenFOAM Foundation, GPL-3.0).
* The Gmsh reader and polyMesh writer come from the author's `easyddt` project.

nativeFoam is therefore distributed under the **GNU GPL v3** (see `LICENSE`). nativeFoam is an unofficial helper
and is not affiliated with the OpenFOAM Foundation, the detonationFoam authors or Gmsh.
