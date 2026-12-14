# TB-tbG: tight-binding solver for twisted bilayer graphene

TB-tbG is an MPI-parallel Fortran program that computes electronic properties of twisted bilayer graphene (tbG) and related graphene structures from an atomistic tight-binding model:

- **Band structure** along a k-path.
- **Density of states (DOS)** on a k-mesh with Gaussian broadening.
- **Electron energy loss spectrum (EELS)**: the loss function -Im[1/ε(q,ω)] in the random phase approximation.

The unit cell can be of any size, from a two-atom primitive cell to moiré cells with more than 10⁴ atoms. Structures are read in VASP POSCAR format and k-points in VASP KPOINTS format. Calculations are configured with a keyword file (`input.in`).

## 1. Build

Requirements: Intel oneAPI Fortran with Intel MPI (`mpiifx`), Intel MKL, and `make`.

```bash
git clone https://github.com/gawcista/TB-tbG.git
cd TB-tbG
make            # parallel builds (make -j) are supported
```

This produces the executable `tbsolver`. Object and module files go to `build/`; `make clean` removes both.

Default settings in the Makefile:

- Compiler: `mpiifx`
- Flags: `-O2 -qmkl -qopenmp -module build -Ibuild -xHost`

The source avoids vendor extensions (`ifx -stand f18` reports only two obsolescent `character*1` declarations in `src/interface.f90`). Another compiler needs an MPI library that provides the `mpi_f08` module and a LAPACK/BLAS library, with `FC`, `FFLAGS` and `LDFLAGS` passed on the `make` command line. Such a build has not been tested.

## 2. Running

```bash
mpirun -n 4 ./tbsolver              # reads input.in
mpirun -n 4 ./tbsolver input.dos    # reads the named input file
```

k-points are distributed over MPI ranks. Each rank diagonalizes with threaded MKL, so set the thread count to match the cores available per rank, for example for a pure MPI run:

```bash
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
```

A run needs three files:

1. An input file with keywords (Section 4).
2. A structure file in POSCAR format (`FPOSCAR`, default `cont.vasp`), in direct or Cartesian coordinates. The first two lattice vectors must lie in the xy plane, and the layers are stacked along z, which is treated as non-periodic.
3. A k-point file (`FKPOINTS`, default `KPOINTS`; Section 5). A band job without `FKPOINTS` uses the built-in path Γ-K-M-Γ with 10 points per segment.

## 3. Model and conventions

Energies are in eV, lengths in Å, wave vectors in Å⁻¹ (the factor 2π is included).

### 3.1 Hamiltonian

Each carbon atom carries one p_z orbital. The hopping between two atoms separated by **r** follows the Slater-Koster form of Trambly de Laissardière, Mayou and Magaud [1], also used by Moon and Koshino [2]. The reference lengths a and d0 are those of the relaxed structures used during development rather than the values of Ref. [1]:

```
t(r)   = n² Vσ(r) + (1 - n²) Vπ(r),          n = r_z / |r|
Vπ(r)  = -γ0 exp[ κ (a_cc - r) ] Fc(r)
Vσ(r)  =  γ1 exp[ κ (d0   - r) ] Fc(r)
Fc(r)  = 1 / (1 + exp[(r - rc)/lc])
```

| Symbol | Value | Keyword |
|---|---|---|
| γ0, nearest-neighbor intralayer hopping | 2.7 eV | `TB_GAMMA0` |
| γ1, interlayer hopping at vertical distance d0 | 0.48 eV | `TB_GAMMA1` |
| d0, reference interlayer distance | 3.380180130823483 Å | `TB_D0` |
| On-site energy | -0.78 eV | `TB_ONSITE` |
| a, lattice constant | 2.4684713048999796 Å | fixed |
| a_cc = a/√3, nearest-neighbor distance | 1.4252 Å | fixed |
| κ = ln(10)/(a - a_cc), so the second-neighbor hopping is 0.1 γ0 | 2.207 Å⁻¹ | fixed |
| rc = 2.5 a, smooth cutoff radius | 6.171 Å | fixed |
| lc, smooth cutoff width | 0.265 Å | fixed |

Properties of this parametrization that matter when comparing with experiment:

- `TB_D0` is the distance at which the vertical interlayer hopping equals `TB_GAMMA1`, not a property of the structure. The default is the AB spacing of the Kolmogorov-Crespi-relaxed structures used during development. At another spacing d the hopping is γ1 exp[κ(d0 - d)]: an AB spacing of 3.288 Å gives 0.588 eV with the default d0.
- The Fermi velocity at the default γ0 is ħv_F = 5.25 eV Å (0.80 × 10⁶ m/s). It is lower than the nearest-neighbor-only value 5.77 eV Å because of the hoppings beyond nearest neighbors.
- The on-site energy places the Dirac point of the ideal monolayer at +3.5 meV. In relaxed twisted cells the charge neutrality point lies a few meV higher or lower (0.2 to 10 meV in the cells checked). The program does not determine the Fermi level; set `EFERMI` explicitly.

The Bloch Hamiltonian is built in the atomic gauge, with the full interatomic vector in the phase:

```
H_ij(k) = ε δ_ij + Σ_R t(τ_j + R - τ_i) exp[ i k·(τ_j + R - τ_i) ]
```

The sum runs over in-plane lattice vectors R with |τ_j + R - τ_i| < `TB_RCUT`.

### 3.2 Neighbor list

The hoppings do not depend on k, so they are evaluated once at start-up. For every atom the program collects all atoms closer than `TB_RCUT`, including periodic images along the two in-plane lattice vectors, and stores the hopping together with the displacement vector. Each H(k) is then assembled from this list.

Because periodic images are included, the unit cell can be of any size: a primitive monolayer or AB-bilayer cell gives the same bands as its supercell.

The truncation error falls quickly with `TB_RCUT`. Measured on the 5.086° cell (508 atoms) against the untruncated result:

| `TB_RCUT` (Å) | Neighbors per atom | Max. band-energy error (eV) |
|---|---|---|
| 6 | 68 | 1.1e-3 |
| 7 | 101 | 4.5e-6 |
| 8 | 140 | 7.2e-9 |
| 9 | 184 | 1.4e-11 |
| 10 (default) | 228 | 4e-14 (round-off) |

With the dense eigensolver the diagonalization dominates the run time, so a smaller radius saves almost nothing. 8 Å is a reasonable choice only if the sparsity of H matters.

### 3.3 Density of states

```
D(E) = (1/Nk) Σ_{n,k} exp[-(E - E_nk)²/σ²] / (σ√π)
```

The result is in states/eV per unit cell without a spin factor; multiply by 2 for spin. σ (`SIGMA`) follows the VASP convention and is √2 times the standard deviation of the Gaussian. Integrated over all bands the DOS equals the number of atoms in the cell.

### 3.4 Loss function

```
χ0(q,ω) = 2/(2π)² ∫_BZ d²k Σ_{n,m} |M_mn|² [f(E_nk) - f(E_mk+q)] / [E_nk - E_mk+q + ω + iδ]
M_mn    = Σ_i conj[C_im(k+q)] C_in(k)
ε(q,ω)  = 1 - V(q) χ0(q,ω),        V(q) = e² / (2 ε0 εr q)
L(q,ω)  = -Im[1/ε(q,ω)]
```

- The factor 2 is the spin degeneracy. Both valleys are included because the sum covers the whole Brillouin zone.
- The integral is a sum over the uniform k-mesh given in `FKPOINTS`. The mesh spacing must be much smaller than |q| to resolve intraband transitions.
- M_mn is the matrix element ⟨m,k+q| e^{iq·r} |n,k⟩ for point-like orthogonal orbitals. In the atomic gauge it is the plain overlap of eigenvectors C, with no additional phase factor.
- V(q) is the two-dimensional Coulomb interaction in a medium with dielectric constant εr (`TB_EPSILON`; the default 4.9 follows Ref. [3]).
- ε is a scalar: local-field effects (umklapp components G ≠ 0) are neglected. This approximation weakens when |q| approaches a moiré reciprocal lattice vector.

For a doped monolayer the program reproduces the analytic plasmon dispersion of a Dirac cone in the RPA to within 1.4% (E_F = 0.4 eV, q = 0.008-0.024 Å⁻¹). Exact agreement is not expected because the tight-binding band is not an ideal cone.

## 4. Input keywords

One keyword per line, followed by its values. Keywords are case-sensitive. Blank lines are skipped, and a line whose first non-blank character is `!`, `#` or `/` is a comment. Text after the last expected value is ignored. Lines may be up to 512 characters long and file names up to 64 characters.

An unknown keyword prints a warning and is ignored. A value that cannot be read stops the run and prints the offending line.

### General

| Keyword | Arguments | Description |
|---|---|---|
| **JOB** | `B`, `D` or `E` | Band structure, DOS, or EELS. |
| **FPOSCAR** | `<file>` | Structure file (default `cont.vasp`). |
| **FKPOINTS** | `<file>` | k-point file (default `KPOINTS`). Line mode for `JOB B`, mesh mode for `JOB D` and `JOB E`. |
| **IBAND** | `<first> <last>` | Compute only this range of bands, counted from 1 in order of increasing energy (default: all bands). In EELS only transitions among these bands are included. |
| **NCACHE** | `<integer>` | Number of k-points each rank processes per batch (default 0, meaning 1). Larger values need more memory per rank and fewer MPI messages. |
| **MODEL** | `tbg` | Hamiltonian model. Only `tbg` is implemented; any other value stops the run. |
| **TMPI** | `<logical>` | Print a timing line for each batch (default `.true.`). |
| **TDEBUG** | `<logical>` | Print additional debug timings (default `.false.`). |

### Band structure (`JOB B`)

| Keyword | Arguments | Description |
|---|---|---|
| **FEIGEN** | `<file>` | Output file for the bands (default `tb_band.dat`). |

### Density of states (`JOB D`)

| Keyword | Arguments | Description |
|---|---|---|
| **FDOS** | `<file>` | Output file (default `tb_dos.dat`). |
| **NEDOS** | `<integer>` | Number of energy points (default 1001, must exceed 1). |
| **ERANGE** | `<emin> <emax>` | Energy window in eV (default `-1.0 1.0`). |
| **SIGMA** | `<value>` | Gaussian broadening σ in eV (default 0.01); see Section 3.3 for the convention. |
| **GAUSSIAN_CUTOFF** | `<value>` | Add each Gaussian only within this many σ of its center (default 0.0, no cutoff). A value near 5 speeds up large runs. |
| **DOS_NORMALIZE** | `<logical>` | Divide by the number of k-points (default `.true.`). |

### EELS (`JOB E`)

| Keyword | Arguments | Description |
|---|---|---|
| **QPOINT** | `<nq> <q1x q1y q1z> <q2x q2y q2z>` | Required. `nq` momentum transfers evenly spaced from q1 to q2, both included. With `nq` = 1 only q1 is used. |
| **QTAG** | `D` or `C` | Coordinates of `QPOINT`: `D` for fractions of the reciprocal lattice vectors (default), `C` for Cartesian Å⁻¹. |
| **OMEGA** | `<n> <first> <last>` | Energy-loss grid in eV (default `21 0.0 0.1`). |
| **EFERMI** | `<value>` | Fermi energy in eV (default 0.0). |
| **TEMPERATURE** | `<value>` | Temperature in K for the Fermi-Dirac occupations (default 300). |
| **DELTA** | `<value>` | Broadening δ in eV (default 1e-3). |
| **EELSMODE** | `0`, `1` or `2` | 0: all transitions (default). 1: only terms with equal band index at k and k+q. 2: only terms with different band index. |
| **FEELS** | `<file>` | Output file (default `tb_eels.dat`). |
| **WRITEM** | `<logical>` | Also write the contribution of every band pair (default `.false.`). |
| **FEMATRIX** | `<file>` | Output file for `WRITEM` (default `tb_eels.mat`). |

### Model parameters

| Keyword | Arguments | Description |
|---|---|---|
| **TB_GAMMA0** | `<value>` | Intralayer nearest-neighbor hopping γ0 in eV (default 2.7). |
| **TB_GAMMA1** | `<value>` | Interlayer hopping γ1 in eV at vertical distance `TB_D0` (default 0.48). |
| **TB_D0** | `<value>` | Reference interlayer distance d0 in Å (default 3.380180130823483). |
| **TB_ONSITE** | `<value>` | On-site energy in eV (default -0.78). |
| **TB_RCUT** | `<value>` | Truncation radius of the neighbor list in Å (default 10.0, must be positive); see Section 3.2. |
| **TB_EPSILON** | `<value>` | Background dielectric constant εr in the Coulomb interaction (default 4.9). |

`FWANNIER <file>` is reserved for a future Wannier model. It selects `MODEL wan`, which is not implemented, so the run stops.

## 5. k-point files

Two VASP-like formats are read.

**Line mode** (band paths). The second line is the number of points per segment, and each pair of following lines is one segment in fractions of the reciprocal lattice vectors:

```plaintext
High-symmetry path
40
Line-mode
Reciprocal
0.000000 0.000000 0.000000
0.333333 0.333333 0.000000
0.333333 0.333333 0.000000
0.500000 0.000000 0.000000
0.500000 0.000000 0.000000
0.000000 0.000000 0.000000
```

The labels written to `tb_labels.dat` assume an angle of 120° between the first two lattice vectors: Γ = (0,0,0), K = (1/3,1/3,0), M = (1/2,0,0); every other point is labeled `?`. In a cell with a 60° angle the K points are (2/3,1/3,0) and (1/3,2/3,0), and (1/3,1/3,0) is not a high-symmetry point.

**Mesh mode** (DOS and EELS). The second line is 0, the third starts with `G` (Γ-centered) or `M` (Monkhorst-Pack), and the fourth gives the divisions. The shift line is ignored:

```plaintext
Uniform mesh
0
G
60 60 1
0.0 0.0 0.0
```

The mesh covers the full Brillouin zone without symmetry reduction. Explicit k-point lists are not supported.

## 6. Output files

| File | Content |
|---|---|
| `tb_band.dat` (`FEIGEN`) | One block per band in order of increasing energy, blocks separated by a blank line. Columns: path length in Å⁻¹, energy in eV. |
| `tb_labels.dat` | Label and path position of each segment end point. |
| `tb_dos.dat` (`FDOS`) | Header lines starting with `#`, then energy in eV and DOS. |
| `tb_eels.dat` (`FEELS`) | One header line with temperature, δ and Fermi energy, then one block per q separated by blank lines. Columns: q_x, q_y, q_z in Å⁻¹ (Cartesian), ω in eV, loss function. |
| `tb_eels.mat` (`FEMATRIX`) | For each q and ω a comment line with q, ω and the total loss, then one line per band pair: band index at k+q, band index at k, and the loss function computed from that pair alone. These values do not add up to the total. The file has nbands² × nω × nq lines, so restrict the bands with `IBAND`. |

## 7. Examples

The `IBAND` values below select the 40 bands around charge neutrality of a 508-atom cell (bands 254 and 255 meet at the Dirac point); adapt them to the cell size.

Band structure:

```plaintext
JOB B
FPOSCAR cont.vasp
FKPOINTS KPOINTS.band
FEIGEN tb_band.dat
IBAND 235 274
```

Density of states:

```plaintext
JOB D
FPOSCAR cont.vasp
FKPOINTS KPOINTS.dos
FDOS tb_dos.dat
SIGMA 0.05
NEDOS 2001
ERANGE -3.0 3.0
GAUSSIAN_CUTOFF 5.0
```

EELS:

```plaintext
JOB E
FPOSCAR cont.vasp
FKPOINTS KPOINTS.mesh
IBAND 235 274
OMEGA 101 0.0 1.0
QTAG D
QPOINT 20 0.0 0.0 0.0 0.1 0.1 0.0
EFERMI 0.0
TEMPERATURE 5
DELTA 0.02
TB_EPSILON 4.9
```

## 8. Performance and memory

- The dense eigensolver (LAPACK `zheevr`) scales as N³ in the number of atoms N and dominates the run time, also when `IBAND` selects a few bands. As a guide, one k-point of the 1.085° cell (11164 atoms) takes about 2 minutes on 16 cores. Building the neighbor list for that cell takes about 2 s, once.
- Each rank holds one dense Hamiltonian of 16 N² bytes (2.0 GB for 11164 atoms) plus the LAPACK workspace.
- EELS stores eigenvectors for `NCACHE` k-points at k and at k+q: 2 × 16 × N × nbands × `NCACHE` bytes per rank. Use `IBAND` to keep this small.
- Timings in the log are wall-clock times.

## 9. Code structure

| File | Role |
|---|---|
| `src/constants.f90` | Physical constants, defaults, and global run parameters. |
| `src/interface.f90` | Interfaces to the LAPACK/BLAS routines used. |
| `src/types.f90` | Derived types for the crystal structure. |
| `src/utils.f90` | Coordinate conversions, k-mesh generation, Gaussian broadening. |
| `src/parser.f90` | Input keyword parser. |
| `src/tbmodel.f90` | Hopping function, neighbor list, H(k) assembly, k-path generation. |
| `src/solver.f90` | Diagonalization of H(k) for a list of k-points. |
| `src/eels.f90` | Polarization function and loss function. |
| `src/ioutils.f90` | POSCAR and KPOINTS readers, output writers. |
| `src/mpi_solver.f90` | MPI initialization, work distribution, and the three job drivers. |
| `src/main.f90` | Main program: initialization and job dispatch. |

## 10. Adding a Hamiltonian model

`MODEL` is dispatched in `build_H` (`src/tbmodel.f90`). Band, DOS and EELS code only needs a routine that fills the Hermitian matrix `Hk(nions,nions)` for a given k in fractional coordinates, so a new model (for example one read from `wannier90_hr.dat`) consists of:

1. A reader that sets the number of orbitals `nions`, the band range `iband`/`nbands`, the lattice (`basis`, `basis_rec`) and the orbital centers `position_frac`/`position_cart`. These are currently set from the POSCAR in `parseCrystal` and broadcast in `init_POSCAR_mpi`. The model-specific set-up (`build_neighbor_list` for `tbg`) is called from the same routine.
2. A builder called from `build_H`.

Requirements on the builder:

- **Use the atomic gauge.** Write H_ij(k) = Σ_R H_ij(R) exp[i k·(R + τ_j - τ_i)], with τ the orbital (Wannier) centers. The EELS matrix element is then the plain eigenvector overlap and `src/eels.f90` works unchanged. With the lattice gauge exp(i k·R) instead, every matrix element would need an extra factor exp(i q·τ_i); omitting it, or applying it in the atomic gauge, makes the loss function depend on the choice of unit cell.
- **Wannier90 input.** Divide H(R) by the degeneracy weights listed in `wannier90_hr.dat`.
- **Spin.** The factor 2 in χ0 assumes spin-degenerate bands. A spinor model needs a factor 1.
- **Dimensionality.** The Brillouin-zone area and the Coulomb interaction are two-dimensional and use the first two lattice vectors.

Checks that any model should pass (all hold for `tbg`):

- The bands of a primitive cell on an n×n mesh equal the Γ-point spectrum of its n×n supercell.
- The loss function for a given Cartesian q is the same for a primitive cell and its supercell on equivalent meshes.
- `QTAG C` and `QTAG D` give the same loss function for the same q.

## 11. License and references

This software is provided for academic and research use. If you use TB-tbG in your work, please cite the relevant publications.

1. G. Trambly de Laissardière, D. Mayou and L. Magaud, Phys. Rev. B 86, 125413 (2012).
2. P. Moon and M. Koshino, Phys. Rev. B 85, 195458 (2012).
3. P. Novelli, I. Torre, F. H. L. Koppens, F. Taddei and M. Polini, Phys. Rev. B 102, 125403 (2020).
