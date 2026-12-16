# TB-tbG: tight-binding solver for twisted bilayer graphene

TB-tbG is an MPI-parallel Fortran program that computes electronic properties of twisted bilayer graphene (tbG) and related graphene structures from an atomistic tight-binding model:

- **Band structure** along a k-path.
- **Density of states (DOS)** on a k-mesh with Gaussian broadening.
- **Electron energy loss spectrum (EELS)**: the loss function $-\mathrm{Im}[1/\varepsilon(\mathbf{q},\omega)]$ in the random phase approximation.

The unit cell can be of any size, from a two-atom primitive cell to moiré cells with more than $10^4$ atoms. Structures are read in VASP POSCAR format and k-points in VASP KPOINTS format. Calculations are configured with a keyword file (`input.in`).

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
- Link: `-qmkl -qopenmp`, plus `-Wl,-rpath,$MKLROOT/lib/intel64` when `MKLROOT` is set. The executable then finds MKL on clusters whose modules leave it out of `LD_LIBRARY_PATH` (the MPCDF systems, for example).

The source is standard Fortran 2018 (checked with `ifx -stand f18`) and uses the `mpi_f08` interface. To build with another compiler, pass `FC`, `FFLAGS` and `LDFLAGS` on the `make` command line and link a LAPACK/BLAS library.

## 2. Running

```bash
mpirun -n 4 ./tbsolver              # reads input.in
mpirun -n 4 ./tbsolver input.dos    # reads the named input file
```

Under Slurm with Intel MPI, `srun ./tbsolver` replaces `mpirun` where the site requires it.

k-points are distributed over MPI ranks, and each rank diagonalizes with threaded MKL. Choose ranks × threads to fill the node, for example on a node with 2 × 20 cores:

```bash
export OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
export I_MPI_PIN_DOMAIN=omp       # Intel MPI: one block of OMP_NUM_THREADS cores per rank
mpirun -n 10 ./tbsolver           # 10 ranks x 4 threads
```

- Use as many ranks as there are k-points, up to the memory limit (Section 8), and give the remaining cores to each rank as threads. For cells of a few thousand atoms, 1 to 4 threads per rank are fastest.
- Choose a thread count that divides the number of cores per socket (1, 2, 4, 5, 10 or 20 for a 20-core socket). Intel MPI then pins every rank to its own set of cores on one socket.
- Run at least one rank per socket.

A run needs three files:

1. An input file with keywords (Section 4).
2. A structure file in POSCAR format (`FPOSCAR`, default `cont.vasp`), in direct or Cartesian coordinates. The first two lattice vectors lie in the xy plane, and the layers are stacked along z, which is treated as non-periodic.
3. A k-point file (`FKPOINTS`, default `KPOINTS`; Section 5). A band job without `FKPOINTS` uses the built-in path Γ-K-M-Γ with 10 points per segment.

## 3. Model and conventions

Energies are in eV, lengths in Å, wave vectors in Å⁻¹ (the factor $2\pi$ is included).

### 3.1 Hamiltonian

Each carbon atom carries one $p_z$ orbital. The hopping between two atoms separated by $\mathbf{r}$ has the Slater-Koster form of Trambly de Laissardière, Mayou and Magaud [1], also used by Moon and Koshino [2]:

$$t(\mathbf{r}) = n^2 V_\sigma(r) + (1 - n^2) V_\pi(r), \qquad n = \frac{r_z}{r}$$

$$V_\pi(r) = -\gamma_0 e^{\kappa (a_{cc} - r)} F_c(r), \qquad V_\sigma(r) = \gamma_1 e^{\kappa (d_0 - r)} F_c(r)$$

$$F_c(r) = \frac{1}{1 + e^{(r - r_c)/l_c}}$$

| Symbol | Meaning | Value | Keyword |
|---|---|---|---|
| $\gamma_0$ | Nearest-neighbor intralayer hopping | 2.7 eV | `TB_GAMMA0` |
| $\gamma_1$ | Interlayer hopping at vertical distance $d_0$ | 0.48 eV | `TB_GAMMA1` |
| $d_0$ | Reference interlayer distance | 3.380180130823483 Å | `TB_D0` |
| $E_0$ | On-site energy | -0.78 eV | `TB_ONSITE` |
| $a$ | Lattice constant | 2.4684713048999796 Å | fixed |
| $a_{cc} = a/\sqrt{3}$ | Nearest-neighbor distance | 1.4252 Å | fixed |
| $\kappa = \ln 10/(a - a_{cc})$ | Decay constant; the second-neighbor hopping is $0.1 \gamma_0$ | 2.207 Å⁻¹ | fixed |
| $r_c = 2.5 a$ | Smooth cutoff radius | 6.171 Å | fixed |
| $l_c$ | Smooth cutoff width | 0.265 Å | fixed |

The reference lengths $a$ and $d_0$ are those of the relaxed structures the code was developed with.

The Bloch Hamiltonian is built in the atomic gauge, with the full interatomic vector in the phase:

$$H_{ij}(\mathbf{k}) = E_0 \delta_{ij} + \sum_{\mathbf{R}} t(\boldsymbol{\tau}_j + \mathbf{R} - \boldsymbol{\tau}_i) e^{i \mathbf{k} \cdot (\boldsymbol{\tau}_j + \mathbf{R} - \boldsymbol{\tau}_i)}$$

The sum runs over in-plane lattice vectors $\mathbf{R}$ with interatomic distance below `TB_RCUT`.

### 3.2 Calibration

Three numbers connect the parameters to measurable quantities:

- **Fermi velocity.** $\hbar v_F = 5.25$ eV Å ($0.80 \times 10^6$ m/s) at the default $\gamma_0$, and it scales linearly with `TB_GAMMA0`.
- **Interlayer coupling.** `TB_GAMMA1` is the vertical interlayer hopping at distance `TB_D0`. At another spacing $d$ the hopping is $\gamma_1 e^{\kappa (d_0 - d)}$: an AB spacing of 3.288 Å gives 0.588 eV with the default $d_0$. Setting `TB_D0` to the AB spacing of the structure makes `TB_GAMMA1` the AB hopping itself.
- **Charge neutrality.** The Dirac point of the ideal monolayer lies at +3.5 meV, and within 10 meV of zero in the relaxed twisted cells tested. The Fermi level is an input (`EFERMI`).

### 3.3 Neighbor list

The hoppings do not depend on $\mathbf{k}$, so they are evaluated once at start-up. For every atom the program collects all atoms closer than `TB_RCUT`, including periodic images along the two in-plane lattice vectors, and stores the hopping together with the displacement vector. Each $H(\mathbf{k})$ is then assembled from this list.

Because periodic images are included, a primitive monolayer or AB-bilayer cell gives the same bands as its supercell.

The default `TB_RCUT` of 10 Å reproduces the untruncated bands to round-off, and its cost is negligible next to the diagonalization. Convergence on the 5.086° cell (508 atoms):

| `TB_RCUT` (Å) | Neighbors per atom | Max. band-energy error (eV) |
|---|---|---|
| 6 | 68 | 1.1e-3 |
| 7 | 101 | 4.5e-6 |
| 8 | 140 | 7.2e-9 |
| 9 | 184 | 1.4e-11 |
| 10 (default) | 228 | 4e-14 (round-off) |

At 8 Å the matrix has 39% fewer non-zero elements with an error of 7.2e-9 eV.

### 3.4 Density of states

$$D(E) = \frac{1}{N_k} \sum_{n,\mathbf{k}} \frac{1}{\sigma \sqrt{\pi}} \exp\left[ -\frac{(E - E_{n\mathbf{k}})^2}{\sigma^2} \right]$$

The result is in states/eV per unit cell and per spin. $\sigma$ (`SIGMA`) follows the VASP convention and is $\sqrt{2}$ times the standard deviation of the Gaussian. Integrated over all bands the DOS equals the number of atoms in the cell.

### 3.5 Loss function

$$\chi_0(\mathbf{q},\omega) = \frac{2}{(2\pi)^2} \int_{\mathrm{BZ}} d^2k \sum_{n,m} \lvert M_{mn} \rvert^2 \frac{f(E_{n\mathbf{k}}) - f(E_{m\mathbf{k}+\mathbf{q}})}{E_{n\mathbf{k}} - E_{m\mathbf{k}+\mathbf{q}} + \omega + i\delta}$$

$$M_{mn} = \langle m, \mathbf{k}+\mathbf{q} \rvert e^{i \mathbf{q} \cdot \mathbf{r}} \lvert n, \mathbf{k} \rangle = \sum_i C_{im}^{\ast}(\mathbf{k}+\mathbf{q}) C_{in}(\mathbf{k})$$

$$\varepsilon(\mathbf{q},\omega) = 1 - V(q) \chi_0(\mathbf{q},\omega), \qquad V(q) = \frac{e^2}{2 \varepsilon_0 \varepsilon_r q}$$

$$L(\mathbf{q},\omega) = -\mathrm{Im} \frac{1}{\varepsilon(\mathbf{q},\omega)}$$

$\chi_0$ does not depend on $\varepsilon_r$ and is written next to the loss function, so one run gives the loss function for any dielectric constant: `python tools/eels_epsilon.py tb_eels.dat 3.5` rewrites the file for $\varepsilon_r = 3.5$.

- The factor 2 is the spin degeneracy. Both valleys are included because the sum covers the whole Brillouin zone.
- The integral is a sum over the uniform k-mesh given in `FKPOINTS`. Choose a mesh spacing well below $q$ to resolve intraband transitions.
- $C_{in}(\mathbf{k})$ are the eigenvectors of $H(\mathbf{k})$. In the atomic gauge the matrix element of $e^{i\mathbf{q}\cdot\mathbf{r}}$ between point-like orthogonal orbitals is their plain overlap.
- $V(q)$ is the two-dimensional Coulomb interaction in a medium with dielectric constant $\varepsilon_r$ (`TB_EPSILON`; the default 4.9 follows Ref. [3]); $\varepsilon_0$ is the vacuum permittivity.
- $\varepsilon(\mathbf{q},\omega)$ is the macroscopic dielectric function, the $\mathbf{G} = \mathbf{G}' = 0$ element without local-field corrections.

For a doped monolayer the computed plasmon dispersion agrees with the analytic RPA result for a Dirac cone to 1.4% ($E_F = 0.4$ eV, $q$ = 0.008 to 0.024 Å⁻¹). The loss function is identical for a primitive cell and its supercell.

## 4. Input keywords

One keyword per line, followed by its values. Keywords are case-sensitive. Blank lines are skipped, and a line whose first non-blank character is `!`, `#` or `/` is a comment. Text after the last expected value is ignored. Lines may be up to 512 characters long and file names up to 64 characters.

An unknown keyword prints a warning and is ignored. A value that cannot be read stops the run and prints the offending line.

### General

| Keyword | Arguments | Description |
|---|---|---|
| **JOB** | `B`, `D` or `E` | Band structure, DOS, or EELS. |
| **FPOSCAR** | `<file>` | Structure file (default `cont.vasp`). |
| **FKPOINTS** | `<file>` | k-point file (default `KPOINTS`). Line mode or a k-point list for `JOB B`, mesh mode for `JOB D` and `JOB E`. |
| **IBAND** | `<first> <last>` | Compute only this range of bands, counted from 1 in order of increasing energy (default: all bands). In EELS the transitions among these bands are included. |
| **NCACHE** | `<integer>` | Number of k-points each rank processes per batch (default 0, meaning 1). Larger values use more memory per rank and fewer MPI messages. |
| **MODEL** | `tbg` | Hamiltonian model (default `tbg`). Section 10 describes how to add others. |
| **TMPI** | `<logical>` | Print a timing line for each batch (default `.true.`). |
| **TDEBUG** | `<logical>` | Print additional debug timings (default `.false.`). |
| **WRITEH** | `<logical>` | Write the real-space Hamiltonian, i.e. the neighbor list of Section 3.3 (default `.false.`). |
| **FHR** | `<file>` | Output file for `WRITEH` (default `tb_hr.dat`). |

### Band structure (`JOB B`)

| Keyword | Arguments | Description |
|---|---|---|
| **FEIGEN** | `<file>` | Output file for the bands (default `tb_band.dat`). |
| **WRITEW** | `<logical>` | Also write the eigenvectors of the computed bands (default `.false.`). |
| **FWAVEF** | `<file>` | Output file for `WRITEW` (default `tb_wavef.dat`). |

### Density of states (`JOB D`)

| Keyword | Arguments | Description |
|---|---|---|
| **FDOS** | `<file>` | Output file (default `tb_dos.dat`). |
| **NEDOS** | `<integer>` | Number of energy points (default 1001, at least 2). |
| **ERANGE** | `<emin> <emax>` | Energy window in eV (default `-1.0 1.0`). |
| **SIGMA** | `<value>` | Gaussian broadening $\sigma$ in eV (default 0.01); see Section 3.4 for the convention. |
| **GAUSSIAN_CUTOFF** | `<value>` | Add each Gaussian only within this many $\sigma$ of its center (default 0.0, no cutoff). A value near 5 speeds up large runs. |
| **DOS_NORMALIZE** | `<logical>` | Divide by the number of k-points (default `.true.`). |

### EELS (`JOB E`)

| Keyword | Arguments | Description |
|---|---|---|
| **QPOINT** | `<nq> <q1x q1y q1z> <q2x q2y q2z>` | Required. `nq` momentum transfers evenly spaced from q1 to q2, both included. With `nq` = 1 only q1 is used. |
| **QTAG** | `D` or `C` | Coordinates of `QPOINT`: `D` for fractions of the reciprocal lattice vectors (default), `C` for Cartesian Å⁻¹. |
| **OMEGA** | `<n> <first> <last>` | Energy-loss grid in eV (default `21 0.0 0.1`). |
| **EFERMI** | `<value>` | Fermi energy in eV (default 0.0). |
| **TEMPERATURE** | `<value>` | Temperature in K for the Fermi-Dirac occupations (default 300). |
| **DELTA** | `<value>` | Broadening $\delta$ in eV (default 1e-3). |
| **EELSMODE** | `0`, `1` or `2` | 0: all transitions (default). 1: terms with equal band index at $\mathbf{k}$ and $\mathbf{k}+\mathbf{q}$. 2: terms with different band index. |
| **FEELS** | `<file>` | Output file (default `tb_eels.dat`). |
| **WRITEM** | `<logical>` | Also write the contribution of every band pair (default `.false.`). |
| **FEMATRIX** | `<file>` | Output file for `WRITEM` (default `tb_eels.mat`). |

### Model parameters

| Keyword | Arguments | Description |
|---|---|---|
| **TB_GAMMA0** | `<value>` | Intralayer nearest-neighbor hopping $\gamma_0$ in eV (default 2.7). |
| **TB_GAMMA1** | `<value>` | Interlayer hopping $\gamma_1$ in eV at vertical distance `TB_D0` (default 0.48). |
| **TB_D0** | `<value>` | Reference interlayer distance $d_0$ in Å (default 3.380180130823483). |
| **TB_ONSITE** | `<value>` | On-site energy in eV (default -0.78). |
| **TB_RCUT** | `<value>` | Truncation radius of the neighbor list in Å (default 10.0, positive); see Section 3.3. |
| **TB_EPSILON** | `<value>` | Background dielectric constant $\varepsilon_r$ in the Coulomb interaction (default 4.9). |

## 5. k-point files

Three VASP-style formats are read.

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

The labels written to `tb_labels.dat` follow the convention for cells with 120° between the first two lattice vectors: Γ = (0,0,0), K = (1/3,1/3,0), M = (1/2,0,0); other points are labeled `?`. In a cell with a 60° angle the K points are (2/3,1/3,0) and (1/3,2/3,0).

**Mesh mode** (DOS and EELS). The second line is 0, the third starts with `G` (Γ-centered) or `M` (Monkhorst-Pack), and the fourth gives the divisions:

```plaintext
Uniform mesh
0
G
60 60 1
0.0 0.0 0.0
```

The mesh covers the full Brillouin zone. A band job given a mesh file computes the bands on the mesh points.

**Explicit list** (band jobs). The second line is the number of k-points and the third selects the coordinates: `Reciprocal` (or `Direct`) for fractions of the reciprocal lattice vectors, `Cartesian` for Å⁻¹. One k-point per line follows; a fourth column is ignored:

```plaintext
Selected k-points
3
Reciprocal
0.137 0.291 0.000
0.412 0.083 0.000
0.271 0.455 0.000
```

The bands are written in the order of the list, with the accumulated distance between consecutive points as the first column.

## 6. Output files

| File | Content |
|---|---|
| `tb_band.dat` (`FEIGEN`) | One block per band in order of increasing energy, blocks separated by a blank line. Columns: path length in Å⁻¹, energy in eV. |
| `tb_labels.dat` | Label and path position of each segment end point (line mode). |
| `tb_wavef.dat` (`FWAVEF`) | Three header lines, then one block per state: a line `# k <index> <k1 k2 k3> band <index> <energy>` with the k-point in fractional coordinates, followed by the real and imaginary part of the coefficient on each atom. The eigenvectors are in the atomic gauge of Section 3.1 and orthonormal. |
| `tb_hr.dat` (`FHR`) | Header lines with the number of orbitals, on-site energy and `TB_RCUT`, then one line per hopping: `i j n1 n2 d1 d2 d3 t`. The atoms are `i` ≤ `j`, `n1 n2` is the lattice translation of atom `j`, `d` the interatomic vector in fractional coordinates, and `t` the hopping in eV. $H(\mathbf{k})$ follows by adding $t e^{2\pi i \mathbf{k}\cdot\mathbf{d}}$ to element $(i,j)$ and its complex conjugate to $(j,i)$; entries with `i` = `j` are added once, and the on-site energy goes on the diagonal. |
| `tb_dos.dat` (`FDOS`) | Header lines starting with `#`, then energy in eV and DOS. |
| `tb_eels.dat` (`FEELS`) | One header line with temperature, $\delta$ and Fermi energy, then one block per q separated by blank lines. Columns: $q_x$, $q_y$, $q_z$ in Å⁻¹ (Cartesian), $\omega$ in eV, loss function, $\mathrm{Re}\chi_0$ and $\mathrm{Im}\chi_0$ in eV⁻¹Å⁻². The header also records $\varepsilon_r$. |
| `tb_eels.mat` (`FEMATRIX`) | For each q and $\omega$ a comment line with q, $\omega$ and the total loss, then one line per band pair: band index at $\mathbf{k}+\mathbf{q}$, band index at $\mathbf{k}$, and the loss function of that pair taken alone. The file has nbands² × nω × nq lines; select the bands of interest with `IBAND`. |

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

### Frozen-phonon matrix elements

`tools/compute_g.py` (Python with NumPy and SciPy) computes

$$g_{mn}(\mathbf{k}) = \langle m,\mathbf{k} \rvert H_f - H_r \lvert n,\mathbf{k} \rangle$$

from two runs on the same cell: the relaxed structure ($H_r$, eigenvectors) and a structure displaced along a phonon mode ($H_f$). Add these lines to a band input and run it in both directories:

```plaintext
WRITEH T
WRITEW T
IBAND 245 264
```

```bash
python tools/compute_g.py --hr relaxed/tb_hr.dat --hf displaced/tb_hr.dat \
                          --wf relaxed/tb_wavef.dat --out g_matrix.dat
```

The output lists, for every k-point of the run, the band pair and the real part, imaginary part and modulus of $g$ in eV. Both Hamiltonians carry the Bloch phases of the relaxed structure, so $g$ contains the change of the hoppings alone. The diagonal elements reproduce the band-energy shifts of the displaced structure to first order: on the 508-atom cell the remainder falls by a factor of 4 when the displacement is halved.

## 8. Performance and memory

- Run time is set by the dense diagonalization, which scales as $N^3$ in the number of atoms $N$. Eigenvalue-only jobs call LAPACK `zheevr`; for the 1.085° cell (11164 atoms) one call takes 14 s on 20 cores of a Xeon Gold 6148 node. Jobs with eigenvectors tridiagonalize with `zhetrd`, solve the `IBAND` bands with `zstemr` and transform them back with `zunmtr`; for the same cell and 3244 bands these take 134 s, 14 s and 17 s on 4 cores of an EPYC 9554 node. With every core of that node busy (32 ranks × 4 threads) the same steps take 1.9 times as long. The neighbor list for that cell is built once in about 2 s.
- Band and DOS jobs compute eigenvalues only, and cost the same with or without `IBAND`: the full spectrum is computed and `IBAND` selects the bands that are kept. EELS and `WRITEW` compute eigenvectors, for the `IBAND` range only.
- A node of 40 such cores computes the eigenvalues of the 11164-atom cell at 40 k-points in 266 s with 10 ranks × 4 threads. Layouts from 40 × 1 to 2 × 20 are within 25% of this. For a 3268-atom cell, 80 k-points take 18 s with 40 × 1 or 20 × 2 and 37 s with 2 × 20.
- Each rank holds one dense Hamiltonian of $16 N^2$ bytes (2.0 GB for 11164 atoms) plus the LAPACK workspace.
- EELS stores eigenvectors for `NCACHE` k-points at $\mathbf{k}$ and at $\mathbf{k}+\mathbf{q}$: 2 × 16 × N × nbands × `NCACHE` bytes per rank. `IBAND` keeps this small.
- With `WRITEW`, rank 0 collects the eigenvectors of all k-points (16 × N × nbands × nk bytes) and writes about 49 bytes per coefficient. `tb_hr.dat` takes about 110 bytes per hopping (6.4 MB for 508 atoms).
- Timings in the log are wall-clock times.

## 9. Code structure

| File | Role |
|---|---|
| `src/constants.f90` | Physical constants, defaults, and global run parameters. |
| `src/interface.f90` | Interfaces to the LAPACK/BLAS routines used. |
| `src/types.f90` | Derived types for the crystal structure. |
| `src/utils.f90` | Coordinate conversions, k-mesh generation, Gaussian broadening. |
| `src/parser.f90` | Input keyword parser. |
| `src/tbmodel.f90` | Hopping function, neighbor list, $H(\mathbf{k})$ assembly, k-path generation. |
| `src/solver.f90` | Diagonalization of $H(\mathbf{k})$ for a list of k-points. |
| `src/eels.f90` | Polarization function and loss function. |
| `src/ioutils.f90` | POSCAR and KPOINTS readers, output writers. |
| `src/mpi_solver.f90` | MPI initialization, work distribution, and the three job drivers. |
| `src/main.f90` | Main program: initialization and job dispatch. |
| `tools/compute_g.py` | Frozen-phonon matrix elements from `tb_hr.dat` and `tb_wavef.dat`. |
| `tools/eels_epsilon.py` | Loss function for another $\varepsilon_r$ from the $\chi_0$ columns of `tb_eels.dat`. |

## 10. Adding a Hamiltonian model

`MODEL` is dispatched in `build_H` (`src/tbmodel.f90`). Band, DOS and EELS code needs one routine that fills the Hermitian matrix `Hk(nions,nions)` for a given k in fractional coordinates. The keywords `MODEL wan` and `FWANNIER <file>` are reserved for a model read from `wannier90_hr.dat`. A new model consists of:

1. A reader that sets the number of orbitals `nions`, the band range `iband`/`nbands`, the lattice (`basis`, `basis_rec`) and the orbital centers `position_frac`/`position_cart`. The `tbg` model sets these from the POSCAR in `parseCrystal` and broadcasts them in `init_POSCAR_mpi`. The model-specific set-up (`build_neighbor_list` for `tbg`) is called from the same routine.
2. A builder called from `build_H`.

Conventions for the builder:

- **Atomic gauge.** Build the Hamiltonian with the orbital (Wannier) centers $\boldsymbol{\tau}$ in the phase:

  $$H_{ij}(\mathbf{k}) = \sum_{\mathbf{R}} H_{ij}(\mathbf{R}) e^{i \mathbf{k} \cdot (\mathbf{R} + \boldsymbol{\tau}_j - \boldsymbol{\tau}_i)}$$

  The EELS matrix element is then the plain eigenvector overlap, and `src/eels.f90` works unchanged. A model built in the lattice gauge $e^{i\mathbf{k}\cdot\mathbf{R}}$ instead includes a factor $e^{i\mathbf{q}\cdot\boldsymbol{\tau}_i}$ in each matrix element.
- **Wannier90 input.** Divide $H(\mathbf{R})$ by the degeneracy weights listed in `wannier90_hr.dat`.
- **Spin.** The factor 2 in $\chi_0$ counts spin-degenerate bands. A spinor model uses a factor 1.
- **Dimensionality.** The Brillouin-zone area and the Coulomb interaction are two-dimensional and use the first two lattice vectors.

Checks for a new model (all hold for `tbg`):

- The bands of a primitive cell on an n×n mesh equal the Γ-point spectrum of its n×n supercell.
- The loss function for a given Cartesian q is the same for a primitive cell and its supercell on equivalent meshes.
- `QTAG C` and `QTAG D` give the same loss function for the same q.

## 11. License and references

This software is provided for academic and research use. If you use TB-tbG in your work, please cite the relevant publications.

1. G. Trambly de Laissardière, D. Mayou and L. Magaud, Phys. Rev. B 86, 125413 (2012).
2. P. Moon and M. Koshino, Phys. Rev. B 85, 195458 (2012).
3. P. Novelli, I. Torre, F. H. L. Koppens, F. Taddei and M. Polini, Phys. Rev. B 102, 125403 (2020).
