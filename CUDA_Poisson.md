# Optional CUDA solver for `ComponentPoisson2d` and `ComponentPoisson3d`

This source tree adds an opt-in CUDA conjugate-gradient backend for the sparse
FEM Poisson systems assembled by Garfield++'s built-in 2D and 3D components.
The CPU backend remains the default. CUDA support is only enabled when
Garfield++ is configured with `GARFIELD_WITH_CUDA=ON` and a compatible CUDA
compiler/device is available.

## Build

```bash
cmake -S . -B build-cuda \
  -DCMAKE_BUILD_TYPE=Release \
  -DGARFIELD_WITH_CUDA=ON \
  -DCMAKE_CUDA_COMPILER=/path/to/nvcc \
  -DGARFIELD_WITH_EIGEN=ON \
  -DGARFIELD_WITH_EXAMPLES=ON
cmake --build build-cuda -j
cmake --install build-cuda --prefix "$PWD/install-cuda"
```

The CUDA implementation uses double-precision CSR matrix-vector products and
Jacobi-preconditioned conjugate gradients. The FEM mesh, electrode-node
selection and sparse matrix assembly remain on the CPU. CUDA is most useful
for sufficiently large systems; small systems can be faster on CPU. For 3D
systems, inspect convergence and solve time for the mesh, element order,
preconditioner and number of right-hand sides in your application.

## API

Configure the detector geometry, then select CUDA before `Initialise()`:

```cpp
Garfield::ComponentPoisson2d poisson;
// AddRegion, AddElectrode, SetSpaceCharge, etc.
poisson.SetTolerance(1.e-8);
poisson.SetMaxIterations(40000);
poisson.SetUseCudaSolver(true);
if (!poisson.Initialise()) return 1;

poisson.AddCharge(x, y, q);
if (!poisson.Solve()) return 2;
```

`ComponentPoisson3d` uses the same call and preserves its `AddCharge(x, y, z,
q)` and `Solve()` interface. Omit the setter or call `SetUseCudaSolver(false)`
to use the CPU backend. The CUDA backend is PCG with Jacobi preconditioning;
`SetTolerance` and `SetMaxIterations` configure it. The Eigen direct/IC solver
mode does not select the CUDA algorithm. If a non-CUDA Garfield++ build is
used with the setter enabled, solver initialization reports that CUDA support
is unavailable.

## CPU/CUDA examples

With `GARFIELD_WITH_EXAMPLES=ON` and CUDA enabled, build and run:

```bash
cmake --build build-cuda --target poisson2dCudaPair poisson3dCudaPair -j
source build-cuda/setupGarfield.sh
build-cuda/Examples/Poisson2d/poisson2dCudaPair
build-cuda/Examples/Poisson3d/poisson3dCudaPair
```

Both examples compare CPU and CUDA potentials, fields, weighting potentials,
and field statuses on the same generated finite-element geometry. The 3D
example accepts mesh granularity and element order (`1` or `2`):

```bash
build-cuda/Examples/Poisson3d/poisson3dCudaPair 0.005 1
build-cuda/Examples/Poisson3d/poisson3dCudaPair 0.02 2
```

## Local validation snapshot

The packaged 2D CPU/CUDA example ran on an NVIDIA RTX 4060 Ti with a
field-vector relative RMS difference of `1.53e-8`; the maximum weighting
potential difference was `2.79e-8`. The packaged 3D smoke case (1,000 nodes)
reported a field-vector relative RMS difference of `3.52e-9` and maximum
weighting-potential difference of `3.88e-9`.

On the same GPU with CUDA 12.4, a larger 3D P1 mesh with 79,507 nodes and
1,098,339 matrix nonzeros produced a CPU/CUDA field-vector relative RMS
difference of `3.82e-8`; the charged solve was 0.295 s on CPU and 0.050 s on
CUDA. A 15,625-node P2 case had closely matching fields but a single CUDA
charged solve took 0.026 s versus 0.013 s with CPU Eigen's direct solver.
A small 1,000-node case was also slower on CUDA. These are benchmark points,
not a general speed guarantee; use the examples to check the actual mesh and
workload.

The implementation is opt-in and does not change transport models or
non-Poisson field components. It does not move mesh generation or FEM
assembly to the GPU.

## Experimental dynamic solve on an imported COMSOL tet2 mesh

This package also adds `Garfield::ComponentPoissonComsol3d`, an experimental
path for dynamic space-charge corrections on imported COMSOL second-order
tetrahedra (`tet2`). It keeps the imported node potential as the bias field,
assembles a curved-Q2 tetrahedral stiffness matrix, deposits point charges in
the gas, solves for the zero-bias perturbation, and adds that perturbation to
the imported field. The same double-precision CPU/CUDA sparse solver backends
are available:

```cpp
Garfield::ComponentPoissonComsol3d field;
field.SetUseCudaSolver(true);  // Set before Initialise(); false selects CPU.
field.SetTolerance(2.e-8);
field.SetMaxIterations(80000);
if (!field.Initialise("mesh.mphtxt", "dielectrics.dat", "wfield.txt", "mm")) {
  return 1;
}
field.SetGas(&gas);
field.AddCharge(x, y, z, chargeInElementaryCharges);
if (!field.Solve()) return 2;
```

For a compact setup, configure `Options` and call the overload once; each time
step then replaces the previous cloud and performs one solve through
`UpdateSpaceCharge`. The cloud coordinates are Garfield centimetres and each
charge is in elementary-charge units. CPU remains the default; set `useCuda`
to opt in to CUDA. A runnable one-cloud example is built as
`comsol_space_charge` and accepts `--cuda` to select that backend. The lower-
level `AddCharge` / `Solve` methods remain available for incremental use.

The imported reference bias can be changed without rebuilding the space-charge
matrix. `biasScale` scales all reference electrode potentials together while
preserving their ratios. For independently adjustable electrodes, pass each
electrode's COMSOL weighting-potential file and reference/target voltage in
`Options::biasElectrodes`; the bias is reconstructed by linear superposition.
`SetBiasVoltage(label, voltage)` changes one of those target voltages at run
time. The imported field and weighting-potential files must use the same mesh
and node ordering. The charge-induced potential remains a separate additive
correction when the bias changes.

On the supplied F4MUSICSpace mesh, full-size CPU and CUDA checks both accepted
the independently adjustable Anode1 and NHV weighting maps. Doubling one
electrode voltage reproduced the expected potential change within
`1.53e-4 V` (the exported COMSOL maps are rounded); after adding `100000 e`,
changing bias left the charge-induced correction unchanged within
`3.6e-12 V`. At the central probe, the CPU/CUDA total fields differed by less
than `1.3e-8 V/cm` per component. These checks validate the superposition and
backend agreement for this imported map; they do not validate electrode
weighting maps for other meshes or configurations.

Periodic options are set before initialization. `mirrorPeriodicX/Y/Z` configure
mirror extension of the imported field map; the dynamic FEM uses the natural
zero-normal-flux condition at those symmetry faces. `periodicX/Y/Z` additionally
identify matching opposite-face mesh nodes in the dynamic Poisson matrix and
wrap field queries. This requires matching face-node coordinates and a
continuous imported potential; unmatched COMSOL periodic meshes are rejected
with a diagnostic. Larger finite or explicitly tiled `tet2` meshes can be
imported directly, subject to available memory. A periodic query flag does not
turn a small one-cell mesh into a finite-width detector model.

The supplied F4MUSICSpace mesh passes mirror-periodic x/y initialization. Its
opposite faces are not translationally conforming (their node counts differ),
so `periodicX` or `periodicY` correctly rejects this particular mesh. Generate
matching opposite-face nodes and continuous bias/weighting potentials in
COMSOL to use translational periodic constraints, or export an explicitly tiled
finite region.

```cpp
Garfield::ComponentPoissonComsol3d::Options options;
options.meshFile = "mesh.mphtxt";
options.materialFile = "dielectrics.dat";
options.biasFieldFile = "potential.txt";
options.unit = "mm";
options.useCuda = true;
options.mirrorPeriodicX = true;
options.mirrorPeriodicY = true;
options.biasElectrodes = {
    {"Anode1", "pAnode1.txt", 141., 282.},
    {"NHV", "pCathode.txt", -944.7, -1889.4}};
Garfield::ComponentPoissonComsol3d field;
if (!field.Initialise(options, &gas)) return 1;
std::vector<Garfield::ComponentPoissonComsol3d::ChargeDeposit> cloud = {
    {x, y, z, chargeInElementaryCharges}};
if (!field.UpdateSpaceCharge(cloud)) return 2;
// Later bias changes preserve the solved space-charge perturbation.
if (!field.SetBiasVoltage("Anode1", 300.)) return 3;
```

The current conductor rule treats volume domains with relative permittivity at
or above a configurable threshold (default `1e8`) as fixed-potential
conductors for the perturbation. Remaining mesh boundaries use the natural
zero-normal-flux condition. This matches the audited reflective side planes of
the supplied 1.5 mm periodic-cell mesh; it is not a general labeled-boundary
or arbitrary periodic-node constraint system. Only `tet2` meshes are accepted
by this importer. Confirm material-domain assignments, outer boundary
conditions, and mesh convergence for each detector before using it for
quantitative results.

## Imported-mesh validation scope

On the copied 921,341-node, 678,225-element F4MUSICSpace COMSOL mesh, a
`100000 e` point deposit produced CPU/CUDA probe potential increments of
`12.5093031713/12.5093031724 V`; the three sampled field-increment components
agreed to roughly `1e-8 V/cm`. Fixed-node perturbations were exactly zero,
clearing charge restored the imported bias field, and doubling the point
charge doubled the response to solver precision. The CUDA PCG solve used
`n=921341`, `nnz=17291511`, and reached a relative residual of
`1.94361e-8` at a `2e-8` tolerance. A separate weak-form residual check gave
relative residual `1.19e-7` for the imported zero-charge potential.

A zero-charge transport baseline on the same mirror-periodic cell sampled 71
x offsets across the complete 1.5 mm cell, with 32 microscopic electrons per
offset, starting 1.5 mm above the central 75 um wire. All 2,272 tracks reached
the anode in this sample. This is a transport baseline, not a mesh-convergence
or detector-wide wire-transparency measurement. The mesh represents a local
mirror-periodic cell, not the 63 mm finite-width detector. See the project
reports for the exact setup and evidence. No high-rate time-dependent ion
evolution or experimentally validated result is implied by this prototype.


## GitHub package note

The upstream example data file
`Examples/ResistiveMicromegas/Maps/WP/WPotential.txt` (110 MB) is omitted from
this GitHub snapshot because GitHub rejects individual files larger than
100 MiB. It is unrelated to the 2D/3D Poisson CUDA examples in this package;
obtain it from the Garfield++ 2026.10 upstream source if you need the
ResistiveMicromegas example.

## Repeated FEM cells with a shared stiffness matrix

Use `Garfield::Numerics::LinAlg::SparseSPDSolver::ComputeSharedCells`
when many translated or reflected cells have the same local stiffness
matrix K. Each cell has its own map P from global to local degrees of
freedom. The solver applies the sum of Pᵀ K P over all cells without
building a global CSR matrix. Charges and potentials can differ between
cells. Only nodes with the same global index share a potential.

The caller supplies one local CSR with both triangles, the maps and the
global right-hand side. This interface does not infer maps from a COMSOL
file. Apply Dirichlet elimination before setup and include prescribed
potential contributions in the right-hand side.

```cpp
#include <vector>
#include "Garfield/Numerics.hh"

int main() {
  Garfield::Numerics::LinAlg::SparseSPDSolver solver;
  // Uncomment for a CUDA build on a machine with a working GPU.
  // solver.SetUseCuda(true);
  solver.SetTolerance(1.e-10);
  solver.SetMaxIterations(10000);
  // K = [[2,-1],[-1,3]]. The second cell is reflected about node 1.
  const std::vector<size_t> row = {0, 2, 4};
  const std::vector<int> col = {0, 1, 0, 1};
  const std::vector<double> val = {2., -1., -1., 3.};
  const std::vector<std::vector<int>> cells = {{0, 1}, {2, 1}};
  if (!solver.ComputeSharedCells(3, row, col, val, cells)) return 1;
  std::vector<double> x;
  if (!solver.Solve({0., 8., 4.}, x)) return 2;  // x = (1, 2, 3)
  // Reuse the operator when only the charge distribution changes.
  if (!solver.Solve({1., 4., 1.}, x)) return 3;  // x = (1, 1, 1)
}
```

- Use zero-based indices. All maps must have one entry per local row.
  Use -1 only for an empty row with no column entries. Within a cell,
  active indices must be distinct. Together the maps must cover all
  global indices. The flattened maps and local nonzero count must each
  fit in a signed 32-bit integer.
- The global operator must be symmetric positive definite. Setup checks
  the layout and global diagonal but does not prove positive definiteness.
  Every copy of a shared node contributes to the product and diagonal.
- Both backends use double-precision Jacobi-PCG for shared cells,
  independently of the Eigen mode. CPU is the default. CUDA retains the
  previous solution for subsequent solves. Recompute the operator when
  the geometry, coefficients or maps change. Failed setup clears it.
- Storage scales with one local CSR, the flattened maps and global
  vectors. The extra map lookups can increase computation time. Use
  ordinary `Compute` for matrices that vary between cells.

With tests enabled, run `ctest --test-dir build-cuda -R SharedCells`
for the CPU path. On a CUDA host run
`./build-cuda/Tests/SharedCells.test --cuda` for the GPU path.

## CUDA solve diagnostics

After a successful CUDA `Solve`, read the iteration count and relative
residual for that right-hand side. Both ordinary CSR and shared-cell
systems support this call.

```cpp
unsigned int iterations = 0;
double residual = 0.;
if (solver.GetLastCudaSolveStats(iterations, residual)) {
  std::cout << iterations << " iterations, relative residual " << residual
            << std::endl;
}
```

Include `<iostream>` for the example. The reported residual is the PCG
residual norm divided by the right-hand side norm. A zero right-hand side
reports zero iterations and zero residual. A converged warm start can also
report zero iterations. The getter returns false and leaves both outputs
unchanged before a solve, after a failed solve, after matrix setup, or
after a CPU solve.

### Packed mirror cells (opt-in)

Set `GARFIELD_TILE_PCG=1` before calling `ComputeSharedCells`. The solver
infers the number of copies from the cell maps. It accepts any positive
count within the matrix index and memory limits. Local nodes must be
distinct across copies or shared on alternating seams (0,1), (2,3), ...
or (1,2), (3,4), ... . Unpaired end nodes contribute once. Setup checks
the permutation, seam multiplicities and diagonals. Incompatible layouts
use the existing shared-cell solver. Ordinary CSR systems are unaffected.

Consecutive threads read one local matrix row for adjacent copies.
The solver packs the right-hand side and returns the solution in global
order. FP64 PCG reuses the last converged solution and the requested
tolerance. Check the independently computed residual when comparing runs.

### Optional additive algebraic multigrid

Also set `GARFIELD_TILE_MG=1` to replace Jacobi on the packed path.
Setup builds up to 12 coarse levels on the CPU. Each interpolation row
uses a seed or up to three strongly coupled seeds of the same seam class.
Restriction is the transpose of interpolation. The local Galerkin products
supply coarse diagonals, with shared nodes counted according to multiplicity.
The GPU applies the fine inverse diagonal plus the prolongated inverse
diagonals of all coarse levels. The fine term is positive definite and
each correction is positive semidefinite. No coarse direct solve is needed.
The hierarchy is reused for successive right-hand sides.

If no suitable hierarchy can be built, packed PCG retains Jacobi.
Additional storage and transfer kernels can outweigh iteration savings.
Unset `GARFIELD_TILE_MG` for Jacobi or both variables for the original path
before matrix setup. The setup messages `using packed FP64 mirror cells`
and `additive AMG with ... coarse levels` confirm each selection.

Run `ctest -R 'Mirror(Layout|Pcg)[.]test' --output-on-failure` from the
build directory. MirrorPcg requires a CUDA build and a GPU.
