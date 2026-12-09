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
