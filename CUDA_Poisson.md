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


## GitHub package note

The upstream example data file
`Examples/ResistiveMicromegas/Maps/WP/WPotential.txt` (110 MB) is omitted from
this GitHub snapshot because GitHub rejects individual files larger than
100 MiB. It is unrelated to the 2D/3D Poisson CUDA examples in this package;
obtain it from the Garfield++ 2026.10 upstream source if you need the
ResistiveMicromegas example.
