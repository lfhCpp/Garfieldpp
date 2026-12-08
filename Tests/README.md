# Garfield++ tests

The tests are built together with the library (`-DGARFIELD_WITH_TESTS=ON`,
the default) and run with CTest:

```
ctest --test-dir build -L quick --output-on-failure   # what CI runs
ctest --test-dir build --output-on-failure            # everything
ctest --test-dir build -R AnalyticField --output-on-failure
```

## Labels

Each test carries a tier label and a category label, assigned in
`CMakeLists.txt`:

| Label | Meaning |
|---|---|
| `quick` | Fast enough to run on every push; this is what the CI `test` job runs. |
| `nightly` | Too slow or too statistics-hungry for every push. Run by the scheduled pipeline, which runs the complete suite. |
| `unit` | Exercises a class or function in isolation, no physics input. |
| `physics` | Involves media, components, transport, ... |
| `cuda` | Needs a GPU; only built with `-DGARFIELD_WITH_CUDA=ON`. |

As a rule of thumb, a `quick` test should take less than about ten seconds.

## What is covered

| Test | What it covers | Labels |
|---|---|---|
| `CollisionTypes.test` | Collision-type enumerations (checked at compile time) | quick, unit |
| `ComponentContract.test` | Rules every component obeys, whichever component it is; the electrode-label contract | quick, physics |
| `Exceptions.test` | Exception classes and their messages | quick, unit |
| `Geometry.test` | Solids (containment and surface panels), polygons, the geometry container | quick, unit |
| `Grid.test` | `ComponentGrid`: interpolation, periodicities, maps | quick, unit |
| `InterfacePanels.test` | Segment/panel crossing, in 3D, 2D, rotational and folded layouts | quick, unit |
| `LinAlg.test` | Sparse and dense solvers, both backends | quick, unit |
| `Noise.test` | Noise generation in `Sensor` | quick, unit |
| `Numerics.test` | Quadrature, interpolation, Bessel functions, CERNLIB kernels | quick, unit |
| `Overloads.test` | Scan of the headers for inherited methods a derived class hides | quick, unit |
| `Random.test` | Random engines, seeding and distributions | quick, unit |
| `SignalProcessing.test` | What the `Sensor` does with a signal once induced: contributions, convolution, shaping | quick, unit |
| `Symmetry.test` | Symmetry operations | quick, unit |
| `Vector.test` | `Vector` / `Vec3D` | quick, unit |
| `AnalyticField.test` | `ComponentAnalyticField`: fields, signals, wire sag | quick, physics |
| `AvalancheGrid.test` | Grid avalanche in a uniform field: size, saturation, signal | quick, physics |
| `AvalancheGridSpaceCharge.test` | Grid avalanche with space charge | quick, physics |
| `AvalancheMC.test` | Gain, attachment and trapping in `AvalancheMC` | quick, physics |
| `AvalancheMCGain.test` | Gain and excess noise factor of a multiplication layer (silicon) and of a strongly diffusing gas, pinned against the analytic values at coarse and fine steps; per-line ionisation integrals | quick, physics |
| `BridgeHitting.test` | Sampling of the first-hitting fraction of a Brownian bridge | quick, unit |
| `StepSizeHint.test` | Step size hints of the components and their minimum over a sensor | quick, unit |
| `AvalancheMicroscopic.test` | Microscopic tracking: thresholds, induced charge, limits | quick, physics |
| `Deexcitation.test` | De-excitation and photon transport in `MediumMagboltz` | quick, physics |
| `DriftLineRKF.test` | Drift lines, induced charge, avalanche | quick, physics |
| `FieldMap.test` | `ComponentFieldMap`: interpolation on a mesh written by the test | quick, physics |
| `FieldMapFormats.test` | The Ansys, Comsol and Elmer importers, on the maps in `Examples/` | quick, physics |
| `GasFile.test` | Writing, reading and rejecting gas files | quick, physics |
| `Magboltz.test` | Energy range of the Magboltz interface | quick, physics |
| `MicroscopicSwarm.test` | Drift velocity and Townsend coefficient vs the gas tables | nightly, physics |
| `Multithreading.test` | Thread safety and reproducibility of transport | quick, physics |
| `NeBem2d.test` | `ComponentNeBem2d` | quick, physics |
| `Penning.test` | Penning transfer: Townsend adjustment and microscopic transfers | quick, physics |
| `NeBem3d.test` | `ComponentNeBem3d`: parallel-plate solution and weighting field | quick, physics |
| `Poisson2d.test`, `Poisson3d.test` | The built-in Poisson solvers | quick, physics |
| `SemiconductorMedia.test` | The five semiconductor media: shared contract, state, silicon in detail | quick, physics |
| `InducedCharge.test` | Generation of the signal: a drifting charge induces exactly one elementary charge | quick, physics |
| `SuperParticle.test` | Merging and splitting of super particles | quick, physics |
| `Tcad.test` | The TCAD importers, in two and three dimensions | quick, physics |
| `TrackSrim.test` | Clusters from a SRIM stopping-power table: range, energy balance, W | quick, physics |
| `TrackTrim.test` | Clusters replayed from a TRIM EXYZ file | quick, physics |
| `TrackBichsel.test`, `TrackHeed.test` | Energy loss and ionisation | quick, physics |
| `VectorCuda.test` | `Vector` in device code | cuda, unit |

Sizeable parts of the library have no test at all -- the visualisation
classes, most field-map formats (Ansys, CST, Elmer, Tcad, ...), the solids
and the geometry classes, `AvalancheMicroscopic` and most `Track`
implementations. Please add to the table above when you close one of
those gaps.

## Adding a test

Add `MyThing.test.cpp` and one line to `CMakeLists.txt`:

```cmake
garfield_add_test(MyThing.test SOURCE MyThing.test.cpp LABELS "quick;physics")
```

Write the test as a set of named functions, one per property being checked,
and call them from `main`. Do not stop at the first failure: the checks in
`Assert.hh` count failures and carry on, so that a single run reports
everything that is wrong.

```cpp
#include "Assert.hh"

namespace {

/// A linear potential is interpolated exactly.
void TestInterpolation(Component& cmp) {
  EXPECT_NEAR(cmp.ElectricField(x, y, z), v / d, 1.e-6 * v / d);
}

}  // namespace

int main() {
  TestInterpolation(cmp);
  return TEST_SUMMARY("MyThing.test");
}
```

The macros report the source location and the values that were compared:

| Macro | Checks |
|---|---|
| `EXPECT_TRUE(x)`, `EXPECT_FALSE(x)` | a condition |
| `EXPECT_NEAR(a, b, tol)` | `abs(a - b) <= tol` |
| `EXPECT_CLOSE(a, b, eps)` | `abs(a - b) <= eps * abs(b)` |
| `EXPECT_EQUAL(a, b)` | `a == b` |
| `EXPECT_LT/LE/GT/GE(a, b)` | an ordering |
| `EXPECT_THROW(statement, exception)`, `EXPECT_NO_THROW(statement)` | exceptions |

Each macro returns whether the check passed, which is how a test bails out
after a failed precondition or skips one iteration of a loop:

```cpp
if (!EXPECT_TRUE(cmp.Initialise())) return;
...
if (!EXPECT_EQUAL(status, 0)) continue;
```

Not every test is a compiled programme: `Overloads.test` runs
`check_overloads.py` over the public headers and fails if a derived class
declares a method that makes an inherited one unreachable. Deliberate cases
are listed in the script, with the reason.

`UniformGas.hh` provides a medium whose transport parameters do not depend
on the field, which is what makes an analytic comparison possible in the
avalanche tests. It covers electrons and ions -- not holes, which a gas does
not have. Its defaults include an attachment coefficient, so a test that
wants a carrier to cross the gap has to switch that off.

The timeout set in `CMakeLists.txt` is there to catch a test that hangs, not
to police its run time: the default of 60 s is about an order of magnitude
above what the tests need on a development machine. A test that does not fit
in that budget gets an explicit `TIMEOUT`.

## Conventions

- **One file per class, and name it after what it tests.** The exceptions
  are deliberate: a file may instead cover a *contract* that many classes
  obey (`ComponentContract`, `Symmetry`, `Multithreading`, `Exceptions`) or a
  *phenomenon* that spans subsystems (`Penning`, `Deexcitation`,
  `InducedCharge`, `SuperParticle`). Those two shapes are what make a test
  find bugs in classes nobody thought to look at, so they are worth the
  slight ambiguity about where a new test belongs. When in doubt, ask what
  would have to change for the test to fail: if the answer is one class, it
  goes in that class's file.
- **The tier belongs in the label, not in the file name.** CTest labels whole
  executables, so a slow check can only be moved to the nightly tier by
  giving it a file of its own -- but that file still has to be named after
  its subject. `MicroscopicSwarm.test` is nightly because it takes a minute
  to measure swarm parameters, not because "swarm" means "slow"; there is no
  `AvalancheMicroscopicNightly.test`. Before splitting a test out for its run
  time, measure: reading the 40 MB Elmer meshes turned out to cost about a
  second each, and merging that test back into `FieldMapFormats.test` made
  the pair *faster* than it had been as two programmes, because the process
  starts once.
- **Check against the strongest reference available**, in this order:
  1. an analytic solution (parallel-plate field `V/d`, capacitance of a
     coaxial cell, drift time in a uniform field, `exp(alpha*d)`, ...);
  2. an independent calculation: published or supplied numbers
     (`TrackBichsel.test` compares with the tables Bichsel provided), an
     independent implementation of the same problem (`AnalyticField.test`
     cross-checks strip weighting potentials against a BEM solution), or a
     converged run at much finer settings;
  3. a value recorded from an earlier run of the code itself.

  Do not insist on 1. where 2. tests more. An analytic identity is only worth
  as much as the number of ways of getting it wrong that it detects, and some
  of them (a sum rule, a symmetry) are satisfied by implementations that are
  quite wrong in every other respect; a precomputed reference that pins the
  physics is then the stronger test. What 3. buys is only that the behaviour
  has not changed. That is worth having when nothing better exists -- but say
  in a comment where the number came from, and pick the tolerance from the
  accuracy the code is supposed to deliver, so that the test does not have to
  be adjusted every time the implementation is touched.
- **Read avalanche results through `GetElectrons()`**, not through
  `GetNumberOfElectronEndpoints()` and `GetElectronEndpoint()`. Both
  `AvalancheMicroscopic` and `AvalancheMC` expose their drift lines as a
  vector of structs, so a loop reads

  ```cpp
  for (const auto& electron : aval.GetElectrons()) {
    const auto& p0 = electron.path.front();
    const auto& p1 = electron.path.back();
    ...
  }
  ```

  instead of declaring eleven output doubles per iteration. The endpoint
  accessors are on their way out; the same goes for `GetIons()` and, for
  the microscopic class, `GetHoles()`.
- **Keep reference data with the test.** Small tables belong in the test
  source; anything larger goes into `Data/` and is located through
  `GARFIELD_INSTALL` (see how `TrackBichsel.test` and `Deexcitation.test` are
  registered in `CMakeLists.txt`). The gas files that come with the examples
  are a ready-made source of Magboltz swarm parameters;
  `GARFIELD_GASFILE_DIR` points at them (see `MagboltzGas.hh`).
- **Never compare floating-point numbers for equality.** The CI matrix spans
  several compilers and ROOT versions, so results are not bit-reproducible.
  Choose a tolerance that reflects the accuracy the code is supposed to
  deliver, not the accuracy it happens to have.
- **Seed the random number generator** in tests that sample distributions or
  simulate transport:
  ```cpp
  Garfield::RandomEngineRoot engine(1234567);
  Garfield::Random::SetEngine(engine);
  ```
  Note that `SetEngine` takes a copy, so seeding the original object
  afterwards has no effect on the global stream. ROOT's generator produces
  the same sequence on all platforms, the STL one does not
  (`std::generate_canonical` is implementation-defined). `Random::SetSeed`
  reseeds the engine currently in use; since the default one is
  `RandomEngineRoot`, it is a shorter equivalent as long as the test does
  not set an engine of its own.
- **Set statistical tolerances from the sample**, e.g. five times the
  standard error of the mean, rather than from a value observed once. See
  `Random.test.cpp`.
- **Run single-threaded.** `OMP_NUM_THREADS=1` is set for every test. A test
  that deliberately exercises multithreading should set the number of
  threads itself and be labelled `nightly`.
- **Do not rely on the environment being set up.** CI builds the library but
  does not install it, so `GARFIELD_INSTALL` and friends are not defined. If a
  test needs data files that the library locates through an environment
  variable (the Heed database, ...), point the variable at the copy in the
  source tree using the `ENVIRONMENT` argument of `garfield_add_test`.
- **Write scratch files to the working directory** (CTest runs in the build
  directory) and give them a name that identifies the test.
