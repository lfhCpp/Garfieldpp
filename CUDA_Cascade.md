# Electron and photon cascades in a frozen field

Compile a C++17 .cu translation unit with nvcc and link the matching Garfield library. The new batch entry point is independent of the legacy AvalancheMicroscopic GPU stack.

```cpp
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/MicroscopicCascade.cuh"
using namespace Garfield;

int main() {
  MediumMagboltz gas("ar", 90., "ch4", 10.);
  using C = MicroscopicCascade;
  C::Tracks particles{
    C::Track::Seed({0., 0., .5}, 35., 101),       // electron
    C::Track::Seed({0., 0., .5}, 11.624, 102, true) // photon
  };
  auto tracks = CudaMicroscopicCascade::Run(gas, particles);
  return tracks.size() < particles.size();
}
```

For CPU use MicroscopicCascade.hh and MicroscopicCascade::Run. The default gap spans 0 to 1 cm at 141 V/cm. Pass a third argument such as C::Gap{0., 1., 282.} or a field view with these two const methods. Both methods must be device-callable on CUDA, using device-accessible storage.

- int operator()(C::Vec position, int& cache, C::Vec& E) returns 1 inside, 0 outside and -1 for an error. E is in V/cm.
- double distance(C::Vec position, C::Vec unitDirection) returns the straight ray distance in cm to the first opaque surface, or positive infinity for no intersection.

The optional fourth argument CascadeOptions sets the absolute end time in ns (10000), total track capacity (262144), segment length in collisions (512), maximum transitions per track (100000) and radiation trapping (true). To reuse uploaded data, construct MicroscopicCascade host(gas), then CudaMicroscopicCascade device(host) and call device.Transport(particles, field, options) repeatedly. Constructing host with trapping disabled omits the line profiles permanently. Use a dedicated gas object. Construction enables detailed deexcitation, switches off simplified Penning and rebuilds the gas data. Set GARFIELD_INSTALL to the installation containing share/Garfield/Data/Deexcitation. Recreate the tables after changing gas parameters.

Seed positions and times are in cm and ns, energies in eV. Give each primary a unique random stream. Initial directions are isotropic and can be overridden with a unit vector in track.p.dir. Output starts with the input particles in order. Secondary order depends on scheduling. The parent index refers to this same output array. Start data is in start, time and energy. Final data is in p. A photon ends at absorption, escape or timeout. A line absorption can initiate another cascade. The absorption level indexes the frozen state array for a line and a continuum term otherwise. Delayed transitions beyond the window are counted in pending. Impact, photoelectric, Penning and associative products mark ion creation sites via their start positions. No ions are propagated.

Physics follows the Ar deexcitation states available in MediumMagboltz and its continuum optical tables. Excitations without mapped states do not decay. The implementation samples truncated Voigt emission and interpolates tabulated ROOT Voigt absorption rates on 8192 logarithmically spaced intervals per line. It follows secondary electrons including Auger and fluorescence electrons. The electron table must be linear up to at most 400 eV with Opal or uniform splitting. Configure the photon and electron energy ranges before calling Run. Unsupported tables, transport failures and capacity overruns throw exceptions. The model assumes a static field, one homogeneous medium, no magnetic field, no electrode reflections, no signal formation and no space-charge feedback. Execution order across tracks is independent of physical time under these assumptions.

## CUDA collision sampling and reproducibility

The CUDA batch and cascade paths use a local upper bound for the collision rate.
During a free flight in the sampled field, energy follows a quadratic in time.
The sampler chooses a time window in which the energy can move by at most
3.99 bin widths. It bounds the rate with the maximum over the current bin
and up to four neighbouring bins on each side. If the next proposal falls
outside the window, sampling restarts at the window boundary. This boundary
does not cause a physical collision or a field update.

The generator, seed format and precision are unchanged. The number of random
draws per accepted collision can change, so an identical seed may give a
different trajectory from the CPU or an earlier CUDA build. Compare ensembles
using collection fractions and arrival-time distributions. Keep the same
sampler version and configuration when replaying individual tracks.

Recompile CUDA consumers with both MicroscopicBatch.hh and MicroscopicBatch.cuh
from this revision. CudaMicroscopicBatch uploads the rate bounds alongside the
original rates. Use its View() for device code so both tables are present.
