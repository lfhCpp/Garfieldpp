# Charge collection in an irradiated silicon strip sensor

Charge-collection efficiency (CCE) of a 200 um thick, 55 um pitch silicon
strip sensor after irradiation, using electric field and trap maps imported
from Sentaurus Device. The example is set up so that the result can be
compared directly with the transient that TCAD itself computes for the same
device; the reference values are in `reference/`.

```
./cce mesh fluence wfield [nPairs]
./cce n2271_des 1e15 wfield_4e15.txt
```

`runs.sh` has the five configurations that come with reference values.
`nPairs` is the number of electron/hole pairs deposited and defaults to 16000,
the charge left by a minimum-ionising particle crossing the sensor. A run with
the default takes about twenty seconds, of which some four are spent reading
the maps.

## What the program does

* Imports the mesh (`.grd`) and the nodal solution (`.dat`) into a
  `ComponentTcad2d`. The map covers a single pitch and is repeated along `x`.
  Besides the electric field it provides the electron and hole drift
  velocities and the occupancies of the three trap levels.
* Associates the silicon bulk with a `MediumSilicon`. Only regions that have a
  medium are drift regions, so the oxide and the contacts are excluded.
* Sets the trap parameters. The introduction rates and capture cross-sections
  are hardcoded in `cce.C` and match the TCAD deck; the concentrations are the
  introduction rates times the fluence.
* Takes the drift velocities, the trapping rates and the impact ionisation
  coefficients from the map, so that the transport is described by the same
  models as in the TCAD run. 
* Defines the weighting fields of three neighbouring strips twice over: once
  analytically with `ComponentAnalyticField`, and once by importing the
  numerical map into a `ComponentGrid`. 
* Deposits a line of charge along `y` at the centre of the middle strip,
  smeared in `x` with a sigma of 1 um, and drifts the carriers with
  `AvalancheMC`, taking the drift velocity and the trapping rate from the map.
* Writes the induced currents to `<mesh>_<strip>Signal_<analytic|numeric>.csv`
  and prints the collected charge and the CCE.

CCE is defined as the charge collected on the centre strip within 19 ns
divided by the deposited charge, which is what the TCAD inspect script used
for the reference values.

## Field maps

| map | fluence [cm-2] | bias [V] | weighting field |
|---|---|---|---|
| `n2271_des` | 1e15 | -1000 | `wfield_4e15.txt` |
| `n2279_des` | 4e15 | -1000 | `wfield_4e15.txt` |
| `n2287_des` | 8e15 | -1000 | `wfield_8e15.txt` |
| `n2296_des` | 8e15 | -500 | `wfield_8e15.txt` |
| `n2305_des` | 8e15 | -250 | `wfield_8e15.txt` |

The geometry is the same throughout.

Of the datasets in the `.dat` files, Garfield reads the electrostatic
potential, the electric field, the electron and hole drift velocities and
mobilities, the impact ionisation coefficients, the lifetimes and the trap
occupancies. The rest is ignored.

Note that the lifetime datasets are the ordinary Shockley-Read-Hall bulk
lifetimes (milliseconds here) and have nothing to do with the radiation
damage: they do not scale with fluence, and they are some six orders of
magnitude weaker than the capture rate of the radiation-induced traps. This
example therefore enables the trap occupancy map and not the lifetime map.

## Weighting fields

The numerical weighting field was obtained in TCAD by solving the device
twice, once with the centre implant at 0 V and once at 1 V, and subtracting
the two solutions. 
The values are given to six significant digits.

## TCAD input files

`tcad/` holds the Sentaurus command files, with the workbench placeholders
(`@temp@`, `@voltage@`, `@fluence@`, ...) left in place so that they serve as
templates:

| file | what it does |
|---|---|
| `2D_1pixel.jrl` | structure editor journal, one pitch (the map Garfield reads) |
| `2D_5pixel_MIP.jrl` | structure editor journal, five pitches with a refined track |
| `sdevice_fieldmap_des.cmd` | steady state on the one-pitch mesh; produces the `.grd`/`.dat` |
| `sdevice_transient_des.cmd` | transient on the five-pitch mesh, MIP injected as a `HeavyIon` |
| `sdevice.par` | parameter file for both |
| `wfield/` | how the weighting field was produced and exported |
| `attachment_vis.tcl` | exports the trapping rates on a regular grid (see below) |

The transient injects `LET_f = 1.282e-5` pC/um over 200 um, i.e. 16005
electron/hole pairs, which is why `nPairs` defaults to 16000.

The intermediate `.tdr` files from which the weighting fields were computed
have not been kept, so `wfield/` documents the method but does not rerun it.

`attachment_vis.tcl` is not used by `cce.C`; it is there for the case where
only a `.tdr` is available, or where the field map is already being handled
by a `ComponentGrid`. It samples the trap occupancies and writes out the
trapping *rates* of electrons and holes, which can then be imported with
`ComponentGrid::LoadElectronAttachment` / `LoadHoleAttachment`. Reading the
`.dat` directly, as `cce.C` does, is the simpler route and should be
preferred.

## Reference values

`reference/cce.csv` lists the CCE that TCAD obtains for each configuration,
and `reference/transient_<map>.csv` are the corresponding transients
(currents on the centre, neighbouring and back electrodes), converted from
the Sentaurus DF-ISE `xyplot` files. Re-integrating the centre-strip current
in those CSV files reproduces the tabulated CCE.
