# OpenDiS/ExaDiS packages

Packages extend OpenDiS/ExaDiS with new physics or features (precipitates,
FEM coupling, time integrators, custom loading, analysis, ...) without
modifying the core code in `src/`. Packages can be freely combined in a
simulation.


## Available packages

| Package | Description |
|---|---|
| [`particle_apb`](particle_apb/) | Outward anti-phase boundary (APB) force exerted by cuboidal precipitates on the dislocation segments at their interface. Adds the `GLOBAL_MODEL` force contribution `FORCE_PARTICLE_APB` and the `ParticleAPB` python package. |

Examples of python packages used in the tutorial (`FEM`, `Precipitates`,
`MachineStiffnessLoading`, `StressStrainMonitor`, ...) are prototypes
defined in [`tutorial/example.py`](tutorial/example.py).


## How to use packages

### 1. Compile ExaDiS with the packages

Packages that contain C++ code must be compiled into ExaDiS. They are
selected with the cmake option `EXADIS_PACKAGES`, a list of directory
names under `packages/` or absolute paths to package directories located
anywhere:

```bash
./configure.sh -DSYS=<sys> -DEXADIS_PACKAGES="particle_apb;other_package"
cmake --build build -j8
```

Entries can also be separated by commas, and `-DEXADIS_PACKAGES=all`
enables every package under `packages/`. The option can also be set in a
`cmake/sys.cmake.<sys>` file. Write it as a cache variable so that it can
still be changed with `-D` on the command line:

```cmake
set(EXADIS_PACKAGES "particle_apb" CACHE STRING "")
```

Enabling or disabling a package requires rebuilding ExaDiS. The packages
compiled into pyexadis can be checked from python:

```python
import pyexadis
print(pyexadis.packages)                            # e.g. ['particle_apb', 'other_package']
print(pyexadis.Force.GLOBAL_MODEL.available_forces) # includes package force contributions
```

Packages written in python only do not need to be compiled.

### 2. Use the packages in a script

Simulations with packages are run with the `SimulateNetworkPackages`
driver defined in [`packages.py`](packages.py), which takes the list of
packages to run. The user builds the modules (force, mobility, integrator,
...) as usual, including the contributions required by the packages:

```python
import sys
sys.path.append('/path/to/exadis/python')
sys.path.append('/path/to/exadis/packages')
sys.path.append('/path/to/exadis/packages/particle_apb')
sys.path.append('/path/to/exadis/packages/other_package')

from pyexadis_base import CalForce, MobilityLaw, TimeIntegration, ...
from packages import SimulateNetworkPackages
from particle_apb import ParticleAPB
from other_package import OtherPackage

particles = ParticleAPB(edge_length=40.0, apb_energy=0.15)
calforce = CalForce(state=state, force_mode='GLOBAL_MODEL', cell=N.cell, force_list={
    'FORCE_CORE_SELF_PKEXT': {},
    **particles.force_entry(),   # {'FORCE_PARTICLE_APB': {...}}
})

mobility = MobilityLaw(state=state, mobility_law='FCC_0', ...)
timeint  = TimeIntegration(state=state, integrator='Trapezoid', force=calforce, mobility=mobility)

otherpackage = OtherPackage(...)
...

sim = SimulateNetworkPackages(state=state, calforce=calforce, mobility=mobility,
                              timeint=timeint, ..., packages=[particles, otherpackage])
sim.run(N, state)
```

Packages are run in the order in which they are listed. The driver checks
that the packages can be combined and that the modules satisfy their
requirements, and raises an error otherwise (e.g. if a package was not
compiled into pyexadis, or if the force module does not contain the
package contribution).

Packages are not supported by the `SimulateNetwork` and
`SimulateNetworkPerf` drivers, which raise an error if given the
`packages` option. Packages that only provide modules can however
be used with any driver, see the documentation of each package.


## How to write packages

A package is made of up to two parts, both located in its own directory:

- **A python part**, a class deriving from `Package` (`packages.py`) that
  implements only the hooks it needs. The `SimulateNetworkPackages` driver
  calls the hooks of every package around each stage of the time step
  (`before_<stage>`, `after_<stage>`), at the start and end of the run
  (`initialize`, `finalize`) and when writing configurations
  (`write_config`). A package can also fully replace a stage, declare the
  modules it requires, and its dependencies on or conflicts with other
  packages.
- **A compiled part**, C++ code compiled into ExaDiS when the package is
  enabled with `EXADIS_PACKAGES`. Files are picked up by name in the
  package directory: `force_*.h` (force contributions added to the
  `GLOBAL_MODEL` force), `mobility_*.h` (mobility laws), `pybind_*.h`
  (python bindings), `package.cmake` (configure-time script) and
  `CMakeLists.txt` (build script, e.g. to compile sources into pyexadis or
  build executables).

See the [tutorial](tutorial/README.md) for a step-by-step guide to writing
packages, with examples of each kind of package. The packages listed above
can also be used as templates.
