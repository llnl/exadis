# Tutorial: writing OpenDiS/ExaDiS packages

This tutorial explains how to write **packages** that extend the OpenDiS/ExaDiS
simulation driver with new physics or features (e.g. precipitates, FEM
coupling, custom loading, analysis, ...), and how packages can be freely
**combined** in a simulation.

Each package is a small object that implements only what it needs, and a
single driver, `SimulateNetworkPackages` (`packages/packages.py`), runs a
list of them:

```python
sim = SimulateNetworkPackages(..., packages=[FEM(), Precipitates()])
```

Combining packages is just a matter of listing them. The tutorial covers,
step by step:

1. how the driver calls packages during a run (this section);
2. how to write a package with python hooks ([Writing a package](#writing-a-package));
3. how a package can fully replace a step stage ([Replacing a stage](#replacing-a-stage));
4. how a package declares the modules it needs ([Packages that require specific modules](#packages-that-require-specific-modules));
5. how a package adds C++ code compiled into ExaDiS: force contributions,
   mobility laws or modules ([Packages with compiled contributions](#packages-with-compiled-contributions-forces-mobilities)).

The examples used throughout the tutorial are runnable:

- [`example.py`](example.py) (in this folder): python packages (`FEM`, `Precipitates`,
  `MachineStiffnessLoading`, `StressStrainMonitor`, ...) combined in a simulation;
- [`../particle_apb/`](../particle_apb/): a package adding a compiled
  `GLOBAL_MODEL` force contribution;
- [`../example_module/`](../example_module/): a package compiling its own C++
  module, exposed as a pyexadis submodule.


## Overview: how the driver runs packages

Before writing a package, it helps to know where packages are called during
a run. `SimulateNetworkPackages.run()` executes the following sequence, and
calls the package hooks marked with `←`:

```
SimulateNetworkPackages.run()
 ├─ setup (restart check, timer, step counters)
 ├─ check module requirements of all packages
 ├─ initialize()                       ← each package, in list order
 ├─ initial plot and configuration     (write_config() ← each package)
 ├─ time-stepping loop: step()
 │   ├─ step_begin
 │   ├─ step_integrate
 │   ├─ step_topological_operations
 │   ├─ step_update_response
 │   ├─ step_write_files               (write_config() ← each package)
 │   ├─ step_print_info
 │   ├─ step_visualize
 │   └─ step_end
 ├─ final results and plot
 └─ finalize()                         ← each package, in reverse list order
```

Each step is split into **stages**, those of `SimulateNetwork.step()`
(listed in `STAGES` in `packages.py`). A package can act around each
stage, and every stage is executed as:

```
before_<stage>   of every package that defines it, in list order
<stage>          of the ONE package that replaces it, otherwise the default SimulateNetwork version
after_<stage>    of every package that defines it, in list order
```

Both `run()` and `step()` are written out explicitly in
`SimulateNetworkPackages`, so the whole sequence can be read in one place.
The next sections show how to plug into it.


## Writing a package

A package derives from `Package`, gives itself a unique `name`, and defines
any subset of the hooks below. Hooks that are not defined are never called
and cost nothing during the run.

| Hook | When it is called |
|---|---|
| `setup(self, sim, state)` | When the driver is constructed. Check options, allocate data, find other packages. |
| `initialize(self, sim, N, state)` | Once, when the run starts, before the first configuration is written. |
| `before_<stage>(self, sim, N, state)` | Before a step stage. |
| `after_<stage>(self, sim, N, state)` | After a step stage. |
| `<stage>(self, sim, N, state)` | Instead of a step stage (must be declared in `replaces`, see below). |
| `write_config(self, sim, N, state, basename)` | Each time the driver writes a configuration, to write package-specific files. |
| `finalize(self, sim, N, state)` | Once, after the last step, in reverse package order. |

Every hook receives the driver (`sim`), the dislocation network (`N`) and
the state dictionary. Through `sim` a package can access the driver
modules (`sim.calforce`, `sim.mobility`, `sim.timeint`, ...) and options
(`sim.write_dir`, ...).

### Example: a minimal package

```python
from packages import Package

class Precipitates(Package):
    name = 'Precipitates'

    def __init__(self, precipitates=None):
        self.precipitates = precipitates
        self.num_calls = 0

    def after_step_integrate(self, sim, N, state):
        # handle dislocation/precipitate intersections after nodes have moved
        self.num_calls += 1

    def finalize(self, sim, N, state):
        print(f'[{self.name}] intersection handled {self.num_calls} times')
```

### Example: an analysis package

A package that only reads the state can be added to any simulation:

```python
class StressStrainMonitor(Package):
    name = 'StressStrainMonitor'

    def __init__(self, freq=1):
        self.freq = freq
        self.history = []

    def after_step_update_response(self, sim, N, state):
        if state["istep"] % self.freq == 0:
            self.history.append((state["istep"], state["strain"], state["stress"]))
```

### Order of execution

Packages are called in the order they are listed in `packages`, and
`finalize()` in reverse order (last set up, first torn down). If a package
must run before another one at the same stage, list it first.

### Sharing data between packages

Packages do not need to know about each other's internals. They can:

- publish results in the state dictionary under their name, e.g.
  `state['FEM'] = {...}`, for other packages to read;
- look up another package with `sim.get_package('FEM')`.

### Declaring dependencies and incompatibilities

```python
class SurfaceSteps(Package):
    name = 'SurfaceSteps'
    requires = ('FEM',)              # needs the FEM package to be present
    conflicts = ('PeriodicImages',)  # cannot run together with this package
```

These declarations are checked when the driver is constructed, so an
invalid combination fails before anything runs.


## Replacing a stage

Some packages must fully override a stage: the default implementation must
not run at all. Such a package lists the stage in `replaces` and implements
a method with the stage name.

```python
class MachineStiffnessLoading(Package):
    """Strain-rate loading with a loading machine of finite stiffness"""
    name = 'MachineStiffnessLoading'
    replaces = ('step_update_response',)

    def __init__(self, erate, Kmachine):
        self.erate = erate
        self.Kmachine = Kmachine

    def step_update_response(self, sim, N, state):
        # Full replacement: this method takes over everything the default
        # stage does, including fetching the plastic strain increment.
        ...
        return state
```

Rules enforced by the driver when it is constructed:

- **One package per stage.** If two packages replace the same stage, the
  driver raises an error: two full overrides cannot be combined
  automatically, so the user must resolve the conflict (e.g. write one
  package that does both).
- **Replacement must be declared.** A package that defines a stage method
  without listing it in `replaces` gets an error pointing it to
  `before_<stage>`/`after_<stage>`. This prevents a hook meant to add work
  from silently disabling the default behavior.
- **Additive hooks still run.** `before_`/`after_` hooks of other packages
  run around a replaced stage, so e.g. `StressStrainMonitor` works whether
  `step_update_response` is the default one or a replacement.

A replacing package can still run the default implementation, for instance
to reuse it under some conditions:

```python
    def step_update_response(self, sim, N, state):
        if not self.active:
            return sim.default_stage('step_update_response', N, state)
        ...
```


## Packages that require specific modules

Some packages only work with specific modules, e.g. the FEM package needs
its own mobility law `MobilityLawFEM`, or a package needs a `GLOBAL_MODEL`
force containing an FFT contribution. A package declares this in
`requires_modules`, which maps a module slot (`calforce`, `mobility`,
`timeint`, `topology`, `collision`, `remesh`, `cross_slip`) to either:

- a **class**: the module must be an instance of it;
- a **`ModuleRequirement`** object, which inspects the module.

```python
class FEM(Package):
    name = 'FEM'
    requires_modules = {'mobility': MobilityLawFEM}


class FFTStressField(Package):
    name = 'FFTStressField'
    requires_modules = {
        'calforce': CalForceRequirement(
            force_mode='GLOBAL_MODEL',
            force_list=[('FORCE_FFT', 'FORCE_LONG_FFT_SHORT_ISO')],
        ),
    }
```

Available requirements:

| Requirement | Checks |
|---|---|
| `SomeClass` or `IsInstance(SomeClass)` | the module is an instance of `SomeClass` (a tuple of classes accepts any of them) |
| `CalForceRequirement(force_mode=..., force_list=[...])` | the module is a `CalForce`, optionally with the given `force_mode` and, for `GLOBAL_MODEL`, with the given `force_list` entries. A tuple entry accepts any one of several equivalent names. |
| `AllOf(req1, req2, ...)` | all the given requirements |

New requirements are written by deriving from `ModuleRequirement` and
implementing `check(module)`, which returns the list of problems found
(empty if the requirement is satisfied).

If requirements depend on the package options, set them per instance:

```python
    def __init__(self, Ngrid):
        self.requires_modules = {'calforce': CalForceRequirement(force_mode='GLOBAL_MODEL')}
```

### The user builds and wires the modules

Packages do not build or modify modules. The user builds them in the usual
order and passes the same objects everywhere they are needed. This matters
because exadis binds modules to each other at construction: `TimeIntegration`
and `Topology` keep the force and mobility they were built with, and call
them internally during the step.

```python
calforce = CalForce(force_mode='CUTOFF_MODEL', state=state, cutoff=0.1*Lbox)
mobility = MobilityLawFEM(MobilityLaw(mobility_law='BCC_0B', state=state, ...))

timeint  = TimeIntegration(integrator='Trapezoid', multi=2, state=state,
                           force=calforce, mobility=mobility)
# TopologyParallel only supports pyexadis modules; MobilityLawFEM is python-based
topology = Topology(topology_mode='TopologySerial', state=state,
                    force=calforce, mobility=mobility)

sim = SimulateNetworkPackages(state=state, calforce=calforce, mobility=mobility,
                              timeint=timeint, topology=topology, ...,
                              packages=[FEM()])
```

### What the driver checks

When the run starts, before the `initialize()` hooks, the driver checks for
every package:

1. that the driver module satisfies the requirement, e.g.
   `Package FFTStressField: module calforce does not satisfy the package
   requirements: force_list must contain FORCE_FFT or FORCE_LONG_FFT_SHORT_ISO,
   got ['FORCE_CORE_SELF_PKEXT']`;
2. that the modules bound to it (`timeint` and `topology` for force and
   mobility, `cross_slip` for force) use the same object, e.g.
   `Package FEM: module timeint is not bound to the mobility module of the
   driver. Build timeint with the same MobilityLawFEM object.`

This catches the easy mistake of giving `MobilityLawFEM` to the driver but
building `timeint` with the base mobility law, in which case the FEM mobility
would silently be skipped during time integration.

Because the check runs at `run()`, a module replaced on the driver after
construction (`sim.mobility = ...`) is also checked.


## Packages with compiled contributions (forces, mobilities)

Some packages must change the forces or velocities computed inside ExaDiS
(e.g. during `step_integrate`, or in topological operations). For
performance and GPU support, these contributions are written in C++ and
compiled into ExaDiS, but their code stays in the package directory,
outside of `src/`. They are enabled when building ExaDiS with the cmake
option `EXADIS_PACKAGES`, a list of package directory names under
`packages/` or absolute paths to package directories located anywhere:

```bash
cmake -DEXADIS_PACKAGES="particle_apb;/path/to/my_package" ...
cmake -DEXADIS_PACKAGES=all ...   # every directory under packages/
```

The following files of an enabled package are picked up:

| File | Content |
|---|---|
| `force_*.h` | Force contributions registered with `EXADIS_FORCE(Type, FORCE_ALIAS)`. They are added to the list of contributions of the `GLOBAL_MODEL` force, exactly like the core contributions of `src/force_types/`. |
| `mobility_*.h` | Mobility laws registered with `EXADIS_MOBILITY(Type, ALIAS)`. |
| `pybind_*.h` | Python bindings, compiled into the pyexadis module. Force types are bound with `EXADIS_FORCE_BINDING(Name) { ... }`, in which `m` is the `pyexadis.Force` submodule. |
| `package.cmake` | Optional cmake script included at configure time (`EXADIS_PACKAGE_NAME`, `EXADIS_PACKAGE_DIR` and `EXADIS_PACKAGE_NAMES` are defined), e.g. to check options or dependencies on other packages. |
| `CMakeLists.txt` | Optional cmake build script, added with `add_subdirectory` once the `exadis` and `pyexadis` targets are defined, to compile package sources (see *Packages with compiled modules*). |

The package directory is added to the include paths, so headers are
included by their file name: file names and force/mobility aliases must be
unique across the core and all enabled packages (checked at build time).

A `GLOBAL_MODEL` contribution is used by adding its alias to the
`force_list` of the force module, with a dict of keyword arguments of its
python `Params` class (the `Params` class must therefore be bound in
`pybind_*.h`), or directly a `Params` object:

```python
calforce = CalForce(state=state, force_mode='GLOBAL_MODEL', cell=cell, force_list={
    'FORCE_CORE_SELF_PKEXT': {},
    'FORCE_PARTICLE_APB': {'edge_length': 40.0, 'apb_energy': 0.15},
})
```

Available contributions and compiled packages can be listed from python
with `pyexadis.Force.GLOBAL_MODEL.available_forces` and `pyexadis.packages`.

The python side of the package declares the requirement on the force
module as usual, and should check that pyexadis was built with the package
enabled. See [`../particle_apb/`](../particle_apb/) for a complete example:

```
particle_apb/
  force_particle_apb.h    # ForceSegParticleAPB, registered as FORCE_PARTICLE_APB
  pybind_particle_apb.h   # pyexadis.Force.PARTICLE_APB and its Params class
  particle_apb.py         # ParticleAPB package
  test_particle_force.py
```

```python
from particle_apb import ParticleAPB

particles = ParticleAPB(edge_length=40.0)    # fails if not compiled in pyexadis
calforce = CalForce(state=state, force_mode='GLOBAL_MODEL', cell=cell,
                    force_list={'FORCE_CORE_SELF_PKEXT': {}, **particles.force_entry()})
...
sim = SimulateNetworkPackages(..., calforce=calforce, packages=[particles])
```

When the run starts, `ParticleAPB` checks that the force module contains
`FORCE_PARTICLE_APB` with the same parameters as the package.

### Packages with compiled modules

A package can also compile its own C++ sources, e.g. a module exposed to
python as a pyexadis submodule, or a standalone executable. It does so in
its own `CMakeLists.txt`, which is processed after the `exadis` and
`pyexadis` targets are defined (its build files go to
`<build>/packages/<name>`). See [`../example_module/`](../example_module/):

```
example_module/
  CMakeLists.txt              # builds the example_module executable, adds sources to pyexadis
  example_module.h/.cpp       # module code (main() guarded by #ifndef EXADIS_PYBIND)
  pybind_example_module.cpp   # pyexadis.example_module submodule
  example.py
```

```cmake
add_executable(example_module example_module.cpp)
target_include_directories(example_module PRIVATE ${EXADIS_INCLUDE_DIRS})
target_link_libraries(example_module PRIVATE exadis ${EXADIS_EXTERN_LIBS})

if(EXADIS_PYTHON_BINDING)
    target_sources(pyexadis PRIVATE pybind_example_module.cpp example_module.cpp)
endif()
```

The submodule is registered with `EXADIS_MODULE_BINDING(Name) { ... }`, in
which `m` is the pyexadis module. Unlike force bindings, module bindings
are not deduplicated: they must be written in a source file compiled once
into pyexadis (`pybind_*.cpp` added with `target_sources`), and never in a
`pybind_*.h` header, which is included in several pyexadis source files.

Target names (e.g. `example_module`) must be unique across all enabled
packages and the core.


## Complete example

```python
import numpy as np
from pyexadis_base import (ExaDisNet, DisNetManager, CalForce, MobilityLaw,
                           TimeIntegration, Collision, Topology, Remesh)
from packages import SimulateNetworkPackages
from example import (FEM, MobilityLawFEM, Precipitates,
                     MachineStiffnessLoading, StressStrainMonitor)

# state, Lbox and the network N are defined as in main() of example.py
calforce  = CalForce(force_mode='CUTOFF_MODEL', state=state, cutoff=0.1*Lbox)
mobility  = MobilityLawFEM(MobilityLaw(mobility_law='BCC_0B', state=state, Medge=2600.0,
                                       Mscrew=20.0, Mclimb=1e-4, vmax=3400.0))
timeint   = TimeIntegration(integrator='Trapezoid', multi=2, state=state,
                            force=calforce, mobility=mobility)
collision = Collision(collision_mode='Retroactive', state=state)
topology  = Topology(topology_mode='TopologySerial', state=state,
                     force=calforce, mobility=mobility)
remesh    = Remesh(remesh_rule='LengthBased', state=state)

packages = [
    FEM(),                                              # requires MobilityLawFEM
    Precipitates(),                                     # after_step_integrate hook
    MachineStiffnessLoading(erate=3e3, Kmachine=50e9),  # replaces step_update_response
    StressStrainMonitor(freq=10),                       # reads the state only
]

sim = SimulateNetworkPackages(
    calforce=calforce, mobility=mobility, timeint=timeint,
    topology=topology, collision=collision, remesh=remesh,
    loading_mode='strain_rate', erate=3e3, edir=np.array([0., 0., 1.]),
    max_step=1000, burgmag=state["burgmag"], state=state,
    print_freq=1, write_freq=100, write_dir="output_example_packages",
    packages=packages,
)
sim.run(N, state)
```

See `main()` in [`example.py`](example.py) for the full runnable script:

```bash
cd packages/tutorial
python example.py 20
```

The optional argument is the number of steps (default 1000).


## Limitations and open points

- **Forces and velocities seen by the integrator.** With the Trapezoid, RKF
  and Subcycling integrators, forces and velocities are recomputed inside
  ExaDiS during `step_integrate`, using the modules the integrator was built
  with. A package that must change them has to provide a force or mobility
  module (as FEM does with `MobilityLawFEM`), or a compiled contribution
  (see [Packages with compiled contributions](#packages-with-compiled-contributions-forces-mobilities)); hooks around `step_integrate` cannot do it.
- **Compiled contributions require a rebuild.** Enabling or disabling a
  package with compiled contributions requires rebuilding ExaDiS, and all
  enabled contributions are compiled into the `GLOBAL_MODEL` force (the
  ones that are not in the `force_list` only cost a test at run time).
- **Python modules are slower** and are not accepted by `TopologyParallel`.
  For production, modules like `MobilityLawFEM` should be implemented in C++
  and exposed through pybind.
- **Same-object check for native modules.** The check that `timeint` and
  `topology` use the package module only works for python-based modules,
  whose wrappers can be inspected. For native pyexadis modules the binding
  only exists on the C++ side and the check is skipped. It would become
  complete if `TimeIntegration`, `Topology` and `CrossSlip` stored the
  modules they were built with.
- **Strict module sharing.** The same-object check requires every bound
  module to share the required module. Some setups intentionally use a
  different mobility for topology (e.g. `tests/test_gnn/test_gnn.py`); if
  such cases are legitimate, a requirement should be able to state which
  bound modules must share it.
- **`SimulateNetworkPerf`** from pyexadis runs its time loop in C++ 
  (`driver.cpp`), so package hooks are not called there.
- **Integration into OpenDiS.** The hook dispatch could be moved into
  `SimulateNetwork` itself (with an empty package list by default), so that
  existing drivers keep working and no separate driver class is needed.
