# Package `particle_apb`

User package that implements the outward anti-phase boundary (APB) force
exerted by cuboidal precipitates (particles) on the dislocation segments
located at their interface, ported from Tushar Jogi's ParaDiS ParticleForce.c.

The force is computed in ExaDiS by the `GLOBAL_MODEL` force contribution
`FORCE_PARTICLE_APB` (`force_particle_apb.h`), which is available when
ExaDiS is built with the package enabled:

```
./configure.sh -DEXADIS_PACKAGES=particle_apb ...
```

## Usage
The user builds the GLOBAL_MODEL force including the contribution
of the package (`force_entry()` returns the matching `force_list` entry), and
gives the package to the driver, which checks that the force module
actually contains the contribution with the same parameters:

```python
from particle_apb import ParticleAPB
from packages import SimulateNetworkPackages

particles = ParticleAPB(edge_length=40.0, apb_energy=0.15)
calforce = CalForce(state=state, force_mode='GLOBAL_MODEL', cell=cell, force_list{
    'DDD_FFT_MODEL': {'Ngrid': Ngrid},
    ...,
    **particles.force_entry()
})
...
sim = SimulateNetworkPackages(..., calforce=calforce, packages=[particles])
```

## Parameters

`edge_length` corresponds to ParaDiS `ScaleFactor * Cubelength`. Both it and `transition_length` (default 10) are in units of `state["burgmag"]`, which is specified in meters. The default `apb_energy` is 0.15 J/m². With `num_particles=1` (default), the inclusion is centered in the cell. Values from 2 through 8 populate the cell octants in the original ParaDiS order. Zero disables the contribution.

The axis-aligned particle surface is given by `x⁴ + y⁴ + z⁴ = (edge_length/2)⁴` relative to its center. The segment midpoint samples the outward surface normal and the original tanh profile within the transition distance on either side. Each endpoint receives half the integrated force. This applies to every segment character and retains the component perpendicular to the slip plane. Periodic directions use ExaDiS's minimum-image convention.