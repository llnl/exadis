# Package `particle_apb`

This package implements the outward anti-phase boundary (APB) force exerted by
cuboidal precipitates on dislocation segments near their interfaces. The model
was ported from Tushar Jogi's ParaDiS `ParticleForce.c`.

## Build and run

From the ExaDiS root, add `-DEXADIS_PACKAGES=particle_apb` to your usual
CMake options and build the Python module. For example, with the default
Python output directory and dependencies on the CMake search path, run

```sh
cmake -S . -B build-apb -DEXADIS_PACKAGES=particle_apb -DEXADIS_PYTHON_BINDING=ON
cmake --build build-apb --target pyexadis -j 4
python packages/particle_apb/test_particle_force.py
python packages/particle_apb/example_particle_apb.py
```

Use the same Python environment for configuration and execution. If you set
`PYEXADIS_OUTPUT_DIR`, put that directory first on `PYTHONPATH`.

## Example based on OpenDiS tutorial 06

The example adapts [Simple precipitates](https://github.com/OpenDiS/OpenDiS/blob/main/tutorials/06_simple_precipitates/example_simple_precipitates.py).
The box axes and particle edges follow [100], [010] and [001]. The initial
Burgers vector is a₀/2 [110] and the pure-edge line direction is [1 -1 -2].
For the default cube, one line period spans the box translation (L, -L, -2L). The pieces visible
on opposite sides of the cube are parts of the same dislocation.

The example applies 100 MPa of resolved shear along [110] on (1 -1 1).
For unit slip direction s and unit plane normal n, the applied stress is
100 MPa times (s ⊗ n + n ⊗ s). The driver uses cutoff interactions, FCC
mobility, trapezoidal integration, retroactive collisions, serial topology
and length-based remeshing. Cross-slip is disabled for this single-slip
check. At every step, `GlideCheck` verifies that x − y + z is zero modulo
the cell length L, to within a normal distance of 10⁻⁶ b. It reports the
largest deviation at the end of the run.

The tutorial projects nodes onto impenetrable spheres. Here `GLOBAL_MODEL`
combines `CUTOFF_MODEL` and `FORCE_PARTICLE_APB`. The finite APB force acts
during integration, so the interface is not a hard constraint. The example
uses only the ExaDiS package and does not import the OpenDiS tutorial.

Matplotlib shows the 3D cell beside a true section through the (1 -1 1)
glide plane. The horizontal axis follows the initial line [1 -1 -2] and
positive glide along [110] points upward. Both axes have the same scale.
The plot translates periodic pieces onto x − y + z = 0 and shows a full
line period of length √6 L. The dashed line marks the starting position
at −200 b. The orange disk is the central section of the quartic particle.

### Single particle at 2,000 steps

The PNG and GIF show the same run of [example_particle_apb.py](example_particle_apb.py).
One Burgers-vector magnitude (`b`) is 0.25 nm. The script specifies the center
and full edge length in one row and uses the package defaults for APB energy
and transition length.

| Particle parameter | Value in the figures |
| --- | --- |
| Number and center | One particle at (0, 0, 0), the center of the periodic cell |
| Shape and orientation | Rounded cuboid with a quartic surface and edges along [100], [010] and [001] |
| Full edge length (`edge_length`) | 200 b (50 nm) |
| APB energy (`apb_energy`) | 0.15 J/m² |
| Interaction distance (`transition_length`) | 10 b (2.5 nm) on each side of the interface |
| Radius of the circular section on (1 -1 1) | Approximately 118.9 b (29.7 nm), calculated from the quartic surface |

| Simulation parameter | Value in the figures |
| --- | --- |
| Periodic cell | 800 b (200 nm) per side, periodic in all three directions |
| FCC slip system | [110] glide on (1 -1 1), with initial edge line along [1 -1 -2] |
| Initial glide coordinate | −200 b (−50 nm) relative to the particle center |
| Resolved shear stress | 100 MPa |
| Shear modulus and Poisson's ratio | 50 GPa and 0.3 |
| Segment length limits (`minseg`, `maxseg`) | 5 b to 20 b |
| Cutoff for segment interactions | 80 b (20 nm) |
| Initial and maximum time steps (`nextdt`, `maxdt`) | 0.1 ps and 0.5 ps |

![FCC edge dislocation bowing around a single 200 b particle in the periodic cell and on the glide plane at step 2,000](example_particle_apb.png)

![Glide-plane animation of a dislocation bowing around a single particle over 2,000 steps](example_particle_apb.gif)

At 94.0 ps, the dislocation has bowed around the particle and remains
connected. The animation shows a close-up of the same run every 20 steps.
The lower arc entering the view is a periodic image of the same line.

The example runs for 1,000 steps by default. Use `--steps` to change the
duration. To run 2,000 steps and save the final frame without a window, run

```sh
MPLBACKEND=Agg python packages/particle_apb/example_particle_apb.py --steps 2000 --save bowing.png
```

### Mixed-size example

`--mixed-sizes` changes the particle rows to `(0, 0, 0, 180)` and
`(-400, -400, 0, 100)` in units of b. The full edge lengths are 45 nm and
25 nm, respectively. Both particles use the same APB energy and transition
length as the single-particle run. The two partial disks at the edges of
the section belong to the same 100 b particle.

```sh
python packages/particle_apb/example_particle_apb.py --mixed-sizes
```

To save the initial network, configurations every ten steps, and the
stress, strain and density history, add `--output output_precip`. The example
writes no simulation files by default. You can combine `--output` with
`--save` and `--mixed-sizes`.

## Usage

From a script in this directory, add the particle contribution to the
`GLOBAL_MODEL` force and pass the same package to the driver. Given a
simulation state, cell, mobility and time integrator configured for this
force, the setup follows this pattern.

```python
from particle_apb import ParticleAPB
from packages import SimulateNetworkPackages
from pyexadis_base import CalForce

# Each row gives x, y, z and the full edge length in units of b.
particles = ParticleAPB(particles=[
    (-60, 0, 0, 20),
    ( 60, 0, 0, 40),
])
calforce = CalForce(state=state, force_mode="GLOBAL_MODEL", cell=cell,
                    force_list={"FORCE_CORE_SELF_PKEXT": {}, **particles.force_entry()})
# Construct the time integrator with calforce before creating the driver.
sim = SimulateNetworkPackages(state=state, calforce=calforce, mobility=mobility,
                              timeint=timeint, packages=[particles])
```

The driver checks that the force and the package use the same parameters.
See [example_particle_apb.py](example_particle_apb.py) for a complete simulation.

## Crystal orientation

The particle edges follow the crystal [100], [010] and [001] axes. ExaDiS
uses the normalized rows of `state["Rorient"]` to define the crystal-to-lab
rotation R. Its columns give the three particle axes in the simulation box.
With the default identity rotation, the crystal and box axes coincide.

The example sets `state["Rorient"] = np.eye(3)`. For other crystal
orientations, centers and lattice spacings stay in box coordinates.
The force first applies the cell's periodic
boundaries to the center-to-midpoint displacement, then transforms it by
R⁻¹ to evaluate the quartic surface. The resulting force returns to the lab
frame through R. The initial node check uses the same rotation.

The central (1 -1 1) section in the example is circular. In crystal
coordinates, x - y + z = 0 implies x⁴ + y⁴ + z⁴ = (x² + y² + z²)²/2.
The section radius is therefore 2^(1/4) times the half edge. This follows
from the fourth-power model. An ideal sharp cube would give a hexagon.

## Periodic particle arrays

Use the simulation cell to place a regular array of centers. For example,
in an 800 b cubic cell the following gives a spacing of 400 b along x and y
and 800 b along z.

```python
cell = pyexadis.Cell(800.0, centered=True)
particles = ParticleAPB.lattice(cell, repeats=(2, 2, 1), edge_length=100.0)
```

The three counts divide the cell vectors into equal intervals. By default
each site is at the center of its subcell. `offset` gives the fractional
position within each subcell, from 0 inclusive to 1 exclusive. A zero
component puts a site on the lower face. To alternate sizes along y, use

```python
particles = ParticleAPB.lattice(
    cell, repeats=(1, 2, 1), edge_length=[100., 180.], offset=(0.55, 0., 0.5)
)
```

Supply one size or one per site, ordered with z varying fastest, then y,
then x. The helper computes Cartesian centers from the supplied cell once.
Use the same cell for the network and force. The entire pattern, including
the sizes, repeats across periodic cell boundaries.

For every placement method, enter each physical site only once per cell.
The force and initial node check use ExaDiS's minimum-image convention along
periodic axes only. A particle spanning a boundary acts on both sides.
Explicitly adding its image as another site would double its contribution.
The example draws the visible copies without adding them to the force list.

## Particle placement and size

Choose one input format. Each edge length must be finite and positive.

- `particles` accepts a list or NumPy array of shape (N, 4). Each row gives
  a Cartesian center and its full edge length `(x, y, z, edge_length)`.
  Use this argument alone for placement and size. An empty list disables
  the contribution.
- `positions` accepts a list or NumPy array of shape (N, 3). Each row is a
  fixed Cartesian center (x, y, z) in the same coordinates and units as the
  network nodes. Supply `edge_length` as a shared scalar or a sequence
  with one value per center, in the same order. An empty list of positions
  disables the force.
- `num_particles=1` (default) places one particle at the cell center.
  Values from 2 through 8 populate the cell octants in the original ParaDiS
  order. Zero disables the force. These placements follow the cell geometry.

For example, the following is equivalent to the two rows in the usage example.

```python
particles = ParticleAPB(positions=[[-60, 0, 0], [60, 0, 0]], edge_length=[20, 40])
```

With preset placements, a sequence of edge lengths follows the octant order.
Both explicit formats allow more than eight particles. Each segment checks
all centers and sums contributions from overlapping interaction bands.
For direct `GLOBAL_MODEL` dictionaries, use `positions` and `edge_length`.
The Python package converts `particles` to these fields in `force_entry()`.

## Initial node check

Before the first step, `SimulateNetworkPackages` rejects any dislocation node
strictly inside a particle. The check uses the quartic surface below and the
network cell's periodic images. Nodes on the surface or outside it within the
force transition band are allowed. A `ValueError` reports the first offending
node and particle by zero-based index, their coordinates and the edge length.

The check applies only to initial node positions. It does not test segment
interiors or constrain later motion. If you use `CalForce` without the package
driver, pass the rotation used by the force and an (N, 3) array of Cartesian
node positions before stepping.

```python
particles.make_params().check_initial_nodes(cell, nodes, calforce.params.crystalparams.R)
```

## Force parameters

Each particle has its own `edge_length` (ParaDiS `ScaleFactor * Cubelength`).
All particles share `transition_length` (default 10) and `apb_energy` (default 0.15 J/m²).
Lengths and coordinates are in units of `state["burgmag"]`, specified in meters.

In crystal coordinates relative to each center, the particle surface satisfies
`x⁴ + y⁴ + z⁴ = (edge_length/2)⁴`. The segment midpoint samples the outward
surface normal and the original tanh profile within the transition distance
on either side. Each endpoint receives half the integrated force. This applies
to every segment character and retains the component perpendicular to the
slip plane. Periodic directions use ExaDiS's minimum-image convention.
