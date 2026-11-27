# ExaDiS network conversion tool

`convert.py` converts dislocation network files between the formats used by
ExaDiS/OpenDiS, ParaDiS, and crystal analysis tools (DXA/OVITO). It can also
remesh dislocation lines and condition the simulation box for ParaDiS during
the conversion.

| Format | Extensions      | Description                    | Read | Write |
|--------|-----------------|--------------------------------|:----:|:-----:|
| `data` | `.data`         | ParaDiS/OpenDiS data file      | yes  | yes   |
| `h5`   | `.h5`, `.hdf5`  | OpenDiS HDF5 file              | yes  | yes   |
| `json` | `.json`         | OpenDiS JSON file              | yes  | yes   |
| `ca`   | `.ca`           | Crystal Analysis file (DXA)    | yes  | yes   |
| `vtk`  | `.vtk`          | VTK file (for visualization)   | no   | yes   |

## Requirements

- The ExaDiS Python bindings (`pyexadis`) must be built. The script finds
  them in `../../python/` relative to its own location, so it can be run
  from any directory.
- `h5py` is needed to read or write HDF5 files (`pip install h5py`).

## Usage

```sh
python convert.py input output [options]
```

The input and output formats are detected from the file extensions. Use
`--from` / `--to` when a file has a non-standard extension.

### Options

| Option | Description |
|--------|-------------|
| `--from FMT` | Input format: `data`, `h5`, `json`, `ca` (aliases: `paradis`, `hdf5`). Default: from the extension. |
| `--to FMT` | Output format: `data`, `h5`, `json`, `ca`, `vtk` (aliases: `paradis`, `hdf5`). Default: from the extension. |
| `--crystal {bcc,fcc}` | Crystal structure. Required to write a `.ca` file unless the input is a `.ca` file. |
| `--rorient R11 R12 ... R33` | Crystal orientation matrix (9 values, row-wise) written to a `.ca` file. Default: the orientation of a `.ca` input, otherwise the identity. Rows are normalized. |
| `--scale S` | Length scale of `.ca` files: lengths in the `.ca` file = `S` × lengths in the other formats. See [Units](#units-and-burgers-vectors). |
| `--remesh SEGSIZE` | Remesh the dislocation lines to an average segment length `SEGSIZE` (in Burgers units). |
| `--paradis-box` | Center the box on the origin and round its dimensions to even integers, as required by ParaDiS. Orthorhombic cells only. |
| `--enforce-planes` | `.ca` input: always snap glide planes to crystallographic planes. |
| `--flip-burgers` | `.ca` input: flip the sign of all Burgers vectors (e.g. to switch to the RH/SF convention). |

Run `python convert.py --help` for the full list.

### Examples

Convert between ExaDiS/OpenDiS formats:

```sh
python convert.py config.data config.h5
python convert.py config.h5 config.json
python convert.py config.json config.vtk
```

Convert a DXA `.ca` file to a ParaDiS data file, remeshing the lines to an
average segment length of 5 b and preparing the box for ParaDiS:

```sh
python convert.py loop.48800.ca loop.48800.data --remesh 5 --paradis-box
```

Write a `.ca` file from a network with a rotated crystal orientation:

```sh
python convert.py config.data config.ca --crystal fcc --rorient 1 1 0 -1 1 0 0 0 1
```

Write a `.ca` file in physical units (Angstrom) for a bcc Ta network
(b = 2.86 Å):

```sh
python convert.py config.data config.ca --crystal bcc --scale 2.86
python convert.py config.ca config_back.data --scale 2.86   # read it back
```

## Units and Burgers vectors

**`data`, `h5`, `json`:** lengths are in units of the Burgers vector
magnitude b. Burgers vectors are expressed in the lab frame and normalized
so that the native Burgers vector has unit magnitude: 1/2<111> in bcc,
1/2<110> in fcc. For instance, 1/2[111] in a bcc crystal aligned with the
lab frame is stored as (0.577, 0.577, 0.577).

**`ca`:** Burgers vectors are expressed in the crystal frame in lattice
units (e.g. `0.5 0.5 0.5` for 1/2[111]). The cluster orientation matrix O
maps the crystal frame to the lab frame (b_lab = O · b_crystal). The
conversion uses

    b_lab = O · b_crystal / (|b_native| · a)

where |b_native| is √3/2 in bcc and √2/2 in fcc, and a is the lattice
parameter.

**Length scale of `.ca` files:**

- **Reading:** `.ca` files written by DXA store lengths in physical units
  (e.g. Å) and include the lattice parameter a in the orientation matrix
  (a = det(O)^(1/3)). In that case lengths are divided by
  burgmag = |b_native| · a, e.g. √3/2 × 3.30263 Å = 2.860 Å for Ta.
  If O is a pure rotation (a = 1), as in `.ca` files written by ExaDiS,
  lengths are kept unchanged. `--scale` overrides this automatic choice.
- **Writing:** lengths are kept unchanged by default (`--scale 1`) and O is
  written as a pure rotation. Use `--scale` to write the network in
  physical units. The scale is not stored in the file (O remains a pure
  rotation), so pass the same `--scale` when reading such a file back.

The cell matrix (`SIMULATION_CELL_MATRIX`) follows the same convention as
ExaDiS: its columns are the cell vectors.

## Reading `.ca` files

A `.ca` file describes the network as a set of dislocation lines (polylines
with a constant Burgers vector) and a table of junctions connecting their
end points. When reading a `.ca` file, the script:

1. Rescales the lengths to Burgers units, as described above.
2. Merges into a single node the line end points that are connected in the
   `DISLOCATION_JUNCTIONS` section, as well as the two end points of closed
   lines. If the file has no junction section, coincident end points are
   merged instead.
3. Merges double links, i.e. several segments connecting the same pair of
   nodes, by summing their Burgers vectors. Segments whose Burgers vectors
   cancel out are removed.
4. Pins (constraint 7) the end nodes and the nodes that do not conserve
   the Burgers vector.
5. Reconstructs the glide planes, which are not stored in `.ca` files.
   The plane normal of each segment is computed as b × t (t: line
   direction) and snapped to the closest crystallographic glide plane
   containing b ({110} in bcc, {111} in fcc) if their normals are within
   0.99 (always with `--enforce-planes`). Screw segments, for which b × t
   is ill-defined, take the plane of the closest non-screw segment along
   the same line.

The crystal structure and orientation read from a `.ca` input are reused
when writing a `.ca` output, unless they are overridden with `--crystal` and
`--rorient`. Only bcc and fcc crystals with a single crystal structure are
supported.

### Information lost in conversions

- `.ca` files do not store node tags, node constraints, or glide planes.
  Tags are renumbered, constraints are reset (except for the pinned nodes
  above), and planes are reconstructed.
- Converting to `.ca` merges the discretization nodes of each physical
  dislocation line into a polyline; the node positions are preserved.
- `vtk` files are written for visualization only and cannot be read back.

## Optional processing

These options apply to any input format, in this order, before the output
file is written.

**`--remesh SEGSIZE`** redistributes the nodes along each physical
dislocation line (between junction or end nodes) so that the segments have
an average length close to `SEGSIZE`, refining or coarsening the lines as
needed. It uses `RemeshNetwork` from [`remesh.py`](remesh.py). End and
junction nodes are not moved. DXA lines are typically very finely
discretized, so remeshing to a few b (e.g. 5) is recommended before
running a simulation.

**`--paradis-box`** prepares the box for ParaDiS: nodes are folded into
the cell, the box dimensions are rounded to the nearest even integers by
rescaling the positions along each axis, and the box is shifted so that it
is centered on the origin. This changes the geometry slightly (by less than
1% for boxes of a few hundred b). It requires an orthorhombic cell.

## Python interface

The functions in `convert.py` can also be used from Python:

```python
import sys
sys.path.append('path/to/exadis/tools/convert')
from convert import convert, read_network, write_network
import pyexadis  # importable once convert has been imported

pyexadis.initialize()

# One-step conversion
convert('loop.ca', 'loop.data', remesh=5.0, paradis=True)

# Read a network, then write it in several formats
N, info = read_network('config.ca')   # info: crystal, Rorient, scale
write_network(N, 'config.h5')
write_network(N, 'config_rot.ca', crystal=info['crystal'], Rorient=info['Rorient'])

pyexadis.finalize()
```

`read_network` returns a `DisNetManager` that can be used directly with the
other `pyexadis` tools.

