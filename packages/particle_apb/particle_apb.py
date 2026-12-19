"""
Package particle_apb: outward anti-phase boundary (APB) force exerted by
cuboidal precipitates (particles) on the dislocation segments located at
their interface, ported from Tushar Jogi's ParaDiS ParticleForce.c.

The force is computed in ExaDiS by the GLOBAL_MODEL force contribution
FORCE_PARTICLE_APB (force_particle_apb.h), which is only available when
ExaDiS is built with the package enabled:

    cmake -DEXADIS_PACKAGES=particle_apb ...

Usage: the user builds the GLOBAL_MODEL force including the contribution
of the package (force_entry() returns the matching force_list entry), and
gives the package to the driver, which checks that the force module
actually contains the contribution with the same parameters:

    particles = ParticleAPB(edge_length=40.0, apb_energy=0.15)
    calforce = CalForce(state=state, force_mode='GLOBAL_MODEL', cell=cell,
                        force_list={'FORCE_CORE_SELF_PKEXT': {},
                                    **particles.force_entry()})
    ...
    sim = SimulateNetworkPackages(..., calforce=calforce, packages=[particles])
"""
from pathlib import Path
import sys

_packages_path = str(Path(__file__).resolve().parents[1])
_pyexadis_path = str(Path(__file__).resolve().parents[2] / "python")
for _path in (_packages_path, _pyexadis_path):
    if _path not in sys.path: sys.path.append(_path)

import numpy as np
import pyexadis
from pyexadis_base import ExaDisNet
from packages import Package, CalForceRequirement


class ParticleAPB(Package):
    """ParticleAPB: package adding the outward APB force of cuboidal
    particles to a GLOBAL_MODEL force. Edges follow the crystal <100>
    directions defined by state["Rorient"]. Centers are in lab coordinates.

    Parameters (see force_particle_apb.h):
        particles: rows of (x, y, z, edge_length), in units of b.
            Use instead of positions, num_particles and edge_length.
        edge_length: one common edge length or one per particle, in units of b.
        apb_energy: APB energy (J/m^2)
        transition_length: width of the interface band in which the force
            is applied (in units of b)
        num_particles: number of particles in the cell (between 0 and 8),
            1 particle at the cell center or up to 8 particles at the
            centers of the cell octants (default: 1)
        positions: explicit Cartesian particle centers in units of b, shape
            (N, 3). Use instead of num_particles. An empty list disables the force.
    """
    name = 'ParticleAPB'
    # GLOBAL_MODEL force contribution of the package
    force_key = 'FORCE_PARTICLE_APB'

    def __init__(self, edge_length=None, apb_energy=0.15, transition_length=10.0,
                 num_particles=None, positions=None, *, particles=None):
        if particles is not None:
            if edge_length is not None or positions is not None or num_particles is not None:
                raise ValueError("use particles alone to specify centers and edge lengths")
            rows = np.asarray(particles, dtype=float)
            if rows.shape == (0,):
                rows = rows.reshape(0, 4)
            if rows.ndim != 2 or rows.shape[1] != 4:
                raise ValueError("particles must contain rows of (x, y, z, edge_length)")
            positions, edge_length = rows[:, :3], rows[:, 3]
        if edge_length is None:
            raise ValueError("provide edge_length or particles")
        if np.ndim(edge_length) == 1:
            edge_length = tuple(edge_length)
        elif np.ndim(edge_length) != 0:
            raise ValueError("edge_length must be a scalar or a one-dimensional sequence")
        self.params = dict(edge_length=edge_length, apb_energy=apb_energy,
                           transition_length=transition_length)
        if positions is None:
            self.params['num_particles'] = 1 if num_particles is None else num_particles
        elif num_particles is not None:
            raise ValueError("specify either positions or num_particles, not both")
        else:
            self.params['positions'] = tuple(tuple(r) for r in positions)
        self.requires_modules = {
            'calforce': CalForceRequirement(force_mode='GLOBAL_MODEL', force_list=[self.force_key]),
        }

    @classmethod
    def lattice(cls, cell, repeats, edge_length, *, offset=(0.5, 0.5, 0.5),
                apb_energy=0.15, transition_length=10.0):
        """Place one particle per subcell along the three cell vectors.

        repeats gives the number of sites in each direction. offset is the
        position within each subcell in fractional coordinates. Sites are
        ordered with the last index varying fastest. The network cell's PBC
        supplies all images of these Cartesian centers.
        """
        counts = np.asarray(repeats)
        if counts.shape != (3,) or counts.dtype.kind not in 'iu' or np.any(counts <= 0):
            raise ValueError("repeats must contain three positive integers")
        offset = np.asarray(offset, dtype=float)
        if offset.shape != (3,) or not np.all((0 <= offset) & (offset < 1)):
            raise ValueError("offset must contain three fractions in [0, 1)")
        centers = [cell.real_position((index + offset) / counts)
                   for index in np.ndindex(*counts)]
        return cls(positions=centers, edge_length=edge_length, apb_energy=apb_energy,
                   transition_length=transition_length)

    @classmethod
    def is_available(cls):
        """is_available: whether pyexadis was built with the package enabled"""
        available = getattr(pyexadis.Force.GLOBAL_MODEL, 'available_forces', [])
        return cls.force_key in available

    @classmethod
    def check_available(cls):
        if not cls.is_available():
            raise RuntimeError(f'Package {cls.name}: force contribution {cls.force_key} is not '
                               f'compiled in pyexadis. Rebuild ExaDiS with the package enabled, '
                               f'e.g. cmake -DEXADIS_PACKAGES=particle_apb ...')

    def force_entry(self):
        """force_entry: force_list entry of the package contribution, to be
        merged into the force_list of the GLOBAL_MODEL force module"""
        return {self.force_key: dict(self.params)}

    def make_params(self, params=None):
        """make_params: return the pyexadis Params object of the contribution
        (from the package parameters by default). Raises ValueError for
        invalid parameters."""
        self.check_available()
        if params is None:
            params = self.params
        if isinstance(params, dict):
            return pyexadis.Force.PARTICLE_APB.Params(**params)
        return params

    def setup(self, sim, state):
        # Fail early, when the driver is constructed
        self.make_params()

    def initialize(self, sim, N, state):
        # The force module is built by the user: check that it uses the
        # same particle parameters as the package
        used = self.make_params(sim.calforce.force_list[self.force_key])
        mine = self.make_params()
        names = ('edge_length', 'apb_energy', 'transition_length', 'num_particles', 'positions')
        diff = [f'{n}={getattr(used, n)} (package: {getattr(mine, n)})'
                for n in names if getattr(used, n) != getattr(mine, n)]
        if diff:
            raise ValueError(f'Package {self.name}: the {self.force_key} contribution of the force '
                             f'module has different parameters than the package: ' + ', '.join(diff) +
                             '. Build the force_list with the package force_entry().')

        if mine.num_particles:
            net = N.get_disnet(ExaDisNet)
            mine.check_initial_nodes(net.cell, net.get_positions(), sim.calforce.params.crystalparams.R)
