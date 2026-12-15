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

import pyexadis
from packages import Package, CalForceRequirement


class ParticleAPB(Package):
    """ParticleAPB: package adding the outward APB force of cuboidal
    particles to a GLOBAL_MODEL force.

    Parameters (see force_particle_apb.h):
        edge_length: edge length of the cuboidal particles (in units of b)
        apb_energy: APB energy (J/m^2)
        transition_length: width of the interface band in which the force
            is applied (in units of b)
        num_particles: number of particles in the cell (between 0 and 8),
            1 particle at the cell center or up to 8 particles at the
            centers of the cell octants
    """
    name = 'ParticleAPB'
    # GLOBAL_MODEL force contribution of the package
    force_key = 'FORCE_PARTICLE_APB'

    def __init__(self, edge_length, apb_energy=0.15, transition_length=10.0, num_particles=1):
        self.params = dict(edge_length=edge_length, apb_energy=apb_energy,
                           transition_length=transition_length, num_particles=num_particles)
        self.requires_modules = {
            'calforce': CalForceRequirement(force_mode='GLOBAL_MODEL', force_list=[self.force_key]),
        }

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
        names = ('edge_length', 'apb_energy', 'transition_length', 'num_particles')
        diff = [f'{n}={getattr(used, n)} (package: {getattr(mine, n)})'
                for n in names if getattr(used, n) != getattr(mine, n)]
        if diff:
            raise ValueError(f'Package {self.name}: the {self.force_key} contribution of the force '
                             f'module has different parameters than the package: ' + ', '.join(diff) +
                             '. Build the force_list with the package force_entry().')

        # TO DO: check that the initial dislocation configuration
        # is fully outside of the particles.
