"""
Example packages of the packages tutorial (README.md), built on the
package architecture of packages/packages.py, and a simulation script
combining them.

    python example.py [max_step]
"""
from pathlib import Path
import numpy as np
import sys

# Import pyexadis and the packages driver (paths relative to this file)
_packages_path = str(Path(__file__).resolve().parents[1])
_pyexadis_path = str(Path(__file__).resolve().parents[2] / "python")
for _path in (_pyexadis_path, _packages_path):
    if _path not in sys.path: sys.path.append(_path)
try:
    import pyexadis
    from pyexadis_base import ExaDisNet, DisNetManager, VisualizeNetwork
    from pyexadis_base import CalForce, MobilityLaw, TimeIntegration, Collision, Topology, Remesh
except ImportError:
    raise ImportError('Cannot import pyexadis')

from packages import Package, SimulateNetworkPackages, CalForceRequirement


# ---------------------------------------------------------------------------
# Example packages
# ---------------------------------------------------------------------------

class FFTStressField(Package):
    """FFTStressField: example of a package that requires a GLOBAL_MODEL
    force containing an FFT long-range contribution (e.g. to output the
    stress field computed on the FFT grid)"""
    name = 'FFTStressField'
    requires_modules = {
        'calforce': CalForceRequirement(
            force_mode='GLOBAL_MODEL',
            force_list=[('FORCE_FFT', 'FORCE_LONG_FFT_SHORT_ISO')],
        ),
    }

    def __init__(self, freq=100):
        self.freq = freq

    def after_step_update_response(self, sim, N, state):
        if state["istep"] % self.freq == 0:
            # This is where the FFT stress field would be extracted/written
            pass


class Precipitates(Package):
    """Precipitates: prototype of the precipitate-dislocation package"""
    name = 'Precipitates'

    def __init__(self, precipitates=None):
        self.precipitates = precipitates
        self.num_calls = 0

    def after_step_integrate(self, sim, N, state):
        # This is where the dislocation/precipitate interaction would be implemented
        self.num_calls += 1

    def finalize(self, sim, N, state):
        print(f'[{self.name}] intersection handled {self.num_calls} times')


class MobilityLawFEM:
    """MobilityLawFEM: python mobility module used by the FEM package.
    Wraps a base mobility law and applies the FEM-specific treatment
    (e.g. constraints on nodes at free surfaces) to the resulting velocities.
    Being a python module, it is called by ExaDiS through MobilityLawPython.
    """
    def __init__(self, base, fem=None):
        self.base = base
        self.fem = fem
        self.non_linear = getattr(base, 'non_linear', False)
        self.num_calls = 0

    def Mobility(self, N, state):
        self.base.Mobility(N, state)
        # This is where surface nodes velocities would be modified
        self.num_calls += 1
        return state

    def OneNodeMobility(self, N, state, tag, f, update_state=True):
        return self.base.OneNodeMobility(N, state, tag, f, update_state)


class FEM(Package):
    """FEM: prototype of the FEM coupling package"""
    name = 'FEM'
    requires_modules = {'mobility': MobilityLawFEM}

    def __init__(self, fem_options=None):
        self.fem_options = fem_options
        self.num_solves = 0
        self.num_surface = 0

    def initialize(self, sim, N, state):
        # e.g. build mesh, factorize stiffness matrix...
        print(f'[{self.name}] initialize')

    def before_step_integrate(self, sim, N, state):
        # This is where the FEM solve would be performed. Results that other
        # packages may need are published in the state dict under the
        # package name, so no package needs to know about another's internals.
        self.num_solves += 1
        state[self.name] = {"num_solves": self.num_solves}

    def after_step_integrate(self, sim, N, state):
        # This is where dislocation/FEM surface intersections would be handled
        self.num_surface += 1

    def finalize(self, sim, N, state):
        print(f'[{self.name}] {self.num_solves} solves, {self.num_surface} surface updates, '
              f'{sim.mobility.num_calls} FEM mobility calls')


class MachineStiffnessLoading(Package):
    """MachineStiffnessLoading: example of a package that FULLY replaces
    step_update_response (the base implementation is not executed).
    Strain-rate loading along edir where the specimen is in series with a
    loading machine of finite stiffness Kmachine (Pa), i.e. the effective
    stiffness is 1/(1/E + 1/Kmachine) instead of the Young's modulus E."""
    name = 'MachineStiffnessLoading'
    replaces = ('step_update_response',)

    def __init__(self, erate, Kmachine):
        self.erate = erate
        self.Kmachine = Kmachine

    def setup(self, sim, state):
        if sim.rotation:
            raise ValueError(f'{self.name} does not support lattice rotation')

    def step_update_response(self, sim, N, state):
        # A full replacement takes over all responsibilities of the stage,
        # including retrieving the plastic strain increment.
        if sim.exadis_plastic_strain:
            dEp, dWp, state["density"] = N.get_disnet(ExaDisNet).net.get_plastic_strain()
            state["dEp"] = np.array(dEp).ravel()[[0,4,8,5,2,1]] # xx,yy,zz,yz,xz,xy
            state["dWp"] = np.array(dWp).ravel()[[5,2,1]] # yz,xz,xy
        dEp = state["dEp"]

        A0 = np.outer(state["edir"], state["edir"])
        A = np.hstack([np.diag(A0), A0.ravel()[[5,2,1]]])
        A2 = np.hstack([np.diag(A0), 2.0*A0.ravel()[[5,2,1]]])
        dpstrain = np.dot(dEp, A2)
        dstrain = self.erate * state["dt"]
        Eyoung = 2.0 * state["mu"] * (1.0 + state["nu"])
        Keff = 1.0 / (1.0/Eyoung + 1.0/self.Kmachine)
        state["applied_stress"] += Keff * (dstrain - dpstrain) * A
        state["Etot"] += dstrain * A
        state["strain"] = np.dot(state["Etot"], A2)
        state["stress"] = np.dot(state["applied_stress"], A2)
        return state


class StressStrainMonitor(Package):
    """StressStrainMonitor: example of a light-weight analysis package that
    can be added to any simulation (it only reads the state). Note that it
    keeps working whether step_update_response is the default one or has
    been replaced by another package."""
    name = 'StressStrainMonitor'

    def __init__(self, freq=1):
        self.freq = freq
        self.history = []

    def after_step_update_response(self, sim, N, state):
        if state["istep"] % self.freq == 0:
            self.history.append((state["istep"], state["strain"], state["stress"]))

    def finalize(self, sim, N, state):
        if self.history:
            istep, strain, stress = self.history[-1]
            print(f'[{self.name}] {len(self.history)} samples, '
                  f'last: step={istep} strain={strain:e} stress={stress:e}')


# ---------------------------------------------------------------------------

def main():
    pyexadis.initialize()

    max_step = int(sys.argv[1]) if len(sys.argv) > 1 else 1000

    state = {
        "crystal": 'bcc',
        "burgmag": 2.85e-10,
        "mu": 55.0e9,
        "nu": 0.339,
        "a": 6.0,
        "maxseg": 1000.0,
        "minseg": 200.0,
        "rtol": 1.0,
        "rann": 1.0,
        "nextdt": 1e-12,
    }

    Lbox = 10000.0
    G = ExaDisNet()
    G.generate_prismatic_config(state["crystal"], Lbox, 12, 0.21*Lbox, 0.5*state["maxseg"], uniform=True, seed=123)
    N = DisNetManager(G)

    vis = None #VisualizeNetwork()

    calforce  = CalForce(force_mode='CUTOFF_MODEL', state=state, cutoff=0.1*Lbox)
    mobility  = MobilityLaw(mobility_law='BCC_0B', state=state, Medge=2600.0, Mscrew=20.0, Mclimb=1e-4, vmax=3400.0)
    # The FEM package requires the FEM mobility law, which wraps the base one.
    # It must be used consistently by all modules and the driver.
    mobility  = MobilityLawFEM(mobility)
    timeint   = TimeIntegration(integrator='Trapezoid', multi=2, state=state, force=calforce, mobility=mobility)
    collision = Collision(collision_mode='Retroactive', state=state)
    # TopologyParallel only supports pyexadis modules, MobilityLawFEM is python-based
    topology  = Topology(topology_mode='TopologySerial', state=state, force=calforce, mobility=mobility)
    remesh    = Remesh(remesh_rule='LengthBased', state=state)

    erate = 1e4 #3e3

    # Any combination of packages, in the order they must be executed
    packages = [
        FEM(fem_options=None),
        Precipitates(precipitates=None),
        MachineStiffnessLoading(erate=erate, Kmachine=50e9),
        StressStrainMonitor(freq=10),
    ]

    sim = SimulateNetworkPackages(
        calforce=calforce, mobility=mobility, timeint=timeint,
        topology=topology, collision=collision, remesh=remesh, vis=vis,
        loading_mode='strain_rate', erate=erate, edir=np.array([0.,0.,1.]),
        max_step=max_step, burgmag=state["burgmag"], state=state,
        print_freq=1, plot_freq=10, plot_pause_seconds=0.01,
        write_freq=100, write_dir="output_example_packages",
        packages=packages,
    )

    sim.run(N, state)

    pyexadis.finalize()


if __name__ == "__main__":
    main()
