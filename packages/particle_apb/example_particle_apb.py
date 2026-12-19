"""Drive a periodic FCC edge dislocation against cuboidal APB particles.

Adapted from OpenDiS tutorials/06_simple_precipitates/example_simple_precipitates.py.
The APB force acts through GLOBAL_MODEL during integration. ParticleAPB checks
the initial nodes and the driver never projects them back onto the interface.
"""
import argparse

import matplotlib.pyplot as plt
import numpy as np

from particle_apb import ParticleAPB
from packages import Package, SimulateNetworkPackages
import pyexadis
from pyexadis_base import (CalForce, Collision, DisNetManager, ExaDisNet,
                           MobilityLaw, Remesh, TimeIntegration, Topology)
from pyexadis_utils import insert_infinite_line
from visualize_particle_apb import ParticlePlot


def init_line_config(cell, burg, normal, maxseg, start):
    """Close the [1 -1 -2] edge line through periodic images of the cube."""
    nodes, segs = insert_infinite_line(
        cell, [], [], burg, normal, start * burg,
        linedir=np.cross(burg, normal), maxseg=maxseg)
    return DisNetManager(ExaDisNet(cell, nodes, segs))


class GlideCheck(Package):
    """Measure departures from the periodic (1 -1 1) plane after each step."""
    name = "GlideCheck"

    def initialize(self, sim, N, state):
        self.max_error = 0.
        self.after_step_end(sim, N, state)

    def after_step_end(self, sim, N, state):
        net = N.get_disnet(ExaDisNet)
        length = net.cell.h[0][0]
        # Wrapping a node can shift x - y + z by an integer multiple of L.
        residual = net.get_positions() @ np.array([1., -1., 1.])
        residual -= length * np.rint(residual / length)
        error = np.max(np.abs(residual)) / np.sqrt(3.)
        if not np.isfinite(error) or error > 1e-6:
            raise RuntimeError(f"Node left the glide plane at step {state['istep']} ({error:g} b)")
        self.max_error = max(self.max_error, error)

    def finalize(self, sim, N, state):
        print(f"Maximum distance from the periodic glide plane: {self.max_error:.3g} b")


def main(save=None, mixed_sizes=False, output=None, steps=1000):
    if steps < 1:
        raise ValueError("steps must be positive")
    ParticleAPB.check_available()
    length, start = 800.0, -200.0
    cell = pyexadis.Cell(length, centered=True)
    state = dict(crystal="fcc", Rorient=np.eye(3), burgmag=2.5e-10, mu=50e9, nu=0.3, a=3.0,
                 maxseg=20.0, minseg=5.0, rtol=0.2, rann=1.0, nextdt=1e-13, maxdt=5e-13)

    # Box axes and particle edges follow [100], [010], [001].
    burg = np.array([1., 1., 0.]) / np.sqrt(2)
    normal = np.array([1., -1., 1.]) / np.sqrt(3)
    network = init_line_config(cell, burg, normal, state["maxseg"], start)

    # The second site is half a line period away, folded into the primary cell.
    rows = [(0., 0., 0., 200.)]
    if mixed_sizes:
        rows = [(0., 0., 0., 180.), (-length/2, -length/2, 0., 100.)]
    particles = ParticleAPB(particles=rows)

    # Add the particle contribution to tutorial 06's cutoff model.
    force = CalForce(state, force_mode="GLOBAL_MODEL", cell=cell,
                     force_list={"CUTOFF_MODEL": {"cutoff": 0.1 * length}, **particles.force_entry()})
    mobility = MobilityLaw(state=state, mobility_law="FCC_0", Medge=60000., Mscrew=60000.,
                           vmax=3400.)
    timeint = TimeIntegration(state, integrator="Trapezoid", force=force, mobility=mobility)
    collision = Collision(state, collision_mode="Retroactive")
    topology = Topology(state, topology_mode="TopologySerial", force=force, mobility=mobility)
    remesh = Remesh(state, remesh_rule="LengthBased")

    # Resolve shear along [110] on (1 -1 1). Keep cross-slip off for single glide.
    shear = 100e6
    stress = shear * (np.outer(burg, normal) + np.outer(normal, burg))
    applied_stress = stress[[0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]]  # xx yy zz yz xz xy
    plot = ParticlePlot(cell, particles, network, animate=save is None)
    sim = SimulateNetworkPackages(
        state=state, packages=[particles, GlideCheck()], calforce=force, mobility=mobility, timeint=timeint,
        collision=collision, topology=topology, remesh=remesh,
        loading_mode="stress", applied_stress=applied_stress, burgmag=state["burgmag"],
        max_step=steps, write_dir=output or "", write_freq=10 if output else None,
        print_freq=10 if output else None,
        vis=plot, plot_freq=10 if save is None else steps, plot_pause_seconds=0.03)
    sim.run(network, state)
    if save is None:
        plt.show()
    else:
        plot.fig.savefig(save, dpi=160)
        plt.close(plot.fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", metavar="FILE", help="save the final frame instead of animating")
    parser.add_argument("--mixed-sizes", action="store_true", help="use two different particle sizes")
    parser.add_argument("--output", metavar="DIR", help="write configurations and results every 10 steps")
    parser.add_argument("--steps", type=int, default=1000, help="step count (default 1000)")
    args = parser.parse_args()
    pyexadis.initialize()
    try:
        main(args.save, args.mixed_sizes, args.output, args.steps)
    finally:
        pyexadis.finalize()
