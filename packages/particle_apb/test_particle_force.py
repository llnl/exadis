"""Check the outward particle force through the ExaDiS network and single-node APIs.
Requires ExaDiS built with the package enabled (cmake -DEXADIS_PACKAGES=particle_apb)."""
from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2] / "python"))
import pyexadis
from pyexadis_base import CalForce, DisNetManager, ExaDisNet
from particle_apb import ParticleAPB
from packages import SimulateNetworkPackages


def test_particle_force():
    cell = pyexadis.Cell(128.0, centered=True)
    state = dict(crystal="fcc", burgmag=2.5e-10, mu=45e9, nu=0.37, a=3.0,
                 maxseg=15.0, applied_stress=[0, 0, 350e6, 0, 0, 0])
    burgers = np.array([1, -1, 0]) / np.sqrt(2.0)
    plane = np.ones(3) / np.sqrt(3.0)
    magnitude = 0.15 / state["burgmag"] * np.tanh(3.0)  # length 2b

    def loop(midpoint, tangent, length, fold, return_offset, box=cell):
        half_line = 0.5 * length * np.asarray(tangent) / np.linalg.norm(tangent)
        # Close the loop with two segments whose midpoints miss the interaction band.
        nodes = np.array([midpoint - half_line, midpoint + half_line,
                          np.asarray(midpoint) + return_offset])
        if fold:
            nodes = (nodes + 64.0) % 128.0 - 64.0
        segs = [[i, (i+1) % 3, *burgers, *plane] for i in range(3)]
        return DisNetManager(ExaDisNet(box, nodes, segs))

    def evaluate(network, contributions):
        force = CalForce(state, force_mode="GLOBAL_MODEL", cell=network.get_disnet(ExaDisNet).cell,
                         force_list=contributions)
        bulk = force.NodeForce(network, state)["nodeforces"]
        for tag, expected in zip(state["nodeforcetags"], bulk):
            single = force.OneNodeForce(network, state, tag, update_state=False)
            np.testing.assert_allclose(single, expected, rtol=1e-12, atol=1e-5)
        return bulk

    def check(midpoint, expected, tangent=burgers, length=2.0, fold=False,
              return_offset=(0, 60, -60), **params):
        network = loop(midpoint, tangent, length, fold, return_offset)
        bulk = evaluate(network, {"FORCE_PARTICLE_APB": {"edge_length": 40.0, **params}})
        np.testing.assert_allclose(bulk, [expected, expected, np.zeros(3)], rtol=1e-12, atol=1e-5)

    face = np.array([20.0, 0.0, 0.0])
    outward = np.array([magnitude, 0.0, 0.0])
    for tangent in (burgers, [1, 1, -2], [1, 0, -1]):  # screw, edge, mixed in (111)
        check(face, outward, tangent=tangent)
    check(-face, -outward)
    check(face, 2 * outward, apb_energy=0.30)
    for x in (15.0, 25.0):
        check([x, 0, 0], outward * (np.tanh(1.5) / np.tanh(3.0)))
    check([25.0, 0, 0], np.zeros(3), transition_length=4.0)
    for x in (0.0, 5.0, 10.0, 30.0, 40.0):
        check([x, 0, 0], np.zeros(3))
    check(face, np.zeros(3), length=0.0)
    check(face, np.zeros(3), num_particles=0)

    # On a rounded corner the quartic gradient is proportional to (1, 8, -1).
    corner = 20.0 * np.array([1, 2, -1]) / 18**0.25
    check(corner, magnitude * np.array([1, 8, -1]) / np.sqrt(66.0))
    check([63, 0, 0], 2 * outward, edge_length=126.0, tangent=[1, 0, 0], length=4,
          fold=True, return_offset=(48, 0, -48))
    check(face + [128, -128, 0], outward)
    check([52, 32, 32], outward, num_particles=8, return_offset=(0, 48, -48))
    check([0, 32, 32], np.zeros(3), edge_length=64, num_particles=2, return_offset=(48, -24, -24))

    # Also test a rotated box following the slip system, with crystal <100> particle axes.
    b = np.array([1., 1., 0.]) / np.sqrt(2.)
    n = np.array([1., -1., 1.]) / np.sqrt(3.)
    rotation = np.array([b, np.cross(n, b), n])
    state["Rorient"] = rotation
    # The [001] face normal has both lab y and z components, even across a seam.
    axis = rotation[:, 2]
    check(20 * axis, magnitude * axis, return_offset=(0, 60, 60))
    check([0, -128, 0] + 20 * axis, magnitude * axis, return_offset=(0, 60, 60))
    # On a central {111} cut, sum(r_i^4) = |r|^4 / 2.
    radius = 20 * 2**0.25
    check([radius, 0., 0.], outward)
    rotated = ParticleAPB(40.)
    rotated_params = rotated.make_params()
    rotated_params.check_initial_nodes(cell, [20 * axis, [radius, 0., 0.]], rotation)
    with np.testing.assert_raises_regex(ValueError, "inside particle 0"):
        rotated_params.check_initial_nodes(cell, [[22., 0., 0.]], rotation)
    rotated_force = CalForce(state, force_mode="GLOBAL_MODEL", cell=cell,
                             force_list=rotated.force_entry())
    with np.testing.assert_raises_regex(ValueError, "inside particle 0"):
        rotated.initialize(SimpleNamespace(calforce=rotated_force),
                           loop([22., 0., 0.], burgers, 2., False, (0, 60, -60)), state)
    del state["Rorient"]

    # Explicit Cartesian centers, periodic images, and additive contributions.
    center = np.array([12., -7., 4.])
    check(center + face, outward, positions=[center])
    check([-52, -7, 4], outward, positions=[[56, -7, 4]])
    check(face, np.zeros(3), positions=[])
    check(face, outward + [0, magnitude, 0], positions=[[0, 0, 0], [20, -20, 0]],
          return_offset=(0, 60, 60))
    check(face, outward, positions=[[x, 0, 0] for x in range(-48, -40)] + [[0, 0, 0]])

    # A boundary site is stored once. A segment straddling the seam must feel
    # the same force as its unwrapped image, with the size of that site.
    lattice = ParticleAPB.lattice(cell, repeats=(1, 2, 1), edge_length=[20., 40.],
                                  offset=(0.5, 0., 0.5))
    sites = lattice.make_params()
    np.testing.assert_allclose(sites.positions, [[0, -64, 0], [0, 0, 0]])
    for y in (-64., 64., 192.):
        check([10., y, 0.], outward, tangent=[0, 1, -1], fold=(y == 64.),
              **lattice.force_entry()["FORCE_PARTICLE_APB"])
    sites.check_initial_nodes(cell, [[11., 63., 0.]])
    with np.testing.assert_raises_regex(ValueError, "inside particle 0 .*edge_length=20"):
        sites.check_initial_nodes(cell, [[0., 63., 0.]])
    grid = ParticleAPB.lattice(cell, repeats=(4, 3, 2), edge_length=10.).make_params()
    assert grid.num_particles == 24
    np.testing.assert_allclose(grid.positions[0], [-48., -128./3, -32.])
    np.testing.assert_allclose(grid.positions[-1], [48., 128./3, 32.])
    for repeats in ((1, 0, 2), (1.5, 2, 1), (2, 3)):
        with np.testing.assert_raises(ValueError):
            ParticleAPB.lattice(cell, repeats, edge_length=10.)
    with np.testing.assert_raises(ValueError):
        ParticleAPB.lattice(cell, (1, 1, 1), 10., offset=(0., 1., 0.))

    # Different sizes must stay paired with the right centers in both force APIs.
    rows = np.array([[-32., 0., 0., 20.], [32., 0., 0., 40.]])
    mixed = ParticleAPB(particles=rows)
    mixed_params = mixed.make_params()
    assert mixed_params.edge_length == [20., 40.]
    separate = ParticleAPB(positions=rows[:, :3], edge_length=rows[:, 3])
    assert mixed.force_entry() == separate.force_entry()
    sizes = mixed.force_entry()["FORCE_PARTICLE_APB"]
    check([-22., 0., 0.], outward, **sizes)
    check([52., 0., 0.], outward, **sizes)
    check([-12., 0., 0.], np.zeros(3), **sizes)
    check([-52., 0., 0.], outward, positions=[[0., 0., 0.], [56., 0., 0.]],
          edge_length=[20., 40.])
    # At a distance of 15 b, only the larger particle contains the node.
    mixed_params.check_initial_nodes(cell, [[-17., 0., 0.], [-22., 0., 0.], [52., 0., 0.]])
    with np.testing.assert_raises_regex(ValueError, "inside particle 1 .*edge_length=40"):
        mixed_params.check_initial_nodes(cell, [[47., 0., 0.]])
    with np.testing.assert_raises_regex(ValueError, "inside particle 0 .*edge_length=20"):
        mixed_params.check_initial_nodes(cell, [[-23., 0., 0.]])
    assert ParticleAPB(particles=[]).make_params().num_particles == 0
    for invalid in (dict(particles=[[1., 2., 3.]]), dict(particles=rows, edge_length=40.),
                    dict(particles=rows, positions=[]), dict(particles=rows, num_particles=2),
                    dict(positions=rows[:, :3], edge_length=[20.]),
                    dict(positions=rows[:, :3], edge_length=[20., 0.]),
                    dict(positions=rows[:, :3], edge_length=[20., np.nan])):
        with np.testing.assert_raises(ValueError):
            ParticleAPB(**invalid).make_params()

    network = loop(face, burgers, 2.0, False, (0, 60, -60))
    particle = {"FORCE_PARTICLE_APB": {"edge_length": 40.0}}
    core = {"FORCE_CORE_SELF_PKEXT": {}}
    np.testing.assert_allclose(evaluate(network, {**core, **particle}),
                               evaluate(network, core) + evaluate(network, particle), rtol=1e-12)
    for bad_params in ({"edge_length": 0.0}, {"apb_energy": -0.1},
                       {"transition_length": np.nan}, {"num_particles": 9},
                       {"positions": [[0, 1]]}, {"positions": [[0, np.inf, 0]]},
                       {"positions": [[0, 0, 0]], "num_particles": 1}):
        with np.testing.assert_raises(ValueError):
            pyexadis.Force.PARTICLE_APB.Params(**{"edge_length": 40.0, **bad_params})

    # Params objects are accepted in place of dicts
    params = pyexadis.Force.PARTICLE_APB.Params(edge_length=40.0)
    np.testing.assert_allclose(evaluate(network, {"FORCE_PARTICLE_APB": params}),
                               evaluate(network, particle), rtol=1e-12)

    # Package interface
    package = ParticleAPB(edge_length=40.0)
    assert ParticleAPB.is_available()
    assert "particle_apb" in pyexadis.packages
    force = CalForce(state, force_mode="GLOBAL_MODEL", cell=cell,
                     force_list={**core, **package.force_entry()})
    assert package.requires_modules["calforce"].check(force) == []
    # This force-test loop straddles the interface. Reject it before stepping.
    driver_state = state.copy()
    sim = SimulateNetworkPackages(state=driver_state, calforce=force, packages=[package])
    with np.testing.assert_raises_regex(ValueError, "initial node 0 .* inside particle 0"):
        sim.run(network, driver_state)
    assert driver_state["istep"] == 0

    outside = loop([40., 0., 0.], burgers, 2.0, False, (0, 60, -60))
    package.initialize(sim, outside, state)
    # Surface nodes and points outside the rounded corners are valid.
    params.check_initial_nodes(cell, [face, corner, [19., 19., 0.]])
    with np.testing.assert_raises_regex(ValueError, "initial node 1 .* inside particle 0"):
        params.check_initial_nodes(cell, [face, 0.999 * corner])
    for disabled in (ParticleAPB(40., positions=[]), ParticleAPB(40., num_particles=0)):
        disabled.make_params().check_initial_nodes(cell, [[0., 0., 0.]])
    octants = ParticleAPB(40., num_particles=2).make_params()
    with np.testing.assert_raises_regex(ValueError, "inside particle 1"):
        octants.check_initial_nodes(cell, [[-32., 32., 32.]])
    periodic = ParticleAPB(40., positions=[center, [60., 0., 0.]]).make_params()
    with np.testing.assert_raises_regex(ValueError, "inside particle 1"):
        periodic.check_initial_nodes(cell, [[-60., 0., 0.]])
    free_x = pyexadis.Cell(cell)
    free_x.set_pbc([0, 1, 1])
    periodic.check_initial_nodes(free_x, [[-60., 0., 0.]])

    # No force from the x image when that axis has free boundaries.
    boundary = ParticleAPB.lattice(cell, (1, 1, 1), 40., offset=(0., 0.5, 0.5))
    check([44., 0., 0.], -outward, **boundary.force_entry()["FORCE_PARTICLE_APB"])
    free_loop = loop([44., 0., 0.], burgers, 2., False, (0, 60, -60), box=free_x)
    np.testing.assert_allclose(evaluate(free_loop, boundary.force_entry()), 0., atol=1e-5)

    custom = ParticleAPB(edge_length=40.0, positions=np.array([center]))
    assert custom.make_params().num_particles == 1
    custom_force = CalForce(state, force_mode="GLOBAL_MODEL", cell=cell,
                            force_list=custom.force_entry())
    custom.initialize(SimpleNamespace(calforce=custom_force), outside, state)
    with np.testing.assert_raises_regex(ValueError, "inside particle 0"):
        custom.initialize(SimpleNamespace(calforce=custom_force), network, state)
    with np.testing.assert_raises(ValueError):
        ParticleAPB(40., positions=[face]).initialize(SimpleNamespace(calforce=custom_force),
                                                     outside, state)
    other = CalForce(state, force_mode="GLOBAL_MODEL", cell=cell,
                     force_list={"FORCE_PARTICLE_APB": {"edge_length": 30.0}})
    with np.testing.assert_raises(ValueError):
        package.initialize(SimpleNamespace(calforce=other), outside, state)
    assert package.requires_modules["calforce"].check(CalForce(
        state, force_mode="GLOBAL_MODEL", cell=cell, force_list=core)) != []
    with np.testing.assert_raises(ValueError):
        CalForce(state, force_mode="GLOBAL_MODEL", cell=cell, force_list={"FORCE_UNKNOWN": {}})


if __name__ == "__main__":
    pyexadis.initialize(verbose=False)
    try:
        test_particle_force()
    finally:
        pyexadis.finalize()
    print("PASS")
