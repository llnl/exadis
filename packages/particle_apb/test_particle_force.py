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


def test_particle_force():
    cell = pyexadis.Cell(128.0, centered=True)
    state = dict(crystal="fcc", burgmag=2.5e-10, mu=45e9, nu=0.37, a=3.0,
                 maxseg=15.0, applied_stress=[0, 0, 350e6, 0, 0, 0])
    burgers = np.array([1, -1, 0]) / np.sqrt(2.0)
    plane = np.ones(3) / np.sqrt(3.0)
    magnitude = 0.15 / state["burgmag"] * np.tanh(3.0)  # length 2b

    def loop(midpoint, tangent, length, fold, return_offset):
        half_line = 0.5 * length * np.asarray(tangent) / np.linalg.norm(tangent)
        # Close the loop with two segments whose midpoints miss the interaction band.
        nodes = np.array([midpoint - half_line, midpoint + half_line,
                          np.asarray(midpoint) + return_offset])
        if fold:
            nodes = (nodes + 64.0) % 128.0 - 64.0
        segs = [[i, (i+1) % 3, *burgers, *plane] for i in range(3)]
        return DisNetManager(ExaDisNet(cell, nodes, segs))

    def evaluate(network, contributions):
        force = CalForce(state, force_mode="GLOBAL_MODEL", cell=cell, force_list=contributions)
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

    network = loop(face, burgers, 2.0, False, (0, 60, -60))
    particle = {"FORCE_PARTICLE_APB": {"edge_length": 40.0}}
    core = {"FORCE_CORE_SELF_PKEXT": {}}
    np.testing.assert_allclose(evaluate(network, {**core, **particle}),
                               evaluate(network, core) + evaluate(network, particle), rtol=1e-12)
    for bad_params in ({"edge_length": 0.0}, {"apb_energy": -0.1},
                       {"transition_length": np.nan}, {"num_particles": 9}):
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
    package.initialize(SimpleNamespace(calforce=force), network, state)
    other = CalForce(state, force_mode="GLOBAL_MODEL", cell=cell,
                     force_list={"FORCE_PARTICLE_APB": {"edge_length": 30.0}})
    with np.testing.assert_raises(ValueError):
        package.initialize(SimpleNamespace(calforce=other), network, state)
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
