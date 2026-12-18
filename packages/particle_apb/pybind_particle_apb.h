/*---------------------------------------------------------------------------
 *
 *  ExaDiS
 *
 *  Package particle_apb: python binding of the FORCE_PARTICLE_APB force
 *  contribution, exposed as pyexadis.Force.PARTICLE_APB. The Params class
 *  must be bound so that the contribution can be given as a dict in the
 *  force_list of a GLOBAL_MODEL force:
 *
 *   CalForce(state, force_mode='GLOBAL_MODEL', cell=cell, force_list={
 *       'FORCE_PARTICLE_APB': {'edge_length': 40.0},
 *       ...
 *   })
 * 
 *  Contributor: Tushar Jogi
 * 
 *-------------------------------------------------------------------------*/

#pragma once
#ifndef EXADIS_PYBIND_PARTICLE_APB_H
#define EXADIS_PYBIND_PARTICLE_APB_H

#include "force_particle_apb.h"

EXADIS_FORCE_BINDING(PARTICLE_APB)
{
    py::class_<ForceType::PARTICLE_APB, Force> force(m, "PARTICLE_APB");
    using Params = ForceType::PARTICLE_APB::Params;
    py::class_<Params>(force, "Params")
        .def(py::init<Params::EdgeLength, double, double, std::optional<int>,
                      std::optional<std::vector<Vec3>>>(),
             py::arg("edge_length"), py::arg("apb_energy")=0.15,
             py::arg("transition_length")=10.0, py::arg("num_particles")=py::none(),
             py::arg("positions")=py::none())
        .def_readonly("edge_length", &Params::edge_length)
        .def_readonly("apb_energy", &Params::apb_energy)
        .def_readonly("transition_length", &Params::transition_length)
        .def_readonly("num_particles", &Params::num_particles)
        .def_readonly("positions", &Params::positions)
        .def("check_initial_nodes", &Params::check_initial_nodes,
             py::arg("cell"), py::arg("nodes"), py::arg("Rorient")=Mat33().eye());
}

#endif
