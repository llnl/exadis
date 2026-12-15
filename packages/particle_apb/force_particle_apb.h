/*---------------------------------------------------------------------------
 *
 *  ExaDiS
 *
 *  Outward precipitate force from https://doi.org/10.1088/1361-651X/abe0a8.
 *
 *  Package particle_apb: this header registers the GLOBAL_MODEL force
 *  contribution FORCE_PARTICLE_APB. It is compiled into ExaDiS when the
 *  package is enabled with the cmake option -DEXADIS_PACKAGES=particle_apb.
 * 
 *  Contributor: Tushar Jogi
 * 
 *-------------------------------------------------------------------------*/

#pragma once
#ifndef EXADIS_FORCE_PARTICLE_APB_H
#define EXADIS_FORCE_PARTICLE_APB_H

#include "force.h"
#include <cmath>
#include <stdexcept>

namespace ExaDiS {

struct ForceSegParticleAPB {
    static const bool has_pre_compute = false;
    static const bool has_compute_team = false;
    static const bool has_node_force = false;

    struct Params {
        const double edge_length, apb_energy, transition_length;
        const int num_particles;

        explicit Params(double edge_length, double apb_energy = 0.15,
                        double transition_length = 10.0, int num_particles = 1)
            : edge_length(edge_length), apb_energy(apb_energy),
              transition_length(transition_length), num_particles(num_particles) {
            if (!std::isfinite(edge_length) || edge_length <= 0.0)
                throw std::invalid_argument("particle edge_length must be finite and positive");
            if (!std::isfinite(apb_energy) || apb_energy < 0.0)
                throw std::invalid_argument("particle apb_energy must be finite and nonnegative");
            if (!std::isfinite(transition_length) || transition_length <= 0.0)
                throw std::invalid_argument("particle transition_length must be finite and positive");
            if (num_particles < 0 || num_particles > 8)
                throw std::invalid_argument("num_particles must be between 0 and 8");
        }
    };

    double half_edge, energy_over_b, transition_length;
    int num_particles;
    Vec3 scaled_centers[8];

    ForceSegParticleAPB(System* system, const Params& p)
        : half_edge(0.5 * p.edge_length), energy_over_b(p.apb_energy / system->params.burgmag),
          transition_length(p.transition_length), num_particles(p.num_particles) {
        // ParaDiS octant order, expressed in fractional cell coordinates.
        const double lo = 0.25, hi = 0.75;
        const Vec3 octants[] = {
            {hi, hi, hi}, {lo, hi, hi}, {hi, lo, hi}, {hi, hi, lo},
            {lo, lo, hi}, {lo, hi, lo}, {hi, lo, lo}, {lo, lo, lo}
        };
        for (int j = 0; j < num_particles; ++j)
            scaled_centers[j] = num_particles == 1 ? Vec3(0.5) : octants[j];
    }

    template<class N>
    KOKKOS_INLINE_FUNCTION
    SegForce segment_force(System*, N* net, const int& i) const {
        auto nodes = net->get_nodes();
        auto segs = net->get_segs();
        const auto& cell = net->cell;
        const Vec3 r1 = nodes[segs[i].n1].pos;
        const Vec3 r2 = cell.pbc_position(r1, nodes[segs[i].n2].pos);
        const Vec3 midpoint = 0.5 * (r1 + r2);
        const double prefactor = 0.5 * (r2 - r1).norm() * energy_over_b;
        Vec3 force(0.0);
        for (int j = 0; j < num_particles; ++j) {
            const Vec3 center = cell.real_position(scaled_centers[j]);
            const Vec3 r = cell.pbc_position(center, midpoint) - center;
            // The outward gradient of sum(r_i^4) is proportional to (r_i^3).
            const Vec3 grad(r.x*r.x*r.x, r.y*r.y*r.y, r.z*r.z*r.z);
            const double grad_norm = grad.norm();
            if (grad_norm == 0.0) continue;  // no outward normal at the center
            const Vec3 normal = (1.0 / grad_norm) * grad;
            const double beta = half_edge / sqrt(sqrt(dot(r, grad)));
            // Same normal-distance estimate as ParaDiS, evaluated on both sides.
            const double distance = fabs((1.0 - beta) * dot(r, normal));
            if (distance < transition_length) {
                const double weight = tanh(3.0 * (transition_length - distance) / transition_length);
                force += (prefactor * weight) * normal;
            }
        }
        return SegForce(force, force);
    }

    static constexpr const char* name = "ForceSegParticleAPB";
};

namespace ForceType {
    using PARTICLE_APB = ForceSeg<ForceSegParticleAPB>;
}

EXADIS_FORCE(ForceType::PARTICLE_APB, FORCE_PARTICLE_APB)

} // namespace ExaDiS

#endif
