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
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <variant>
#include <vector>

namespace ExaDiS {

struct ForceSegParticleAPB {
    static const bool has_pre_compute = false;
    static const bool has_compute_team = false;
    static const bool has_node_force = false;

    struct Params {
        using EdgeLength = std::variant<std::vector<double>, double>;
        const EdgeLength edge_length;
        const double apb_energy, transition_length;
        const int num_particles;
        const std::optional<std::vector<Vec3>> positions;

        explicit Params(EdgeLength edge_length, double apb_energy = 0.15,
                        double transition_length = 10.0, std::optional<int> num_particles = {},
                        std::optional<std::vector<Vec3>> positions = {})
            : edge_length(std::move(edge_length)), apb_energy(apb_energy),
              transition_length(transition_length),
              num_particles(positions ? static_cast<int>(positions->size()) : num_particles.value_or(1)),
              positions(std::move(positions)) {
            auto check_length = [](double length) {
                if (!std::isfinite(length) || length <= 0.0)
                    throw std::invalid_argument("particle edge_length must be finite and positive");
            };
            if (const auto* lengths = std::get_if<std::vector<double>>(&this->edge_length)) {
                if (lengths->size() != this->num_particles)
                    throw std::invalid_argument("edge_length must contain one value per particle");
                for (double length : *lengths) check_length(length);
            } else {
                check_length(std::get<double>(this->edge_length));
            }
            if (!std::isfinite(apb_energy) || apb_energy < 0.0)
                throw std::invalid_argument("particle apb_energy must be finite and nonnegative");
            if (!std::isfinite(transition_length) || transition_length <= 0.0)
                throw std::invalid_argument("particle transition_length must be finite and positive");
            if (this->positions) {
                if (num_particles)
                    throw std::invalid_argument("specify either positions or num_particles, not both");
                for (const Vec3& r : *this->positions)
                    if (!std::isfinite(r.x) || !std::isfinite(r.y) || !std::isfinite(r.z))
                        throw std::invalid_argument("particle positions must be finite");
            } else if (this->num_particles < 0 || this->num_particles > 8)
                throw std::invalid_argument("num_particles must be between 0 and 8");
        }

        double length_at(int j) const {
            if (const auto* length = std::get_if<double>(&edge_length)) return *length;
            return std::get<std::vector<double>>(edge_length)[j];
        }

        // ParaDiS octant order, expressed in fractional cell coordinates.
        Vec3 scaled_center(int j) const {
            const double lo = 0.25, hi = 0.75;
            const Vec3 octants[] = {
                {hi, hi, hi}, {lo, hi, hi}, {hi, lo, hi}, {hi, hi, lo},
                {lo, lo, hi}, {lo, hi, lo}, {hi, lo, lo}, {lo, lo, lo}
            };
            return num_particles == 1 ? Vec3(0.5) : octants[j];
        }

        void check_initial_nodes(const Cell& cell, const std::vector<Vec3>& nodes,
                                 const Mat33& Rorient = Mat33().eye()) const {
            // Match Crystal::set_orientation, including unnormalized Miller indices.
            const Mat33 rotation = Rorient.normalized();
            if (!(std::abs(std::abs(rotation.det()) - 1.0) <= 1e-10))
                throw std::invalid_argument("Rorient must have orthogonal, nonzero rows");
            const Mat33 lab_to_crystal = rotation.inverse();
            for (int j = 0; j < num_particles; ++j) {
                const double half = 0.5 * length_at(j);
                const Vec3 center = positions ? (*positions)[j] : cell.real_position(scaled_center(j));
                for (std::size_t i = 0; i < nodes.size(); ++i) {
                    const Vec3& node = nodes[i];
                    const Vec3 r = lab_to_crystal * (cell.pbc_position(center, node) - center);
                    const double x = r.x / half, y = r.y / half, z = r.z / half;
                    // Allow roundoff on the quartic surface, including rounded corners.
                    if (x*x*x*x + y*y*y*y + z*z*z*z < 1.0 - 8*std::numeric_limits<double>::epsilon()) {
                        std::ostringstream msg;
                        msg << "ParticleAPB: initial node " << i << " at (" << node.x << ", "
                            << node.y << ", " << node.z << ") is inside particle " << j
                            << " centered at (" << center.x << ", " << center.y << ", "
                            << center.z << ") with edge_length=" << length_at(j);
                        throw std::invalid_argument(msg.str());
                    }
                }
            }
        }
    };

    struct Particle {
        Vec3 center;
        double half_edge;
    };

    double energy_over_b, transition_length;
    int num_particles;
    bool fractional;
    Kokkos::View<Particle*, T_memory_shared> particles;

    ForceSegParticleAPB(System* system, const Params& p)
        : energy_over_b(p.apb_energy / system->params.burgmag),
          transition_length(p.transition_length), num_particles(p.num_particles),
          fractional(!p.positions), particles("particle_apb", num_particles) {
        for (int j = 0; j < num_particles; ++j)
            particles(j) = {p.positions ? (*p.positions)[j] : p.scaled_center(j), 0.5 * p.length_at(j)};
    }

    template<class N>
    KOKKOS_INLINE_FUNCTION
    SegForce segment_force(System* system, N* net, const int& i) const {
        auto nodes = net->get_nodes();
        auto segs = net->get_segs();
        const auto& cell = net->cell;
        const Vec3 r1 = nodes[segs[i].n1].pos;
        const Vec3 r2 = cell.pbc_position(r1, nodes[segs[i].n2].pos);
        const Vec3 midpoint = 0.5 * (r1 + r2);
        const double prefactor = 0.5 * (r2 - r1).norm() * energy_over_b;
        Vec3 force(0.0);
        for (int j = 0; j < num_particles; ++j) {
            const Particle& particle = particles(j);
            const Vec3 center = fractional ? cell.real_position(particle.center) : particle.center;
            // Wrap in the simulation cell before evaluating the {100} particle
            // faces in the crystal frame. Centers remain in lab coordinates.
            const Vec3 r = system->crystal.Rinv * (cell.pbc_position(center, midpoint) - center);
            // The outward gradient of sum(r_i^4) is proportional to (r_i^3).
            const Vec3 grad(r.x*r.x*r.x, r.y*r.y*r.y, r.z*r.z*r.z);
            const double grad_norm = grad.norm();
            if (grad_norm == 0.0) continue;  // no outward normal at the center
            const Vec3 normal = (1.0 / grad_norm) * grad;
            const double beta = particle.half_edge / sqrt(sqrt(dot(r, grad)));
            // Same normal-distance estimate as ParaDiS, evaluated on both sides.
            const double distance = fabs((1.0 - beta) * dot(r, normal));
            if (distance < transition_length) {
                const double weight = tanh(3.0 * (transition_length - distance) / transition_length);
                force += (prefactor * weight) * normal;
            }
        }
        const Vec3 lab_force = system->crystal.R * force;
        return SegForce(lab_force, lab_force);
    }

    static constexpr const char* name = "ForceSegParticleAPB";
};

namespace ForceType {
    using PARTICLE_APB = ForceSeg<ForceSegParticleAPB>;
}

EXADIS_FORCE(ForceType::PARTICLE_APB, FORCE_PARTICLE_APB)

} // namespace ExaDiS

#endif
