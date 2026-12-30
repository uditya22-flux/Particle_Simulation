#include "particle3d.hpp"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <random>
#include <stdexcept>

namespace {

int reflect_axis(double& pos, double& vel, double min_bound, double max_bound,
                 double wall_restitution) {
    int hits = 0;

    if (max_bound <= min_bound) {
        pos = 0.5 * (min_bound + max_bound);
        vel = -vel * wall_restitution;
        return 1;
    }

    for (int iter = 0; iter < 32; ++iter) {
        if (pos < min_bound) {
            pos = 2.0 * min_bound - pos;
            vel = -vel * wall_restitution;
            ++hits;
        } else if (pos > max_bound) {
            pos = 2.0 * max_bound - pos;
            vel = -vel * wall_restitution;
            ++hits;
        } else {
            break;
        }
    }

    pos = std::clamp(pos, min_bound, max_bound);
    return hits;
}

}  // namespace

void Particle3D::print(std::ostream& out) const {
    out << std::left << std::setw(5) << id
        << std::setw(8) << mass
        << std::setw(8) << radius
        << std::setw(8) << pos.x
        << std::setw(8) << pos.y
        << std::setw(8) << pos.z
        << std::setw(8) << vel.x
        << std::setw(8) << vel.y
        << std::setw(8) << vel.z
        << std::setw(10) << kinetic_energy() << "\n";
}

bool check_collision_3d(const Particle3D& a, const Particle3D& b) {
    const Vec3 delta = b.pos - a.pos;
    const double radius_sum = a.radius + b.radius;
    return delta.norm_sq() <= radius_sum * radius_sum;
}

bool resolve_collision_3d(Particle3D& a, Particle3D& b, double restitution,
                          bool correct_position) {
    const Vec3 delta = b.pos - a.pos;
    const double radius_sum = a.radius + b.radius;
    const double dist_sq = delta.norm_sq();

    if (dist_sq > radius_sum * radius_sum) {
        return false;
    }

    const double dist = std::sqrt(dist_sq);
    Vec3 normal{1.0, 0.0, 0.0};  // Deterministic fallback for coincident centres
    double effective_dist = 0.0;

    if (dist > 1e-12) {
        normal = delta / dist;
        effective_dist = dist;
    }

    const double inv_mass_a = 1.0 / a.mass;
    const double inv_mass_b = 1.0 / b.mass;
    const double inv_mass_sum = inv_mass_a + inv_mass_b;

    if (correct_position) {
        const double penetration = radius_sum - effective_dist;
        if (penetration > 0.0) {
            const double correction_mag = penetration / inv_mass_sum;
            a.pos -= normal * (correction_mag * inv_mass_a);
            b.pos += normal * (correction_mag * inv_mass_b);
        }
    }

    const Vec3 rel_vel = b.vel - a.vel;
    const double vel_along_normal = rel_vel.dot(normal);

    if (vel_along_normal >= 0.0) {
        return false;
    }

    const double impulse_mag = -(1.0 + restitution) * vel_along_normal / inv_mass_sum;
    const Vec3 impulse = normal * impulse_mag;

    a.vel -= impulse * inv_mass_a;
    b.vel += impulse * inv_mass_b;
    return true;
}

int resolve_wall_collision_3d(Particle3D& p, double box_x, double box_y, double box_z,
                              double wall_restitution) {
    int hits = 0;
    hits += reflect_axis(p.pos.x, p.vel.x, p.radius, box_x - p.radius, wall_restitution);
    hits += reflect_axis(p.pos.y, p.vel.y, p.radius, box_y - p.radius, wall_restitution);
    hits += reflect_axis(p.pos.z, p.vel.z, p.radius, box_z - p.radius, wall_restitution);
    return hits;
}

double calculate_total_energy_3d(const std::vector<Particle3D>& particles) {
    double total = 0.0;
    for (const Particle3D& p : particles) {
        total += p.kinetic_energy();
    }
    return total;
}

Vec3 calculate_total_momentum_3d(const std::vector<Particle3D>& particles) {
    Vec3 total;
    for (const Particle3D& p : particles) {
        total += p.momentum();
    }
    return total;
}

double calculate_temperature_3d(const std::vector<Particle3D>& particles) {
    if (particles.empty()) {
        return 0.0;
    }
    // Reduced units (k_B = 1), 3 degrees of freedom per particle: KE = (3/2) * N * T
    return (2.0 / 3.0) * calculate_total_energy_3d(particles) / static_cast<double>(particles.size());
}

Simulation3D::Simulation3D(SimConfig3D config) : config_(config) {
    if (config_.substeps < 1) {
        config_.substeps = 1;
    }
    if (config_.solver_iterations < 1) {
        config_.solver_iterations = 1;
    }
}

void Simulation3D::init_random() {
    std::mt19937 rng(config_.use_fixed_seed
                         ? config_.seed
                         : static_cast<std::uint32_t>(std::time(nullptr)));

    std::uniform_real_distribution<double> mass_dist(config_.mass_min, config_.mass_max);
    std::uniform_real_distribution<double> radius_dist(config_.radius_min, config_.radius_max);
    std::uniform_real_distribution<double> vel_dist(config_.vel_min, config_.vel_max);
    std::uniform_real_distribution<double> unit_dist(0.0, 1.0);

    particles_.clear();
    particles_.reserve(config_.num_particles);
    history_.clear();
    time_ = 0.0;
    step_count_ = 0;
    total_particle_collisions_ = 0;
    total_wall_collisions_ = 0;

    for (int i = 0; i < config_.num_particles; ++i) {
        Particle3D p;
        p.id = i + 1;
        p.mass = mass_dist(rng);
        p.radius = radius_dist(rng);
        p.vel = {vel_dist(rng), vel_dist(rng), vel_dist(rng)};

        const double span_x = config_.box_x - 2.0 * p.radius;
        const double span_y = config_.box_y - 2.0 * p.radius;
        const double span_z = config_.box_z - 2.0 * p.radius;
        if (span_x <= 0.0 || span_y <= 0.0 || span_z <= 0.0) {
            throw std::runtime_error("Particle radius exceeds cuboid box dimensions.");
        }

        bool placed = false;
        constexpr int max_attempts = 10000;
        for (int attempt = 0; attempt < max_attempts; ++attempt) {
            p.pos.x = p.radius + unit_dist(rng) * span_x;
            p.pos.y = p.radius + unit_dist(rng) * span_y;
            p.pos.z = p.radius + unit_dist(rng) * span_z;

            bool overlaps = false;
            for (const Particle3D& existing : particles_) {
                if (check_collision_3d(p, existing)) {
                    overlaps = true;
                    break;
                }
            }

            if (!overlaps) {
                placed = true;
                break;
            }
        }

        if (!placed) {
            throw std::runtime_error("Failed to place non-overlapping 3D particle " +
                                     std::to_string(p.id) + ". Increase box size or reduce radius/count.");
        }

        particles_.push_back(p);
    }

    StepStats3D initial_stats;
    initial_stats.step = 0;
    initial_stats.time = 0.0;
    initial_stats.total_energy = calculate_total_energy_3d(particles_);
    initial_stats.average_energy = particles_.empty()
                                       ? 0.0
                                       : initial_stats.total_energy / static_cast<double>(particles_.size());
    initial_stats.temperature = calculate_temperature_3d(particles_);
    initial_stats.total_momentum = calculate_total_momentum_3d(particles_);
    record_frame(initial_stats);
}

void Simulation3D::set_particles(std::vector<Particle3D> particles) {
    particles_ = std::move(particles);
    history_.clear();
    time_ = 0.0;
    step_count_ = 0;
    total_particle_collisions_ = 0;
    total_wall_collisions_ = 0;

    StepStats3D initial_stats;
    initial_stats.step = 0;
    initial_stats.time = 0.0;
    initial_stats.total_energy = calculate_total_energy_3d(particles_);
    initial_stats.average_energy = particles_.empty()
                                       ? 0.0
                                       : initial_stats.total_energy / static_cast<double>(particles_.size());
    initial_stats.temperature = calculate_temperature_3d(particles_);
    initial_stats.total_momentum = calculate_total_momentum_3d(particles_);
    record_frame(initial_stats);
}

StepStats3D Simulation3D::step() {
    const double sub_dt = config_.dt / static_cast<double>(config_.substeps);
    const std::size_t n = particles_.size();

    StepStats3D stats;
    stats.step = ++step_count_;

    for (int s = 0; s < config_.substeps; ++s) {
        // 1. Integrate positions and reflect against radius-aware cuboid walls
        for (Particle3D& p : particles_) {
            p.pos += p.vel * sub_dt;
            stats.wall_collisions +=
                resolve_wall_collision_3d(p, config_.box_x, config_.box_y, config_.box_z,
                                          config_.wall_restitution);
        }

        // 2. Iterative pairwise spherical collision resolution
        for (int iter = 0; iter < config_.solver_iterations; ++iter) {
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = i + 1; j < n; ++j) {
                    if (check_collision_3d(particles_[i], particles_[j])) {
                        if (resolve_collision_3d(particles_[i], particles_[j],
                                                 config_.restitution, true)) {
                            ++stats.particle_collisions;
                            stats.events.push_back({particles_[i].id, particles_[j].id});
                        }
                    }
                }
            }

            for (Particle3D& p : particles_) {
                stats.wall_collisions +=
                    resolve_wall_collision_3d(p, config_.box_x, config_.box_y, config_.box_z,
                                              config_.wall_restitution);
            }
        }
    }

    time_ += config_.dt;
    stats.time = time_;
    stats.total_energy = calculate_total_energy_3d(particles_);
    stats.average_energy = n == 0 ? 0.0 : stats.total_energy / static_cast<double>(n);
    stats.temperature = calculate_temperature_3d(particles_);
    stats.total_momentum = calculate_total_momentum_3d(particles_);

    total_particle_collisions_ += stats.particle_collisions;
    total_wall_collisions_ += stats.wall_collisions;

    record_frame(stats);
    return stats;
}

void Simulation3D::record_frame(const StepStats3D& stats) {
    history_.push_back({stats, particles_});
}

void Simulation3D::print_table(std::ostream& out) const {
    out << std::left << std::setw(5) << "ID"
        << std::setw(8) << "MASS"
        << std::setw(8) << "RAD"
        << std::setw(8) << "X"
        << std::setw(8) << "Y"
        << std::setw(8) << "Z"
        << std::setw(8) << "VX"
        << std::setw(8) << "VY"
        << std::setw(8) << "VZ"
        << std::setw(10) << "KE (J)" << "\n";
    for (const Particle3D& p : particles_) {
        p.print(out);
    }
}

void Simulation3D::export_csv(const std::string& path) const {
    std::ofstream file(path);
    if (!file) {
        throw std::runtime_error("Could not open CSV file for writing: " + path);
    }

    file << "step,time,id,mass,radius,x,y,z,vx,vy,vz,ke,total_ke,px,py,pz,temperature\n";
    file << std::setprecision(10);
    for (const Frame3D& frame : history_) {
        for (const Particle3D& p : frame.particles) {
            file << frame.stats.step << ","
                 << frame.stats.time << ","
                 << p.id << ","
                 << p.mass << ","
                 << p.radius << ","
                 << p.pos.x << ","
                 << p.pos.y << ","
                 << p.pos.z << ","
                 << p.vel.x << ","
                 << p.vel.y << ","
                 << p.vel.z << ","
                 << p.kinetic_energy() << ","
                 << frame.stats.total_energy << ","
                 << frame.stats.total_momentum.x << ","
                 << frame.stats.total_momentum.y << ","
                 << frame.stats.total_momentum.z << ","
                 << frame.stats.temperature << "\n";
        }
    }
}

void Simulation3D::export_json(const std::string& path) const {
    std::ofstream file(path);
    if (!file) {
        throw std::runtime_error("Could not open JSON file for writing: " + path);
    }

    file << std::setprecision(8);
    file << "{\n";
    file << "  \"dimension\": 3,\n";
    file << "  \"box\": [" << config_.box_x << ", " << config_.box_y << ", " << config_.box_z << "],\n";
    file << "  \"dt\": " << config_.dt << ",\n";
    file << "  \"restitution\": " << config_.restitution << ",\n";
    file << "  \"frames\": [\n";

    for (std::size_t f = 0; f < history_.size(); ++f) {
        const Frame3D& frame = history_[f];
        file << "    {\n";
        file << "      \"step\": " << frame.stats.step << ",\n";
        file << "      \"time\": " << frame.stats.time << ",\n";
        file << "      \"total_energy\": " << frame.stats.total_energy << ",\n";
        file << "      \"temperature\": " << frame.stats.temperature << ",\n";
        file << "      \"momentum\": [" << frame.stats.total_momentum.x << ", "
             << frame.stats.total_momentum.y << ", "
             << frame.stats.total_momentum.z << "],\n";
        file << "      \"particle_collisions\": " << frame.stats.particle_collisions << ",\n";
        file << "      \"wall_collisions\": " << frame.stats.wall_collisions << ",\n";
        file << "      \"particles\": [\n";
        for (std::size_t i = 0; i < frame.particles.size(); ++i) {
            const Particle3D& p = frame.particles[i];
            file << "        {\"id\": " << p.id
                 << ", \"m\": " << p.mass
                 << ", \"r\": " << p.radius
                 << ", \"x\": " << p.pos.x
                 << ", \"y\": " << p.pos.y
                 << ", \"z\": " << p.pos.z
                 << ", \"vx\": " << p.vel.x
                 << ", \"vy\": " << p.vel.y
                 << ", \"vz\": " << p.vel.z << "}";
            if (i + 1 < frame.particles.size()) {
                file << ",";
            }
            file << "\n";
        }
        file << "      ]\n";
        file << "    }";
        if (f + 1 < history_.size()) {
            file << ",";
        }
        file << "\n";
    }

    file << "  ]\n";
    file << "}\n";
}
