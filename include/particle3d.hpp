#ifndef PARTICLE_SIM_PARTICLE3D_HPP
#define PARTICLE_SIM_PARTICLE3D_HPP

#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

#include "vec3.hpp"

struct Particle3D {
    int id = 0;
    double mass = 1.0;
    double radius = 0.5;
    Vec3 pos;
    Vec3 vel;

    double speed() const { return vel.norm(); }
    double kinetic_energy() const { return 0.5 * mass * vel.norm_sq(); }
    Vec3 momentum() const { return vel * mass; }

    void print(std::ostream& out) const;
};

struct SimConfig3D {
    int num_particles = 12;
    double box_x = 10.0;
    double box_y = 10.0;
    double box_z = 10.0;
    double dt = 0.1;
    int substeps = 10;
    int solver_iterations = 4;
    double restitution = 1.0;
    double wall_restitution = 1.0;
    double mass_min = 1.0;
    double mass_max = 10.0;
    double radius_min = 0.25;
    double radius_max = 0.6;
    double vel_min = -2.0;
    double vel_max = 2.0;
    bool use_fixed_seed = false;
    std::uint32_t seed = 42;
};

struct CollisionEvent3D {
    int id_a = 0;
    int id_b = 0;
};

struct StepStats3D {
    int step = 0;
    double time = 0.0;
    double total_energy = 0.0;
    double average_energy = 0.0;
    double temperature = 0.0;
    Vec3 total_momentum;
    int particle_collisions = 0;
    int wall_collisions = 0;
    std::vector<CollisionEvent3D> events;
};

struct Frame3D {
    StepStats3D stats;
    std::vector<Particle3D> particles;
};

// Pure physics helpers (usable directly in controlled tests without walls)
bool check_collision_3d(const Particle3D& a, const Particle3D& b);
bool resolve_collision_3d(Particle3D& a, Particle3D& b, double restitution = 1.0,
                          bool correct_position = true);
int resolve_wall_collision_3d(Particle3D& p, double box_x, double box_y, double box_z,
                              double wall_restitution = 1.0);

double calculate_total_energy_3d(const std::vector<Particle3D>& particles);
Vec3 calculate_total_momentum_3d(const std::vector<Particle3D>& particles);
double calculate_temperature_3d(const std::vector<Particle3D>& particles);

class Simulation3D {
public:
    explicit Simulation3D(SimConfig3D config = SimConfig3D{});

    void init_random();
    void set_particles(std::vector<Particle3D> particles);

    StepStats3D step();
    void record_frame(const StepStats3D& stats);

    const SimConfig3D& config() const { return config_; }
    const std::vector<Particle3D>& particles() const { return particles_; }
    const std::vector<Frame3D>& history() const { return history_; }
    double time() const { return time_; }
    int step_count() const { return step_count_; }
    int total_particle_collisions() const { return total_particle_collisions_; }
    int total_wall_collisions() const { return total_wall_collisions_; }

    void print_table(std::ostream& out) const;

    void export_csv(const std::string& path) const;
    void export_json(const std::string& path) const;

private:
    SimConfig3D config_;
    std::vector<Particle3D> particles_;
    std::vector<Frame3D> history_;
    double time_ = 0.0;
    int step_count_ = 0;
    int total_particle_collisions_ = 0;
    int total_wall_collisions_ = 0;
};

#endif
