#ifndef PARTICLE_SIM_PARTICLE2D_HPP
#define PARTICLE_SIM_PARTICLE2D_HPP

#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

#include "vec2.hpp"

struct Particle2D {
    int id = 0;
    double mass = 1.0;
    double radius = 0.5;
    Vec2 pos;
    Vec2 vel;

    double speed() const { return vel.norm(); }
    double kinetic_energy() const { return 0.5 * mass * vel.norm_sq(); }
    Vec2 momentum() const { return vel * mass; }

    void print(std::ostream& out) const;
};

struct SimConfig2D {
    int num_particles = 10;
    double box_width = 9.0;
    double box_height = 9.0;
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

struct CollisionEvent2D {
    int id_a = 0;
    int id_b = 0;
};

struct StepStats2D {
    int step = 0;
    double time = 0.0;
    double total_energy = 0.0;
    double average_energy = 0.0;
    double temperature = 0.0;
    Vec2 total_momentum;
    int particle_collisions = 0;
    int wall_collisions = 0;
    std::vector<CollisionEvent2D> events;
};

struct Frame2D {
    StepStats2D stats;
    std::vector<Particle2D> particles;
};

// Pure physics helpers (usable directly in controlled tests without walls)
bool check_collision_2d(const Particle2D& a, const Particle2D& b);
bool resolve_collision_2d(Particle2D& a, Particle2D& b, double restitution = 1.0,
                          bool correct_position = true);
int resolve_wall_collision_2d(Particle2D& p, double box_width, double box_height,
                              double wall_restitution = 1.0);

double calculate_total_energy_2d(const std::vector<Particle2D>& particles);
Vec2 calculate_total_momentum_2d(const std::vector<Particle2D>& particles);
double calculate_temperature_2d(const std::vector<Particle2D>& particles);

class Simulation2D {
public:
    explicit Simulation2D(SimConfig2D config = SimConfig2D{});

    void init_random();
    void set_particles(std::vector<Particle2D> particles);

    StepStats2D step();
    void record_frame(const StepStats2D& stats);

    const SimConfig2D& config() const { return config_; }
    const std::vector<Particle2D>& particles() const { return particles_; }
    const std::vector<Frame2D>& history() const { return history_; }
    double time() const { return time_; }
    int step_count() const { return step_count_; }
    int total_particle_collisions() const { return total_particle_collisions_; }
    int total_wall_collisions() const { return total_wall_collisions_; }

    void print_table(std::ostream& out) const;
    void print_grid(std::ostream& out, int grid_size = 10) const;

    void export_csv(const std::string& path) const;
    void export_json(const std::string& path) const;

private:
    SimConfig2D config_;
    std::vector<Particle2D> particles_;
    std::vector<Frame2D> history_;
    double time_ = 0.0;
    int step_count_ = 0;
    int total_particle_collisions_ = 0;
    int total_wall_collisions_ = 0;
};

#endif
