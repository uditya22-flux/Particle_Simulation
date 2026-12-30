#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

class particle {
public:
    double mass = 1.0;
    double velocity = 0.0;
    int particle_id = 0;
    double x = 0.0;
    double y = 0.0;
    double vx = 0.0;
    double vy = 0.0;
    double radius = 0.5;

    void storedata(double m, double v, int id) {
        mass = m;
        velocity = v;
        particle_id = id;
    }

    double kinetic_energy() const {
        return 0.5 * mass * (vx * vx + vy * vy);
    }

    void show_details() const {
        cout << left << setw(8) << particle_id
             << setw(10) << mass
             << setw(10) << radius
             << setw(10) << vx
             << setw(10) << vy
             << setw(12) << kinetic_energy() << "\n";
    }
};

bool compare(const particle& a, const particle& b) {
    return a.kinetic_energy() > b.kinetic_energy();
}

double calculate_total_energy(const vector<particle>& particles) {
    double total = 0.0;
    for (const particle& p : particles) {
        total += p.kinetic_energy();
    }
    return total;
}

double calculate_total_momentum_x(const vector<particle>& particles) {
    double total = 0.0;
    for (const particle& p : particles) {
        total += p.mass * p.vx;
    }
    return total;
}

double calculate_total_momentum_y(const vector<particle>& particles) {
    double total = 0.0;
    for (const particle& p : particles) {
        total += p.mass * p.vy;
    }
    return total;
}

// Collision check using squared distance to avoid unnecessary square roots
bool check_collision(const particle& a, const particle& b) {
    double dx = b.x - a.x;
    double dy = b.y - a.y;
    double distance_squared = dx * dx + dy * dy;
    double radius_sum = a.radius + b.radius;
    return distance_squared <= radius_sum * radius_sum;
}

// Elastic collision response with positional correction and zero-distance handling
bool resolve_collision(particle& a, particle& b, double restitution = 1.0) {
    double dx = b.x - a.x;
    double dy = b.y - a.y;
    double radius_sum = a.radius + b.radius;
    double distance_sq = dx * dx + dy * dy;

    if (distance_sq > radius_sum * radius_sum) {
        return false;
    }

    double distance = sqrt(distance_sq);
    double nx = 1.0;
    double ny = 0.0;

    // Handle coincident centres safely with a deterministic fallback normal
    if (distance > 1e-12) {
        nx = dx / distance;
        ny = dy / distance;
    } else {
        distance = 0.0;
    }

    double inv_mass_a = 1.0 / a.mass;
    double inv_mass_b = 1.0 / b.mass;
    double inv_mass_sum = inv_mass_a + inv_mass_b;

    // Positional correction to separate overlapping particles proportional to inverse mass
    double penetration = radius_sum - distance;
    if (penetration > 0.0) {
        double correction = penetration / inv_mass_sum;
        a.x -= correction * inv_mass_a * nx;
        a.y -= correction * inv_mass_a * ny;
        b.x += correction * inv_mass_b * nx;
        b.y += correction * inv_mass_b * ny;
    }

    // Relative velocity along the collision normal
    double relative_vx = b.vx - a.vx;
    double relative_vy = b.vy - a.vy;
    double velocity_along_normal = relative_vx * nx + relative_vy * ny;

    // Ignore impulse if particles are already moving apart
    if (velocity_along_normal >= 0.0) {
        return false;
    }

    // Impulse magnitude (e = 1.0 for perfectly elastic collisions)
    double impulse = -(1.0 + restitution) * velocity_along_normal / inv_mass_sum;

    // Apply equal and opposite impulses
    a.vx -= impulse * inv_mass_a * nx;
    a.vy -= impulse * inv_mass_a * ny;
    b.vx += impulse * inv_mass_b * nx;
    b.vy += impulse * inv_mass_b * ny;

    return true;
}

// Radius-aware elastic wall reflection inside [0, box_max] x [0, box_max]
int resolve_wall_collision(particle& p, double box_max = 9.0) {
    int hits = 0;
    const double min_x = p.radius;
    const double max_x = box_max - p.radius;
    const double min_y = p.radius;
    const double max_y = box_max - p.radius;

    // Vertical walls (left and right boundaries affect x and vx)
    for (int iter = 0; iter < 16; ++iter) {
        if (p.x < min_x) {
            p.x = 2.0 * min_x - p.x;
            p.vx = -p.vx;
            ++hits;
        } else if (p.x > max_x) {
            p.x = 2.0 * max_x - p.x;
            p.vx = -p.vx;
            ++hits;
        } else {
            break;
        }
    }
    p.x = clamp(p.x, min_x, max_x);

    // Horizontal walls (bottom and top boundaries affect y and vy)
    for (int iter = 0; iter < 16; ++iter) {
        if (p.y < min_y) {
            p.y = 2.0 * min_y - p.y;
            p.vy = -p.vy;
            ++hits;
        } else if (p.y > max_y) {
            p.y = 2.0 * max_y - p.y;
            p.vy = -p.vy;
            ++hits;
        } else {
            break;
        }
    }
    p.y = clamp(p.y, min_y, max_y);

    return hits;
}

void run_controlled_collision_test(const string& label, particle a, particle b) {
    vector<particle> pair = {a, b};
    double e_before = calculate_total_energy(pair);
    double px_before = calculate_total_momentum_x(pair);
    double py_before = calculate_total_momentum_y(pair);

    resolve_collision(pair[0], pair[1], 1.0);

    double e_after = calculate_total_energy(pair);
    double px_after = calculate_total_momentum_x(pair);
    double py_after = calculate_total_momentum_y(pair);

    double d_e = fabs(e_after - e_before);
    double d_px = fabs(px_after - px_before);
    double d_py = fabs(py_after - py_before);
    double dist = hypot(pair[1].x - pair[0].x, pair[1].y - pair[0].y);

    cout << "\n[TEST] " << label << "\n";
    cout << "  A vel: (" << a.vx << ", " << a.vy << ") -> (" << pair[0].vx << ", " << pair[0].vy << ")\n";
    cout << "  B vel: (" << b.vx << ", " << b.vy << ") -> (" << pair[1].vx << ", " << pair[1].vy << ")\n";
    cout << "  Separation dist: " << dist << " (min " << (pair[0].radius + pair[1].radius) << ")\n";
    cout << "  dE=" << d_e << "  dPx=" << d_px << "  dPy=" << d_py
         << "  => " << ((d_e < 1e-9 && d_px < 1e-9 && d_py < 1e-9 && dist + 1e-9 >= pair[0].radius + pair[1].radius) ? "PASS" : "FAIL") << "\n";
}

int main(int argc, char* argv[]) {
    bool use_fixed_seed = false;
    uint32_t seed = 42;
    int n = 10;
    int steps = 5;
    double dt = 1.0;
    int substeps = 10;
    const double box_max = 9.0;

    for (int arg = 1; arg < argc; ++arg) {
        string flag = argv[arg];
        if (flag == "--seed" && arg + 1 < argc) {
            seed = static_cast<uint32_t>(stoul(argv[++arg]));
            use_fixed_seed = true;
        } else if (flag == "--steps" && arg + 1 < argc) {
            steps = stoi(argv[++arg]);
        } else if (flag == "--dt" && arg + 1 < argc) {
            dt = stod(argv[++arg]);
        } else if (flag == "--substeps" && arg + 1 < argc) {
            substeps = max(1, stoi(argv[++arg]));
        } else if (flag == "--count" && arg + 1 < argc) {
            n = stoi(argv[++arg]);
        }
    }

    cout << fixed << setprecision(4);
    cout << "=== CONTROLLED TWO-PARTICLE VALIDATION TESTS (NO WALLS) ===\n";

    // 1. Equal-mass head-on collision
    {
        particle a{2.0, 0.0, 1, 2.0, 2.0, 1.0, 0.0, 1.0};
        particle b{2.0, 0.0, 2, 4.0, 2.0, -1.0, 0.0, 1.0};
        run_controlled_collision_test("Equal-mass head-on", a, b);
    }

    // 2. Unequal-mass head-on collision
    {
        particle a{1.0, 0.0, 1, 2.0, 2.0, 3.0, 0.0, 0.5};
        particle b{4.0, 0.0, 2, 2.9, 2.0, -1.0, 0.0, 0.5};
        run_controlled_collision_test("Unequal-mass head-on (overlapping)", a, b);
    }

    // 3. Oblique 2D collision
    {
        particle a{2.0, 0.0, 1, 2.0, 2.0, 2.0, 1.5, 1.0};
        particle b{5.0, 0.0, 2, 3.2, 3.2, -1.0, 0.5, 1.0};
        run_controlled_collision_test("Oblique unequal-mass collision", a, b);
    }

    // 4. Zero-distance coincident centres
    {
        particle a{2.0, 0.0, 1, 4.0, 4.0, 1.5, 0.5, 0.5};
        particle b{3.0, 0.0, 2, 4.0, 4.0, -0.5, 0.5, 0.5};
        run_controlled_collision_test("Zero-distance coincident centres", a, b);
    }

    mt19937 rng(use_fixed_seed ? seed : static_cast<uint32_t>(time(nullptr)));
    if (use_fixed_seed) {
        cout << "\nUsing fixed random seed: " << seed << "\n";
    } else {
        cout << "\nUsing time-based random seed (pass --seed <N> for reproducibility)\n";
    }

    uniform_int_distribution<int> mass_dist(1, 10);
    uniform_int_distribution<int> vel_dist(-1, 1);
    uniform_int_distribution<int> radius_step_dist(1, 3);
    uniform_real_distribution<double> unit_dist(0.0, 1.0);

    vector<particle> particles(n);

    for (int i = 0; i < n; ++i) {
        particles[i].particle_id = i + 1;
        particles[i].mass = static_cast<double>(mass_dist(rng));
        particles[i].vx = static_cast<double>(vel_dist(rng));
        particles[i].vy = static_cast<double>(vel_dist(rng));
        particles[i].radius = radius_step_dist(rng) * 0.25;

        bool valid_position = false;
        const int max_attempts = 10000;

        for (int attempt = 0; attempt < max_attempts && !valid_position; ++attempt) {
            particles[i].x = particles[i].radius +
                             unit_dist(rng) * (box_max - 2.0 * particles[i].radius);
            particles[i].y = particles[i].radius +
                             unit_dist(rng) * (box_max - 2.0 * particles[i].radius);

            valid_position = true;
            for (int j = 0; j < i; ++j) {
                if (check_collision(particles[i], particles[j])) {
                    valid_position = false;
                    break;
                }
            }
        }

        if (!valid_position) {
            throw runtime_error("Failed to place non-overlapping particle " + to_string(i + 1));
        }
    }

    cout << "\n------------------- PARTICLE DETAILS -------------------\n";
    cout << left << setw(8) << "ID"
         << setw(10) << "MASS"
         << setw(10) << "RADIUS"
         << setw(10) << "VX"
         << setw(10) << "VY"
         << setw(12) << "KE (J)" << "\n";

    for (const particle& p : particles) {
        p.show_details();
    }
    cout << "--------------------------------------------------------\n";

    double total_energy = calculate_total_energy(particles);
    double average_energy = (n > 0) ? total_energy / n : 0.0;

    cout << "TOTAL ENERGY   = " << total_energy << " J\n";
    cout << "AVERAGE ENERGY = " << average_energy << " J\n";
    cout << "--------------------------------------------------------\n";

    int high_energy_count = 0;
    for (const particle& p : particles) {
        if (p.kinetic_energy() > 100.0) {
            cout << "Particle " << p.particle_id << " ---- " << p.kinetic_energy() << " J\n";
            ++high_energy_count;
        }
    }
    cout << "Total particles with kinetic energy > 100 J: " << high_energy_count << "\n";
    cout << "--------------------------------------------------------\n";

    sort(particles.begin(), particles.end(), compare);
    cout << "Top particles by kinetic energy:\n";
    for (int i = 0; i < min(3, n); ++i) {
        cout << "  Particle " << particles[i].particle_id
             << " Kinetic energy: " << particles[i].kinetic_energy() << " J\n";
    }
    cout << "--------------------------------------------------------\n";

    double initial_energy = calculate_total_energy(particles);
    double initial_momentum_x = calculate_total_momentum_x(particles);
    double initial_momentum_y = calculate_total_momentum_y(particles);

    cout << "INITIAL ENERGY    : " << initial_energy << " J\n";
    cout << "Initial Momentum X: " << initial_momentum_x << "\n";
    cout << "Initial Momentum Y: " << initial_momentum_y << "\n";
    cout << "dt = " << dt << ", substeps = " << substeps << ", box = [0, " << box_max << "]^2\n";

    const double sub_dt = dt / substeps;
    int total_wall_hits = 0;
    int total_pair_hits = 0;

    // 2D simulation loop
    for (int t = 0; t < steps; ++t) {
        cout << "\nTIME STEP : " << t + 1 << "\n";

        // Approximate 10x10 ASCII grid display
        for (int row = 0; row < 10; ++row) {
            for (int col = 0; col < 10; ++col) {
                bool found = false;
                for (int k = 0; k < n; ++k) {
                    int gx = clamp(static_cast<int>(particles[k].x), 0, 9);
                    int gy = clamp(static_cast<int>(particles[k].y), 0, 9);
                    if (row == gy && col == gx) {
                        cout << particles[k].particle_id << " ";
                        found = true;
                        break;
                    }
                }
                if (!found) {
                    cout << ". ";
                }
            }
            cout << "\n";
        }

        int step_wall_hits = 0;
        int step_pair_hits = 0;

        for (int s = 0; s < substeps; ++s) {
            // 1. Advance positions using sub_dt
            for (particle& p : particles) {
                p.x += p.vx * sub_dt;
                p.y += p.vy * sub_dt;
                step_wall_hits += resolve_wall_collision(p, box_max);
            }

            // 2. Detect and resolve particle-particle collisions (multiple passes for stability)
            const int solver_iterations = 4;
            for (int iter = 0; iter < solver_iterations; ++iter) {
                for (int i = 0; i < n; ++i) {
                    for (int j = i + 1; j < n; ++j) {
                        if (check_collision(particles[i], particles[j])) {
                            if (resolve_collision(particles[i], particles[j], 1.0)) {
                                ++step_pair_hits;
                                cout << "  Collision between Particle "
                                     << particles[i].particle_id
                                     << " and Particle "
                                     << particles[j].particle_id << "\n";
                            }
                        }
                    }
                }

                // Re-enforce radius-aware wall bounds after positional correction
                for (particle& p : particles) {
                    step_wall_hits += resolve_wall_collision(p, box_max);
                }
            }
        }

        total_wall_hits += step_wall_hits;
        total_pair_hits += step_pair_hits;

        double current_energy = calculate_total_energy(particles);
        cout << "Total energy after step " << t + 1 << ": " << current_energy
             << " J (drift: " << scientific << (current_energy - initial_energy) << fixed << " J)\n";
        cout << "Collisions this step: " << step_pair_hits
             << " particle-particle, " << step_wall_hits << " wall\n";
    }

    double final_energy = calculate_total_energy(particles);
    double final_momentum_x = calculate_total_momentum_x(particles);
    double final_momentum_y = calculate_total_momentum_y(particles);

    cout << "\n------------------- FINAL SUMMARY -------------------\n";
    cout << "Final Energy      : " << final_energy << " J\n";
    cout << "Energy Drift      : " << scientific << (final_energy - initial_energy) << fixed << " J\n";
    cout << "Final Momentum X  : " << final_momentum_x
         << " (changed by wall impulses from " << initial_momentum_x << ")\n";
    cout << "Final Momentum Y  : " << final_momentum_y
         << " (changed by wall impulses from " << initial_momentum_y << ")\n";
    cout << "Total collisions  : " << total_pair_hits
         << " particle-particle, " << total_wall_hits << " wall\n";

    return 0;
}
