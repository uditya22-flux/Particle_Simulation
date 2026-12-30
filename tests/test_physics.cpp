#include "particle2d.hpp"
#include "particle3d.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

int g_passed = 0;
int g_failed = 0;
constexpr double kTol = 1e-9;

bool approx(double a, double b, double tol = kTol) {
    return std::fabs(a - b) <= tol;
}

void report(const std::string& name, bool ok, const std::string& detail = "") {
    if (ok) {
        ++g_passed;
        std::cout << "[PASS] " << name << "\n";
    } else {
        ++g_failed;
        std::cout << "[FAIL] " << name;
        if (!detail.empty()) {
            std::cout << " -- " << detail;
        }
        std::cout << "\n";
    }
}

void test_2d_equal_mass_head_on() {
    Particle2D a{1, 2.0, 1.0, {2.0, 2.0}, {1.0, 0.0}};
    Particle2D b{2, 2.0, 1.0, {4.0, 2.0}, {-1.0, 0.0}};
    const std::vector<Particle2D> init = {a, b};
    const double e0 = calculate_total_energy_2d(init);
    const Vec2 p0 = calculate_total_momentum_2d(init);

    const bool hit = resolve_collision_2d(a, b, 1.0, true);
    const std::vector<Particle2D> after = {a, b};
    const double e1 = calculate_total_energy_2d(after);
    const Vec2 p1 = calculate_total_momentum_2d(after);

    const bool ok = hit && approx(a.vel.x, -1.0) && approx(b.vel.x, 1.0) &&
                    approx(a.vel.y, 0.0) && approx(b.vel.y, 0.0) &&
                    approx(e0, e1) && approx(p0.x, p1.x) && approx(p0.y, p1.y);
    report("2D equal-mass head-on collision", ok);
}

void test_2d_unequal_mass_head_on() {
    Particle2D a{1, 1.0, 0.5, {2.0, 5.0}, {4.0, 0.0}};
    Particle2D b{2, 3.0, 0.5, {3.0, 5.0}, {0.0, 0.0}};
    const double e0 = calculate_total_energy_2d({a, b});
    const Vec2 p0 = calculate_total_momentum_2d({a, b});

    // Analytical 1D elastic result: va' = (m1-m2)/(m1+m2)*v1 = -2, vb' = 2*m1/(m1+m2)*v1 = +2
    const bool hit = resolve_collision_2d(a, b, 1.0, true);
    const double e1 = calculate_total_energy_2d({a, b});
    const Vec2 p1 = calculate_total_momentum_2d({a, b});

    const bool ok = hit && approx(a.vel.x, -2.0) && approx(b.vel.x, 2.0) &&
                    approx(e0, e1) && approx(p0.x, p1.x) && approx(p0.y, p1.y);
    report("2D unequal-mass head-on vs stationary target", ok);
}

void test_2d_oblique_elastic() {
    Particle2D a{1, 2.5, 1.0, {1.0, 1.0}, {3.0, 1.2}};
    Particle2D b{2, 6.0, 1.0, {2.1, 2.0}, {-1.5, 0.4}};
    const double e0 = calculate_total_energy_2d({a, b});
    const Vec2 p0 = calculate_total_momentum_2d({a, b});

    const bool hit = resolve_collision_2d(a, b, 1.0, true);
    const double e1 = calculate_total_energy_2d({a, b});
    const Vec2 p1 = calculate_total_momentum_2d({a, b});
    const double dist = (b.pos - a.pos).norm();

    const bool ok = hit && approx(e0, e1) && approx(p0.x, p1.x) && approx(p0.y, p1.y) &&
                    dist + kTol >= a.radius + b.radius;
    report("2D oblique unequal-mass elastic collision & separation", ok);
}

void test_2d_zero_distance() {
    Particle2D a{1, 2.0, 0.5, {4.0, 4.0}, {2.0, 0.5}};
    Particle2D b{2, 3.0, 0.5, {4.0, 4.0}, {-1.0, -0.5}};
    const double e0 = calculate_total_energy_2d({a, b});
    const Vec2 p0 = calculate_total_momentum_2d({a, b});

    const bool hit = resolve_collision_2d(a, b, 1.0, true);
    const double e1 = calculate_total_energy_2d({a, b});
    const Vec2 p1 = calculate_total_momentum_2d({a, b});
    const double dist = (b.pos - a.pos).norm();

    const bool ok = hit && std::isfinite(a.pos.x) && std::isfinite(b.pos.x) &&
                    approx(dist, a.radius + b.radius) &&
                    approx(e0, e1) && approx(p0.x, p1.x) && approx(p0.y, p1.y);
    report("2D zero-distance coincident centres handling", ok);
}

void test_2d_wall_radius_awareness() {
    Particle2D p{1, 2.0, 0.75, {0.2, 8.8}, {-3.0, 4.0}};
    const double e0 = p.kinetic_energy();
    const int hits = resolve_wall_collision_2d(p, 9.0, 9.0, 1.0);
    const double e1 = p.kinetic_energy();

    const bool ok = hits == 2 &&
                    p.pos.x >= p.radius - kTol && p.pos.x <= 9.0 - p.radius + kTol &&
                    p.pos.y >= p.radius - kTol && p.pos.y <= 9.0 - p.radius + kTol &&
                    p.vel.x > 0.0 && p.vel.y < 0.0 &&
                    approx(e0, e1);
    report("2D radius-aware wall reflection & energy conservation", ok);
}

void test_2d_separating_pair_ignored() {
    Particle2D a{1, 2.0, 1.0, {2.0, 2.0}, {-1.0, 0.0}};
    Particle2D b{2, 2.0, 1.0, {3.5, 2.0}, {1.0, 0.0}};
    const bool hit = resolve_collision_2d(a, b, 1.0, true);
    const double dist = (b.pos - a.pos).norm();
    const bool ok = !hit && approx(a.vel.x, -1.0) && approx(b.vel.x, 1.0) &&
                    dist + kTol >= a.radius + b.radius;
    report("2D separating pair skips impulse but resolves overlap", ok);
}

void test_2d_inelastic_restitution() {
    Particle2D a{1, 2.0, 0.5, {1.0, 1.0}, {2.0, 0.0}};
    Particle2D b{2, 2.0, 0.5, {2.0, 1.0}, {0.0, 0.0}};
    const double e0 = calculate_total_energy_2d({a, b});
    const Vec2 p0 = calculate_total_momentum_2d({a, b});

    // Perfectly inelastic (e = 0): both move at v = 1.0, KE drops by half, P conserved
    const bool hit = resolve_collision_2d(a, b, 0.0, true);
    const double e1 = calculate_total_energy_2d({a, b});
    const Vec2 p1 = calculate_total_momentum_2d({a, b});

    const bool ok = hit && approx(a.vel.x, 1.0) && approx(b.vel.x, 1.0) &&
                    approx(p0.x, p1.x) && approx(e1, 0.5 * e0);
    report("2D inelastic restitution (e=0) momentum & energy loss", ok);
}

void test_2d_bounded_simulation_conservation() {
    SimConfig2D cfg;
    cfg.num_particles = 12;
    cfg.box_width = 12.0;
    cfg.box_height = 12.0;
    cfg.dt = 0.2;
    cfg.substeps = 10;
    cfg.use_fixed_seed = true;
    cfg.seed = 12345;

    Simulation2D sim(cfg);
    sim.init_random();
    const double e0 = calculate_total_energy_2d(sim.particles());

    bool bounds_ok = true;
    bool overlap_ok = true;
    for (int s = 0; s < 100; ++s) {
        sim.step();
        const auto& ps = sim.particles();
        for (std::size_t i = 0; i < ps.size(); ++i) {
            if (ps[i].pos.x < ps[i].radius - 1e-7 || ps[i].pos.x > cfg.box_width - ps[i].radius + 1e-7 ||
                ps[i].pos.y < ps[i].radius - 1e-7 || ps[i].pos.y > cfg.box_height - ps[i].radius + 1e-7) {
                bounds_ok = false;
            }
            for (std::size_t j = i + 1; j < ps.size(); ++j) {
                const double dist = (ps[j].pos - ps[i].pos).norm();
                if (dist + 1e-6 < ps[i].radius + ps[j].radius) {
                    overlap_ok = false;
                }
            }
        }
    }

    const double e1 = calculate_total_energy_2d(sim.particles());
    const bool ok = bounds_ok && overlap_ok && approx(e0, e1, 1e-7) &&
                    sim.total_particle_collisions() > 0 && sim.total_wall_collisions() > 0;
    report("2D bounded 100-step energy, bounds & no-overlap", ok,
           "dE=" + std::to_string(e1 - e0) +
               " pair=" + std::to_string(sim.total_particle_collisions()) +
               " wall=" + std::to_string(sim.total_wall_collisions()));
}

void test_2d_reproducibility() {
    SimConfig2D cfg;
    cfg.num_particles = 8;
    cfg.use_fixed_seed = true;
    cfg.seed = 999;

    Simulation2D s1(cfg);
    Simulation2D s2(cfg);
    s1.init_random();
    s2.init_random();
    for (int i = 0; i < 20; ++i) {
        s1.step();
        s2.step();
    }

    bool ok = true;
    for (std::size_t i = 0; i < s1.particles().size(); ++i) {
        if (!approx(s1.particles()[i].pos.x, s2.particles()[i].pos.x) ||
            !approx(s1.particles()[i].pos.y, s2.particles()[i].pos.y)) {
            ok = false;
        }
    }
    report("2D deterministic fixed-seed reproducibility", ok);
}

void test_2d_isolated_multiparticle_conservation() {
    // Huge box so zero wall hits occur over the test window
    SimConfig2D cfg;
    cfg.box_width = 1000.0;
    cfg.box_height = 1000.0;
    cfg.dt = 0.05;
    cfg.substeps = 10;

    Simulation2D sim(cfg);
    sim.set_particles({
        {1, 2.0, 0.8, {500.0, 500.0}, {2.0, 0.0}},
        {2, 3.0, 0.8, {502.5, 500.1}, {-1.0, 0.2}},
        {3, 1.5, 0.8, {501.2, 502.2}, {0.3, -2.5}},
    });

    const double e0 = calculate_total_energy_2d(sim.particles());
    const Vec2 p0 = calculate_total_momentum_2d(sim.particles());

    for (int i = 0; i < 60; ++i) {
        sim.step();
    }

    const double e1 = calculate_total_energy_2d(sim.particles());
    const Vec2 p1 = calculate_total_momentum_2d(sim.particles());

    const bool ok = sim.total_wall_collisions() == 0 && sim.total_particle_collisions() > 0 &&
                    approx(e0, e1) && approx(p0.x, p1.x) && approx(p0.y, p1.y);
    report("2D isolated multi-particle energy & momentum conservation", ok);
}

void test_3d_oblique_elastic() {
    Particle3D a{1, 2.0, 1.0, {1.0, 1.0, 1.0}, {2.5, 1.0, -1.5}};
    Particle3D b{2, 5.0, 1.0, {2.0, 1.9, 1.8}, {-1.0, -0.5, 2.0}};
    const double e0 = calculate_total_energy_3d({a, b});
    const Vec3 p0 = calculate_total_momentum_3d({a, b});

    const bool hit = resolve_collision_3d(a, b, 1.0, true);
    const double e1 = calculate_total_energy_3d({a, b});
    const Vec3 p1 = calculate_total_momentum_3d({a, b});
    const double dist = (b.pos - a.pos).norm();

    const bool ok = hit && approx(e0, e1) && approx(p0.x, p1.x) && approx(p0.y, p1.y) &&
                    approx(p0.z, p1.z) && dist + kTol >= a.radius + b.radius;
    report("3D oblique unequal-mass elastic collision & separation", ok);
}

void test_3d_zero_distance() {
    Particle3D a{1, 1.5, 0.6, {3.0, 3.0, 3.0}, {2.0, -1.0, 0.5}};
    Particle3D b{2, 4.5, 0.4, {3.0, 3.0, 3.0}, {-1.0, 0.5, 1.0}};
    const double e0 = calculate_total_energy_3d({a, b});
    const Vec3 p0 = calculate_total_momentum_3d({a, b});

    const bool hit = resolve_collision_3d(a, b, 1.0, true);
    const double e1 = calculate_total_energy_3d({a, b});
    const Vec3 p1 = calculate_total_momentum_3d({a, b});
    const double dist = (b.pos - a.pos).norm();

    const bool ok = hit && approx(dist, a.radius + b.radius) &&
                    approx(e0, e1) && approx(p0.x, p1.x) && approx(p0.y, p1.y) &&
                    approx(p0.z, p1.z);
    report("3D zero-distance coincident centres handling", ok);
}

void test_3d_wall_radius_awareness() {
    Particle3D p{1, 3.0, 0.8, {0.1, 9.7, -0.2}, {-2.0, 3.0, -1.5}};
    const double e0 = p.kinetic_energy();
    const int hits = resolve_wall_collision_3d(p, 10.0, 10.0, 10.0, 1.0);
    const double e1 = p.kinetic_energy();

    const bool ok = hits == 3 &&
                    p.pos.x >= p.radius - kTol && p.pos.x <= 10.0 - p.radius + kTol &&
                    p.pos.y >= p.radius - kTol && p.pos.y <= 10.0 - p.radius + kTol &&
                    p.pos.z >= p.radius - kTol && p.pos.z <= 10.0 - p.radius + kTol &&
                    p.vel.x > 0.0 && p.vel.y < 0.0 && p.vel.z > 0.0 &&
                    approx(e0, e1);
    report("3D radius-aware cuboid wall reflection & energy conservation", ok);
}

void test_3d_bounded_simulation_conservation() {
    SimConfig3D cfg;
    cfg.num_particles = 14;
    cfg.box_x = 10.0;
    cfg.box_y = 10.0;
    cfg.box_z = 10.0;
    cfg.dt = 0.2;
    cfg.substeps = 10;
    cfg.use_fixed_seed = true;
    cfg.seed = 2026;

    Simulation3D sim(cfg);
    sim.init_random();
    const double e0 = calculate_total_energy_3d(sim.particles());

    bool bounds_ok = true;
    bool overlap_ok = true;
    for (int s = 0; s < 100; ++s) {
        sim.step();
        const auto& ps = sim.particles();
        for (std::size_t i = 0; i < ps.size(); ++i) {
            if (ps[i].pos.x < ps[i].radius - 1e-7 || ps[i].pos.x > cfg.box_x - ps[i].radius + 1e-7 ||
                ps[i].pos.y < ps[i].radius - 1e-7 || ps[i].pos.y > cfg.box_y - ps[i].radius + 1e-7 ||
                ps[i].pos.z < ps[i].radius - 1e-7 || ps[i].pos.z > cfg.box_z - ps[i].radius + 1e-7) {
                bounds_ok = false;
            }
            for (std::size_t j = i + 1; j < ps.size(); ++j) {
                const double dist = (ps[j].pos - ps[i].pos).norm();
                if (dist + 1e-6 < ps[i].radius + ps[j].radius) {
                    overlap_ok = false;
                }
            }
        }
    }

    const double e1 = calculate_total_energy_3d(sim.particles());
    const bool ok = bounds_ok && overlap_ok && approx(e0, e1, 1e-7) &&
                    sim.total_wall_collisions() > 0;
    report("3D bounded 100-step energy, bounds & no-overlap", ok,
           "dE=" + std::to_string(e1 - e0) +
               " pair=" + std::to_string(sim.total_particle_collisions()) +
               " wall=" + std::to_string(sim.total_wall_collisions()));
}

void test_3d_isolated_multiparticle_conservation() {
    SimConfig3D cfg;
    cfg.box_x = 1000.0;
    cfg.box_y = 1000.0;
    cfg.box_z = 1000.0;
    cfg.dt = 0.05;
    cfg.substeps = 10;

    Simulation3D sim(cfg);
    sim.set_particles({
        {1, 2.0, 0.8, {500.0, 500.0, 500.0}, {2.0, 0.5, 0.2}},
        {2, 4.0, 0.8, {502.5, 500.6, 500.3}, {-1.2, -0.3, -0.1}},
        {3, 1.5, 0.8, {501.2, 502.4, 501.0}, {0.1, -2.0, -0.8}},
    });

    const double e0 = calculate_total_energy_3d(sim.particles());
    const Vec3 p0 = calculate_total_momentum_3d(sim.particles());

    for (int i = 0; i < 60; ++i) {
        sim.step();
    }

    const double e1 = calculate_total_energy_3d(sim.particles());
    const Vec3 p1 = calculate_total_momentum_3d(sim.particles());

    const bool ok = sim.total_wall_collisions() == 0 && sim.total_particle_collisions() > 0 &&
                    approx(e0, e1) && approx(p0.x, p1.x) && approx(p0.y, p1.y) &&
                    approx(p0.z, p1.z);
    report("3D isolated multi-particle energy & momentum conservation", ok);
}

}  // namespace

int main() {
    std::cout << "=== PARTICLE DYNAMICS PHYSICS VALIDATION SUITE ===\n";

    test_2d_equal_mass_head_on();
    test_2d_unequal_mass_head_on();
    test_2d_oblique_elastic();
    test_2d_zero_distance();
    test_2d_wall_radius_awareness();
    test_2d_separating_pair_ignored();
    test_2d_inelastic_restitution();
    test_2d_isolated_multiparticle_conservation();
    test_2d_bounded_simulation_conservation();
    test_2d_reproducibility();

    test_3d_oblique_elastic();
    test_3d_zero_distance();
    test_3d_wall_radius_awareness();
    test_3d_isolated_multiparticle_conservation();
    test_3d_bounded_simulation_conservation();

    std::cout << "\nResult: " << g_passed << " passed, " << g_failed << " failed.\n";
    return g_failed == 0 ? 0 : 1;
}
