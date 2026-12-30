#include "particle3d.hpp"

#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void print_usage(const char* prog) {
    std::cout << "Usage: " << prog << " [options]\n"
              << "  --count <N>        Number of particles (default: 12)\n"
              << "  --steps <S>        Number of macro time steps (default: 20)\n"
              << "  --dt <T>           Time step duration (default: 0.25)\n"
              << "  --substeps <K>     Substeps per macro step (default: 10)\n"
              << "  --box <L>          Cubic box side length (default: 10.0)\n"
              << "  --restitution <e>  Particle restitution [0..1] (default: 1.0)\n"
              << "  --wall-rest <e>    Wall restitution [0..1] (default: 1.0)\n"
              << "  --seed <N>         Fixed random seed for reproducibility\n"
              << "  --csv <path>       Export trajectory CSV\n"
              << "  --json <path>      Export trajectory JSON for visualizer\n"
              << "  --help             Show this help message\n";
}

}  // namespace

int main(int argc, char* argv[]) {
    SimConfig3D config;
    int steps = 20;
    std::string csv_path;
    std::string json_path;

    try {
        for (int i = 1; i < argc; ++i) {
            const std::string arg = argv[i];
            if (arg == "--count" && i + 1 < argc) {
                config.num_particles = std::stoi(argv[++i]);
            } else if (arg == "--steps" && i + 1 < argc) {
                steps = std::stoi(argv[++i]);
            } else if (arg == "--dt" && i + 1 < argc) {
                config.dt = std::stod(argv[++i]);
            } else if (arg == "--substeps" && i + 1 < argc) {
                config.substeps = std::stoi(argv[++i]);
            } else if (arg == "--box" && i + 1 < argc) {
                const double side = std::stod(argv[++i]);
                config.box_x = side;
                config.box_y = side;
                config.box_z = side;
            } else if (arg == "--restitution" && i + 1 < argc) {
                config.restitution = std::stod(argv[++i]);
            } else if (arg == "--wall-rest" && i + 1 < argc) {
                config.wall_restitution = std::stod(argv[++i]);
            } else if (arg == "--seed" && i + 1 < argc) {
                config.seed = static_cast<std::uint32_t>(std::stoul(argv[++i]));
                config.use_fixed_seed = true;
            } else if (arg == "--csv" && i + 1 < argc) {
                csv_path = argv[++i];
            } else if (arg == "--json" && i + 1 < argc) {
                json_path = argv[++i];
            } else if (arg == "--help") {
                print_usage(argv[0]);
                return 0;
            } else {
                std::cerr << "Unknown or incomplete option: " << arg << "\n";
                print_usage(argv[0]);
                return 1;
            }
        }

        Simulation3D sim(config);
        sim.init_random();

        const double initial_energy = calculate_total_energy_3d(sim.particles());
        const Vec3 initial_momentum = calculate_total_momentum_3d(sim.particles());

        std::cout << std::fixed << std::setprecision(4);
        std::cout << "=== 3D PARTICLE DYNAMICS SIMULATION ===\n";
        std::cout << "Particles: " << config.num_particles
                  << " | Box: " << config.box_x << " x " << config.box_y << " x " << config.box_z
                  << " | dt: " << config.dt << " (" << config.substeps << " substeps)"
                  << " | e: " << config.restitution << "\n";
        if (config.use_fixed_seed) {
            std::cout << "Seed: " << config.seed << " (fixed)\n";
        }
        std::cout << "\nInitial Particle State:\n";
        sim.print_table(std::cout);
        std::cout << "Initial Total KE   : " << initial_energy << " J\n";
        std::cout << "Initial Temperature: " << calculate_temperature_3d(sim.particles()) << " (reduced units)\n";
        std::cout << "Initial Momentum   : (" << initial_momentum.x << ", "
                  << initial_momentum.y << ", " << initial_momentum.z << ")\n\n";

        for (int t = 0; t < steps; ++t) {
            const StepStats3D stats = sim.step();
            const double drift = stats.total_energy - initial_energy;

            std::cout << "Step " << std::setw(3) << stats.step
                      << " | t=" << std::setw(6) << stats.time
                      << " | KE=" << std::setw(9) << stats.total_energy
                      << " | dE=" << std::scientific << std::setprecision(2) << drift << std::fixed << std::setprecision(4)
                      << " | P=(" << std::setw(7) << stats.total_momentum.x
                      << ", " << std::setw(7) << stats.total_momentum.y
                      << ", " << std::setw(7) << stats.total_momentum.z << ")"
                      << " | pair=" << stats.particle_collisions
                      << " wall=" << stats.wall_collisions << "\n";
        }

        const double final_energy = calculate_total_energy_3d(sim.particles());
        const Vec3 final_momentum = calculate_total_momentum_3d(sim.particles());

        std::cout << "\n=== SUMMARY ===\n";
        std::cout << "Final Total KE   : " << final_energy << " J\n";
        std::cout << "Energy Drift     : " << std::scientific << std::setprecision(3)
                  << (final_energy - initial_energy) << std::fixed << std::setprecision(4) << " J\n";
        std::cout << "Final Temperature: " << calculate_temperature_3d(sim.particles()) << " (reduced units)\n";
        std::cout << "Final Momentum   : (" << final_momentum.x << ", "
                  << final_momentum.y << ", " << final_momentum.z << ")\n";
        std::cout << "Total Collisions : " << sim.total_particle_collisions()
                  << " particle-particle, " << sim.total_wall_collisions() << " wall\n";

        if (!csv_path.empty()) {
            sim.export_csv(csv_path);
            std::cout << "Exported CSV  -> " << csv_path << "\n";
        }
        if (!json_path.empty()) {
            sim.export_json(json_path);
            std::cout << "Exported JSON -> " << json_path << "\n";
        }
    } catch (const std::exception& ex) {
        std::cerr << "Error: " << ex.what() << "\n";
        return 1;
    }

    return 0;
}
