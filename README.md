# Particle Dynamics Simulation (C++)

A computational physics project modeling multi-particle motion, wall reflections, and elastic/inelastic collisions in both **2D** (circular particles in a rectangle) and **3D** (spherical particles in a cuboid), with automated conservation-law validation.

## Repository Layout

| Path | Description |
| --- | --- |
| `basic/main.cpp` | Stage 0: initial 1D particle properties, kinetic energy, and sorting |
| `2d/bounce.cpp` | Stage 1: basic 2D grid prototype |
| `2d/stage2.cpp` | Stage 2 (standalone): updated with radius-aware walls, positional correction, zero-distance handling, fixed seeding, substepping, and controlled two-particle tests |
| `include/vec2.hpp`, `include/vec3.hpp` | Lightweight 2D and 3D vector math utilities |
| `include/particle2d.hpp`, `src/particle2d.cpp` | Modular 2D particle simulation engine with CSV/JSON export |
| `include/particle3d.hpp`, `src/particle3d.cpp` | Modular 3D spherical-particle simulation engine with CSV/JSON export |
| `src/sim2d_main.cpp` | Configurable CLI runner for 2D simulations |
| `src/sim3d_main.cpp` | Configurable CLI runner for 3D simulations |
| `tests/test_physics.cpp` | Automated 2D & 3D physics validation suite (energy, momentum, bounds, overlap, restitution, determinism) |
| `visualize/index.html` | Zero-dependency HTML5 Canvas viewer for exported 2D/3D JSON trajectories |
| `CMakeLists.txt` | CMake build and CTest configuration |

## Physics Corrections Implemented

- **Radius-aware wall collisions**: Enforces `r <= x <= L - r` on every axis with elastic reflection mirroring (`pos = 2 * bound - pos; vel = -e_w * vel`).
- **Positional correction**: Separates overlapping particles along the collision normal weighted by inverse mass.
- **Zero-distance handling**: Uses a deterministic fallback normal when two particle centres coincide instead of skipping separation.
- **Substepped collision stability**: Advances with `sub_dt = dt / substeps` and runs multiple pairwise relaxation passes per substep to avoid tunneling and handle multi-body contacts.
- **Reproducibility**: Uses `std::mt19937` with optional `--seed <N>` for deterministic runs.
- **Controlled isolated validation**: Tests momentum and kinetic energy conservation directly across equal-mass, unequal-mass, oblique, stationary-target, zero-distance, inelastic, and wall-free multi-particle configurations.
- **3D extension**: Full `Vec3`, `Particle3D`, cuboid boundary reflections, spherical collision detection/resolution, 3D kinetic energy, 3D momentum `(Px, Py, Pz)`, and temperature in reduced units ($k_B = 1$).

## Build & Run

### Using CMake (recommended)

```bash
cmake -S . -B build
cmake --build build
ctest --test-dir build --output-on-failure
```

### Run Simulations

```bash
# Updated standalone Stage 2 (with built-in controlled tests)
./build/stage2 --seed 42 --steps 5

# Full modular 2D simulation with JSON/CSV export and ASCII grid
./build/sim2d --count 10 --steps 40 --dt 0.2 --substeps 10 --seed 42 --json visualize/sample2d.json --csv visualize/sample2d.csv

# Full modular 3D simulation with JSON/CSV export
./build/sim3d --count 12 --steps 40 --dt 0.2 --substeps 10 --seed 42 --json visualize/sample3d.json --csv visualize/sample3d.csv
```

### Direct `g++` Compile for Standalone Stage 2

```bash
g++ -std=c++17 -O2 -Wall -Wextra 2d/stage2.cpp -o 2d/stage2
./2d/stage2 --seed 42
```

### Visualize

Open `visualize/index.html` in a browser and select any exported JSON file (e.g., `visualize/sample2d.json` or `visualize/sample3d.json`). In 3D mode, drag on the canvas to rotate the cuboid.
