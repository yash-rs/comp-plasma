# plasma-prep

Numerical methods for computational plasma physics, implemented from scratch in
C++17. The goal is to understand each method properly while building a small,
reusable and tested library, working towards kinetic plasma simulations
(Vlasov–Poisson and Vlasov–Maxwell).

The problems follow the *Computational Plasma Physics* course by
Prof. E. Sonnendrücker (TUM).

## Highlights

- **Arbitrary finite-difference stencils**, with weights computed from the
  node offsets
- **Periodic Poisson solver** that diagonalises the circulant system with FFTW,
  in O(N log N), for general stencils
- **2D Maxwell solvers** (TE mode) with leapfrog time stepping, on a collocated
  grid with centred differences and on a staggered Yee grid, including a
  discrete divergence that is preserved to round-off
- **Verification against exact solutions**, with unit tests in GoogleTest and a
  CI workflow

## Status

| Topic | Method | State |
|---|---|---|
| 1D Poisson, Dirichlet | centred FD, sparse direct solve | done |
| 1D Poisson, mixed Dirichlet/Neumann | FD with general stencils | implemented |
| 1D Poisson, periodic | FD diagonalised by FFT | solver done, driver pending |
| 1D/2D Poisson, periodic | Fourier spectral | planned |
| 2D Maxwell, TE mode | leapfrog, collocated centred FD | solver done, driver pending |
| 2D Maxwell, TE mode | Yee scheme (staggered grid), discrete div E | solver done, driver pending |
| ODE and geometric integrators | Butcher tableaux, symplectic | planned |
| Finite elements | Lagrange and B-spline | planned |

## ODE and geometric integrators

Developed in parallel with the PDE solvers.

- **General Runge–Kutta framework** driven by Butcher tableaux, explicit first
  and then implicit, so that a new method is just a new tableau (explicit
  Euler, Heun, RK4, implicit midpoint, Gauss–Legendre)
- **Symplectic methods:** symplectic Euler and Störmer–Verlet as partitioned
  Runge–Kutta methods
- **Splitting and composition:** Strang splitting, higher-order compositions
- **Plasma-specific:** Boris particle pusher

Methods will be compared on order of accuracy and on long-time behaviour
(energy drift, phase-space area, time reversibility), using the harmonic
oscillator, pendulum, Kepler problem and charged-particle motion.

## Roadmap

1. Spectral Poisson solver and electric field
2. Yee scheme: experimental CFL study and energy comparison with the
   collocated scheme
3. 2D Poisson with finite differences
4. Finite elements in 1D: Lagrange and B-spline bases, a posteriori error
   estimation, then a 2D tensor-product check
5. Advection with finite differences and finite volumes
6. Vlasov–Poisson: particle-in-cell (including Landau damping) and
   semi-Lagrangian
7. Stretch: Vlasov–Maxwell PIC and structure-preserving finite elements (FEEC)

## Layout

```
include/, lib/   headers and sources, grouped by method
  core/          shared utilities (convergence, manufactured solutions)
  fd/            finite differences: grids (collocated and staggered),
                 stencils, Poisson, Maxwell
  spectral/      Fourier spectral methods (in progress)
src/             drivers, prefixed by problem number
tests/           unit tests (GoogleTest)
scripts/         Python plotting
```

New method families get their own folder (`ode/`, `fem/`, `fv/`, `pic/`).

## Requirements

- C++17 compiler and CMake 3.16 or newer
- Eigen 3.3 or newer
- FFTW3 and pkg-config
- Python with matplotlib, for plots only

GoogleTest is downloaded by CMake at configure time.

## Build and test

```bash
cmake -S . -B build
cmake --build build -j
ctest --test-dir build
```

The default build type is `Release`.

## License

Released under the MIT License. See [LICENSE](LICENSE).