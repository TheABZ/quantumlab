# QuantumLab v2 — Numerical verification of stationary and time-dependent quantum mechanics

## Abstract
This computational study extends a one-dimensional finite-difference eigensolver with grid-refinement analysis, a dense matrix cross-check, double-well energy splitting, discrete observables and Crank–Nicolson time evolution. Analytical reference solutions establish numerical accuracy without requiring experimental data. The box convergence slope is 1.9993, consistent with second-order discretization. A displaced harmonic ground-state packet reproduces the analytical mean position with maximum absolute error 0.00331 over six scaled time units. Thirteen automated tests passed in both the development and local Windows environments; the original GitHub CI run also succeeded. The study is a reproducible numerical benchmark, not a claim of new physical discovery.

## 1. Research questions
1. Does the energy discretization error scale quadratically with grid spacing?
2. How does the lowest double-well energy splitting vary with separation at fixed quartic coefficient?
3. Does the propagator conserve norm and energy, and reproduce a known analytical trajectory?

## 2. Methods
Use dimensionless units with hbar = m = oscillator frequency = 1. The stationary Hamiltonian is H = -0.5 d²/dx² + V(x). On N interior points, dx = L/(N+1); Dirichlet endpoints enforce zero wavefunction. The central difference yields diagonal 1/dx² + V and off-diagonal -1/(2 dx²). Eigenvectors are normalized using dx times the sum of squared amplitudes. A dense symmetric solver independently evaluates the same matrix; this cross-check does not remove discretization error.

For a box of length 10, exact levels are E_n = n² pi²/(2 L²), n = 1,2,... . Refine N from 50 to 800 and fit log(maximum absolute error across four energies) against log(dx). For a harmonic oscillator, E_n = n+1/2 with n = 0,1,... . The original user-run dashboard displayed the first four energies for both models, with six original tests passed on Windows.

For the double well, V(x) = 0.08 (x²-d²)²; d denotes half-separation, not grid spacing. L=14, N=800. The lowest even/odd eigenpair splitting is E1-E0. Increasing d also increases barrier height and changes local curvature, so this is not a pure separation-only experiment. The original model already included this potential; v2 adds the systematic sweep.

For dynamics, i dψ/dt = Hψ. Crank–Nicolson uses (I+i dt H/2)ψ_next = (I-i dt H/2)ψ_current, solved with a tridiagonal banded linear solve. For Hermitian H the update is unitary in exact arithmetic. Use L=16, N=600, dt=0.005 and t=0..6. Initial ψ is proportional to exp[-(x-2)²/2], normalized numerically. Exact infinite-domain mean position is 2 cos(t). Probability density is |ψ|². Position and momentum means use dx-weighted inner products, momentum uses centered first differences; squared momentum uses the negative discrete Laplacian. The reported uncertainty product is a discretized estimate, not a strict continuum bound.

## 3. Results
| Metric | Value |
|---|---:|
| Box convergence slope | 1.99935 |
| Maximum box absolute energy error, N=800 | 1.61942e-5 |
| Maximum box relative energy error, N=800 | 0.002051% |
| Double-well gap, d=2 | 0.0903347 |
| Double-well gap, d=2.5 | 0.00333582 |
| Largest norm drift | 1.37668e-14 |
| Largest discrete energy drift | 8.88178e-15 |
| Maximum mean position error | 0.00330655 |
| Ground-state uncertainty product | 0.49997785 |

The convergence slope confirms expected finite-difference behavior for the chosen box problem. Reduced splitting is consistent with weaker coupling between localized well states as the barrier changes. Near conservation does not prove trajectory accuracy; the analytical trajectory supplies a separate check. Ground-state uncertainty is close to 0.5, with the small undershoot arising from discretization. Dense and tridiagonal eigenvalues agreed to displayed machine precision for N=100; timings in examples/timings.csv are illustrative and hardware dependent.

![Four numerical benchmarks](examples/benchmark_v2.png)

## 4. Limitations and future work
Finite domains, mesh spacing and time step affect accuracy. No spatial/time convergence sweep for dynamics is claimed. The model assumes one particle, one dimension, static real potentials and no environmental coupling. No experimental comparison, many-body physics or quantitative real-material prediction is included. The original analytical rectangular-barrier scattering calculator remains distinct from the finite-domain propagation study. A future study could add time-step refinement, independent domain refinement and wave-packet scattering against analytical transmission.

## 5. Reproduction
Run `python -m pytest -q` and `python benchmark_v2.py` after installing requirements. Generated CSVs, JSON and figure are in examples/. Development run: Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0; thirteen tests passed. Windows reproduction: Python 3.14.0, NumPy 2.5.5, SciPy 1.18.1; all 13 tests passed in 30.07 seconds. The results table uses the committed Windows benchmark (examples/metrics_v2.json). The [original GitHub Actions run](https://github.com/TheABZ/quantumlab/actions/runs/46343248613) succeeded. No cloud deployment is necessary.

## References for further study
- D. J. Griffiths and D. F. Schroeter, Introduction to Quantum Mechanics, 3rd ed., Cambridge University Press, 2018.
- J. Crank and P. Nicolson, A practical method for numerical evaluation of solutions of partial differential equations of the heat-conduction type, Proceedings of the Cambridge Philosophical Society 43 (1947), 50–67.

- R. J. LeVeque, *Finite Difference Methods for Ordinary and Partial Differential Equations*, SIAM, 2007. https://doi.org/10.1137/1.9780898717839
