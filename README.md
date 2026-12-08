# QuantumLab
A reproducible computational study of one-dimensional stationary and time-dependent quantum mechanics, rectangular-barrier scattering and numerical verification.

![Numerical benchmark](examples/benchmark.png)

## Run locally
Locally verified with Python 3.14.0, NumPy 2.5.5 and SciPy 1.18.1; other versions depend on package compatibility. From this folder:
```sh
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m pytest -q
python demo.py
streamlit run app.py
```

## Mathematics
In scaled units (hbar = mass = 1), H = -0.5 d²/dx² + V(x). A centered second-order finite difference on N interior points with spacing L/(N+1) produces a symmetric tridiagonal matrix with diagonal 1/dx² + V and off-diagonal -1/(2 dx²). Dirichlet endpoints impose zero wavefunction. Eigenvectors are normalized with dx-weighted inner products. The box and harmonic oscillator have analytic eigenvalues used in tests. The double well uses V=0.08(x²-4)².

For a rectangular barrier with height V and width a, transmission below the barrier is T = [1 + V² sinh²(a sqrt(2(V-E)))/(4 E(V-E))]^-1. Above the barrier replace sinh with sin and V-E with E-V. At E=V use T=[1+Va²/2]^-1. This is an analytic scattering calculation, not an eigenstate simulation.

## Benchmark
Default length 10, 800 interior points. Harmonic energies: 0.49999513, 1.49997565, 2.49993676, 3.49987945. Maximum absolute deviation from infinite-domain analytic energies: 0.00012055. The original six tests passed locally; v2 extends the suite to 13 tests. See examples/harmonic.csv for full precision. Wavefunctions in plots are shifted by their eigenenergies and scaled for display, not probability densities.

## Limitations
Finite-domain truncation and second-order discretization introduce error; increase domain and refine spacing independently to study convergence. Only one particle, one spatial dimension, time-independent real potentials and scaled units are supported; v2 propagates states in time under these potentials. Barrier transmission assumes ideal plane waves and a rectangular barrier on an infinite line. No experimental validation, many-body effects or time-dependent potentials. The Streamlit source was syntax checked; live hosting is not verified.

## Deployment
Create an empty public repository named quantumlab, then push this folder. For optional free hosting, connect the repository to Streamlit Community Cloud and select app.py; availability and account eligibility may vary. No secrets or paid services required.

## Version 2: numerical verification study
The original dashboard and six tests are retained. Seven new tests cover grid convergence, independent dense eigensolver agreement, observables, unitary evolution, stationary density, double-well splitting and harmonic packet motion.

Run `python benchmark_v2.py` to regenerate CSV, JSON and the four-panel figure in examples/. Run `python -m pytest -q` for all tests. The extended analyses are script-based; the original dashboard remains optional. See `REPORT_V2.md` for the full research rationale, equations and interpretation. Timings depend on hardware and BLAS threading; use them only as local measurements. All quantities are dimensionless. No external or experimental data are used.

![Version 2 benchmarks](examples/benchmark_v2.png)

## Verified results
All 13 tests passed on Windows (30.07 s), and the [original GitHub Actions run](https://github.com/TheABZ/quantumlab/actions/runs/46343248613) succeeded. The [Windows benchmark metrics](examples/metrics_v2.json) record convergence order 1.99935, maximum relative box energy error 0.002051%, norm drift 1.38e-14 and discrete energy drift 8.88e-15. These are numerical verification results, not experimental validation.

See [research report](REPORT_V2.md) and [publication draft](LINKEDIN_V2.md). Cloud deployment is optional.
