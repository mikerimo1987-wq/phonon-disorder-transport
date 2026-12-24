# Which way do lithium domains grow?

**A phase-field study of transport and interfacial anisotropy in a model insertion electrode**

If lithium can move faster along one axis, does a lithium-rich stripe grow along that same axis? In this simulated quench, faster transport along y selects mostly horizontal stripes. Raising the energetic cost of composition gradients along y instead selects vertical stripes. Changing both together gives the same maximum linear growth rate in every direction, yet the ensemble retains a directional bias. The geometry of the unstable modes helps explain why.

[Four-page report](results/Phase_Separation.pdf) · [Derivation and references](docs/methods.md) · [Notebook](Analysis.ipynb) · [Python solver](spinodal/model.py) · [Verification tests](tests/test_physics.py)

![Lithium occupancy at times 4, 12 and 36 for four choices of transport and interface coefficients](results/domains.png)

*Same starting field in each column. Blue is lithium-poor, amber lithium-rich. The fixed scale makes weak fluctuations hard to see early in the simulation. Download [Explorer.html](results/Explorer.html) and open it locally to inspect the four observables offline.*

## Scope and provenance

This is an AI-assisted computational demonstration. The initial code, documentation and experiment design were generated with OpenAI assistance. All results come from numerical simulations with dimensionless parameters. No experimental data, employer code, institutional endorsement, peer review or thesis affiliation is claimed. The project models bulk phase separation in a closed system. It does not predict the performance of a particular commercial battery.

## Experiment

The custom solver evolves a conserved field using the Cahn–Hilliard equation with a logarithmic regular-solution potential. It treats the gradient term implicitly and evaluates the nonlinear force in real space. The implementation uses NumPy arrays and SciPy's real Fourier transforms. It includes a discrete energy diagnostic, spectral moments and checks on every step.

A 96 × 96 grid covers a periodic square of side 48. The interaction parameter is 2.6. Initial occupancy is 0.5 with standard deviation 0.005. Each material starts from the same eight seeded fields, 101 through 108. Each trajectory runs for 900 steps of 0.04. The x mobility and x gradient coefficient are both one.

| Material | y mobility | y gradient coefficient | Mean orientation at t = 36 | Paired change vs. isotropic, approximate 95% interval |
|---|---:|---:|---:|---:|
| Isotropic | 1 | 1 | −0.013 | Reference |
| Fast y transport | 4 | 1 | −0.928 | −0.915 [−1.091, −0.739] |
| High y gradient cost | 1 | 4 | +0.967 | +0.980 [+0.815, +1.144] |
| Both effects | 4 | 4 | +0.409 | +0.422 [+0.222, +0.621] |

Orientation is the power-weighted average of cos(2θ), where θ is the angle of the wavevector from x. Values near +1 indicate vertical stripes and values near −1 indicate horizontal stripes. Each orientation lies between −1 and 1. A difference between two orientations can range from −2 to 2. Intervals reflect variation over seeds only.

![Time evolution of four metrics, showing mean and sample standard deviation](results/kinetics.png)

## Reproduce

Use Python 3.12 in the repository root. The reference dependency versions are pinned. A GPU is unnecessary.

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -v
python verify.py
python reproduce.py
~~~

On Windows use `py -3.12 -m venv .venv` and `.venv\Scripts\Activate.ps1` in PowerShell. Run the same remaining Python commands. The full workflow writes to a fresh `reproduced/` directory and leaves the reference files intact. It includes a 384 × 384 comparison calculation. Floating-point results can vary slightly across FFT libraries and machines.

For the optional notebook, install JupyterLab separately with `python -m pip install jupyterlab`, then run `python -m jupyterlab Analysis.ipynb`. The notebook includes paired bootstrap estimates and a new parameter sweep.

## Evidence and failure modes

- **Conservation.** The largest absolute mean drift in the 32 baseline trajectories was 1.11 × 10⁻¹⁶. No energy increase was detected. Bound violations stop integration.
- **Independent checks.** The tests include a full-complex FFT reference, a directional derivative of the energy, tensor-axis exchange and even/odd grid checks. A further 72 perturbations test the discrete dispersion law.
- **Resolution.** Halving the step changed any terminal orientation by at most 0.01674. Doubling grid resolution for seed 101 changed it by less than 10⁻⁸ across the four cases. This one-seed grid check does not bound all initial conditions.
- **Breakdown of linear theory.** In the fast-transport case, linear propagation gives an impossible occupancy standard deviation above 12 at t = 8. The nonlinear simulation gives 0.258. The [methods](docs/methods.md) explain this comparison and the geometric origin of directional bias.
- **Physical limits.** Closed periodic boundaries omit particle surfaces. Coherency strain, concentration-dependent mobility and reactions could change these trends. Estimating material constants from a single final image would be underdetermined.

![Analytical dispersion curves and weak-amplitude measurements](results/rates.png)

## Data and code map

| File | What to inspect |
|---|---|
| [study.py](study.py) | Paired ensemble, continuum limits, discrete mode experiment and refinement |
| [angular.py](angular.py) | Finite-grid linear propagation from the original random fields |
| [sensitivity.py](sensitivity.py) | Matched temporal and spatial controls at the final time |
| [settings.json](results/settings.json) | Material coefficients, seeds and runtime versions |
| [history.csv](results/history.csv) | 1,184 sampled states with running maximum mass and energy violations |
| [fields.npz](results/fields.npz) | Twelve 96 × 96 arrays indexed by case and time, e.g. transport_36 |
| [contrasts.csv](results/contrasts.csv) | Means, paired differences and Student intervals |
| [dispersion.csv](results/dispersion.csv) | Analytical, discrete and measured rates |
| [linear_response.csv](results/linear_response.csv) | Linear and nonlinear orientation and amplitude |
| [refinement.csv](results/refinement.csv) | Reference-field RMS differences and effective orders |
| [sensitivity.csv](results/sensitivity.csv) | Per-seed changes in orientation, length and composition contrast |
| [publish.py](publish.py) and [explorer.py](explorer.py) | Figure, report and offline viewer generation |

## Possible independent extensions

A useful next experiment is to repeat the orientation comparison at matched composition contrast. Specify the threshold before looking at outcomes. Record runs that never cross it. A second extension is to infer transport coefficients from noisy early-time spectra with a known thermodynamic curvature, then test the inference on held-out modes. The methods note describes the associated identifiability problem.
