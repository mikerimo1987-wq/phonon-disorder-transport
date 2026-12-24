# When does atomic pairing help heat flow?

**Phonon transport through binary harmonic chains with correlated mass disorder**

Two finite chains contain exactly the same numbers of light and heavy atoms. One mixes individual sites at random. The other groups like masses in adjacent pairs before shuffling. Does pairing increase or decrease thermal conductance?

In a 256-site simulated chain, the answer reverses with temperature. Relative to the clean-chain conductance, pairing costs 8.75 percentage points at reduced temperature 0.10 and gains 4.44 points at 0.80. The estimated crossover is **0.3485** with a 95% disorder-bootstrap interval of **0.3300–0.3674**. These temperatures are dimensionless.

[Research report](results/Phonon_Transport.pdf) · [Mathematical derivation](docs/theory.md) · [Python implementation](chain/transport.py) · [Interactive notebook](Resonances.ipynb) · [Tests](tests/test_transport.py)

![Conductance vs temperature and the estimated crossover for a 256-site device](results/crossover.png)

## Why the sign changes

At low temperature, transport predominantly samples low-frequency vibrations. In this simulation, pairing suppresses much of that transmission. At higher temperature, modes in two additional frequency windows carry more heat. The transmission gained in those windows outweighs the low-frequency penalty.

![Mean spectra with the heavy-pair resonance marked, and three frequency contributions to the net conductance difference](results/spectral.png)

A particularly useful diagnostic is the exact heavy-pair resonance. There the two-site transfer matrix is minus the identity. Rearranging the blocks leaves transmission invariant. At 256 sites this gives approximately 0.935 for every dimer realization, even though individual spectra differ. The peak alone cannot explain a broadband thermal integral. The code separately accounts for all three spectral windows.

## Reference experiment

| Quantity | Choice |
|---|---|
| Device | Scalar harmonic chain between identical, semi-infinite monatomic leads |
| Mass ratios | 0.7 and 1.3 in equal numbers |
| Controls | Clean reference and periodic alternating chain |
| Lengths | 16, 32, 64, 128 and 256 sites |
| Disorder | 32 seeded shuffles per length for each random arrangement |
| Integration | 4,096 midpoint frequencies in the open lead band |
| Temperature | Seven baseline values and 301 values for the 256-site crossover |
| Statistics | 4,000 bootstrap draws, resampling whole realizations |

## Reproduce from a clean checkout

Use Python 3.12. The solver needs NumPy. Matplotlib generates the figures and report. All calculations run on a CPU.

~~~bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -v
python verify.py
python reproduce.py
~~~

On Windows PowerShell use `py -3.12 -m venv .venv` and `.venv\Scripts\Activate.ps1` for the first two commands. The full run writes to a fresh `reproduced/` directory. Move existing reproduced results aside before repeating. For the optional notebook install JupyterLab separately and open `Resonances.ipynb` from the repository root.

### Run a custom calculation

~~~python
import numpy as np
from chain.transport import masses, midpoint, log_transmission, conductance

w = midpoint(4096)
m = masses(n=128, delta=0.22, order="dimer", seed=11)
tau = np.exp(log_transmission(m, w))
theta = 0.32
ratio = conductance(tau, theta) / conductance(np.ones_like(tau), theta)
print(f"Fraction of clean conductance: {ratio:.5f}")
~~~

The report text and numerical regression checks describe the fixed reference experiment. For a new material contrast, use the notebook or a separate script and update the analysis before interpreting a new threshold.

## Verification

The 12 tests include analytical clean and single-defect limits, flux conservation against a dense outgoing-wave solution, reversal symmetry, resonance invariance, quantum and classical limits and stability in strongly attenuating chains. The output audit checks the spectral mean, band decomposition, crossover, resolution and sample counts.

![Length dependence and convergence of frequency quadrature](results/resolution.png)

The reference grid differs from the 16,384-bin comparison by less than 0.00068 in normalized conductance across the validation subset. This check covers four disorder seeds and the ordered control at three temperatures. It does not establish convergence for every realization.

## Repository guide

| Path | Purpose |
|---|---|
| [study.py](study.py) | Generate mass ensembles, spectra, conductance ratios and resolution checks |
| [crossover.py](crossover.py) | Resolve the crossover, bootstrap its location and separate frequency bands |
| [figures.py](figures.py) | Rebuild the report and plots |
| [verify.py](verify.py) | Audit the saved outputs |
| [samples.csv](results/samples.csv) | 2,275 baseline observations, including deterministic controls |
| [summary.csv](results/summary.csv) and [contrasts.csv](results/contrasts.csv) | Means, paired differences and percentile intervals |
| [spectra.npz](results/spectra.npz) | Frequency array omega, arithmetic spectra such as dimer_256 and geometric spectra with suffix _typical |
| [resonance.csv](results/resonance.csv) | Exact heavy-resonance evaluations by realization |
| [bands.csv](results/bands.csv) and [threshold.csv](results/threshold.csv) | Dense temperature sweep, signed contributions and root statistics |
| [quadrature.csv](results/quadrature.csv) and [config.json](results/config.json) | Integration sensitivity and reproducibility settings |

## Limits and provenance

This project was generated with AI assistance, including the initial Python implementation, documentation and experimental design. All measurements shown are simulated. It is a computational demonstration without a publication or university affiliation claim. The model omits anharmonicity, transverse modes and chemical force-constant variation. It predicts two-terminal conductance for ideal leads. It cannot establish a bulk conductivity in W/(m K) or assign a transition temperature in kelvin for an actual alloy.

The [expanded study](README.md) implements the controlled broken-pair experiment and adds a length and contrast sweep.
