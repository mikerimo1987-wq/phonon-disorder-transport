# Phonon transport in disordered binary chains

**Can rearranging atoms change which chain carries more heat?** This Python study compares two arrangements with identical composition. One shuffles individual atoms. The other shuffles pairs of like atoms. A frequency-resolved scattering calculation shows where the advantage switches as temperature rises.

[Read the nine-page study](results/Phonon_Atlas.pdf) · [Explore the atlas](Atlas.ipynb) · [Inspect the solver](chain/transport.py) · [See the derivation](docs/theory.md) · [Methods and data](docs/extended_methods.md)

![Map of crossover temperatures by mass contrast and device length, with selected uncertainty bands](results/extended/atlas.png)

## Three results worth checking

1. **The effect changes sign.** With 256 sites and masses 0.7 and 1.3, pairing reduces conductance by 8.75 percentage points of the clean value at reduced temperature 0.10. It increases conductance by 4.44 points at 0.80. The [reference experiment](BASELINE.md) puts the reversal at 0.3485, with a 95% bootstrap interval of 0.3300–0.3674.
2. **The temperature window matters.** All 40 ensemble means cross within the sweep. For the longest, highest-contrast device, 443 of 1,500 resampled means have no detected crossing through 1.24. Extending the window to 100 leaves 66 unresolved. A confidence interval calculated from detected roots alone hides that distinction.
3. **A resonance only tells part of the story.** Mixing just two of 64 blocks lowers mean transmission at the heavy-pair resonance from 0.970 to 0.654. The cold thermal integral rises slightly while the warm integral falls. A narrow feature is a poor substitute for full spectral integration here.

![Resonance loss and conductance changes when pairs are disrupted](results/extended/damage.png)

## Choose an experiment

| Question | Start here | Evidence |
|---|---|---|
| Which frequencies reverse the ranking? | [Resonances notebook](Resonances.ipynb) | [Spectral decomposition](results/spectral.png) |
| How does mass contrast affect the result? | [Sweep](advanced/experiments.py) | [40 conditions](results/extended/map.csv) |
| Does a longer scan recover missed roots? | [Inference](advanced/inference.py) | [Window comparison](results/extended/window.png) |
| How rapidly do modes attenuate? | [Log transmission](chain/transport.py) | [Length fits](results/extended/slopes.csv) |
| How spread out are closed-chain vibrations? | [Mode solver](chain/disorder.py) | [Participation ratios](results/extended/modes.png) |
| Can we predict an unseen length? | [Atlas notebook](Atlas.ipynb) | Fresh 96-site simulations using seeds 900–915 |

## Run locally

Use Python 3.12 from the directory containing this file. The saved tables and figures are included so you can inspect the study before launching the full calculation.

~~~bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -v
python verify.py
python -m advanced.audit
python reproduce.py
~~~

On Windows PowerShell activate with `.\.venv\Scripts\Activate.ps1`. The last command creates `reproduced/` with both reports, plots, data and checks. It refuses to overwrite a populated output directory. Move that directory before repeating. For optional interactive work install JupyterLab with `python -m pip install jupyterlab` and launch `jupyter lab` in the same environment.

The [continuous integration workflow](.github/workflows/test.yml) runs 22 tests and both saved-data audits. Full numerical regeneration is a separate local step. See the [upload guide](docs/upload.md) for publishing the source tree.

## Scope and provenance

These are simulated, dimensionless results for harmonic one-dimensional devices with ideal leads. They cannot establish an alloy's bulk thermal conductivity or operating temperature. The study design, Python implementation, notebooks and writing were generated with AI assistance. This is a reproducible computational demonstration. It carries no claim of experimental validation, academic affiliation or publication. When building on it, document your own code changes and independent checks.
