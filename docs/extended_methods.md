# Experimental protocol and data dictionary

The [scattering derivation](theory.md) defines the unit system, contact conditions and transport solver. The [baseline](../BASELINE.md) describes the original ensemble. All new tables live in [results/extended](../results/extended). Frequencies, temperatures, masses and conductance ratios are dimensionless.

## 1. Estimating a reversal

Use masses $1-\delta$ and $1+\delta$ in equal numbers. For a fixed length and seed, generate one sample of each ordering. Reuse those samples across the temperature sweep. At the open-band midpoint frequencies $w_j$, let $x_j=w_j/\theta$ and $a_j=x_j^2 e^{-x_j}/(1-e^{-x_j})^2$. The paired response is

$$
D_s(\theta)=\frac{\sum_j a_j(\theta)[\mathcal T_{s,\mathrm{pair}}(w_j)-\mathcal T_{s,\mathrm{random}}(w_j)]}{\sum_j a_j(\theta)}.
$$

The denominator is the clean response on the same grid. Equal quadrature widths cancel. Positive values favor pairs. A common seed defines a computational pairing of two different permutations. It does not imply a one-to-one physical correspondence between sites.

The map combines eight contrasts and five lengths with 24 seed pairs per condition (400–423), giving 1,920 devices. Each spectrum uses 2,048 frequencies. Weights for 241 temperatures from 0.04 through 1.24 are calculated once. Matrix multiplication reuses the spectra. For $N$ sites, $F$ frequencies and $K$ temperatures, each spectrum costs $O(NF)$ operations and reweighting costs $O(KF)$. The recurrence needs only a few frequency vectors. The shared weight matrix occupies $O(KF)$ storage.

Average the responses first. Find the earliest adjacent values with $D_i<0$ and $D_{i+1}\geq0$. Return

$$
\theta_* = \theta_i-D_i\frac{\theta_{i+1}-\theta_i}{D_{i+1}-D_i}.
$$

This estimates the root of an ensemble mean. Averaging individual roots would answer a different question and discard samples without a root. The detector can miss tangencies and two crossings within one step.

| File | Interpretation |
|---|---|
| map.csv | One row per condition. root is the first upward crossing. upcrossings counts all sampled upward changes. found and draws provide the denominator for interpreting lower and upper. |
| thermal_curves.csv | 9,640 rows. difference is the mean of paired responses. sem uses the sample standard deviation divided by the square root of 24. |
| paired_curves.npz | values has axes delta, n, seeds, theta with shape (8, 5, 24, 241). Each axis has a matching key. |

## 2. Uncertainty and finite windows

For each draw, sample 24 seed indices with replacement using multinomial counts (seed 872). Keep the entire temperature curve together. The same 1,500 count vectors serve all conditions, preserving cross-condition dependence. The 2.5th and 97.5th percentiles are conditional on a detected crossing. They are pointwise summaries. They do not give simultaneous coverage of the map.

At contrast 0.44 and length 256, append 219 geometrically spaced temperatures through 100. As temperature increases, each thermal weight approaches one. Thus the limiting difference equals the ordinary frequency mean of the transmission difference. Compute that quantity directly for each seed and apply the same bootstrap counts.

| Frequency bins | Missing through 1.24 | Missing through 100 | Nonpositive limiting difference |
|---|---:|---:|---:|
| 2,048 | 443 | 66 | 66 |
| 8,192 | 452 | 68 | 68 |

At both resolutions every remaining unresolved draw has a nonpositive limit. This endpoint alone cannot rule out a temporary positive excursion. Only the largest contrast and length received this extended diagnostic. See edge.csv for counts and edge_curves.csv for pointwise bootstrap bands on the mean.

The root_grid.csv sensitivity experiment varies frequency resolution from 2,048 to 16,384 and temperature spacing from 0.002 to 0.020, holding the 32 baseline pairs fixed. Grid changes probe deterministic sensitivity. Comparing against seeds 400–423 also changes sample size and is only a replication check.

## 3. Breaking pairs at fixed composition

Start with 64 blocks at contrast 0.30. Randomly rank light and heavy blocks separately. For every two blocks selected, flip one randomly chosen site in a light block and one in a heavy block. The number of atoms of each mass stays constant. The same block ranks and site choices are reused as the damage level increases.

For each of 48 seeds (600–647), evaluate 0, 2, 4, 8, 16, 32, 48 and 64 mixed blocks. defects.csv records the mixed fraction, heavy resonance transmission at $\sqrt{2/1.3}$, integrated responses at 0.10, 0.40 and 0.80, and nearest-neighbor mass correlation averaged over 127 bonds after centering at one and dividing by $\delta^2$. The resonance is evaluated directly, even when it falls between integration nodes.

Subtract the intact response within each seed. defect_changes.csv gives the raw mean and paired mean change with percentile bounds from 4,000 whole-seed draws (seed 8872). At maximum disruption every block contains unlike neighbors. This endpoint imposes local anticorrelation, so using it as the fully random control would bias the comparison.

## 4. Length scaling and closed modes

For both orders, attenuation.csv contains 3,456 log transmissions at nine frequencies, six lengths doubling from 32 to 1,024 and seeds 700–731. Retaining log transmission avoids loss of very small values. Fit each seed separately with an intercept

$$
-\tfrac12\log \mathcal T_s(N,w)=b_s(w)+\gamma_s(w)N+\epsilon_s.
$$

slopes.csv reports mean coefficients for the full length range and the subset starting at 128. Resample the 32 seed slopes 3,000 times (seed 913). A positive slope is consistent with exponential decay over the measured range. Near a transparent resonance, contact oscillations can yield small negative fitted slopes. Interpreting their reciprocal as a localization length would be misleading.

For a separate closed system attach both end sites to fixed walls with unit springs. Diagonalize the symmetric tridiagonal mass-weighted matrix with diagonal $2/m_i$ and off-diagonal $-1/\sqrt{m_i m_{i+1}}$. The eigenvalues are squared angular frequencies. For a normalized eigenvector $v$ compute

$$
P=\frac{1}{N\sum_i |v_i|^4}.
$$

A single occupied site gives $1/N$ and uniform magnitude gives one. modes.csv has 4,352 rows for 34 chains of length 128. The clean and alternating controls each occur once. The disordered groups each contain 16 devices (700–715). eigenvectors.npz stores one mass vector and one column-wise eigenbasis per order, with suffixes _mass and _vectors. Modes of the same device are dependent. A comparison of medians is descriptive. Frequencies above two cannot enter the propagating lead channel.

## 5. Out-of-grid prediction

The [Atlas notebook](../Atlas.ipynb) linearly interpolates the roots at 64 and 128 sites for contrast 0.30. The resulting prediction at 96 sites is 0.24102. A fresh set of 16 pairs gives 0.25681 at 1,024 bins and 0.25682 at 4,096. Frequency refinement moves the estimate much less than the prediction error. Sampling variability remains a competing explanation. An independent follow-up could bootstrap the difference itself and test several lengths with a prespecified interpolation rule.

## 6. Reproduction order

Run reproduce.py from the root. It runs tests, baseline simulations, crossover inference, verification and baseline rendering. The advanced stages then run in order through experiments, inference, audit, charts and report. To redraw only the expanded figures and report from bundled data, run the following commands from the repository root.

~~~bash
python -m advanced.audit
python -m advanced.charts
python -m advanced.report
~~~

These last commands use results by default and replace its generated graphics. Pass the same alternative data directory to each module to render a separate run. Small numerical differences across numerical libraries or hardware may change low-order digits and threshold counts. Compare physical invariants before treating a byte difference as a regression.
