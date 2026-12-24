# From atomic motion to a conductance crossover

## 1. Scales and boundary conditions

Take a nearest-neighbor spring constant $K$, reference mass $m_0$, and frequency unit $\omega_0=\sqrt{K/m_0}$. Let $m_j$ denote mass divided by $m_0$, $w=\omega/\omega_0$ and $\theta=k_BT/(\hbar\omega_0)$. The lattice spacing sets the unit of distance. One scalar degree of freedom per site gives one propagating channel in identical semi-infinite monatomic leads.

The Hamiltonian in reduced units is

$$
H=\sum_j \frac{p_j^2}{2m_j} + \frac12\sum_j(u_{j+1}-u_j)^2.
$$

A harmonic ansatz $u_j(t)=U_j e^{-iwt}$ gives

$$
-U_{j-1}+(2-m_jw^2)U_j-U_{j+1}=0.
$$

For a lead mass of one this implies $w=2\sin(q/2)$ on $0<q<\pi$. Each semi-infinite outgoing lead subtracts $e^{iq}$ from the adjacent diagonal of the device matrix. For a single-site device both corrections apply to the same entry. The band edges have zero or singular limiting factors, so sample open-interval midpoints. No imaginary broadening parameter is introduced.

## 2. Stable transmission evaluation

Write $D$ for the corrected tridiagonal matrix, with off-diagonal entries $-1$. Impose unit incidence from the left. The incoming source at site one is $-2i\sin q$. The outgoing right amplitude is therefore $-2i\sin q (D^{-1})_{N1}$. The identical leads have equal group velocities. With unit springs the corner cofactor equals one, so

$$
\mathcal T = 4\sin^2 q / |\det D|^2.
$$

Compute pivots $p_1=D_{11}$ and $p_j=D_{jj}-1/p_{j-1}$. Rather than multiply many large factors, sum their log magnitudes:

$$
\log\mathcal T=2\left[\log(2\sin q)-\sum_j\log|p_j|\right].
$$

The code loops over sites and vectorizes frequency. For B bins and N sites this costs O(NB) arithmetic and O(B) auxiliary storage per chain. Log transmission stays meaningful when conversion to ordinary transmission underflows. Near singular pivots may still lose precision. Flux checks, the dense reference solve and quadrature refinements are safeguards, not proofs of stability at arbitrary lengths.

For one defect with excess mass $\Delta m$, the real part of the corrected diagonal is $-\Delta m w^2$ and its imaginary part is $-2\sin q$. Hence

$$
\mathcal T_{\rm defect}=\frac{4-w^2}{4-w^2+(\Delta m)^2w^2}.
$$

This recovers perfect ballistic transmission for zero excess mass.

## 3. A transparent block and its limits

A site maps $(U_j,U_{j-1})$ to $(U_{j+1},U_j)$ via

$$
A_m=\begin{pmatrix}2-mw^2&-1\\1&0\end{pmatrix}.
$$

At $w_h=\sqrt{2/(1+\delta)}$ the heavy site has zero trace. Its determinant is one, so $A_h^2=-I$. All heavy dimers then commute with all light blocks. A balanced sample reduces, up to a global sign, to $A_l^{N/2}$. At the resonance the result depends on count and interfaces but is invariant under dimer permutation. For $\delta=0.30$ and $N=256$, transmission is about 0.93458, below one. The remaining light segment is not impedance matched to the leads.

At the light resonance the remaining heavy block has single-site trace $-4\delta/(1-\delta)$. The propagation condition that its absolute value be below two fails for $\delta>1/3$. The notebook explores this counterexample. At $\delta\ge1/2$ the light resonance itself lies at or above the lead cutoff.

A spectral line of zero width cannot by itself alter an integral. The width of the surrounding transmission window and the loss in other windows determine the total change.

## 4. Thermal weighting

For elastic transmission, the difference in lead Bose populations sets the energy current. Linearizing around equal temperatures gives

$$
g(\theta) = \frac{2\pi G}{k_B\omega_0}
=\int_0^2 \mathcal T(w)\frac{x^2e^{-x}}{(1-e^{-x})^2}\,dw,\qquad x=w/\theta .
$$

Use a negative exponential and expm1 for numerical accuracy. The high-temperature weight approaches one. At low temperature the clean channel approaches $g=\pi^2\theta/3$ by expanding the integrand in decaying exponentials. The reported ratio $R=g/g_{\rm clean}$ compares chains at the same temperature. For the band decomposition every contribution uses the same full-band clean denominator. Additivity follows immediately.

The object measured is conductance across an ideal contact pair. Converting it to bulk conductivity by multiplying by length and dividing by an arbitrary area would impose a diffusive interpretation that this model does not establish.

## 5. Sampling and numerical uncertainty

Each length has equal counts of masses 0.7 and 1.3. Shuffling without replacement imposes a global constraint. Single-site disorder is therefore not an independent Bernoulli draw. In the paired case the permutations act on blocks of length two. All samples start on a block boundary. The alternating lattice begins with a light mass. Its reversal has identical transmission by reciprocity.

Seeds 100 through 131 index the two disorder ensembles. A seed pair shares a random number initialization, not an identical atom configuration. Bootstrap whole seed pairs with replacement to preserve this coupling and temperature covariance. The 4,000 draws for the threshold use multinomial counts over the 32 pairs. Each resampled mean curve is searched for its first upward sign change over 301 equally spaced temperatures in [0.10, 0.70]. Linearly interpolate between adjacent values. Record missing crossings separately. Percentile bounds describe disorder sampling for this finite chain, conditional on the model and numerical grid. No draw lacked a crossing in the supplied run.

The seven-temperature summary and the fine crossover grid use separate bootstrap streams. Their point estimates agree at common temperatures. Their uncertainty endpoints need not coincide exactly. Bootstrap intervals are pointwise and make no simultaneous coverage claim.

The quadrature test compares ratios at 512 to 16,384 bins for N=256, seeds 100 to 103 and the alternating control. Narrow resonances can cause non-monotone convergence. This test does not quantify the uncertainty of the entire threshold distribution. To improve it, rerun all samples with twice as many bins and compare roots with identical seeds.

## 6. Literature and extensions

- [Dunlap, Wu and Phillips (1990), Physical Review Letters 65, 88](https://doi.org/10.1103/PhysRevLett.65.88). Random-dimer mechanism in a tight-binding model. Here the site parameter is frequency dependent and the scattering problem is vibrational.
- [Dhar (2001), Physical Review Letters 86, 5882](https://doi.org/10.1103/PhysRevLett.86.5882). Boundary and bath sensitivity of heat conduction in disordered harmonic chains.
- [Wang, Wang and Lü (2008), Quantum thermal transport in nanostructures](https://arxiv.org/abs/0802.2761). Background on mesoscopic heat transport.

**Research extension.** Randomize a prescribed fraction of dimer boundaries while preserving composition. Predict which of the two resonances will broaden first, test the prediction against held-out chains, and report both arithmetic and geometric means. For material-specific claims, build a force-constant model, include transverse modes and evaluate the role of inelastic scattering.
