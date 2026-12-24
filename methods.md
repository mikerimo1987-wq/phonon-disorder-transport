# Direction selection in an anisotropic insertion solid

## 1. Physical question and scope

A striped composition map is ambiguous. A material can develop a preferred direction because atom transport is easier in that direction or because an interface normal to another direction is costly. Can a controlled quench separate the two effects? We compare four idealized solids under the same periodic boundary conditions, using a shared initial field for each group of four.

The state variable is a continuous fraction of occupied intercalation sites. This is a bulk thought experiment inspired by insertion electrodes. There is no specific chemistry, particle surface, external circuit or measured parameter set. Constant mobility describes a neighborhood of intermediate filling more naturally than a dilute vacancy limit. The noise is an initial perturbation. There is no stochastic forcing after time zero.

## 2. Free energy, units and conserved dynamics

Use a reference energy density $f_0$, gradient coefficient $\kappa_0$ and mobility $M_0$. Choose length $\ell_0=\sqrt{\kappa_0/f_0}$ and time $t_0=\ell_0^2/(M_0 f_0)$ for a dimensionless occupation evolving under a chemical potential in energy-density units. Divide energy per unit out-of-plane thickness by $f_0\ell_0^2$. Parameters below are ratios to these scales. No conversion to seconds or nanometers is justified without calibration.

$$
F[c]=\int_\Omega \left[c\ln c+(1-c)\ln(1-c)+\chi c(1-c)
+\tfrac12\nabla c^\top K\nabla c\right]\,dA.
$$

Integration by parts on the torus yields

$$
\mu=\ln\frac{c}{1-c}+\chi(1-2c)-\nabla\cdot(K\nabla c),
\qquad \partial_t c=\nabla\cdot(M\nabla\mu).
$$

Both tensors are constant, diagonal and positive. Integrating the evolution over the box gives zero mass change. Multiplying by $\mu$ and integrating by parts gives

$$
\frac{dF}{dt}=-\int_\Omega \nabla\mu^\top M\nabla\mu\,dA\leq 0.
$$

The code reports $F/|\Omega|$. For a planar equilibrium interface with unit normal $n$, the one-dimensional first integral gives $(n^\top K n)(dc/ds)^2/2=\Delta f(c)$, where the common tangent is subtracted from the homogeneous free energy. Thus surface energy and intrinsic width each scale as $\sqrt{n^\top K n}$. A fourfold penalty means a twofold surface energy for that normal.

### Coexistence and stability

By symmetry the coexistence compositions are the two outer roots of $f'(c)=0$ for $\chi>2$. The middle root $1/2$ is unstable in a sufficiently large box. The spinodal boundaries solve $f''=0$, giving $c_\pm=(1\pm\sqrt{1-2/\chi})/2$. These boundaries mark a change in local stability, distinct from binodal compositions. A homogeneous state can be metastable between the two boundaries on either side. Interfacial curvature, incomplete relaxation and finite volume all complicate extraction of bulk compositions from field extrema.

## 3. Linear theory and an apparent paradox

Write $c=c_0+\epsilon e^{\sigma t+i q\cdot x}$. Set $a=2\chi-1/[c_0(1-c_0)]$, $B=q^\top Mq$, $D=q^\top Kq$. To first order,

$$
\sigma(q)=B(a-D).
$$

For $a>0$ and unit direction $n$, maximize with respect to squared wave number. The fastest mode and its rate are

$$
q_*^2=\frac{a}{2 n^\top K n},\qquad
\sigma_*=\frac{a^2}{4}\frac{n^\top M n}{n^\top K n}.
$$

At $c_0=0.5$, $\chi=2.6$, $a=1.2$. The reference x-axis peak is 0.36 at wave number $\sqrt{0.6}$. Allowed box modes are multiples of $2\pi/48$. The analytical continuous maximum need not occur on that grid.

**Why equal maximum growth need not give isotropic fields.** When $M=K=\mathrm{diag}(1,r)$, the unstable region becomes circular after the transformation $p=(q_x,\sqrt{r}q_y)$. A radial power distribution in p has a uniform polar angle $\phi$ in that coordinate system. In physical reciprocal coordinates the quadrupole moment then has the continuum value

$$
A=\frac{1}{2\pi}\int_0^{2\pi}
\frac{\cos^2\phi-\sin^2\phi/r}{\cos^2\phi+\sin^2\phi/r}\,d\phi
=\frac{\sqrt r-1}{\sqrt r+1}.
$$

To evaluate, reduce to one quadrant and substitute $u=\tan\phi$. The integrand becomes $(r-u^2)/[(r+u^2)(1+u^2)]$ and splits into two elementary rational integrals. At $r=4$ the benchmark is $1/3$. The finite disk of seeded modes, reciprocal lattice, finite ensemble and nonlinear transfer break the radial assumption. This value is a geometric benchmark, not a fitted or universal late-time prediction.

The stronger comparison uses actual discrete modes. At time 4, linear propagation gives mean A = 0.39148 in the combined case versus 0.39143 from the nonlinear solver. In the fast-transport case, by time 8 the linear prediction gives a standard deviation of 12.94, while the nonlinear result is 0.258. A fraction in [0,1] cannot have standard deviation above 0.5. This failure identifies an approximation outside its range of validity.

## 4. Algorithm and discrete checks

The collocation grid includes zero and excludes the endpoint in each direction. Transform the local chemical potential evaluated in real space and treat the gradient term implicitly. Add $S(c^{j+1}-c^j)$ to the numerical chemical potential with $S=1$. Rearrangement gives

$$
\hat c^{j+1}=\hat c^j-
\frac{\Delta t B}{1+\Delta t B(D+S)}
\left[\widehat{f'(c^j)}+D\hat c^j\right].
$$

The zero mode is unchanged. This is first order in time. For a small perturbation the discrete growth rate is $\log(1+\Delta t\,\sigma/[1+\Delta t B(D+S)])/\Delta t$. Comparing the measured rate to this expression isolates implementation error from temporal truncation. The continuous prediction is stored separately.

The logarithmic curvature diverges near both endpoints. A fixed stabilizer does not provide an unconditional positivity or energy guarantee here. The implementation rejects the trajectory on a bound violation, mass drift above $10^{-12}$ or a per-step energy increase above $10^{-12}$. Reduce the step and repeat from the same initial condition if needed. It does not clip the solution. Nonlinear products are evaluated without explicit dealiasing, so the grid-refinement results are important and should be repeated after sharper quenches.

A real FFT stores half the x frequencies. Multiply interior columns by two when accumulating power. Keep zero and the even-grid Nyquist column at weight one. The y dimension is complete. For even grids the gradient cost uses the squared wave numbers directly, including Nyquist frequencies. Each update costs $O(N^2\log N)$ time and $O(N^2)$ working storage on an N by N grid.

## 5. Diagnostics and inference

Exclude the zero mode and let $P_q=|\hat c_q|^2/N^4$ with the multiplicities above. Report

$$
A=\frac{\sum P_q(q_x^2-q_y^2)/|q|^2}{\sum P_q},
\qquad
\ell=2\pi\frac{\sum P_q}{\sum |q|P_q}.
$$

The first statistic cannot detect a diagonal preference or distinguish orthogonal mixtures from isotropy. The second responds to changes in both domain size and interface sharpness. The notebook explores a new parameter sweep, including ties where an argmax picks only one direction.

The random coefficients are independent normal draws on one half of an integer disk of radius 11. Normalize the resulting real field to mean 0.5 and population standard deviation 0.005. Pair seeds across material cases. Compute each difference within a seed before averaging. Intervals use a two-sided Student multiplier with seven degrees of freedom and the sample standard deviation of eight differences divided by $\sqrt{8}$. These are exploratory marginal intervals without a multiplicity correction. They cannot quantify model bias, finite-box bias or uncertainty in physical parameters.

Refinement uses a common continuous perturbation on nested meshes. The reported difference is the square root of the spatial mean of squared discrepancies. The time comparison holds N fixed. The space comparison holds the time step fixed. Very small errors approach the floating-point floor. Large apparent spatial orders are not evidence for a polynomial order valid for arbitrary fields.

## 6. Research extensions and falsification

- **Box-size control.** Double L and N while holding the wave-number cutoff fixed in physical units. Increase the integer noise radius accordingly. Estimate whether the combined-case A approaches the angular benchmark before saturation.
- **Identifiability.** Fit $\sigma/q^2$ against $q^2$ along each axis. Intercept and slope identify $Ma$ and $-MK$. Without an independent estimate of a, a global scaling remains ambiguous. Test this with noisy rates and held-out modes.
- **Elastic coupling.** Derive the Fourier elastic kernel from a specified stiffness tensor and eigenstrain before claiming crystallographic selection. Compare energy and orientation to the uncoupled control. Surface relaxation requires different boundary conditions.
- **Matched progress.** Interpolate the first crossing of a prescribed standard deviation. Report censored runs and compare contrasts with the fixed-time results.

## Literature

- J. W. Cahn and J. E. Hilliard (1958). [Free Energy of a Nonuniform System. I. Interfacial Free Energy](https://doi.org/10.1063/1.1744102). Gradient-energy framework.
- D. A. Cogswell and M. Z. Bazant (2012). [Coherency Strain and the Kinetics of Phase Separation in LiFePO4 Nanoparticles](https://doi.org/10.1021/nn204177u). Explains why elastic and surface effects matter beyond the present bulk approximation.
- D. Li and Z. Qiao (2017). [On Second Order Semi-implicit Fourier Spectral Methods for 2D Cahn–Hilliard Equations](https://research.polyu.edu.hk/en/publications/on-second-order-semi-implicit-fourier-spectral-methods-for-2d-cah/). Background on stabilized schemes. Their second-order guarantees are not assumed for this first-order algorithm.
