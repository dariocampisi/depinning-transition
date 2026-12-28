# From an elastic line to a numerical update

Numbers in brackets point to the [reading guide](references.md). The nondimensionalization, interpolation rules and stability bounds below are derived for this project.

## 1. Why a line?

A thin domain wall in a two-dimensional medium can be described by a profile translated by a single height $h(x,t)$ [3]. Projecting dissipative bulk dynamics onto that displacement motivates overdamped motion. A line with tension $c$ costs energy proportional to its length. Expanding $c\sqrt{1+h_x^2}$ gives a constant plus $c h_x^2/2$ at small slopes. We take this harmonic law as the model, even when rough configurations would make the geometric approximation questionable.

## 2. Energy and forces

A discrete chain with spacing $a$, site potentials $V_i$ per unit length, periodic indices and uniform force density $F$ has energy

$$
H_a=a\sum_i\left[\frac{c}{2a^2}(h_{i+1}-h_i)^2+V_i(h_i)-Fh_i\right].
$$

This is one microscopic line model. It does not uniquely specify the underlying material. With drag $a\eta$ per site, gradient flow gives

$$
\eta\dot h_i=-a^{-1}\partial_{h_i}H_a
=\frac{c}{a^2}(h_{i+1}-2h_i+h_{i-1})+F+f_i(h_i),\qquad f_i=-V_i'.
$$

The continuum elastic term is $c\partial_x^2h$. At fixed drive and zero temperature, $dH_a/dt=-a\eta\sum_i\dot h_i^2$. The elastic forces sum to zero. These give separate checks on signs and periodic indexing.

## 3. Assumptions

A single-valued line excludes overhangs and bubbles. Elasticity is short-range, harmonic and homogeneous. Friction is local, inertia absent. Use a constant drive, a flat initial state and zero temperature first [1,2]. The same frozen medium is sampled at every step. A flat start does not imply positive initial force at every site. Allow negative heights and backward steps. Never clip velocities.

## 4. Defining quenched disorder

For independent columns choose zero mean and

$$
\mathbb E[f_i(u)f_j(v)]=\delta_{ij}\Delta(u-v).
$$

The force decorrelates over a short height range. A continuum convention with $\delta(x-x')$ instead gives a factor $1/a$ in the covariance of cell averages. Here $a$ is a fixed microscopic spacing. Increasing the number of sites increases the physical size. Changing $a$ at fixed length would require a separate study of disorder normalization.

## 5. Two distinct landscapes

* **Random field (RF)**. Draw independent force knots, then interpolate linearly. The integrated force covariance is positive. Potential increments have variance growing linearly at large separation.
* **Random bond (RB)**. Draw independent potential knots and interpolate with $s(p)=3p^2-2p^3$ for fractional cell position $p$. Evaluate the negative derivative analytically. Potential increment variance saturates. For stationary short-range potential covariance $R$, the force covariance is $-R''$ and integrates to zero [2,4].

An independent uniform phase per column removes alignment of knots with the flat initial line. For unit knot spacing, linear force interpolation multiplies knot variance by $\int_0^1[(1-p)^2+p^2]dp=2/3$. For RB the factor is $2\int_0^1[6p(1-p)]^2dp=12/5$. Use knot variances $3/2$ and $5/12$ for unit force variance before multiplying by strength. Both kernels are project choices. Changing RF to RB also changes the correlation shape. To isolate the effect of the input distribution, keep the same kernel and compare uniform and Gaussian knots at fixed variance.

## 6. Units and independent controls

Use $x=aX$, $h=bU$ where $b$ is the knot spacing, and $t=(\eta a^2/c)\tau$. The force scale is $F_0=cb/a^2$. In these units,

$$
\frac{dU_i}{d\tau}=U_{i+1}-2U_i+U_{i-1}+g+D\phi_i(U_i),
\qquad g=F/F_0,\quad D=\sigma_f/F_0.
$$

Here $\sigma_f$ is the RMS force and $\phi$ has unit variance. At fixed kernel and knot law the controls are drive, disorder strength and number of sites, plus any finite landscape boundaries. A sweep of physical stiffness changes both dimensionless forces and the time unit. Compare physical thresholds after converting back. Avoid counting equivalent unit changes as new physics.

## 7. Discretization and checks

Use a synchronous Euler step in dimensionless units. With zero disorder a Fourier mode of wavenumber $q$ decays at rate $4\sin^2(q/2)$ and has one-step multiplier $1-4\delta\tau\sin^2(q/2)$. The clean stability boundary is $1/2$. Disorder adds local slopes. For maximum absolute pinning-force slope $K$ including strength, a conservative condition for an order-preserving update is $\delta\tau(2+K)\leq1$ because every partial derivative of the update is then nonnegative. It also satisfies the gradient descent energy bound $\delta\tau<2/(4+K)$ for $K>0$. This is a sufficient bound for this scheme, not an accuracy estimate. Halve the step at fixed physical times.

Use explicit bounds on the displacement table. Stop if it is exhausted. Negative indices must not wrap and a missing row must never be resampled based on time. For larger runs generate deterministic blocks keyed by column and signed height block with consistent endpoint knots. For a vertically periodic study use a separately declared period and analyze its effects [6].
