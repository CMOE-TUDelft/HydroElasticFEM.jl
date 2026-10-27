# Theory

## Governing equations

HydroElasticFEM solves the linearised water-wave/structure interaction problem
in either the frequency domain (harmonic steady state) or the time domain.

### Fluid: potential flow

The fluid is governed by Laplace's equation for the velocity potential $\phi$:

```math
\nabla^2 \phi = 0 \quad \text{in } \Omega,
```

subject to the linearised free-surface condition on $\Gamma_\kappa$:

```math
\frac{\partial \phi}{\partial t} + g\,\kappa = 0, \qquad
\frac{\partial \kappa}{\partial t} = \frac{\partial \phi}{\partial z},
```

where $\kappa$ is the free-surface elevation auxiliary variable.

### Structures

**Membrane (1D in a 2D domain):**

```math
m_\rho \ddot{\eta} - T_\rho \nabla^2 \eta + \text{coupling} = 0
\quad \text{on } \Gamma_\eta.
```

**Euler–Bernoulli beam:**

```math
m_\rho \ddot{\eta} + EI_\rho \nabla^4 \eta + \text{coupling} = 0
\quad \text{on } \Gamma_\eta.
```

**Tensioned Euler–Bernoulli beam:**

`TensionedEulerBernoulliBeam` combines the two operators above — membrane
pre-tension and Euler–Bernoulli bending — in a single structure:

```math
m_\rho \ddot{\eta} + EI_\rho \nabla^4 \eta - \nabla\cdot(T_\rho \nabla \eta)
+ \text{coupling} = 0 \quad \text{on } \Gamma_\eta.
```

Setting `EIᵨ = 0` recovers the `Membrane` operator exactly; setting `Tᵨ = 0`
recovers the `EulerBernoulliBeam` operator exactly (both are verified at the
assembled-matrix level, to machine precision, in
`test/examples/TensionedEulerBernoulliBeamWeakFormTests.jl`). For a mode of
wavenumber $k$, the two contributions scale as $EI_\rho k^2$ (bending) and
$T_\rho$ (tension); the crossover wavenumber $k^\star = \sqrt{T_\rho / EI_\rho}$
separates a tension-dominated regime ($EI_\rho k^2 \ll T_\rho$, membrane-like)
from a bending-dominated regime ($EI_\rho k^2 \gg T_\rho$, beam-like).

### Resonators

Point-mass resonators are modelled as locally resonant mass–spring–damper
systems coupled to the free surface through Dirac-delta functionals.

### Rigid bodies

A rigid body has the generalized displacement $\xi$ (translations $\xi_t$
and small rotations $\alpha$ about the reference point $x_r$), so that a
body point moves by

```math
u(x) = \xi_t + \alpha \times (x - x_r).
```

On the wetted surface $\Gamma_b$, with $n$ the fluid normal (pointing into
the body), the normal displacement is $u\cdot n = \xi\cdot N$ with the
generalized normal $N = (n,\ (x - x_r)\times n)$; in 2D,
$N = (n_x,\ n_z,\ r_z n_x - r_x n_z)$, $r = x - x_r$.  The body equation
and the kinematic condition, divided by $\rho_w$, read

```math
\hat M \ddot\xi + \hat B_{ext}\dot\xi + (\hat C + \hat K_{ext})\xi
  + \int_{\Gamma_b} \partial_t\phi\, N \,\mathrm{d}\Gamma = 0, \qquad
\partial_n \phi = \dot\xi\cdot N \ \text{on } \Gamma_b,
```

with the weak coupling $\int_{\Gamma_b} \big((\zeta\cdot N)\,\partial_t\phi - w\,(\partial_t\xi\cdot N)\big)\,\mathrm{d}\Gamma$, which has the same
structure as the fluid–structure coupling of the elastic structures (with
$\eta$ replaced by $\xi\cdot N$).  $M$ is the rigid-body mass matrix about
$x_r$.  The hydrostatic matrix $C$ follows from the divergence theorem
applied to the submerged volume, closed by the waterplane, so that only
wetted-surface integrals are needed: e.g. $\int_{wp} f\,\mathrm{d}A = \int_{\Gamma_b} f\, n_z\,\mathrm{d}\Gamma$ and
$V = -\int_{\Gamma_b} (z - z_s)\, n_z\,\mathrm{d}\Gamma$ (Newman 1977).
For a body of zero draft it reduces to
$\int_{\Gamma_b} g\,(\zeta\cdot N)(\xi\cdot N)\,\mathrm{d}\Gamma$.

The unknown $\xi$ is a vector-valued constant FE field; constant matrices
are assembled as $\int_{\Gamma_b} \zeta\cdot(A\,\xi)/|\Gamma_b| \,\mathrm{d}\Gamma$.

**Connections.**  The motion of a body point $p$ is $T(p)\,\xi = (u(p), \alpha)$.  A spring/damper between bodies $a$ and $b$ adds
$(T_a\zeta_a - T_b\zeta_b)^T K\,(T_a\xi_a - T_b\xi_b)$.  A joint imposes
$H(T_a\xi_a - T_b\xi_b) = 0$, either with a Lagrange multiplier $\lambda$
(the joint reaction is $-\rho_w\lambda$) or with a penalty $\beta$.  A
rigid–elastic connection penalizes $\eta - u_z$ and, for a rigid connection,
$\nabla\eta - \nabla u_z$, at a beam point (2D) or along a plate edge (3D).

**Resonators** on a body act on the vertical displacement under them,
$u_z(x_p) = \xi\cdot U(x_p)$, exactly as on an elastic structure with $\eta$
replaced by $\xi\cdot U$.

**Coefficients.**  In the frequency domain the motion splits into the
diffraction problem (body fixed, excitation $X$) and one radiation problem
per mode (unit forced motion), which give the added mass and damping from
$F = (\omega^2 A + i\omega B)\,\xi$.  The time-domain model integrates the
coupled fluid–body system directly: it is equivalent to the Cummins (1962)
equation without computing its memory kernel, and, being a volume method,
has no irregular frequencies.

## Frequency-domain discretisation

After Fourier transformation (``\partial_t \to -i\omega``), the system
reduces to a complex-valued linear FE problem.  The bilinear form is:

```math
a(u,v) = -\omega^2 m(u,v) - i\omega c(u,v) + k(u,v).
```

For `Membrane`, `EulerBernoulliBeam`, and `TensionedEulerBernoulliBeam`, the
mass form $m$, the hydrostatic part of the stiffness form $k$, and the
right-hand-side form share one common implementation
(`AbstractHydroelasticStructure`, see [How to Add a New Structural
Entity](@ref)), and the damping form $c$ is obtained automatically as the
structure's elastic stiffness operator scaled by its Rayleigh damping
coefficient $\tau$. Each structure only supplies its own elastic stiffness
operator — pre-tension for `Membrane`, bending for `EulerBernoulliBeam`, or
their sum for `TensionedEulerBernoulliBeam`.

## Time-domain discretisation

Time integration uses the **Generalised-``\alpha``** method (second-order,
unconditionally stable for ``\rho_\infty \in [0,1]``) as implemented by
`Gridap.ODEs.GeneralizedAlpha2`.

## Stabilisation

A stabilised free-surface formulation is optionally available, controlled by
``\beta_h \in (0,1]`` in `FreeSurface` and the derived ``\alpha_h`` parameter
stored in the assembly context.

## References

- Colomes, Agarwal et al. — *HydroElasticFEM: a Gridap-based FE solver for
  wave–structure interaction* (in preparation).
- Donéa & Huerta, *Finite Element Methods for Flow Problems*, Wiley, 2003.
- Newman, *Marine Hydrodynamics*, MIT Press, 1977 (rigid-body hydrostatics, §6.16).
- Cummins, *The impulse response function and ship motions*, Schiffstechnik 9, 1962.
