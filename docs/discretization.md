# DGSEM discretization

Theseus uses a nodal discontinuous Galerkin spectral element method (DGSEM) on
tensor-product elements; see [Hesthaven and Warburton](https://doi.org/10.1007/978-0-387-72067-8). Within each element, the solution is represented
at tensor-product Gauss-Lobatto nodes using nodal Lagrange polynomials. The same
nodes define the quadrature rule, giving a diagonal mass matrix. Tensor-product
differentiation matrices and the summation-by-parts property provide the volume
derivatives and their connection to numerical surface fluxes.

For the conservation law

$$
\frac{\partial U}{\partial t}+\nabla \cdot F(U)=0,
$$

the semidiscrete residual combines element-volume derivatives with numerical
fluxes on interior and boundary faces. The inviscid operator by default uses
entropy-stable Chandrashekar two-point numerical fluxes.  Optional subcell
finite-volume blending adds a shock-robust residual without changing the
form (or physical meaning) of the conservative state $U$.

Explicit $s$-stage Runge-Kutta methods advance the resulting method-of-lines
system in time.

## Entropy-stable BR1 viscous discretization

The compressible Navier-Stokes operator uses an entropy-stable form of the BR1
method described by [Gassner et al.](https://arxiv.org/abs/1704.03646). Directly differentiating conservative variables and then converting
their gradients can lose the entropy structure needed by the viscous
discretization. Theseus instead constructs the entropy state first and applies
the DG gradient operator to that state.

For a calorically perfect gas, define

$$
s = \log p-\gamma\log\rho,
\qquad
\beta=\frac{\rho}{p}.
$$

For the conservative state $U=(\rho,\rho\vec{v},\rho E)$, the entropy state is

$$
S(U)=
\begin{bmatrix}
\displaystyle \frac{\gamma-s}{\gamma-1}
-\frac{\beta}{2}|\vec{v}|^2, \\
\beta \vec{v}, \\
-\beta
\end{bmatrix}.
$$

## Coupled primary and auxiliary equations

BR1 introduces an auxiliary gradient variable, here $G_S=\nabla S(U)$.
The viscous flux is evaluated from $U$ and the primitive gradients obtained from
$G_S$. The coupled equations are

$$
G_S-\nabla S(U)=0,
$$

$$
\frac{\partial U}{\partial t}
+\nabla\cdot\left(F^I(U)-F^V(U,G_S)\right)=\mathcal{S}.
$$

Here $\mathcal{S}$ is physical forcing, while $S(U)$ is the entropy state.
The auxiliary equation is evaluated from the solution at each time-integration
stage; $G_S$ is not a separately advanced solution.

## Element approximation and weak form

Let $K$ be an element with outward unit normal $\mathbf{n}$. The conservative
state is approximated by tensor-product polynomials of degree $p$ in each
reference coordinate. Values on neighboring elements are independent.
With nodal basis functions $\ell_i$,

$$
U_h|_K=\sum_i U_i(t)\ell_i.
$$

The entropy state is evaluated at the same nodes and interpolated in this space:

$$
S_h|_K=\sum_i S(U_i)\ell_i.
$$

We denote the element-volume inner product and its boundary counterpart as $(a,b)_K$,
and $\langle a,b \rangle_{\partial K}$, repsectively. Vector and tensor products include the
appropriate component contractions. For test functions $\phi$ and $\psi$, integration
by parts gives the primary equation:

$$
\left(\phi,\frac{\partial U_h}{\partial t}\right)_K
=\left(\nabla\phi,F_h\right)_K
-\left\langle\phi,\widehat f_h\right\rangle_{\partial K}
+\left(\phi,\mathcal{S}_h\right)_K,
$$

where $F_h=F^I(U_h)-F^V(U_h,G_{S,h})$. The numerical normal flux is
$\widehat f_h=\widehat f^I_h-\widehat f^V_h$.
For each physical coordinate direction $j$, the auxiliary equation is

$$
\left(\psi,G_{S,j}\right)_K
=-\left(\partial_{x_j}\psi,S_h\right)_K
+\left\langle\psi,\widehat S\,n_j\right\rangle_{\partial K}.
$$

The face quantities $\widehat f_h$ and $\widehat S$ couple neighboring elements.
They also provide the boundary data at physical domain faces.

## Numerical fluxes

At an interior face, superscripts $-$ and $+$ denote the traces from the local
and neighboring elements, respectively. The normal $\mathbf n$ points outward
from the local element. Define the arithmetic average by

$$
\lbrace a\rbrace=\frac{a^-+a^+}{2}.
$$

### Inviscid flux

The selected numerical flux takes both conservative states and the face normal:
$\widehat f^I=\widehat f^I(U_h^-,U_h^+;\mathbf n)$.
Consistency and conservation require

$$
\widehat f^I(U,U;\mathbf n)=F^I(U)\cdot\mathbf n,
$$

$$
\widehat f^I(U^-,U^+;\mathbf n)
=-\widehat f^I(U^+,U^-;-\mathbf n).
$$

Theseus supplies several flux choices through the physics factory; see
[numerical fluxes](numflux.md). The inviscid volume discretization uses the
selected two-point volume flux, as described below.

### Entropy-gradient trace

BR1 uses the centered entropy trace,

$$
\widehat S=\lbrace S_h\rbrace.
$$

Equivalently, the element gradient contains a volume derivative plus a lifted
face correction:

$$
G_{S,j}=\partial_{x_j}S_h
+\mathcal L_K\left[(\widehat S-S_h^-)n_j\right],
$$

where the lifting operator is defined by
$(\psi,\mathcal L_K b)_K=\langle\psi,b\rangle_{\partial K}$.
Thus the interior-face correction uses half the difference between the two
entropy traces. This is the quantity assembled by the interior gradient kernel.

### Viscous flux

Each element evaluates its viscous flux using its state and recovered primitive
gradients. The common face flux is the average of those two viscous fluxes:

$$
\widehat f^V
=\frac{1}{2}\left(F^V(U_h^-,G_S^-)+F^V(U_h^+,G_S^+)\right)\cdot\mathbf n.
$$

The same normal flux enters adjacent residuals with opposite orientation.

## GLL quadrature and flux differencing

The element inner products are evaluated with tensor-product Gauss-Lobatto
quadrature. In one reference coordinate, let $\omega_i$ be the quadrature weights
and $D_{ij}=\ell_j'(\xi_i)$ the nodal differentiation matrix. Collocation gives
a diagonal mass matrix $M=\operatorname{diag}(\omega_i)$ and the
summation-by-parts identity

$$
MD+D^T M=B,
$$

where $B$ extracts the right endpoint value minus the left endpoint value.
This is the discrete integration-by-parts relation joining volume derivatives
to the face terms.

For nonlinear inviscid fluxes, Theseus uses a two-point flux-differencing volume
operator. In one reference direction its basic form is

$$
\left(\mathcal D^I U\right)_i
=2\sum_j D_{ij}F^{I,\#}(U_i,U_j).
$$

The two-point flux is symmetric in its state arguments and reduces to the
physical flux when the arguments coincide. On mapped elements, its evaluation
also includes the metric terms. Numerical face fluxes supply the element-surface
contributions. The resulting volume/surface operator is the DGSEM realization
of the conservation law, with the SBP identity providing the discrete connection
between the two contributions.

For the entropy-gradient equation, the strong-form volume derivative and lifted
centered trace above are evaluated using these same nodal and face operators.
See [Fisher and Carpenter](https://ntrs.nasa.gov/citations/20130011028) for the
flux-differencing/SBP construction.

## Domain boundaries

At a physical boundary, the boundary handler supplies the entropy trace for the
auxiliary equation and the normal fluxes for the primary equation. These are
separate parts of the boundary treatment: an inviscid exterior state alone
does not specify the complete viscous boundary condition.

For a prescribed state $U_{bc}$, the gradient boundary correction uses
$S(U_{bc})-S(U_h^-)$, corresponding to $\widehat S=S(U_{bc})$.
Wall handlers supply the velocity and thermal conditions appropriate to the wall:
no-slip specifies wall velocity, adiabatic specifies zero normal heat flux, and
isothermal specifies wall temperature. Those conditions enter the entropy trace
and viscous flux calculation as appropriate to each operator.

Boundary traces and fluxes are implemented in
[`bc_kernels.hpp`](../include/bc_kernels.hpp). See
[boundary conditions](boundaryconditions.md) for the boundary interfaces.

## Evaluation in Theseus

At each Runge-Kutta stage, the viscous-gradient path is:

1. Evaluate $S(U)$ pointwise at every volume degree of freedom.
2. Apply the BR1 DG gradient operator to obtain a discrete approximation
   $G_S\approx\nabla S$. Interior faces use the centered BR1 trace, while
   boundary traces are supplied by the physical boundary condition.
3. At each volume point and in each spatial direction, use the local
   thermodynamic Jacobian to convert entropy-state gradients to primitive
   gradients:

$$
G_V
= \frac{\partial V}{\partial S}\bigg|_{U}G_S,
\qquad
V=(\rho,\vec{v},p)^T.
$$

4. Compute $\nabla T$ from $\nabla\rho$ and $\nabla p$ through the gas model,
   then form the viscous stress tensor, heat flux, and viscous energy flux.
5. Apply the DG divergence operator to the viscous flux. BR1 uses the centered
   viscous flux on interior faces, with boundary fluxes determined by the wall,
   symmetry, inflow, or outflow condition.

[`NSOperator::FlowMult`](../include/NSOperator_impl.hpp) evaluates this sequence.
The volume, interior-face, and boundary contributions are assembled in
[`DGSEMIntegrator.hpp`](../include/DGSEMIntegrator.hpp); face contributions are
lifted into the volume representation through MFEM restriction operators and
`MultTranspose`.

The arrays that initially contain $\nabla S$ are overwritten pointwise by
$\nabla V$ before viscous flux evaluation. This means BR1 aux equations
are those for the gradient of the entropy variables while allowing the
transport kernels to consume the primitive gradients they require.

## Axisymmetric CNS

For an axisymmetric CNS simulation, the same entropy-state BR1 procedure
produces the meridional primitive gradients. The viscous flux kernel then uses
the cylindrical velocity divergence, including $u_r/r$, and forms the
azimuthal stress $\tau_{\theta\theta}$. The spatial operator adds the remaining
cylindrical viscous source terms described in the
[axisymmetric formulation](axisymmetry.md). At $r=0$, parity-based analytic
limits replace direct division by $r$.

## References

- Hesthaven, J. S. and Warburton, T. (2008). [Nodal Discontinuous Galerkin Methods](https://doi.org/10.1007/978-0-387-72067-8).
- Fisher, T. C. and Carpenter, M. H. (2013). [High-Order Entropy Stable Finite Difference Schemes for Nonlinear Conservation Laws: Finite Domains](https://ntrs.nasa.gov/citations/20130011028).
- Gassner, G. J., Winters, A. R., Hindenlang, F. J., and Kopriva, D. A. [The BR1 Scheme is Stable for the Compressible Navier–Stokes Equations](https://arxiv.org/abs/1704.03646).
- [MIRGE-Com discretization strategy](https://mirgecom.readthedocs.io/en/latest/discretization.html): primary/auxiliary DG formulation, numerical fluxes, and boundary treatments.
