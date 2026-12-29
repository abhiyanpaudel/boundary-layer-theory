# Laminar boundary layer on a flat plate

Take a stationary flat plate aligned with a uniform stream of speed $U$. The velocity at the wall is zero. How much of the flow above the plate slows down, and how much drag does that produce?

## Governing equations

Let $x$ be the distance from the leading edge and $y$ the distance normal to the plate. Assume a steady, two-dimensional, incompressible laminar boundary layer with constant properties and zero streamwise pressure gradient.

$$
\frac{\partial u}{\partial x}+\frac{\partial v}{\partial y}=0,
\qquad
u\frac{\partial u}{\partial x}+v\frac{\partial u}{\partial y}
=\nu\frac{\partial^2u}{\partial y^2}. \tag{1}
$$

At $y=0$, $u=v=0$. As $y$ increases through the layer, $u$ approaches $U$. Balancing $U^2/x$ against $\nu U/\ell^2$ gives the length scale $\ell=\sqrt{\nu x/U}$. Introduce a stream function $\psi$ so that $u=\psi_y$ and $v=-\psi_x$. This satisfies continuity.

$$
\eta=\frac{y}{\ell},\qquad \psi=U\ell f(\eta),\qquad
u=Uf',\qquad v=\frac{1}{2}\sqrt{\frac{\nu U}{x}}(\eta f'-f). \tag{2}
$$

Since $\eta_x=-\eta/(2x)$, the terms proportional to $\eta f'f''$ cancel in (1). The remaining terms give the Blasius equation.

$$
f'''+\frac12 f f''=0,\qquad
f(0)=f'(0)=0,\quad f'(\infty)=1. \tag{3}
$$

Primes denote differentiation with respect to $\eta$. With this convention $f''(0)\simeq0.33205734$. Some texts use $\eta=y\sqrt{U/(2\nu x)}$ and scale the stream function accordingly. Their wall curvature differs by a factor of $\sqrt{2}$. Compare physical wall shear using the same convention throughout.

## Shooting

Set $g=f'$ and $h=g'$. March the three first-order equations from the wall using a trial value $s=h(0)$.

$$
f'=g,\qquad g'=h,\qquad h'=-\tfrac12 f h,\qquad
(f,g,h)_{\eta=0}=(0,0,s). \tag{4}
$$

If $g$ falls short of 1, the velocity rises too slowly. Start with $s=0.2$ and $0.5$, then update the wall slope by the secant method.

$$
R_k=g_k(\eta_{\max})-1,\qquad
s_{k+1}=s_k-R_k\frac{s_k-s_{k-1}}{R_k-R_{k-1}}. \tag{5}
$$

The [MATLAB](../matlab/blasius.m) and [Python](../python/boundary_layer/blasius.py) solvers store $(s_k,R_k)$ in `shots` and stop at $|R_k|<10^{-11}$. Each shot starts again at the wall. A small residual only checks the last boundary condition on the chosen grid. Refine the step and extend the domain separately.

| Method | $\eta_{\max}$ | Intervals | $f''(0)$ |
|---|---:|---:|---:|
| Euler | 6 | 6000 | 0.33238983 |
| Euler | 10 | 1000 | 0.33030754 |
| RK4 | 10 | 1000 | 0.33205734 |
| RK4 | 12 | 2000 | 0.33205734 |

## Three thicknesses

The edge $\delta_{99}$ is the height where $u/U=0.99$. Interpolate between the two samples bracketing this value. The result is about $4.910\,\ell$. The common estimate $5\ell$ rounds the coefficient.

The area between the velocity profile and the uniform stream gives the displacement thickness. Weighting the deficit by the local velocity ratio gives the momentum thickness.

$$
\delta^*=\ell\int_0^\infty (1-g)\,d\eta \simeq 1.7208\,\ell,\qquad
\theta=\ell\int_0^\infty g(1-g)\,d\eta \simeq 0.6641\,\ell. \tag{6}
$$

In [flat_plate.m](../matlab/flat_plate.m) and [flat_plate](../python/boundary_layer/blasius.py), both integrals use the trapezoidal rule up to $\eta_{\max}$. The shape factor $H=\delta^*/\theta$ is about 2.59.

## Skin friction and drag

The streamwise stress exerted by the fluid on the plate is $\tau_w=\mu(\partial u/\partial y)_0$. With $\mu=\rho\nu$ and $Re_x=Ux/\nu$,

$$
\tau_w=\frac{\mu U}{\ell}f''(0),\qquad
C_{f,x}=\frac{\tau_w}{\rho U^2/2}=\frac{2f''(0)}{\sqrt{Re_x}}. \tag{7}
$$

For one face of a plate of length $L$, the drag per unit span is $D'=\int_0^L\tau_w\,dx$. The coefficient uses the area of this face.

$$
C_D=\frac{D'}{\rho U^2 L/2}=\frac{4f''(0)}{\sqrt{Re_L}}
=2C_{f,L}=\frac{2\theta(L)}{L}. \tag{8}
$$

The last equality follows from the zero-pressure-gradient momentum integral. This gives a useful check using two separate calculations, the wall slope and the integrated profile. The code returns `cd` for the portion ending at each requested $x$.

Move the probe from 25 to 100 mm. The boundary layer doubles in thickness and the local wall stress halves. The drag accumulated along the plate doubles.

The solution is singular at $x=0$, where the thin-layer approximation breaks down. Use positive stations away from the edge. The model assumes laminar flow throughout. It does not predict transition, separation, heat transfer or turbulent drag.

## Example

Use $L=0.1$ m, $U=5$ m/s and $\nu=1.47\times10^{-5}$ m²/s. The example uses an illustrative constant density of 1.225 kg/m³. At the trailing edge, $Re_L=34014$, $\delta_{99}=2.662$ mm, $\delta^*=0.933$ mm, $\theta=0.360$ mm, $C_{f,L}=0.003601$ and $C_D=0.007202$.

These implementations revisit two archived MATLAB exercises, Euler shooting in `problem1.m` and profile integration in `boundary.m`. The revision separates the similarity solution from the plate dimensions, records the shooting residuals and adds RK4 and numerical checks. It uses only the momentum equation from the shooting exercise.

## References

1. P. K. Kundu, I. M. Cohen and D. R. Dowling, [*Fluid Mechanics*](https://shop.elsevier.com/books/fluid-mechanics/kundu/978-0-12-405935-1), 6th ed., Academic Press, 2016, §§10.2–10.3. See p. 479, Eqs. (10.26)–(10.29) for the similarity equations and pp. 480–481, Table 10.1 for velocity profiles.
2. H. Schlichting and K. Gersten, [*Boundary-Layer Theory*](https://doi.org/10.1007/978-3-662-52919-5), 9th ed., Springer, 2017, §6.5, pp. 156–163. See Eqs. (6.53)–(6.59) for friction drag and (6.60)–(6.64) for the thicknesses. The book denotes $\delta^*$ and $\theta$ by $\delta_1$ and $\delta_2$.

## Verification

The [NASA Glenn laminar flat plate](https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.html) gives 41 values of $u/U$ from the Blasius solution. The [grid program](https://www.grc.nasa.gov/www/wind/valid/fplam/fpgrid.f) uses $t=y\sqrt{U/(2\nu x)}$. Evaluate our profile at $\eta=\sqrt{2}t$ before comparing velocities. No velocity rescaling is needed.

For a second check, [SciPy solve_bvp](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_bvp.html) solves (4) by collocation with $g(14)=1$ and a tolerance of $10^{-10}$. It starts from an exponential profile. The shooting solutions use $g(10)=1$ and $\Delta\eta=0.01$.

| Quantity | Reference | Maximum absolute difference |
| --- | --- | ---: |
| RK4 $u/U$ at 41 stations, linear interpolation | [NASA table](https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.blasius) | 5.88e-6 |
| Euler $u/U$ at the same stations | NASA table | 2.22e-3 |
| RK4 $u/U$ at 1,001 grid points | Collocation | 2.19e-9 |
| RK4 $f''(0)$ | Collocation | 9.89e-10 |
| RK4 $\delta^*/\ell$ | Quadrature of the collocation solution | 2.75e-6 |
| RK4 $\theta/\ell$ | Quadrature of the collocation solution | 2.78e-6 |

The [NASA skin-friction file](https://www.grc.nasa.gov/www/wind/valid/fplam/cf.blasius) gives a separate check. Its [Fortran program](https://www.grc.nasa.gov/www/wind/valid/fplam/blasius.f) uses $x_i=i/29$ ft for $i=1,\ldots,29$, $U=129.6974$ ft/s and $\nu=6.5044372\times10^{-4}$ ft²/s. The script converts those inputs to SI units and reconstructs the unrounded stations. At the last station $Re_L=199398$ and $C_{f,L}=0.00148724$, compared with 0.00149 in the file. The largest absolute difference across all 29 stations is $4.84\times10^{-6}$. NASA uses $0.664/\sqrt{Re_x}$ and writes five decimal places.

The NASA values are rounded. The last two comparisons also include trapezoidal integration error. These checks test the numerical solution of the laminar equations. Predicting transition on a real plate requires additional physics.

Run [verify.py](../python/verify.py) from the repository root after installing the package. Omit both file arguments to run only the collocation check.

```sh
python -m pip install scipy
curl -fsSL https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.blasius -o fplam.blasius
curl -fsSL https://www.grc.nasa.gov/www/wind/valid/fplam/cf.blasius -o cf.blasius
python python/verify.py fplam.blasius cf.blasius
```
