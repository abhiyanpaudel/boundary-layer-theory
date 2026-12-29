# Laminar boundary layer on a flat plate

Take a stationary flat plate aligned with a uniform stream of speed $U$. The velocity at the wall is zero. Compare two changes. Extend the plate from 25 to 100 mm at constant speed, then double the speed with the length fixed. In which test does the boundary layer get thinner? Which test increases drag?

[Try the two changes in the notebook](../notebooks/blasius.ipynb) or [compare the results](#two-experiments).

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

The 99% edge picks a height. Integrating the profile answers three different questions about the same flow. Let $g=u/U$ and $dy=\ell\,d\eta$.

$$
\begin{aligned}
\delta^*&=\ell\int_0^\infty (1-g)\,d\eta &\simeq 1.7208\,\ell,\\
\theta&=\ell\int_0^\infty g(1-g)\,d\eta &\simeq 0.6641\,\ell,\\
\delta_3&=\ell\int_0^\infty g(1-g^2)\,d\eta &\simeq 1.0444\,\ell.
\end{aligned} \tag{6}
$$

| Integral | [MATLAB](../matlab/flat_plate.m) | [Python](../python/boundary_layer/blasius.py) |
| --- | --- | --- |
| $\delta^*$ | `scale*trapz(eta,1-g)` | `scale*np.trapezoid(1-g, eta)` |
| $\theta$ | `scale*trapz(eta,g.*(1-g))` | `scale*np.trapezoid(g*(1-g), eta)` |
| $\delta_3$ | `scale*trapz(eta,g.*(1-g.^2))` | `scale*np.trapezoid(g*(1-g**2), eta)` |

**Displacement.** The volume flow missing per unit span is $U\delta^*$. Raising an ideal slip wall by $\delta^*$ removes the same volume flow. This explains why a viscous layer changes the effective shape seen by the outer flow.

**Momentum.** Each strip carries a mass flow $\rho u\,dy$ per unit span. Multiply by the speed it has lost, $U-u$. The contribution vanishes both at the wall, where no mass moves, and far outside, where no speed is lost. It peaks at $u/U=1/2$. The shape factor $H=\delta^*/\theta$ is about 2.59.

**Kinetic energy.** Multiply the same mass flow by $(U^2-u^2)/2$ instead. The weight $g(1-g^2)$ peaks at $g=1/\sqrt{3}$. Because this weight equals $(1+g)g(1-g)$, $\theta<\delta_3<2\theta$ for this profile. Both integrations use the actual moving mass in each strip.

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

## From a profile to a force

Kundu, Cohen and Dowling, Eq. (10.43), give the von Kármán momentum integral for a steady incompressible boundary layer on an impermeable wall. Here $U_e$ is the local speed just outside the layer.

$$
\frac{\tau_w}{\rho}=\frac{d}{dx}(U_e^2\theta)+U_e\delta^*\frac{dU_e}{dx}. \tag{9}
$$

For this plate $U_e=U$ is constant, so $C_{f,x}/2=d\theta/dx$. Integrate from the leading edge, where $\theta(0)=0$ in the similarity model.

$$
D'(x)=\int_0^x\tau_w\,dx=\rho U^2\theta(x). \tag{10}
$$

One velocity profile now gives the upstream drag per unit span. The local stress depends on how fast $\theta$ grows, while total drag depends on how large it has become. With $\theta\propto\sqrt{x}$ the growth slows downstream. If $U_e$ varies, retain the additional terms in (9).

## Where the energy goes

For this stationary wall the kinetic energy deficit rate per unit span is

$$
P'(x)=\tfrac12\rho U^3\delta_3(x),\qquad
\frac{dP'}{dx}=\mu\int_0^\infty\left(\frac{\partial u}{\partial y}\right)^2dy. \tag{11}
$$

The derivative measures viscous dissipation within the boundary-layer approximation. The plate is stationary and does no mechanical work. Multiplying drag by $U$ would give a different quantity. Using (2) and $\ell\propto\sqrt{x}$ in (11) gives an independent check, $\delta_3/\ell=4\int_0^\infty (f'')^2\,d\eta$.

| Per unit span | MATLAB | Python |
| --- | --- | --- |
| Drag (N/m) | `drag = rho*U^2*theta;` | `drag = rho*U**2*theta` |
| Loss rate (W/m) | `loss = 0.5*rho*U^3*delta3;` | `loss = 0.5*rho*U**3*delta3` |

## Two experiments

At constant density and viscosity, compare each row with the same starting case. The drag and loss rate include one face from the leading edge to $x$.

| Change | All thicknesses | Local wall stress | Drag per span | Loss rate per span |
| --- | ---: | ---: | ---: | ---: |
| Move the probe from 25 to 100 mm at fixed speed | ×2 | ×0.5 | ×2 | ×2 |
| Double the speed at fixed $x$ | ×0.707 | ×2.828 | ×2.828 | ×5.657 |

Extending the plate leaves the stress at the original station unchanged. Compare trailing edges to see the effect of increasing plate length. Increasing speed thins the layer, while the velocity change across it grows. The steeper gradient raises wall shear.

The solution is singular at $x=0$, where the thin-layer approximation breaks down. Use positive stations away from the edge. The model assumes laminar flow throughout. It does not predict transition, separation, heat transfer or turbulent drag.

## Example

Use $L=0.1$ m, $U=5$ m/s and $\nu=1.47\times10^{-5}$ m²/s. The example uses an illustrative constant density of 1.225 kg/m³. At the trailing edge, $Re_L=34014$, $\delta_{99}=2.662$ mm, $\delta^*=0.933$ mm, $\theta=0.360$ mm, $C_{f,L}=0.003601$ and $C_D=0.007202$. The energy thickness is 0.566 mm. The drag is 11.03 mN/m and the kinetic energy deficit rate is 43.36 mW/m.

These implementations revisit two archived MATLAB exercises, Euler shooting in `problem1.m` and profile integration in `boundary.m`. The revision separates the similarity solution from the plate dimensions, records the shooting residuals and adds RK4 and numerical checks. It uses only the momentum equation from the shooting exercise.

## References

1. P. K. Kundu, I. M. Cohen and D. R. Dowling, [*Fluid Mechanics*](https://shop.elsevier.com/books/fluid-mechanics/kundu/978-0-12-405935-1), 6th ed., Academic Press, 2016, §§10.2–10.3 and 10.5. See pp. 475–477, Eqs. (10.16)–(10.17) for displacement and momentum thickness, p. 487, Eq. (10.43) for the momentum integral, and p. 479, Eqs. (10.26)–(10.29) for the similarity equations and pp. 480–481, Table 10.1 for velocity profiles.
2. H. Schlichting and K. Gersten, [*Boundary-Layer Theory*](https://doi.org/10.1007/978-3-662-52919-5), 9th ed., Springer, 2017, §6.5, pp. 156–163. See Eqs. (6.53)–(6.59) for friction drag and (6.60)–(6.66) for the thicknesses. See §7.6, p. 193, Eqs. (7.101)–(7.103) for the energy integral. The book denotes $\delta^*$ and $\theta$ by $\delta_1$ and $\delta_2$.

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
| RK4 $\delta_3/\ell$ | Quadrature of the collocation solution | 2.80e-6 |

The [NASA skin-friction file](https://www.grc.nasa.gov/www/wind/valid/fplam/cf.blasius) gives a separate check. Its [Fortran program](https://www.grc.nasa.gov/www/wind/valid/fplam/blasius.f) uses $x_i=i/29$ ft for $i=1,\ldots,29$, $U=129.6974$ ft/s and $\nu=6.5044372\times10^{-4}$ ft²/s. The script converts those inputs to SI units and reconstructs the unrounded stations. At the last station $Re_L=199398$ and $C_{f,L}=0.00148724$, compared with 0.00149 in the file. The largest absolute difference across all 29 stations is $4.84\times10^{-6}$. NASA uses $0.664/\sqrt{Re_x}$ and writes five decimal places.

The NASA values are rounded. The three thickness comparisons also include trapezoidal integration error. These checks test the numerical solution of the laminar equations. Predicting transition on a real plate requires additional physics.

Run [verify.py](../python/verify.py) from the repository root after installing the package. Omit both file arguments to run only the collocation check.

```sh
python -m pip install scipy
curl -fsSL https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.blasius -o fplam.blasius
curl -fsSL https://www.grc.nasa.gov/www/wind/valid/fplam/cf.blasius -o cf.blasius
python python/verify.py fplam.blasius cf.blasius
```
