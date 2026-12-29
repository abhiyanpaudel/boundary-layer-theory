# Boundary Layer Theory

Laminar flow over a flat plate at zero incidence. The Blasius equation is solved by shooting with Euler or fourth-order Runge–Kutta integration.

- [MATLAB](matlab/) and [Python](python/boundary_layer/) calculate the velocity profile, boundary layer thicknesses, wall shear and drag.
- [Notes](notes/blasius.md) give the formulation, references and [numerical checks against NASA and SciPy](notes/blasius.md#verification).
- [Notebook](notebooks/blasius.ipynb) compares the two methods and plots the profiles at different stations.

## MATLAB

From the `matlab` folder, run `example_plate` for the plots and `check_blasius` for the numerical checks.

## Python 3.10+

```sh
python -m pip install -e ".[plot]"
python -m boundary_layer
python -m unittest discover -s python/tests
```

For Jupyter, install `".[notebook]"` and open `notebooks/blasius.ipynb`.
