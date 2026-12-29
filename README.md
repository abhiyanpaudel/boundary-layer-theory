# Boundary Layer Theory

Double the speed over a flat plate. The layer gets thinner. What happens to the drag and the kinetic energy lost per second? The Blasius equation is solved by shooting with Euler or fourth-order Runge–Kutta integration.

- [MATLAB](matlab/) and [Python](python/boundary_layer/) calculate the velocity profile, displacement, momentum and energy thicknesses, wall shear, drag and kinetic energy deficit per second.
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

## Use and attribution

These examples are intended for education and numerical experimentation. The [MIT License](LICENSE) covers the original code, including notebook code cells. Original notes, notebook text and illustrations by Abhiyan Paudel are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Third-party material retains its original terms.
