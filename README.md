# Finite-element

Python scripts for spectral/finite element methods.

## Lagrange interpolation on GLL points

`Lagrange_interpolation.py` builds the Lagrange polynomials on the N+1
Gauss-Lobatto-Legendre (GLL) points of [-1, 1] and uses them to interpolate
a function (by default `sin(pi x)/x`). It plots the function, the
interpolant and the collocation points.

`GLL_fun.py` provides `gll(N)`, which returns the GLL points and their
quadrature weights.

### Run

```
pip install -r requirements.txt
python Lagrange_interpolation.py
```

Change `N` (polynomial order) and `f` (function to interpolate) at the top
of the script. It also runs as-is in Spyder.

## License

MIT
