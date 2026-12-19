# Paper workspace

These are working notes. Start with [population risk](population.md)
and [ties](population-ties.md). The [estimator](inference.md) leads to
the [regular case](proof.md), [multiple optima](nonunique.md) and
[finite-support inference](finite-inference.md).

[Implementation notes](implementation.md) and [approximation ideas](fast.md)
cover the algorithms. To reproduce the binary coverage experiments,
install the package and run these commands from this directory.

```sh
Rscript exact.R
Rscript compare_rao.R
```

The scripts regenerate the [symmetric comparison](coverage.png),
[unrestricted comparison](rao-coverage.png) and [grid results](rao-grid.csv).
