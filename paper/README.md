# Paper workspace

[Read the two-page draft](main.pdf) or edit [main.tex](main.tex).
The figure uses constructed observations. Real-data applications are
reserved for a later draft.

From this directory, run the following with monokendall installed.

    Rscript marks.R
    pdflatex main.tex
    bibtex main
    pdflatex main.tex
    pdflatex main.tex

Run `lean Marks.lean` from [lean/](lean/) using the pinned Lean 4 toolchain.
The file proves a finite-sample lower bound on loss from tied predictors
and checks the worked examples, including a computation over the 512
cut masks via native_decide. The general population and asymptotic
arguments below remain informal.

## Research notes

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
