# Paper workspace

The package now ignores equal-outcome pairs (lambda = 0). See
[the comparison](lambda.md) and [updated applications](examples.md).
The manuscript and finite Lean examples use the current score.
The older research notes and coverage experiments below use the previous
tie penalty. Their coverage results do not apply to the current package.

[Read the three-page draft](main.pdf) or edit [main.tex](main.tex).
See [applications](examples.md) for data sources and dependencies.

From this directory, run the following with the updated local package installed.

    python examples.py
    Rscript examples.R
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

## Historical research notes

These are working notes. Start with [population risk](population.md)
and [ties](population-ties.md). The [estimator](inference.md) leads to
the [regular case](proof.md), [multiple optima](nonunique.md) and
[finite-support inference](finite-inference.md).

[Implementation notes](implementation.md) and [approximation ideas](fast.md)
cover the algorithms. To reproduce the binary coverage experiments,
install the previous lambda = 1 package and run these commands from this directory.

```sh
Rscript exact.R
Rscript compare_rao.R
```

The scripts regenerate the [symmetric comparison](coverage.png),
[unrestricted comparison](rao-coverage.png) and [grid results](rao-grid.csv).
