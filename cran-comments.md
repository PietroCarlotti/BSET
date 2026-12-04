## Maintenance update

BSET 1.0.1 addresses the CRAN Team email dated 2026-12-02 and the
`donttest` compilation failure linked from the BSET check-results page.

All eight legacy array declarations in the two Stan models use the current
`array[...]` syntax. A new regular package test parses both installed models
to catch syntax incompatibilities when the long examples are skipped.

## Test environment

* Ubuntu 24.04.5 LTS, arm64, in an isolated Rocker container
* R 4.6.2 (2026-10-29)
* rstan 2.32.7, StanHeaders 2.39.1.1

## Check results

The release archive was created with `R CMD build` under R 4.6.2.
`R CMD check --as-cran BSET_1.0.1.tar.gz` completed with:

* 0 errors
* 0 warnings
* 0 notes

The check included a separate `--run-donttest` example pass. Both full BSET
examples (with and without covariates), the Stan parser test, the vignette,
and the PDF and HTML manuals passed. The long-example pass took about
339 seconds elapsed in the container, which was limited to two CPUs.

No reverse strong or suggested dependencies were listed in the current
CRAN package index on 2026-12-04.

Archive SHA-256:
`f1d4f2a1346aae2a236757471ac3c8944029db29f2ee7c473c590fb46bcdfb79`.
