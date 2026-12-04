# BSET 1.0.1

* Update array declarations in both Stan models to the current syntax, fixing
  the compilation error reported by CRAN when running the donttest examples.
* Parse both installed Stan models during ordinary package checks to catch
  syntax incompatibilities even when the long-running examples are skipped.
* Exclude CRAN correspondence, check-results snapshots, and development notes
  from the source package.
