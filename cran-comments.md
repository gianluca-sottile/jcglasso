## Resubmission

This is a resubmission. In this version I have:

* explained all the acronyms in the Description field of the DESCRIPTION file
  (expectation-maximization (EM), alternating direction method of multipliers (ADMM));
* replaced `cat()` with `message()` for the optional progress information of the
  fitting functions (`R/jcglasso_fit.R`, printed only when `trace > 0`, default `0`),
  so that it can be suppressed with `suppressMessages()`. The remaining `cat()`/`print()`
  calls are in `print()` and `summary()` methods.

## Submission

First submission of 'jcglasso', which implements the estimator of Sottile et al.
(2025) <doi:10.1093/jrsssc/qlae052>.

## Test environments

(to be completed after the checks)
* local macOS (aarch64), R release
* GitHub Actions: macOS, Windows, Ubuntu (devel, release, oldrel-1)
* win-builder (devel)

## R CMD check results

0 errors | 0 warnings | 1 note (new submission)
