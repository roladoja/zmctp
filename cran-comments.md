## Summary
This is a bug-fix release of the zmctp package (0.1.1 -> 0.1.2) that
corrects four errors identified during preparation of an accompanying
manuscript. No exported function signatures have changed; only internal
formulas and a missing validity check were corrected.

## Bug fixes

1. `mode_ctp()` and `mode_zictp()` previously returned the mode via a
   naive "round to nearest integer" rule applied to
   `((a-1)^2+b^2)/(gama-2*a+1)`. This rule is incorrect: it can return
   the wrong mode (e.g., returning 1 when the true mode is 0) whenever
   the underlying threshold value falls in (-1, 0). Both functions now
   use the correct rule, derived from the ratio f(y+1)/f(y) and
   verified against direct numerical computation of the pmf across
   multiple parameter regimes, including parameter values fitted to
   four real datasets in the accompanying manuscript.

2. `var_ctp()` and `skew_ctp()` previously used an incorrect algebraic
   combination of terms in computing the distribution's second and
   third central moments (the numerator of the third central moment
   requires the *product* of two bracketed terms; the previous
   implementation used their *sum*, and the variance formula had a
   related error). Both corrected formulas were re-derived from the
   distribution's underlying Gaussian hypergeometric probability
   generating function and verified against direct numerical
   computation of the pmf across multiple parameter regimes.
   `var_zictp()` and `skew_zictp()` required no code changes and
   inherit the correction automatically, since they are built directly
   on `var_ctp()` and `skew_ctp()`. Note that the variance calculation
   used internally within `ctp.fit()` and `zictp.fit()` (for
   `wald_chisq` and the returned fitted variance) is a separate,
   independently-written expression that was already algebraically
   correct; only the standalone exported `var_ctp()` function itself
   was affected.

3. `ctp.fit()` and `zictp.fit()` reparameterize `gama` internally as
   `gama = 2*a + 2 + exp(eta)` during optimization, which guarantees
   `gama > 2*a + 2` but does not by itself guarantee `gama > 0`: for
   sufficiently negative `a` combined with a small `eta`, the
   implied `gama` could be negative, an invalid parameter value not
   otherwise guaranteed to be caught before being passed to `dctp()`.
   Both fitting functions now include an explicit `gama <= 0` check
   alongside their existing parameter validity checks. This is a
   narrow edge-case fix affecting only optimizer trajectories that
   wander into implausible parameter regions; typical fits to
   well-behaved data are unaffected.

4. `tests/testthat/test-moments.R` was previously present but empty
   (contained no runnable tests). It has been populated with genuine
   regression tests for all six moment/mode functions (mean, variance,
   skewness, and mode, for both the CTP and zero-modified CTP
   distributions), including explicit regression tests for fixes 1
   and 2 above and a Monte Carlo cross-check of the skewness formula
   against simulated data from `rzictp()`.

## Backward compatibility
No exported function signatures have changed. Users who relied on the
previous (incorrect) numeric output of `var_ctp()`, `skew_ctp()`,
`var_zictp()`, `skew_zictp()`, `mode_ctp()`, or `mode_zictp()` will see
different results from this version, as intended -- the new results
are correct and have been independently verified against direct
numerical computation from the distributions' probability mass
functions, not merely re-checked against the previous formulas.
`ctp.fit()` and `zictp.fit()` behavior is unchanged for all inputs
except the narrow edge case described in fix 3.

## Test environments
* local: Windows 11 x64 (build 26200), R 4.5.1 (2025-06-13 ucrt) --
  0 errors, 0 warnings, 0 notes
* win-builder (R-devel, 2026-07-21 r90286 ucrt) -- OK
* win-builder (R-release): submitted via devtools::check_win_release();
  no result email was received. Given the clean results on both the
  local check and win-builder R-devel above, and that this release
  contains no new dependencies or platform-specific code (pure-R
  formula corrections and an added validity check), this is not
  expected to indicate a problem.

## R CMD check results
0 errors | 0 warnings | 0 notes

A transient spelling-check discrepancy for the term "ZI" (as in
"ZI-CTP", appearing in mean_zictp.Rd and mode_zictp.Rd) was resolved by
updating the package's spelling wordlist (`spelling::update_wordlist()`)
prior to this final check; it does not appear in the final result
above.

## Additional notes
`devtools::test()` passes cleanly (22 tests, 0 failures, 0 warnings)
prior to submission. Examples were checked with --run-donttest,
including the Monte Carlo verification of `skew_zictp()` in
?mean_zictp against simulated data from `rzictp()`, and passed.