# Prepared DID-INT comparisons and deletion batches

The backend prepares local state-period outcome models and cell primitives for
the integrated parallel-trends calculation. Each assignment rebuilds eligible
comparisons, standardization, and aggregation weights. Complete deletion batches
return every original cluster, exact ATT-term keys, support-change flags, and
method-specific failures.

A deletion may remove a cohort while retaining an estimable aggregate. The
supported remaining terms receive updated weights. The original staggered
aggregation rule is retained when deletion removes a cohort; it is not silently
replaced with the common-adoption definition. The suite reuses prepared objects
for scalar inference and retains a transparent calculation for numerical checks.

Validation compares the prepared and transparent calculations under the same
assignments and physical cluster deletions, including weighted/covariate cases,
support changes, and numerical edge cases. No assignment-dependent nuisance
model, control set, or aggregation denominator is assumed to remain fixed merely
because the underlying observations have not changed.

Timings depend on sample size, event windows, and the requested inference. These
shortcuts do not imply a speed gain for every supported specification.
