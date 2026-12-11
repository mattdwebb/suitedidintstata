{smcl}
{title:Integrated difference-in-differences}
{pstd}{cmd:suite_didint y [covariates], time(var) cluster(var)}
{cmd:gvar(var)} [{cmd:treatment(var) ivar(var) datamode(panel|rcs|auto)}
{cmd:inference(point|standard|full|method list) assignments(matrix)}
{cmd:reps(#) seed(#) exact null(#) ccc(int) adoption(auto|common|staggered)}]{p_end}
{pstd}Supply gvar or treatment. Zero means never treated. Absorbing treatment
must be constant within cluster-period. Required row values must be finite. Identified surviving state-time comparisons are aggregated when some cells are absent.
Predictions must be identified. No observation weights.{p_end}
{pstd}RI supports zero null only. Method list: native jackknife ri_beta
ri_t_native. Native analytic aggregate methods remain unavailable.
Supplied assignments preserve cohort counts, exclude the observed assignment,
and have no duplicates. Columns follow sorted clusters.
Automatic generation preserves the caller's RNG state.{p_end}
{pstd}CV3J is mean-centered over all G delete-cluster estimates and uses t(G-1).
Failed deletions/draws yield missing p-values. No failed draws are dropped.{p_end}
{pstd}e(estimate), e(att_st) for staggered adoption, e(regression_cells) for common adoption, e(delete_estimates),
e(ri_statistics), e(assignments), e(jackknife_se), e(jackknife_t),
e(jackknife_df), e(jackknife_p), e(ri_beta_p), e(ri_beta_p),
0 pass; 1 undefined deletion/draw; 2 zero or roundoff-scale JK variance;
missing means not requested. e(status) describes point success only.{p_end}
{pstd}Staggered-adoption target: state-time effects weighted by treated target-cell size;
control differences weighted by baseline plus target cell size.
UN-DID uses silo-specific pair regressions. DID-INT uses target-standardized
predictions with separate state-time slopes (CCC int).{p_end}
{title:Common adoption}
{pstd}With one treatment cohort, the default matches DiDInt.jl development 0.12.0:
regress state-year first-stage outcomes on state effects, year effects, and treatment,
weighting by state-year observation counts and using all available pre-treatment
periods. With covariates, evaluate outcomes at the treated post-treatment population.
See COMPARATOR_VERSION.md for exact evaluation points and the pinned reference.{p_end}
{pstd}The jackknife retains the original adoption rule. If a staggered cohort
disappears, recompute the surviving terms and weights within that aggregation.
A fresh analysis of the reduced single-cohort sample selects common adoption.
External deletion runners can retain the parent rule with {cmd:adoption(staggered)};
DiD Suite passes this context automatically.{p_end}
{pstd}e(adoption) identifies the definition. Common adoption reports
e(regression_cells): cluster, time, cell weight, standardized outcome, treatment,
and coefficient weight. It does not manufacture ATT(s,t) subaggregates.
Unidentified standardization or a required unidentified deletion fails explicitly.{p_end}
