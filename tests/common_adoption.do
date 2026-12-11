version 16
set more off
set type double
adopath ++ "."
tempfile reference ri summary
import delimited using "tests/fixtures/upstream_20261211/internal_jackknife.csv", clear varnames(1) asdouble
keep if ccc=="int"
save `reference'
foreach design in common common_sparse staggered single_cohorts {
 forvalues adjusted=0/1 {
  local value false
  if `adjusted' local value true
  use `reference', clear
  keep if design=="`design'" & adjusted=="`value'"
  sort deletion
  assert _N==9
  scalar expected_b=estimate[1]
  scalar expected_jk=jackknife_se[1]
  drop if deletion==0
  mkmat estimate, matrix(expected_delete)
  import delimited using "tests/fixtures/upstream_20261211/`design'.csv", clear varnames(1) asdouble
  local x
  if `adjusted' local x x1 x2
  quietly suite_didint y `x', time(time) cluster(state) gvar(g) inference(jackknife)
  assert abs(e(estimate)-expected_b)<2e-11
  assert abs(e(jackknife_se)-expected_jk)<2e-11
  assert e(jackknife_df)==7
  matrix delta=e(delete_estimates)-expected_delete
  mata: assert(max(abs(st_matrix("delta")))<2e-11)
 }
}
import delimited using "tests/fixtures/upstream_20261211/common_ri.csv", clear varnames(1) asdouble
save `ri'
import delimited using "tests/fixtures/upstream_20261211/common_ri_summary.csv", clear varnames(1) asdouble
save `summary'
import delimited using "tests/fixtures/upstream_20261211/common_assignments.csv", clear varnames(nonames) asdouble
mkmat v*, matrix(assignments)
forvalues adjusted=0/1 {
 local value false
 if `adjusted' local value true
 use `ri', clear
 keep if adjusted=="`value'" & draw>0
 sort draw
 mkmat estimate, matrix(expected_draws)
 use `summary', clear
 keep if lower(adjusted)=="`value'"
 assert _N==1
 scalar expected_p=p_value[1]
 scalar expected_hits=hits[1]
 import delimited using "tests/fixtures/upstream_20261211/common.csv", clear varnames(1) asdouble
 local x
 if `adjusted' local x x1 x2
 quietly suite_didint y `x', time(time) cluster(state) gvar(g) inference(ri_beta) assignments(assignments)
 matrix delta=e(ri_statistics)-expected_draws
 mata: assert(max(abs(st_matrix("delta")))<2e-11)
 assert e(ri_beta_p)==expected_p
 assert e(ri_beta_hits)==expected_hits
}
display "PASS 72 internal full/deletion estimates and 38 common-adoption RI statistics"
