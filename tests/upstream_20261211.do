version 16
set more off
set type double
adopath ++ "."
tempfile reference
import delimited using "tests/fixtures/upstream_20261211/development.csv", clear varnames(1) asdouble
save `reference'
foreach design in common staggered single_cohorts {
 forvalues adjusted=0/1 {
  local value false
  if `adjusted' local value true
  forvalues deletion=0/8 {
   use `reference', clear
   keep if design=="`design'" & adjusted=="`value'" & deletion==`deletion'
   assert _N==1
   scalar expected_b=estimate[1]
   scalar expected_jk=jackknife_se[1]
   import delimited using "tests/fixtures/upstream_20261211/`design'.csv", clear varnames(1) asdouble
   if `deletion'>0 drop if state==`deletion'
   local x
   if `adjusted' local x x1 x2
   local method point
   if `deletion'==0 local method jackknife
   quietly suite_didint y `x', time(time) cluster(state) gvar(g) inference(`method')
   assert abs(e(estimate)-expected_b)<2e-11
   if `deletion'==0 {
    assert abs(e(jackknife_se)-expected_jk)<2e-11
    assert e(jackknife_df)==7
    matrix deleted=e(delete_estimates)
    assert rowsof(deleted)==8
   }
  }
 }
}
display "PASS current development DID-INT: 54 physical full and deleted estimates"
