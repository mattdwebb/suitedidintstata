version 16
clear all
set more off
set type double
adopath ++ "."
set obs 1600
generate long state=ceil(_n/80)
generate int time=mod(floor((_n-1)/10),8)+1
generate long id=(state-1)*10+mod(_n-1,10)+1
generate double g=cond(state<=2,4,cond(state<=4,6,0))
generate double x1=sin(id*.31+time*.7)
generate double x2=cos(id*.13-time*.4)
generate double y=state*.1+time*.2+.8*x1-.4*x2+sin(state*time*.2)+cos(id*time*.17)
generate double w=.5+mod(_n,17)/10
foreach design in staggered singleton common {
    replace g=cond(state<=2,4,cond(state<=4,6,0))
    if "`design'"=="singleton" replace g=0 if inlist(state,2,4)
    if "`design'"=="common" replace g=4 if g>0
    local opts
    local opts adoption(staggered)
    if "`design'"=="common" local opts adoption(common)
    suite_didint y x1 x2, time(time) cluster(state) gvar(g) datamode(rcs) inference(jackknife) `opts'
    matrix D=e(delete_estimates)
    matrix S=e(deletion_support)
    assert rowsof(D)==20 & rowsof(S)==20 & colsof(S)==5
    assert e(jackknife_df)==19
    forvalues omit=1/20 {
        quietly suite_didint y x1 x2 if state!=`omit', time(time) cluster(state) gvar(g) datamode(rcs) inference(point) `opts'
        assert reldif(e(estimate),D[`omit',1])<1e-10
        assert e(n_cells_used)==S[`omit',4]
        assert S[`omit',3]==0
    }
}
display "PREPARED_DIDINT_REGRESSION_PASS"
