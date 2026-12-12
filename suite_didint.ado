*! Native suite development adapter 0.1.0, 29sep2026
program define suite_didint, eclass sortpreserve
    version 16.0
    syntax varlist(numeric min=1) [if] [in], TIME(varname numeric) CLuster(varname) ///
        [GVAR(varname numeric) TREATment(varname numeric) IVAR(varname) ///
        DATAMode(string) INference(string) ASSIGNments(name) ///
        REPS(integer 999) SEED(integer 0) EXACT NULL(real 0) CCC(string) ADOption(string)]
    if "`adoption'"=="" local adoption auto
    if !inlist("`adoption'","auto","common","staggered") exit 198
    local adoptioncode=cond("`adoption'"=="auto",0,cond("`adoption'"=="common",1,2))
    if "`gvar'" == "" & "`treatment'" == "" {
        di as error "INVALID_INPUT: supply gvar or treatment"
        exit 198
    }
    if "`ccc'" != "" & "`ccc'" != "int" {
        di as error "UNSUPPORTED: Stata adapter currently supports CCC int only"
        exit 198
    }
    if "`datamode'" == "" | "`datamode'" == "auto" {
        if "`ivar'" == "" local datamode rcs
        else local datamode panel
    }
    if !inlist("`datamode'","panel","rcs") {
        di as error "INVALID_INPUT: datamode must be panel, rcs, or auto"
        exit 198
    }
    if "`datamode'" == "panel" & "`ivar'" == "" {
        di as error "UNSUPPORTED: panel requires ivar"
        exit 198
    }
    if "`inference'" == "" local inference point
    if "`inference'" == "standard" local inference native jackknife
    if "`inference'" == "full" local inference native jackknife ri_beta ri_t_native
    foreach method of local inference {
        if !inlist("`method'","point","native","jackknife","ri_beta","ri_t_native") {
            di as error "UNSUPPORTED: unknown inference method"
            exit 198
        }
    }
    if `reps' < 1 {
        di as error "INVALID_INPUT: reps must be positive"
        exit 198
    }
    marksample touse, novarlist
    quietly count if `touse' & missing(`cluster')
    if r(N) {
        di as error "INVALID_INPUT: missing cluster"
        exit 459
    }
    tempvar sid iid
    quietly egen long `sid' = group(`cluster') if `touse'
    local unitarg ""
    if "`ivar'" != "" {
        quietly count if `touse' & missing(`ivar')
        if r(N) exit 459
        quietly egen long `iid' = group(`ivar') if `touse'
        local unitarg `iid'
    }
    tempname RES DEL DRAWS CELLS REGCELLS ASSN b DIAG
    local rngstate = c(rngstate)
    quietly set seed `seed'
    local ex = ("`exact'" != "")
    capture noisily mata: _sdidint_run("`varlist'","`time'","`sid'","`gvar'", ///
        "`treatment'","`unitarg'","`touse'","`assignments'","`inference'", ///
        `reps',`ex',2,`null',"`RES'","`DEL'","`DRAWS'","`CELLS'","`ASSN'",`adoptioncode',"`REGCELLS'","`DIAG'")
    local rc = _rc
    quietly set rngstate `rngstate'
    if `rc' exit `rc'
    matrix `b' = `RES'[1,1]
    matrix colnames `b' = estimate
    quietly levelsof `cluster' if `touse', local(cluster_order)
    tempvar tagcell
    quietly egen byte `tagcell'=tag(`cluster' `time') if `touse'
    if "`gvar'"!="" quietly count if `tagcell'==1 & `gvar'>0 & `time'>=`gvar'
    else quietly count if `tagcell'==1 & `treatment'==1
    local eligible_count=r(N)
    ereturn post `b', esample(`touse')
    ereturn scalar estimate = `RES'[1,1]
    ereturn scalar N = `RES'[1,2]
    ereturn scalar N_clust = `RES'[1,3]
    ereturn scalar jackknife_se = `RES'[1,4]
    ereturn scalar jackknife_t = `RES'[1,5]
    ereturn scalar jackknife_p = `RES'[1,6]
    ereturn scalar jackknife_df = `RES'[1,7]
    ereturn scalar ri_beta_p = `RES'[1,8]
    ereturn scalar ri_beta_hits = `RES'[1,9]
    ereturn scalar ri_reps = `RES'[1,10]
    ereturn scalar jackknife_status = `RES'[1,11]
    ereturn scalar ri_beta_status = `RES'[1,12]
    ereturn scalar assignment_space = `RES'[1,13]
    ereturn scalar native_se = .
    ereturn scalar native_p = .
    ereturn scalar ri_t_native_p = .
    matrix colnames `CELLS' = cluster g t base estimate target_weight normalized_weight controls_used controls_eligible
    matrix colnames `DRAWS' = beta
    ereturn scalar n_cells_eligible=`eligible_count'
    if `RES'[1,14]==0 {
        ereturn scalar n_cells_used=rowsof(`CELLS')
        ereturn matrix att_st = `CELLS'
        ereturn local adoption "staggered"
    }
    else {
        matrix colnames `REGCELLS'=cluster time cell_weight standardized_outcome treatment coefficient_weight
        ereturn scalar n_cells_used=rowsof(`REGCELLS')
        ereturn scalar n_cells_eligible=rowsof(`REGCELLS')
        ereturn matrix regression_cells=`REGCELLS'
        ereturn local adoption "common"
    }
    ereturn matrix delete_estimates = `DEL'
    matrix colnames `DIAG'=cluster_index estimate failed remaining_terms support_changed
    ereturn matrix deletion_support = `DIAG'
    ereturn matrix ri_statistics = `DRAWS'
    ereturn matrix assignments = `ASSN'
    ereturn local cmd suite_didint
    ereturn local estimator_version "0.1.0"
    ereturn local cluster_order `"`cluster_order'"'
    ereturn local native_method "UNSUPPORTED"
    ereturn local data_mode "`datamode'"
    ereturn local target_label "ATT(s,t)-first; target-cell size weights"
    if `RES'[1,14]==1 ereturn local target_label "Common-adoption group-period regression ATT; cell-count weights"
    ereturn local support_policy "estimable state-year contrasts and control comparisons"
    ereturn local covariate_mode "target-standardized CCC int"
    ereturn local status "PASS"
    di as text "DIDINT estimate: " as result %12.8g e(estimate)
end

version 16.0
mata:
void _sdidint_fail(string scalar message)
{
    errprintf("%s\n", message)
    _error(3498)
}


struct _sdidint_moments {
    real scalar K
    real colvector times,n,means
    real matrix xbar,coef,nullspace,delta
}

struct _sdidint_moments scalar _sdidint_prepare(real colvector y, real matrix X,
    real colvector s, real colvector ti, real colvector times, real colvector a, real scalar kind)
{
    struct _sdidint_moments scalar P
    real scalar G,T,q,h,j,i,t,b,preid,postid,c
    real colvector keys,ord,ix,block,cohorts
    real matrix ranges,Z,inverse,fit
    real rowvector test
    G=rows(a); T=rows(times); q=1+cols(X)
    P.K=cols(X); P.times=times
    P.n=J(G*T,1,0); P.means=J(G*T,1,.)
    P.xbar=P.coef=J(G*T,q,0); P.nullspace=J(G*T*q,q,0)
    P.delta=J(G*T,T,.)
    keys=(s:-1)*T+ti; ord=order((keys,(1::rows(keys))),(1,2)); ranges=panelsetup(keys[ord],1)
    fit=J(G*T,2,.)
    for(h=1;h<=rows(ranges);h++) {
        ix=ord[|ranges[h,1]\ranges[h,2]|]; j=keys[ix[1]]
        fit[j,.]=ranges[h,.]; P.n[j]=rows(ix); P.means[j]=mean(y[ix])
        if(kind==2) {
            Z=(J(rows(ix),1,1),X[ix,.]); inverse=pinv(Z)
            P.coef[j,.]=(inverse*y[ix])'; P.xbar[j,.]=mean(Z)
            block=((j-1)*q+1::j*q); P.nullspace[block,.]=I(q)-inverse*Z
        }
    }
    if(kind==1 | !P.K) {
        cohorts=uniqrows(sort(select(a,a:>0),1))
        for(c=1;c<=rows(cohorts);c++) {
            ix=selectindex(times:<cohorts[c]); if(!rows(ix)) continue
            b=ix[rows(ix)]
            for(t=b+1;t<=T;t++) for(i=1;i<=G;i++) {
                preid=(i-1)*T+b; postid=(i-1)*T+t
                if(!P.n[preid] | !P.n[postid]) continue
                if(!P.K) P.delta[i+(t-1)*G,b]=P.means[postid]-P.means[preid]
                else {
                    ix=(ord[|fit[preid,1]\fit[preid,2]|]\ord[|fit[postid,1]\fit[postid,2]|])
                    Z=(J(rows(ix),1,1),ti[ix]:==t,X[ix,.]); inverse=pinv(Z)
                    test=I(cols(Z))[2,.]
                    if(max(abs(test-inverse[2,.]*Z))<=1e-9) P.delta[i+(t-1)*G,b]=inverse[2,.]*y[ix]
                }
            }
        }
    }
    return(P)
}

real matrix _sdidint_prepared_cells(struct _sdidint_moments scalar P, real colvector a, real scalar kind, real scalar omit)
{
    real scalar G,T,q,j,t,c,b,i,h,postid,preid,weight,effect
    real colvector times, active, controls, cohorts, orderidx, keys, ix, block, treated
    real colvector n, means, delta, usable, cw
    real rowvector target, test
    real matrix ranges, Z, fit, inverse, coef, nullspace, localmean, result
    G=rows(a); T=rows(P.times); q=1+P.K
    times=P.times
    active=selectindex((1::G):!=omit)
    controls=select(active,a[active]:==0)
    cohorts=uniqrows(sort(select(a[active],a[active]:>0),1))
    result=J(0,8,.)
    if (!rows(controls) | !rows(cohorts)) return(result)
    n=P.n; means=P.means; localmean=P.xbar; coef=P.coef; nullspace=P.nullspace
    for (c=1;c<=rows(cohorts);c++) {
        ix=selectindex(times:<cohorts[c])
        if (!rows(ix)) continue
        b=ix[rows(ix)]
        treated=select(active,a[active]:==cohorts[c])
        for (t=1;t<=T;t++) {
            if (times[t]<cohorts[c]) continue
            delta=J(G,1,.)
            if (kind==1 | !P.K) {
                for (h=1;h<=rows(active);h++) {
                    i=active[h]; delta[i]=P.delta[i+(t-1)*G,b]
                }
            }
            for (h=1;h<=rows(treated);h++) {
                i=treated[h]; postid=(i-1)*T+t; preid=(i-1)*T+b
                if (!n[preid] | !n[postid]) continue
                if (kind==2 & P.K>0) {
                    target=localmean[postid,.]
                    delta=J(G,1,.)
                    ix=(i\controls)
                    for (j=1;j<=rows(ix);j++) {
                        preid=(ix[j]-1)*T+b; postid=(ix[j]-1)*T+t
                        if (!n[preid] | !n[postid]) continue
                        if (max(abs(target*nullspace[| (preid-1)*q+1,1 \ preid*q,q |]))>1e-9*max((1,max(abs(target))))) continue
                        if (max(abs(target*nullspace[| (postid-1)*q+1,1 \ postid*q,q |]))>1e-9*max((1,max(abs(target))))) continue
                        delta[ix[j]]=target*(coef[postid,.]-coef[preid,.])'
                    }
                }
                if (delta[i]>=.) continue
                usable=select(controls,delta[controls]:<.)
                if (!rows(usable)) continue
                cw=n[(usable:-1)*T:+t]+n[(usable:-1)*T:+b]
                effect=delta[i]-sum(cw:*delta[usable])/sum(cw)
                weight=n[(i-1)*T+t]
                result=result\(i,cohorts[c],times[t],times[b],effect,weight,rows(usable),rows(controls))
            }
        }
    }
    return(result)
}

real matrix _sdidint_prepared_common(struct _sdidint_moments scalar P, real colvector a, real scalar omit)
{
    real scalar G,T,q,h,i,t,j,c,den,total
    real colvector times,active,cohorts,ix,n,ownn,timen,w,d,dr,loading,rw,sums,period,region
    real matrix coef,xbar,nullspace,Z,inverse,own,bytime,out,targets,wgrid,dgrid,schur
    real rowvector pooled,target
    G=rows(a); T=rows(P.times); q=1+P.K
    times=P.times
    active=selectindex((1::G):!=omit)
    cohorts=uniqrows(sort(select(a[active],a[active]:>0),1))
    if(rows(cohorts)!=1 | !sum(a[active]:==0)) return(J(0,6,.))
    n=P.n; coef=P.coef; xbar=P.xbar
    nullspace=P.nullspace
    own=J(G,q,0); bytime=J(T,q,0); pooled=J(1,q,0)
    ownn=J(G,1,0); timen=J(T,1,0)
    for(h=1;h<=rows(active);h++) for(t=1;t<=T;t++) {
        i=active[h]; c=(i-1)*T+t
        if(!n[c]) continue
        if(a[i]>0 & times[t]>=cohorts[1]) {
            own[i,.]=own[i,.]+n[c]*xbar[c,.]; ownn[i]=ownn[i]+n[c]
            bytime[t,.]=bytime[t,.]+n[c]*xbar[c,.]; timen[t]=timen[t]+n[c]
            pooled=pooled+n[c]*xbar[c,.]
        }
    }
    total=sum(ownn)
    if(!total) return(J(0,6,.))
    pooled=pooled/total
    for(i=1;i<=G;i++) own[i,.]=ownn[i]>0 ? own[i,.]/ownn[i] : pooled
    for(t=1;t<=T;t++) bytime[t,.]=timen[t]>0 ? bytime[t,.]/timen[t] : pooled
    out=J(0,6,.); targets=J(0,q,.)
    wgrid=dgrid=J(G,T,0)
    for(h=1;h<=rows(active);h++) for(t=1;t<=T;t++) {
        i=active[h]; c=(i-1)*T+t
        if(!n[c]) continue
        if(a[i]>0) target=times[t]>=cohorts[1] ? xbar[c,.] : own[i,.]
        else target=times[t]>=cohorts[1] ? bytime[t,.] : pooled
        out=out\(i,times[t],n[c],target*coef[c,.]',a[i]>0 & times[t]>=cohorts[1],c)
        wgrid[i,t]=n[c]; dgrid[i,t]=a[i]>0 & times[t]>=cohorts[1]
        targets=targets\target
    }
    w=out[,3]; d=out[,5]
    rw=J(G,1,0); ix=selectindex(rowsum(wgrid):>0)
    rw[ix]=1:/rowsum(wgrid)[ix]
    sums=rowsum(wgrid:*dgrid)
    schur=diag(colsum(wgrid)')-wgrid'*(wgrid:*rw)
    period=pinv(schur)*(colsum(wgrid:*dgrid)'-wgrid'*(rw:*sums))
    region=rw:*(sums-wgrid*period)
    dr=J(rows(out),1,.)
    for(j=1;j<=rows(out);j++) {
        c=out[j,6]; t=mod(c-1,T)+1
        dr[j]=d[j]-region[out[j,1]]-period[t]
    }
    den=sum(w:*dr:*d)
    if(den<=1e-11*sum(w:*d) | den>=.) return(J(0,6,.))
    loading=w:*dr/den
    for(j=1;j<=rows(out);j++) {
        c=out[j,6]; target=loading[j]*targets[j,.]
        if(max(abs(target*nullspace[|(c-1)*q+1,1\c*q,q|]))>1e-9*max((1,max(abs(target))))) return(J(0,6,.))
    }
    out[,6]=loading
    return(out)
}

real matrix _sdidint_prepared_result(struct _sdidint_moments scalar P,
    real colvector a, real scalar kind, real scalar omit, real scalar adoption,real matrix keys)
{
    real matrix r
    if(kind==2 & _sdidint_common_mode(a,adoption)) {
        r=_sdidint_prepared_common(P,a,omit)
        keys=r[,1..2]
        if(!rows(r)) return((.,0))
        return((sum(r[,4]:*r[,6]),rows(r)))
    }
    r=_sdidint_prepared_cells(P,a,kind,omit)
    keys=r[,1..4]
    if(!rows(r)) return((.,0))
    return((sum(r[,5]:*r[,6])/sum(r[,6]),rows(r)))
}

real matrix _sdidint_cells(real colvector y, real matrix X, real colvector s,
    real colvector ti, real colvector times, real colvector a,
    real scalar kind, real scalar omit)
{
    real scalar G,T,q,j,t,c,b,i,h,postid,preid,weight,effect
    real colvector active, controls, cohorts, orderidx, keys, ix, block, treated
    real colvector n, means, delta, usable, cw
    real rowvector target, test
    real matrix ranges, Z, fit, inverse, coef, nullspace, localmean, result
    G=rows(a); T=rows(times); q=1+cols(X)
    active=selectindex((1::G):!=omit)
    controls=select(active,a[active]:==0)
    cohorts=uniqrows(sort(select(a[active],a[active]:>0),1))
    result=J(0,8,.)
    if (!rows(controls) | !rows(cohorts)) return(result)
    keys=(s:-1)*T+ti
    orderidx=order(keys,1)
    ranges=panelsetup(keys[orderidx],1)
    n=J(G*T,1,0); means=J(G*T,1,.)
    localmean=coef=J(G*T,q,0)
    nullspace=J(G*T*q,q,0)
    // Store the sample slice and, for standardization, the unidentified directions.
    fit=J(G*T,2,.)
    for (h=1;h<=rows(ranges);h++) {
        ix=orderidx[|ranges[h,1]\ranges[h,2]|]
        j=keys[ix[1]]
        fit[j,.]=ranges[h,.]; n[j]=rows(ix); means[j]=mean(y[ix])
        if (kind==2 & cols(X)>0) {
            Z=(J(rows(ix),1,1),X[ix,.])
            inverse=pinv(Z)
            coef[j,.]=(inverse*y[ix])'
            localmean[j,.]=mean(Z)
            block=((j-1)*q+1::j*q)
            nullspace[block,.]=I(q)-inverse*Z
        }
    }
    for (c=1;c<=rows(cohorts);c++) {
        ix=selectindex(times:<cohorts[c])
        if (!rows(ix)) continue
        b=ix[rows(ix)]
        treated=select(active,a[active]:==cohorts[c])
        for (t=1;t<=T;t++) {
            if (times[t]<cohorts[c]) continue
            delta=J(G,1,.)
            if (kind==1 | !cols(X)) {
                for (h=1;h<=rows(active);h++) {
                    i=active[h]; preid=(i-1)*T+b; postid=(i-1)*T+t
                    if (!n[preid] | !n[postid]) continue
                    if (!cols(X)) delta[i]=means[postid]-means[preid]
                    else {
                        ix=(orderidx[|fit[preid,1]\fit[preid,2]|]\orderidx[|fit[postid,1]\fit[postid,2]|])
                        Z=(J(rows(ix),1,1),ti[ix]:==t,X[ix,.])
                        inverse=pinv(Z)
                        test=I(cols(Z))[2,.]
                        if (max(abs(test-inverse[2,.]*Z))<=1e-9)
                            delta[i]=inverse[2,.]*y[ix]
                    }
                }
            }
            for (h=1;h<=rows(treated);h++) {
                i=treated[h]; postid=(i-1)*T+t; preid=(i-1)*T+b
                if (!n[preid] | !n[postid]) continue
                if (kind==2 & cols(X)>0) {
                    target=localmean[postid,.]
                    delta=J(G,1,.)
                    ix=(i\controls)
                    for (j=1;j<=rows(ix);j++) {
                        preid=(ix[j]-1)*T+b; postid=(ix[j]-1)*T+t
                        if (!n[preid] | !n[postid]) continue
                        if (max(abs(target*nullspace[| (preid-1)*q+1,1 \ preid*q,q |]))>1e-9*max((1,max(abs(target))))) continue
                        if (max(abs(target*nullspace[| (postid-1)*q+1,1 \ postid*q,q |]))>1e-9*max((1,max(abs(target))))) continue
                        delta[ix[j]]=target*(coef[postid,.]-coef[preid,.])'
                    }
                }
                if (delta[i]>=.) continue
                usable=select(controls,delta[controls]:<.)
                if (!rows(usable)) continue
                cw=n[(usable:-1)*T:+t]+n[(usable:-1)*T:+b]
                effect=delta[i]-sum(cw:*delta[usable])/sum(cw)
                weight=n[(i-1)*T+t]
                result=result\(i,cohorts[c],times[t],times[b],effect,weight,rows(usable),rows(controls))
            }
        }
    }
    return(result)
}

real scalar _sdidint_common_mode(real colvector a, real scalar adoption)
{
    return(adoption==1 | (adoption==0 & rows(uniqrows(sort(select(a,a:>0),1)))==1))
}

real matrix _sdidint_common(real colvector y, real matrix X, real colvector s,
    real colvector ti, real colvector times, real colvector a, real scalar omit)
{
    real scalar G,T,q,h,i,t,j,c,den,total
    real colvector active,cohorts,ix,n,ownn,timen,w,d,dr,loading,rw,sums,period,region
    real matrix coef,xbar,nullspace,Z,inverse,own,bytime,out,targets,wgrid,dgrid,schur
    real rowvector pooled,target
    G=rows(a); T=rows(times); q=1+cols(X)
    active=selectindex((1::G):!=omit)
    cohorts=uniqrows(sort(select(a[active],a[active]:>0),1))
    if(rows(cohorts)!=1 | !sum(a[active]:==0)) return(J(0,6,.))
    n=J(G*T,1,0); coef=xbar=J(G*T,q,0)
    nullspace=J(G*T*q,q,0)
    own=J(G,q,0); bytime=J(T,q,0); pooled=J(1,q,0)
    ownn=J(G,1,0); timen=J(T,1,0)
    for(h=1;h<=rows(active);h++) for(t=1;t<=T;t++) {
        i=active[h]; c=(i-1)*T+t
        ix=selectindex((s:==i):&(ti:==t))
        if(!rows(ix)) continue
        Z=(J(rows(ix),1,1),X[ix,.]); inverse=pinv(Z)
        n[c]=rows(ix); coef[c,.]=(inverse*y[ix])'; xbar[c,.]=mean(Z)
        nullspace[|(c-1)*q+1,1\c*q,q|]=I(q)-inverse*Z
        if(a[i]>0 & times[t]>=cohorts[1]) {
            own[i,.]=own[i,.]+n[c]*xbar[c,.]; ownn[i]=ownn[i]+n[c]
            bytime[t,.]=bytime[t,.]+n[c]*xbar[c,.]; timen[t]=timen[t]+n[c]
            pooled=pooled+n[c]*xbar[c,.]
        }
    }
    total=sum(ownn)
    if(!total) return(J(0,6,.))
    pooled=pooled/total
    for(i=1;i<=G;i++) own[i,.]=ownn[i]>0 ? own[i,.]/ownn[i] : pooled
    for(t=1;t<=T;t++) bytime[t,.]=timen[t]>0 ? bytime[t,.]/timen[t] : pooled
    out=J(0,6,.); targets=J(0,q,.)
    wgrid=dgrid=J(G,T,0)
    for(h=1;h<=rows(active);h++) for(t=1;t<=T;t++) {
        i=active[h]; c=(i-1)*T+t
        if(!n[c]) continue
        if(a[i]>0) target=times[t]>=cohorts[1] ? xbar[c,.] : own[i,.]
        else target=times[t]>=cohorts[1] ? bytime[t,.] : pooled
        out=out\(i,times[t],n[c],target*coef[c,.]',a[i]>0 & times[t]>=cohorts[1],c)
        wgrid[i,t]=n[c]; dgrid[i,t]=a[i]>0 & times[t]>=cohorts[1]
        targets=targets\target
    }
    w=out[,3]; d=out[,5]
    rw=J(G,1,0); ix=selectindex(rowsum(wgrid):>0)
    rw[ix]=1:/rowsum(wgrid)[ix]
    sums=rowsum(wgrid:*dgrid)
    schur=diag(colsum(wgrid)')-wgrid'*(wgrid:*rw)
    period=pinv(schur)*(colsum(wgrid:*dgrid)'-wgrid'*(rw:*sums))
    region=rw:*(sums-wgrid*period)
    dr=J(rows(out),1,.)
    for(j=1;j<=rows(out);j++) {
        c=out[j,6]; t=mod(c-1,T)+1
        dr[j]=d[j]-region[out[j,1]]-period[t]
    }
    den=sum(w:*dr:*d)
    if(den<=1e-11*sum(w:*d) | den>=.) return(J(0,6,.))
    loading=w:*dr/den
    for(j=1;j<=rows(out);j++) {
        c=out[j,6]; target=loading[j]*targets[j,.]
        if(max(abs(target*nullspace[|(c-1)*q+1,1\c*q,q|]))>1e-9*max((1,max(abs(target))))) return(J(0,6,.))
    }
    out[,6]=loading
    return(out)
}

real scalar _sdidint_point(real colvector y, real matrix X, real colvector s,
    real colvector ti, real colvector times, real colvector a,
    real scalar kind, real scalar omit, real scalar adoption)
{
    real matrix r
    if(kind==2 & _sdidint_common_mode(a,adoption)) {
        r=_sdidint_common(y,X,s,ti,times,a,omit)
        if(!rows(r)) return(.)
        return(sum(r[,4]:*r[,6]))
    }
    r=_sdidint_cells(y,X,s,ti,times,a,kind,omit)
    if (rows(r)==0) return(.)
    return(sum(r[,5]:*r[,6])/sum(r[,6]))
}

real rowvector _sdidint_jk(real colvector y, real matrix X, real colvector s,
    real colvector ti, real colvector times, real colvector a,
    real scalar kind, real scalar null, real scalar adoption)
{
    real scalar G,i,est,se,stat,p,status
    real colvector deleted
    G=rows(a); deleted=J(G,1,.)
    est=_sdidint_point(y,X,s,ti,times,a,kind,0,adoption)
    for (i=1;i<=G;i++) deleted[i]=_sdidint_point(y,X,s,ti,times,a,kind,i,adoption)
    se=stat=p=.; status=1
    if (!any(deleted:>=.)) {
        se=sqrt((G-1)/G*sum((deleted:-mean(deleted)):^2))
        if (se<=64*2.220446049250313e-16*max((1,abs(est),max(abs(deleted))))) status=2
        else {
            stat=(est-null)/se
            p=2*ttail(G-1,abs(stat))
            status=0
        }
    }
    return((se,stat,p,status,deleted'))
}

real matrix _sdidint_draws(real colvector a, real scalar reps, real scalar exact)
{
    real scalar G,space,i,j,z,tmp,B,tries,count,duplicate
    real colvector labels,v,draw
    real matrix out
    G=rows(a); labels=uniqrows(sort(a,1))
    space=lngamma(G+1)
    for (i=1;i<=rows(labels);i++) space=space-lngamma(sum(a:==labels[i])+1)
    space=round(exp(space))
    B=min((reps,space-1))
    if (exact | reps>=space-1) {
        if (space>100000 | space>=.) _sdidint_fail("UNSUPPORTED: exact space exceeds 100000")
        out=J(space-1,G,.); count=0; v=sort(a,1)
        while (1) {
            if (any(v:!=a)) {
                count++
                out[count,.]=v'
            }
            i=G-1
            while (i>0) {
                if (v[i]<v[i+1]) break
                i--
            }
            if (i==0) break
            j=G
            while (v[j]<=v[i]) j--
            tmp=v[i]; v[i]=v[j]; v[j]=tmp
            i++; j=G
            while (i<j) {
                tmp=v[i]; v[i]=v[j]; v[j]=tmp
                i++; j--
            }
        }
        return(out)
    }
    if (B>100000) _sdidint_fail("UNSUPPORTED: draw budget exceeds 100000")
    out=J(B,G,.); count=tries=0
    while (count<B) {
        tries++
        if (tries>max((10000,100*B))) _sdidint_fail("NUMERICAL_FAILURE: sampling retry budget exhausted")
        draw=a[order(runiform(G,1),1)]
        if (all(draw:==a)) continue
        duplicate=0
        for (z=1;z<=count;z++) if (all(out[z,.]:==draw')) duplicate=1
        if (duplicate) continue
        count++; out[count,.]=draw'
    }
    return(out)
}

void _sdidint_run(string scalar vars, string scalar timevar, string scalar svar,
    string scalar gvar, string scalar dvar, string scalar ivar,
    string scalar touse, string scalar assname, string scalar inf,
    real scalar reps, real scalar exact, real scalar kind, real scalar null,
    string scalar resname, string scalar delname, string scalar drawname,
     string scalar cellname, string scalar assout, real scalar adoption, string scalar regname, string scalar diagname)
{
    struct _sdidint_moments scalar P
    real matrix result,diag,termkeys,fullkeys,YX,X,ass,cell,stats,check,regcells
    real colvector y,s,rawtime,times,ti,a,gv,dv,iv,ix,ds,pos,labels,ids
    real rowvector jk
    real scalar G,T,N,i,t,g,B,r,est,betap,bhits,tol,bstatus,space,common
    YX=st_data(.,tokens(vars),touse); y=YX[,1]
    N=rows(y)
    if (cols(YX)>1) X=YX[,2..cols(YX)]
    else X=J(N,0,.)
    s=st_data(.,svar,touse); rawtime=st_data(.,timevar,touse)
    if (N==0 | any(YX:>=.) | any(rawtime:>=.) | any(s:>=.))
        _sdidint_fail("INVALID_INPUT: empty sample or missing required values")
    G=max(s); times=uniqrows(sort(rawtime,1)); T=rows(times)
    ti=J(N,1,.)
    for (t=1;t<=T;t++) {
        ix=selectindex(rawtime:==times[t]); ti[ix]=J(rows(ix),1,t)
    }
    if (ivar!="") {
        iv=st_data(.,ivar,touse); ids=uniqrows(sort(iv,1))
        if (any(iv:>=.)) _sdidint_fail("INVALID_INPUT: missing unit")
        for (i=1;i<=rows(ids);i++) {
            ix=selectindex(iv:==ids[i])
            if (rows(uniqrows(sort(s[ix],1)))!=1 | rows(uniqrows(sort(ti[ix],1)))!=rows(ix))
                _sdidint_fail("INVALID_INPUT: duplicate unit-time or unit changes cluster")
        }
    }
    if (gvar!="") gv=st_data(.,gvar,touse)
    if (dvar!="") dv=st_data(.,dvar,touse)
    a=J(G,1,0)
    for (i=1;i<=G;i++) {
        ix=selectindex(s:==i)
        if (gvar!="") {
            if (any(gv[ix]:>=.) | any(gv[ix]:<0) | min(gv[ix])!=max(gv[ix]))
                _sdidint_fail("INVALID_INPUT: gvar not cluster-constant, finite, nonnegative")
            a[i]=gv[ix[1]]
        }
        ds=J(T,1,0)
        for (t=1;t<=T;t++) {
            ix=selectindex((s:==i):&(ti:==t))
            if (rows(ix)==0) {
                ds[t]=.
                continue
            }
            if (dvar!="") {
                if (any((dv[ix]:!=0):&(dv[ix]:!=1)) | min(dv[ix])!=max(dv[ix]))
                    _sdidint_fail("INVALID_INPUT: treatment must be binary and cell-constant")
                ds[t]=dv[ix[1]]
            }
        }
        if (dvar!="") {
            pos=selectindex(ds:<.)
            for (t=2;t<=rows(pos);t++) if (ds[pos[t]]<ds[pos[t-1]])
                _sdidint_fail("INVALID_INPUT: nonabsorbing treatment")
            if (gvar=="") {
                pos=selectindex(ds:==1)
                if (rows(pos)>0) a[i]=times[pos[1]]
            }
            else if (any(select(ds:!=((a[i]>0):&(times:>=a[i])),ds:<.)))
                _sdidint_fail("INVALID_INPUT: treatment disagrees with gvar")
        }
        if (a[i]>0 & (sum(times:<a[i])==0 | sum(times:>=a[i])==0))
            _sdidint_fail("IDENTIFICATION_FAILURE: cohort needs pre and post")
    }
    if (sum(a:>0)==0 | sum(a:==0)==0)
        _sdidint_fail("IDENTIFICATION_FAILURE: treated and never clusters required")
    P=_sdidint_prepare(y,X,s,ti,times,a,kind)
    common=kind==2 & _sdidint_common_mode(a,adoption)
    if(common) {
        regcells=_sdidint_prepared_common(P,a,0)
        if(!rows(regcells)) _sdidint_fail("IDENTIFICATION_FAILURE: common-adoption regression is unidentified")
        est=sum(regcells[,4]:*regcells[,6])
        cell=J(1,9,.)
    }
    else {
        cell=_sdidint_prepared_cells(P,a,kind,0)
        if (rows(cell)==0) _sdidint_fail("IDENTIFICATION_FAILURE: no estimable treated state-year comparison")
        est=sum(cell[,5]:*cell[,6])/sum(cell[,6])
        cell=(cell[,1..6],cell[,6]/sum(cell[,6]),cell[,7..8])
        regcells=J(1,6,.)
    }
    jk=J(1,4+G,.); betap=.; bhits=.; B=0
    bstatus=.
    if(common) fullkeys=regcells[,1..2]
    else fullkeys=cell[,1..4]
    diag=J(G,5,.)
    if (strpos(inf,"jackknife")) {
        for(i=1;i<=G;i++) {
            result=_sdidint_prepared_result(P,a,kind,i,adoption,termkeys)
            jk[4+i]=result[1,1]
            diag[i,.]=(i,result[1,1],result[1,1]>=.,result[1,2],rows(termkeys)!=rows(fullkeys))
            if(!diag[i,5]) diag[i,5]=any(termkeys:!=fullkeys)
        }
        jk[4]=1
        if(!hasmissing(jk[5..4+G])) {
            jk[1]=sqrt((G-1)/G*sum((jk[5..4+G]:-mean(jk[5..4+G]')):^2))
            if(jk[1]<=64*epsilon(1)*max((1,abs(est),max(abs(jk[5..4+G]))))) jk[4]=2
            else {
                jk[2]=(est-null)/jk[1]; jk[3]=2*ttail(G-1,abs(jk[2])); jk[4]=0
            }
        }
    }
    ass=J(1,G,.); stats=J(1,1,.)
    if (strpos(inf,"ri_beta")) {
        if (null!=0) _sdidint_fail("UNSUPPORTED: randomization supports zero null only")
        if (assname!="") ass=st_matrix(assname)
        else ass=_sdidint_draws(a,reps,exact)
        B=rows(ass)
        if (cols(ass)!=G | B<1 | any(ass:>=.))
            _sdidint_fail("INVALID_INPUT: assignments require finite B by G matrix")
        if (rows(uniqrows(sort(ass,1..G)))!=B)
            _sdidint_fail("INVALID_INPUT: duplicate assignment")
        for (r=1;r<=B;r++) {
            if (any(sort(ass[r,.]',1):!=sort(a,1)) | all(ass[r,.]':==a))
                _sdidint_fail("INVALID_INPUT: assignment counts changed or observed included")
        }
        stats=J(B,1,.)
        for (r=1;r<=B;r++) {
            result=_sdidint_prepared_result(P,ass[r,.]',kind,0,adoption,termkeys)
            stats[r,1]=result[1,1]
        }
        bhits=0; bstatus=0
        for (r=1;r<=B;r++) {
            tol=64*2.220446049250313e-16*max((1,abs(est),abs(stats[r,1])))
            if (stats[r,1]>=.) bstatus=1
            else if (abs(stats[r,1])>=abs(est)-tol) bhits++
        }
        if (bstatus==0) betap=(1+bhits)/(B+1)
        if (!strpos(inf,"ri_beta")) betap=bhits=bstatus=.
    }
    labels=uniqrows(sort(a,1)); space=lngamma(G+1)
    for (i=1;i<=rows(labels);i++) space=space-lngamma(sum(a:==labels[i])+1)
    space=round(exp(space))
    st_matrix(resname,(est,N,G,jk[1..3],G-1,betap,bhits,B,jk[4],bstatus,space,common))
    st_matrix(delname,jk[5..4+G]')
    st_matrix(diagname,diag)
    st_matrix(drawname,stats)
    st_matrix(cellname,cell)
    st_matrix(assout,ass)
    st_matrix(regname,regcells)
}
end
