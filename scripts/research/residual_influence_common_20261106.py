"""Shared residual diagnostics and prespecified sensitivity calculations.

No observations are removed by a diagnostic threshold. Extended diagnostics are
executed only after the owner's response to the pending method question.
"""
import itertools
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.oneway import anova_oneway
from statsmodels.stats.multitest import multipletests

GROUPS = ['ND', 'Aab+', 'T1D']


def regression_diagnostics(y, X, labels=None, meta=None, target=1, extended=False):
    """Return summary dict, observation table, deletion table, coefficient table.

    X must include its intercept and match the original fitted design. labels is
    a DataFrame (e.g. islet_id/case_id) with one row per observation. target is an
    integer column position or an X column name. Exact deletion coefficients use
    the ordinary OLS identity and are independently refit for the most influential
    row. A deletion with zero residual df is identified and supplies no test/CI.
    """
    meta = dict(meta or {})
    names = list(X.columns) if isinstance(X, pd.DataFrame) else [f'x{i}' for i in range(np.shape(X)[1])]
    target = names.index(target) if isinstance(target, str) else int(target)
    a = np.asarray(X, float); b = np.asarray(y, float)
    assert np.isfinite(a).all() and np.isfinite(b).all()
    n, p = a.shape; rank = int(np.linalg.matrix_rank(a)); df = n-rank
    assert rank == p and df > 0
    fit = sm.OLS(b, a).fit()
    fitted = np.asarray(fit.fittedvalues); residual = b-fitted
    constant = bool(np.ptp(b) <= 1e-12)
    sse = float(residual@residual); s2 = sse/df
    numerical_error = float(np.max(abs(fit.params-np.linalg.lstsq(a,b,rcond=None)[0])))
    summary = {**meta, 'n':n, 'parameters':p, 'rank':rank, 'residual_df':df,
               'response_constant':constant, 'target_term':names[target],
               'estimate':float(fit.params[target]), 'SE':float(fit.bse[target]),
               'lower':float(fit.conf_int()[target,0]), 'upper':float(fit.conf_int()[target,1]),
               'p_value':float(fit.pvalues[target]) if not constant else np.nan,
               'residual_rmse':float(np.sqrt(s2)), 'reconstruction_error':numerical_error,
               'extended_diagnostics':extended, 'shapiro_W':np.nan,'shapiro_p':np.nan}
    # With fewer than three residual df there is too little independent residual
    # information for a useful shape check, although the coefficients can exist.
    if not constant and df >= 3 and 3 <= n <= 5000:
        sw=stats.shapiro(residual)
        summary.update(shapiro_W=float(sw.statistic),shapiro_p=float(sw.pvalue))
    obs=pd.DataFrame(index=range(n)) if labels is None else labels.reset_index(drop=True).copy()
    assert len(obs)==n
    for k,v in meta.items():obs[k]=v
    obs['row_number']=np.arange(n);obs['observed']=b;obs['fitted']=fitted;obs['residual']=residual
    coefficients=pd.DataFrame({'term':names,'estimate':fit.params,'SE':fit.bse,
        'lower':fit.conf_int()[:,0],'upper':fit.conf_int()[:,1],
        'p_value':fit.pvalues if not constant else np.full(p,np.nan)})
    for k,v in meta.items():coefficients[k]=v
    if constant:
        # A constant response supplies an algebraic fitted coefficient, not
        # evidence of infinitely precise absence of an association.
        for key in ['SE','lower','upper','p_value']:summary[key]=np.nan
        coefficients[['SE','lower','upper','p_value']]=np.nan
    deletion=pd.DataFrame()
    if not extended:return summary,obs,deletion,coefficients
    pinv=np.linalg.pinv(a);leverage=np.einsum('ij,ji->i',a,pinv)
    remaining=1-leverage;safe=remaining>1e-10
    standardized=np.full(n,np.nan);cook=np.full(n,np.nan);external=np.full(n,np.nan)
    if not constant and s2>0:
        standardized[safe]=residual[safe]/np.sqrt(s2*remaining[safe])
        cook[safe]=standardized[safe]**2*leverage[safe]/(p*remaining[safe])
        if df>1:
            deleted_s2=(sse-residual[safe]**2/remaining[safe])/(df-1)
            valid=deleted_s2>max(sse,1)*1e-14
            idx=np.flatnonzero(safe)[valid]
            external[idx]=residual[idx]/np.sqrt(deleted_s2[valid]*remaining[idx])
    obs['leverage']=leverage;obs['standardized_residual']=standardized
    obs['externally_studentized_residual']=external;obs['cooks_distance']=cook
    obs['leverage_reference']=2*p/n;obs['cook_reference']=4/n
    obs['leverage_flag']=leverage>2*p/n;obs['cook_flag']=cook>4/n
    # Deletion is a diagnostic only. No reduced set replaces the original fit.
    deleted=np.full(n,np.nan)
    deleted[safe]=fit.params[target]-pinv[target,safe]*residual[safe]/remaining[safe]
    deletion=obs[[c for c in obs if c not in ['observed','fitted','residual','standardized_residual','externally_studentized_residual']]].copy()
    deletion['full_estimate']=fit.params[target];deletion['deleted_estimate']=deleted
    deletion['coefficient_change']=deleted-fit.params[target]
    deletion['deleted_residual_df']=df-1
    deletion['coefficient_identifiable']=safe
    deletion['full_design_identifiable_after_deletion']=safe
    deletion['deletion_inference_available']=safe & (df>1) & (not constant)
    deletion['sign_changed']=(np.sign(deleted)!=np.sign(fit.params[target])) & np.isfinite(deleted)
    hc=fit.get_robustcov_results(cov_type='HC3',use_t=True) if not constant and safe.all() else None
    if hc is not None:
        coefficients['HC3_SE']=hc.bse;coefficients['HC3_lower']=hc.conf_int()[:,0]
        coefficients['HC3_upper']=hc.conf_int()[:,1];coefficients['HC3_p']=hc.pvalues
        # Independent sandwich calculation verifies robust covariance.
        weights=residual**2/remaining**2
        independent=(pinv*weights)@pinv.T
        summary['HC3_covariance_error']=float(np.max(abs(independent-hc.cov_params())))
        summary.update(HC3_SE=float(hc.bse[target]),HC3_lower=float(hc.conf_int()[target,0]),
                       HC3_upper=float(hc.conf_int()[target,1]),HC3_p=float(hc.pvalues[target]))
    summary.update(max_leverage=float(leverage.max()),n_leverage_flags=int(obs.leverage_flag.sum()),
                   n_cook_flags=int(obs.cook_flag.sum()),max_cooks_distance=float(np.nanmax(cook)) if np.isfinite(cook).any() else np.nan,
                   deletion_inference_unavailable=int((~deletion.deletion_inference_available).sum()),
                   deletion_min=float(np.nanmin(deleted)) if safe.any() else np.nan,
                   deletion_max=float(np.nanmax(deleted)) if safe.any() else np.nan,
                   deletion_sign_changes=int(deletion.sign_changed.sum()))
    if safe.any():
        idx=int(np.nanargmax(abs(deleted-fit.params[target])))
        keep=np.arange(n)!=idx
        refit=np.linalg.lstsq(a[keep],b[keep],rcond=None)[0][target]
        error=abs(refit-deleted[idx]);summary['max_change_deletion_refit_error']=float(error)
        assert np.isclose(refit,deleted[idx],rtol=2e-7,atol=1e-7),(meta,refit,deleted[idx])
    return summary,obs,deletion,coefficients


def donor_tests(values, meta=None, group_col='donor_status', value_col='value'):
    """Classical and rank companion tests, without switching by observed p.

    Rank comparisons assess distributions/ranks (signed-rank additionally assumes
    symmetric differences), so they are companions rather than replacement tests
    of the arithmetic mean. No unavailable test is converted to p=1.
    """
    meta=dict(meta or {});rows=[]
    samples={g:values.loc[values[group_col].eq(g),value_col].dropna().to_numpy(float) for g in GROUPS}
    def add(test,comparison,p,statistic,n,**kwargs):
        if np.isfinite(p) and np.isfinite(statistic):
            rows.append({**meta,'test':test,'comparison':comparison,'n_donors':n,
                         'p_value':float(p),'statistic':float(statistic),**kwargs})
    nonempty=[x for x in samples.values() if len(x)]
    if len(nonempty)==3 and all(len(x)>=2 for x in nonempty):
        if all(np.var(x,ddof=1)>0 for x in nonempty):
            w=anova_oneway(nonempty,use_var='unequal')
            add('Welch ANOVA','ND vs Aab+ vs T1D',w.pvalue,w.statistic,sum(map(len,nonempty)),df1=w.df_num,df2=w.df_denom,kind='omnibus')
        if np.ptp(np.concatenate(nonempty))>0:
            k=stats.kruskal(*nonempty)
            add('Kruskal-Wallis','ND vs Aab+ vs T1D',k.pvalue,k.statistic,sum(map(len,nonempty)),df1=2,kind='omnibus')
    for g,x in samples.items():
        if len(x)<2:continue
        if np.std(x,ddof=1)>0:
            t=stats.ttest_1samp(x,0);ci=t.confidence_interval()
            add('One-sample t-test',g+' versus zero',t.pvalue,t.statistic,len(x),estimate=float(x.mean()),lower=ci.low,upper=ci.high,df2=t.df,group_1=g,kind='within')
        if np.any(x!=0):
            # Enumerate the exact signed-rank distribution for these small donor
            # samples, including average ranks for ties and omission of zeros.
            nz=x[x!=0]
            if len(nz)<=20:
                ranks=stats.rankdata(abs(nz));positive=float(ranks[nz>0].sum());total=float(ranks.sum())
                observed=min(positive,total-positive);sums=np.array([0.])
                for rank_value in ranks:sums=np.r_[sums,sums+rank_value]
                p_rank=float(np.mean(np.minimum(sums,total-sums)<=observed+1e-12))
                statistic=observed;method='Exact signed-rank distribution; zero differences omitted'
            else:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore');w=stats.wilcoxon(x,zero_method='wilcox',correction=False,method='approx')
                p_rank=float(w.pvalue);statistic=float(w.statistic);method='Normal approximation'
            add('Wilcoxon signed-rank',g+' versus zero',p_rank,statistic,len(x),median=float(np.median(x)),group_1=g,kind='within',rank_method=method,n_nonzero=len(nz))
    for g,h in itertools.combinations(GROUPS,2):
        x,y=samples[g],samples[h]
        if min(len(x),len(y))<2:continue
        if np.var(x,ddof=1)+np.var(y,ddof=1)>0:
            t=stats.ttest_ind(x,y,equal_var=False);ci=t.confidence_interval()
            add('Welch t-test',g+' minus '+h,t.pvalue,t.statistic,len(x)+len(y),estimate=float(x.mean()-y.mean()),lower=ci.low,upper=ci.high,df2=t.df,group_1=g,group_2=h,kind='pair')
        method='exact' if len(np.unique(np.r_[x,y]))==len(x)+len(y) and min(len(x),len(y))<=8 else 'asymptotic'
        u=stats.mannwhitneyu(x,y,alternative='two-sided',method=method)
        add('Mann-Whitney U',g+' versus '+h,u.pvalue,u.statistic,len(x)+len(y),median_difference=float(np.median(x)-np.median(y)),group_1=g,group_2=h,kind='pair',rank_method=method)
    return pd.DataFrame(rows)


def donor_distribution_checks(values, meta=None, group_col='donor_status', value_col='value'):
    meta=dict(meta or {});rows=[];samples=[]
    for group,d in values.groupby(group_col):
        x=d[value_col].dropna().to_numpy(float);samples.append(x)
        rec={**meta,'donor_status':group,'n_donors':len(x),'minimum':float(x.min()),'maximum':float(x.max()),
             'mean':float(x.mean()),'median':float(np.median(x)),'SD':float(np.std(x,ddof=1)) if len(x)>1 else np.nan,
             'shapiro_W':np.nan,'shapiro_p':np.nan}
        if 3<=len(x)<=5000 and np.ptp(x)>0:
            s=stats.shapiro(x);rec.update(shapiro_W=float(s.statistic),shapiro_p=float(s.pvalue))
        rows.append(rec)
    if len(samples)>1 and all(len(x)>1 and np.var(x,ddof=1)>0 for x in samples):
        b=stats.bartlett(*samples)
        rows.append({**meta,'donor_status':'Across groups','n_donors':sum(map(len,samples)),
                     'bartlett_statistic':float(b.statistic),'bartlett_p':float(b.pvalue)})
    return pd.DataFrame(rows)


def donor_deletion_tests(values, meta=None):
    rows=[]
    assert values.case_id.is_unique
    for case in values.case_id:
        d=values.loc[values.case_id.ne(case)]
        tests=donor_tests(d,dict(meta or {},omitted_case_id=str(case),omitted_group=values.loc[values.case_id.eq(case),'donor_status'].iloc[0]))
        rows.append(tests)
    return pd.concat(rows,ignore_index=True) if rows else pd.DataFrame()


def planned_bh(pvalues, slots):
    a=np.asarray(pvalues,float);assert np.isfinite(a).all() and len(a)<=slots
    return multipletests(np.r_[a,np.ones(slots-len(a))],method='fdr_bh')[1][:len(a)]
