#!/usr/bin/env python3
"""Current component-v2 donor Beta census, conditional coverage and C-peptide models."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import gzip
import json
import os

os.environ.setdefault('MPLCONFIGDIR','/tmp/app-h9-h10-20261104-mpl')

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shapely
from shapely.affinity import scale
from shapely.geometry import shape
import statsmodels.api as sm

import app_h9_h10_20261026 as approved
from h1_features_20261022 import PIXEL_UM


ROOT = Path(__file__).resolve().parents[2]
APP = ROOT / 'data/development/uniform-20donor-20261102-component-app-v2'
RUN = ROOT / 'output/app_hypotheses_20261104'
OUT = RUN / 'h9_h10'
CACHE = OUT / 'census'
META = APP / 'donor_metadata.csv'
H2_OBJECTS = RUN / 'h1_h4/data/h2_analysis_objects.csv'
H2_SLOPES = RUN / 'h1_h4/statistics/h2_donor_coefficients.csv'
SHARED = RUN / 'shared/objects.parquet'
GROUPS = approved.GROUPS
COLORS = approved.COLORS


def setup():
    CACHE.mkdir(parents=True, exist_ok=True)
    for family in ('h9','h10','profiles'):
        for name in ('data','figures'):
            (OUT / family / name).mkdir(parents=True, exist_ok=True)
    approved.OUT = OUT
    approved.MANIFEST.clear()
    plt.rcParams.update({'font.size':10, 'pdf.fonttype':42, 'svg.fonttype':'none',
                         'axes.spines.top':False, 'axes.spines.right':False})


def tissue_polygon(path):
    with gzip.open(path, 'rt') as src:
        features = json.load(src)['features']
    pieces = []
    for feature in features:
        cls = (feature['properties'].get('classification') or {}).get('name')
        if cls == 'Tissue':
            geom = shapely.make_valid(shape(feature['geometry']))
            pieces.append(shapely.make_valid(scale(geom, xfact=PIXEL_UM, yfact=PIXEL_UM, origin=(0,0))))
    assert pieces, path
    return shapely.union_all(pieces)


def measure_tissue(case):
    cell_path = APP / 'cell_types' / f'{case}.parquet'
    geometry_path = APP / 'gson' / f'{case:04d}.geojson.gz'
    cells = pd.read_parquet(cell_path, columns=['object_id','case_id','phenotype','x_um','y_um'])
    assert cells.object_id.is_unique and cells.case_id.astype(int).eq(case).all()
    tissue = tissue_polygon(geometry_path)
    shapely.prepare(tissue)
    beta = cells.loc[cells.phenotype.eq('Beta cell'), ['case_id','object_id','x_um','y_um']].copy()
    assert beta[['x_um','y_um']].notna().all().all()
    beta['inside_tissue'] = shapely.covers(tissue, shapely.points(beta[['x_um','y_um']].to_numpy()))
    beta.to_parquet(CACHE / f'{case}_served_beta_membership.parquet', index=False)
    immune_labels=json.loads((APP/'uniform_release.json').read_text())['label_groups']['immune']
    immune=cells.loc[cells.phenotype.isin(immune_labels),['object_id','x_um','y_um']].copy()
    immune['inside_tissue']=shapely.covers(tissue,shapely.points(immune[['x_um','y_um']].to_numpy()))
    immune[['object_id','inside_tissue']].to_parquet(CACHE/f'{case}_served_immune_membership.parquet',index=False)
    return {'case_id':case, 'n_served_cells':len(cells), 'n_served_beta':len(beta),
            'n_served_beta_in_tissue':int(beta.inside_tissue.sum()), 'tissue_area_mm2':tissue.area / 1e6,
            'cells_source':str(cell_path.relative_to(ROOT)), 'cells_sha256':approved.sha(cell_path),
            'geometry_source':str(geometry_path.relative_to(ROOT)), 'geometry_sha256':approved.sha(geometry_path)}


def precompute(workers):
    meta = pd.read_csv(META)
    cases = sorted(meta.case_id.tolist())
    assert len(cases) == len(set(cases)) == 20 and 78 not in cases
    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(measure_tissue, cases))
    preliminary = pd.DataFrame(rows)
    current = pd.read_csv(APP / 'census.csv').set_index('case_id').loc[cases]
    np.testing.assert_allclose(preliminary.tissue_area_mm2, current.tissue_area_mm2, rtol=1e-10)
    np.testing.assert_array_equal(preliminary.n_served_cells, current.analysed)
    preliminary.to_csv(CACHE / 'served_tissue_beta_census.csv', index=False)
    print(f'Bound {len(preliminary)} donor tissue geometries and {preliminary.n_served_cells.sum():,} current release cells.', flush=True)


def final_census():
    if not (RUN/'shared/edge/edge_manifest.json').is_file():
        raise FileNotFoundError('Current complete acquisition-edge manifest is required before final donor counting.')
    preliminary = pd.read_csv(CACHE / 'served_tissue_beta_census.csv')
    result = []
    bindings = []
    for row in preliminary.itertuples():
        edge_path = RUN / 'shared/edge/cells' / f'{row.case_id}.parquet'
        beta = pd.read_parquet(CACHE / f'{row.case_id}_served_beta_membership.parquet')
        edges = pd.read_parquet(edge_path, columns=['object_id','edge_analysis_eligible'])
        beta = beta.merge(edges, on='object_id', how='left', validate='one_to_one')
        assert beta.edge_analysis_eligible.notna().all(), f'{row.case_id}: Beta UUID missing from current edge table'
        eligible = beta.edge_analysis_eligible.astype(bool)
        sample = eligible & beta.inside_tissue
        n = int(sample.sum())
        immune=pd.read_parquet(CACHE/f'{row.case_id}_served_immune_membership.parquet')
        immune=immune.merge(edges,on='object_id',how='left',validate='one_to_one')
        assert immune.edge_analysis_eligible.notna().all()
        n_immune=int((immune.edge_analysis_eligible.astype(bool)&immune.inside_tissue).sum())
        result.append({'case_id':row.case_id, 'tissue_beta_count':n, 'tissue_area_mm2':row.tissue_area_mm2,
            'tissue_beta_density_mm2':n / row.tissue_area_mm2, 'n_current_served_beta':len(beta),
            'tissue_immune_count':n_immune,'tissue_immune_density_mm2':n_immune/row.tissue_area_mm2,
            'n_beta_in_tissue_before_edge_exclusion':int(beta.inside_tissue.sum()),
            'n_edge_excluded_beta_in_tissue':int((~eligible & beta.inside_tissue).sum()),
            'n_edge_eligible_beta_outside_tissue':int((eligible & ~beta.inside_tissue).sum())})
        bindings.append({'case_id':row.case_id, 'edge_source':str(edge_path.relative_to(ROOT)),
            'edge_sha256':approved.sha(edge_path), 'cells_sha256':row.cells_sha256, 'geometry_sha256':row.geometry_sha256})
    quantity = pd.DataFrame(result)
    for family in ('h9','h10'):
        quantity.to_csv(OUT / family / 'data/tissue_beta_quantity.csv', index=False)
    pd.DataFrame(bindings).to_csv(CACHE / 'source_bindings.csv', index=False)
    return quantity


def donor_inputs():
    quantity = final_census()
    meta = pd.read_csv(META)
    objects = pd.read_csv(H2_OBJECTS, low_memory=False)
    measured_immune=quantity.set_index('case_id').tissue_immune_density_mm2
    if 'tissue_immune_density_mm2' in objects:
        np.testing.assert_allclose(objects.tissue_immune_density_mm2,objects.case_id.map(measured_immune))
    objects['tissue_immune_density_mm2']=objects.case_id.map(measured_immune)
    slopes = pd.read_csv(H2_SLOPES)
    assert objects.islet_id.is_unique and slopes.case_id.is_unique
    objects['field_density'] = objects.get('field_density', objects.get('immune_density_field20_100_mm2'))
    assert objects.field_density.notna().all()
    cols = ['coliv_coverage_2um','immune_localization_fraction','n_immune_core','n_immune_peri','core_area_um2','peri_area_um2','tissue_immune_density_mm2']
    assert objects[cols].notna().all().all()
    summaries = objects.groupby(['case_id','donor_status'],as_index=False).agg(
        immune_exposed_objects=('islet_id','size'), mean_boundary_coverage=('coliv_coverage_2um','mean'),
        mean_immune_localization=('immune_localization_fraction','mean'), core_immune_cells=('n_immune_core','sum'))
    donors = meta.merge(quantity,on='case_id',validate='one_to_one').merge(summaries,on='case_id',validate='one_to_one')
    donors = donors.merge(slopes[['case_id','standardized_beta']].rename(columns={'standardized_beta':'coverage_core_immune_slope'}),on='case_id',how='left',validate='one_to_one')
    donors = donors.sort_values('case_id').reset_index(drop=True)
    assert donors.groupby('donor_status').size().to_dict() == {'ND':7,'Aab+':7,'T1D':6}
    assert donors.loc[donors.C_peptide_censored,'case_id'].tolist() == [6550]
    assert donors[approved.clinical.BASE+approved.clinical.COMPONENTS].notna().all().all()
    for family in ('h9','h10'):
        donors.to_csv(OUT / family / 'data/donor_inputs.csv',index=False)
    objects.to_csv(OUT / 'h9/data/analysis_objects.csv',index=False)
    slopes.to_csv(OUT / 'h9/data/source_donor_coefficients.csv',index=False)
    return donors, objects


def overlap(values, name, scope, rows):
    aab = values.loc[values.donor_status.eq('Aab+'),name].dropna()
    t1d = values.loc[values.donor_status.eq('T1D'),name].dropna()
    low, high = max(aab.min(),t1d.min()), min(aab.max(),t1d.max())
    rows.append({'variable':name,'scope':scope,'aab_min':aab.min(),'aab_max':aab.max(),
        't1d_min':t1d.min(),'t1d_max':t1d.max(),'common_low':low,'common_high':high,
        'aab_in_range':int(aab.between(low,high).sum()),'t1d_in_range':int(t1d.between(low,high).sum())})
    return low, high


def h9(donors,objects):
    folder = OUT / 'h9'
    data = folder / 'data'
    cohort = donors[donors.donor_status.isin(['Aab+','T1D']) & donors.coverage_core_immune_slope.notna()].copy()
    center = cohort.tissue_beta_density_mm2.mean()
    def design(q, extra=None):
        x = pd.DataFrame({'Intercept':1.,'Aab_minus_T1D':q.donor_status.eq('Aab+').astype(float),
            'beta_density_per_100':(q.tissue_beta_density_mm2-center)/100},index=q.index)
        if extra:
            x[extra] = (q[extra]-cohort[extra].mean())/cohort[extra].std()
        return x

    ranges = []
    low,high = overlap(cohort,'tissue_beta_density_mm2','donors',ranges)
    cohort['within_shared_beta_range'] = cohort.tissue_beta_density_mm2.between(low,high)
    shared = cohort[cohort.within_shared_beta_range].copy()
    cohort.to_csv(data/'conditional_donor_values.csv',index=False)
    shared.to_csv(data/'donors_in_common_beta_range.csv',index=False)
    for column in ['mean_boundary_coverage','mean_immune_localization','tissue_immune_density_mm2','age_years_npod']:
        overlap(cohort,column,'donors',ranges)
    subset = objects[objects.case_id.isin(shared.case_id)].copy()
    within = pd.Series(True,index=subset.index)
    for column in ['coliv_coverage_2um','field_density','n_immune_nearby']:
        limits = overlap(subset,column,'objects of shared-range donors',ranges)
        within &= subset[column].between(*limits)
    subset['within_joint_measured_ranges'] = within
    subset.to_csv(data/'objects_in_common_beta_range.csv',index=False)
    pd.DataFrame(ranges).to_csv(data/'overlap_ranges.csv',index=False)
    joint = subset.groupby(['case_id','donor_status'],as_index=False).agg(n_objects=('islet_id','size'),
        n_in_joint_ranges=('within_joint_measured_ranges','sum'),core_immune_cells=('n_immune_core','sum'))
    joint.to_csv(data/'joint_overlap_counts.csv',index=False)
    event_donors=joint[joint.n_in_joint_ranges.gt(0) & joint.core_immune_cells.gt(0)].case_id
    analysis = shared[shared.case_id.isin(event_donors)]
    x = design(analysis)
    rank = np.linalg.matrix_rank(x) if len(x) else 0
    residual_df = len(x)-rank
    available = len(analysis)>0 and rank==3 and residual_df>0
    primary = {'hypothesis':'H9','comparison':'Aab+ versus T1D adjusted H2 slope within shared Beta-quantity range',
        'test':'Donor linear-model group coefficient adjusted for sampled tissue Beta density','p_value':np.nan,
        'n_donors':len(analysis),'n_objects':int(subset.case_id.isin(analysis.case_id).sum()),
        'status':'computed' if available else 'unavailable_shared_range_donor_design'}
    models = {}
    contrasts = []
    for label,q,extra in [('shared_range',analysis,None),('all_Aab_T1D',cohort,None),('age_adjusted',cohort,'age_years_npod'),('regional_immune_adjusted',cohort,'tissue_immune_density_mm2')]:
        if label=='shared_range' and not available:
            continue
        fit = sm.OLS(q.coverage_core_immune_slope,design(q,extra)).fit()
        models[label]=fit
        ci = fit.conf_int().loc['Aab_minus_T1D']
        contrasts.append({'model':label,'contrast':'Aab+ minus T1D','estimate':fit.params.Aab_minus_T1D,
            'lower_95':ci.iloc[0],'upper_95':ci.iloc[1],'p_value':fit.pvalues.Aab_minus_T1D,
            'residual_df':fit.df_resid,'n_donors':len(q)})
        (data / f'{label}_model.txt').write_text(fit.summary().as_text()+'\n')
        if label=='shared_range':primary['p_value']=float(fit.pvalues.Aab_minus_T1D)
    results = pd.DataFrame(contrasts)
    results.to_csv(data/'adjusted_group_contrasts.csv',index=False)
    support = {'shared_beta_density_range':[low,high],'shared_donors':shared.case_id.tolist(),
        'eligible_shared_donors':analysis.case_id.tolist(),'shared_objects':len(subset),'joint_range_objects':int(within.sum()),
        'design_rank':int(rank),'residual_df':int(residual_df),'primary_status':primary['status']}
    if available:
        primary_row=results[results.model.eq('shared_range')].iloc[0]
        support['primary_estimate']=float(primary_row.estimate)
        support['primary_lower_95']=float(primary_row.lower_95)
        support['primary_upper_95']=float(primary_row.upper_95)
        support['primary_p_value']=float(primary_row.p_value)
    (folder/'technical_estimability.json').write_text(json.dumps(support,indent=2)+'\n')
    plot = donors[['case_id','donor_status','coverage_core_immune_slope','tissue_beta_density_mm2']]
    plot.to_csv(data/'donor_slopes.csv',index=False)
    fig,axes = plt.subplots(1,2,figsize=(11,4.6))
    lines=[]
    for i,group in enumerate(GROUPS):
        group_donors=plot[plot.donor_status.eq(group)].dropna(subset=['coverage_core_immune_slope'])
        values=group_donors.coverage_core_immune_slope
        axes[0].boxplot(values,positions=[i],widths=.4,showfliers=False,medianprops={'color':'black'})
        axes[0].scatter(i+np.linspace(-.08,.08,len(values)),values,s=36,color=COLORS[group],zorder=3)
        if group=='ND':continue
        z=cohort[cohort.donor_status.eq(group)]
        axes[1].scatter(z.tissue_beta_density_mm2,z.coverage_core_immune_slope,label=group,color=COLORS[group])
        z_shared=z[z.case_id.isin(analysis.case_id)]
        axes[1].scatter(z_shared.tissue_beta_density_mm2,z_shared.coverage_core_immune_slope,
            s=105,facecolors='none',edgecolors='black',linewidths=.9)
        line=pd.DataFrame({'tissue_beta_density_mm2':np.linspace(z.tissue_beta_density_mm2.min(),z.tissue_beta_density_mm2.max(),100),'donor_status':group})
        line['fitted_coefficient']=models['all_Aab_T1D'].predict(design(line))
        axes[1].plot(line.tissue_beta_density_mm2,line.fitted_coefficient,color=COLORS[group],lw=1.4)
        lines.append(line)
    pd.concat(lines).to_csv(data/'conditional_regression_lines.csv',index=False)
    if low<=high:axes[1].axvspan(low,high,color='#dddddd',alpha=.5,zorder=0)
    axes[0].set(xticks=range(3),xticklabels=GROUPS,xlabel='Disease state',ylabel='Adjusted coverage–immune-density coefficient')
    axes[1].set(xlabel='Tissue β-cell density (cells/mm²)',ylabel='Adjusted coverage–immune-density coefficient')
    axes[1].legend(frameon=False)
    for ax in axes:ax.axhline(0,color='#888888',ls='--',lw=.8)
    s=results[results.model.eq('all_Aab_T1D')].iloc[0]
    text=(f'Each point is one donor. The y-axis gives the current H2 within-donor coefficient relating nonvascular ColIV boundary coverage within ±2 µm of the core boundary to core immune density. Density and exposure scaling and covariates follow the current H2 specification. Boxes show median and interquartile range with whiskers at up to 1.5 interquartile ranges. The right panel shows {len(cohort)} Aab+ and T1D donors with estimable coefficients. Lines are the supplementary Beta-adjusted regression across all these donors. Aab+ minus T1D coefficient {s.estimate:.4f} (95% CI {s.lower_95:.4f} to {s.upper_95:.4f}, two-sided p={s.p_value:.5g}). The shaded shared Beta-density range is {low:.3f} to {high:.3f} cells/mm². Open rings identify the {len(analysis)} eligible donors in the primary model. Its residual degrees of freedom are {residual_df}. ')
    if available:
        text+=f'In the restricted range, the adjusted Aab+ minus T1D coefficient is {primary_row.estimate:.4f} (95% CI {primary_row.lower_95:.4f} to {primary_row.upper_95:.4f}, two-sided p={primary_row.p_value:.5g}).'
    else:
        text+='The restricted design does not yield an adjusted group test with residual uncertainty.'
    approved.save(fig,folder,'coverage_association_and_beta_quantity',text,['donor_slopes.csv','conditional_donor_values.csv','conditional_regression_lines.csv','adjusted_group_contrasts.csv'])
    return primary,support


def donor_profiles(donors, objects):
    folder = OUT / 'profiles'
    data = folder / 'data'
    full = pd.read_parquet(SHARED)
    if 'eligible_plotted' in full:
        eligible = full.eligible_plotted
    else:
        eligible = full.in_composition_embedding & full.core_complete & full.neighborhood_complete_20
    state = full[eligible & full.pt_rank.notna()].copy()
    state['case_id'] = state.case_id.astype(int)
    state['cluster'] = state['leiden_0.5'].astype(int)
    clusters = sorted(full.loc[full['leiden_0.5'].notna(),'leiden_0.5'].astype(int).unique())
    order = donors.assign(group_order=donors.donor_status.map(dict(zip(GROUPS,range(3))))).sort_values(['group_order','case_id'])
    occupancy = []
    for row in order.itertuples():
        group=state[state.case_id.eq(row.case_id)]
        for cluster in clusters:
            count=int(group.cluster.eq(cluster).sum())
            occupancy.append({'case_id':row.case_id,'donor_status':row.donor_status,'cluster':cluster,
                'objects_in_cluster':count,'eligible_objects':len(group),
                'occupancy_percent':100*count/len(group) if len(group) else np.nan})
    occ=pd.DataFrame(occupancy)
    occ.to_csv(data/'donor_cluster_occupancy.csv',index=False)
    matrix=occ.pivot(index='case_id',columns='cluster',values='occupancy_percent').loc[order.case_id]
    fig,ax=plt.subplots(figsize=(8.4,7.8))
    im=ax.imshow(matrix,aspect='auto',vmin=0,vmax=100,cmap='viridis')
    ax.set(xticks=range(len(clusters)),xticklabels=clusters,xlabel='Composition cluster (Leiden 0.5)',
        yticks=range(len(order)),yticklabels=[f'{row.donor_status}  {row.case_id}' for row in order.itertuples()])
    fig.colorbar(im,ax=ax,label='Eligible donor objects in cluster (%)')
    for index in [6.5,13.5]:ax.axhline(index,color='white',lw=1)
    approved.save(fig,folder,'donor_composition_cluster_occupancy',
        f'Each row is one donor (7 ND, 7 Aab+, 6 T1D). Percentages use that donor’s complete core and 20 µm peri objects in the current composition embedding. The {len(state)} objects retain their saved Leiden 0.5 assignments. An unoccupied cluster contributes zero percent within a donor with eligible objects. This descriptive display accompanies the donor comparisons.', ['donor_cluster_occupancy.csv'])
    state['immune_density_core_mm2']=state.n_immune_core*1e6/state.core_area_um2
    state['immune_density_peri_mm2']=state.n_immune_peri*1e6/state.peri_area_um2.replace(0,np.nan)
    state['pt_bin']=(state.pt_rank*20).astype(int).clip(0,19)
    state['pt_midpoint']=(state.pt_bin+.5)/20
    features=['immune_density_core_mm2','immune_density_peri_mm2','immune_localization_fraction']
    columns=['islet_id','case_id','donor_status','cluster','pt_rank','pt_bin','pt_midpoint',*features,'n_immune_core','n_immune_peri','core_area_um2','peri_area_um2']
    state[columns].to_csv(data/'core_peri_profile_objects.csv',index=False)
    bins=state.groupby(['case_id','donor_status','pt_bin','pt_midpoint'])[features].agg(['mean','count']).reset_index()
    bins.columns=['_'.join(c).rstrip('_') if isinstance(c,tuple) else c for c in bins.columns]
    bins.to_csv(data/'donor_pseudotime_core_peri_profiles.csv',index=False)
    fig,axes=plt.subplots(3,3,figsize=(11.7,9.5),sharex=True,sharey='row')
    labels=['Core immune density\n(cells/mm²)','Peri immune density\n(cells/mm²)','Core fraction of nearby immune cells']
    for i,(feature,label) in enumerate(zip(features,labels)):
        for j,group in enumerate(GROUPS):
            ax=axes[i,j]
            for _,d in bins[bins.donor_status.eq(group)].groupby('case_id'):
                ax.plot(d.pt_midpoint,d[feature+'_mean'],'o-',ms=2.5,lw=.8,color=COLORS[group],alpha=.65)
            ax.set_xlim(0,1)
            if i==0:ax.set_title(group)
            if j==0:ax.set_ylabel(label)
            if i==2:ax.set_xlabel('Pseudotime rank')
    approved.save(fig,folder,'donor_pseudotime_core_peri_profiles',
        f'Each line follows one donor through 20 fixed bins of the current app pseudotime ranks. The display includes {len(state)} eligible objects. Values are arithmetic means of the available object measurements within a donor and bin. Core and peri densities use their corresponding assessed regional areas. Core immune fraction is core immune count divided by core plus peri immune count and is missing when both counts are zero. This descriptive figure uses the app coordinates and ranks.', ['core_peri_profile_objects.csv','donor_pseudotime_core_peri_profiles.csv'])

    values = objects.copy()
    values['core_density']=values.n_immune_core*1e6/values.core_area_um2
    values['peri_density']=values.n_immune_peri*1e6/values.peri_area_um2
    means=values.groupby(['case_id','donor_status'],as_index=False).agg(n_objects=('islet_id','size'),
        core_density=('core_density','mean'),peri_density=('peri_density','mean'),outer_density=('field_density','mean'),
        mean_boundary_coverage=('coliv_coverage_2um','mean'),mean_immune_localization=('immune_localization_fraction','mean'))
    means['boundary_coverage_percent']=100*means.mean_boundary_coverage
    means.to_csv(data/'all_h2_donor_core_peri_profiles.csv',index=False)
    fig,axes=plt.subplots(1,3,figsize=(11,4.3),sharey=True)
    for ax,group in zip(axes,GROUPS):
        for row in means[means.donor_status.eq(group)].itertuples():
            ax.plot([0,1,2],[row.core_density,row.peri_density,row.outer_density],'-o',color=COLORS[group],ms=4,alpha=.7)
        ax.set(xticks=range(3),xticklabels=['Core','0–20 µm','20–100 µm'],title=group)
    axes[0].set_ylabel('Mean object immune density (cells/mm²)')
    approved.save(fig,folder,'donor_core_peri_density',
        f'Each connected series is one donor. Points are arithmetic donor means of object-specific immune densities in the endocrine core, 0–20 µm peri band and 20–100 µm outer field. The current H2 population contains {len(objects)} nearby-immune-exposed eligible objects across {len(means)} donors. Each regional density uses the assessed area for that object. The plotted measurements retain physical units.', ['all_h2_donor_core_peri_profiles.csv'])
    fig,ax=plt.subplots(figsize=(7,4.8))
    for group in GROUPS:
        sub=means[means.donor_status.eq(group)]
        ax.scatter(sub.boundary_coverage_percent,sub.core_density,s=43,color=COLORS[group],label=group)
    ax.set(xlabel='Mean nonvascular boundary covered by ColIV (%)',ylabel='Mean core immune density (cells/mm²)')
    ax.legend(frameon=False)
    approved.save(fig,folder,'donor_boundary_coverage_and_immune_density',
        f'Each point is one donor (7 ND, 7 Aab+, 6 T1D). X is the arithmetic mean percentage of the nonvascular ±2 µm boundary band covered by the accepted ColIV polygons. Y is the arithmetic mean of the measured object core immune densities. Both values use that donor’s current H2-eligible objects, {len(objects)} total. The conditional H9 regression uses within-donor coefficients, which are reported separately.', ['all_h2_donor_core_peri_profiles.csv'])
    return {'matched_objects':len(state),'matched_donors':int(state.case_id.nunique()),'n_clusters':len(clusters)}


def clinical_quantity_plot(donors):
    folder=OUT/'h10'
    plot=donors[['case_id','donor_status','tissue_beta_density_mm2','tissue_beta_count','tissue_area_mm2',
                 'C_peptide_ng_mL','C_peptide_censored','age_years_npod','admission_glucose_mg_dL']].copy()
    plot.to_csv(folder/'data/clinical_input_points.csv',index=False)
    fig,ax=plt.subplots(figsize=(7,4.6))
    for group in GROUPS:
        data=plot[plot.donor_status.eq(group)]
        measured=data[~data.C_peptide_censored]
        ax.scatter(measured.tissue_beta_density_mm2,measured.C_peptide_ng_mL,s=43,color=COLORS[group],label=group)
    censored=plot[plot.C_peptide_censored]
    ax.scatter(censored.tissue_beta_density_mm2,censored.C_peptide_ng_mL,marker='v',s=55,facecolors='none',edgecolors=COLORS['T1D'],label='Below 0.02')
    ax.set(xlabel='Tissue β-cell density (cells/mm²)',ylabel='Recorded C-peptide (ng/mL)',yscale='log')
    ax.legend(frameon=False)
    approved.save(fig,folder,'beta_quantity_and_c_peptide',
        'Each point is one donor (7 ND, 7 Aab+, 6 T1D). Tissue Beta density counts unique current accepted Beta-cell UUIDs whose centroids fall inside Tissue after acquisition-edge exclusions, divided by sampled tissue area. The y-axis is recorded C-peptide in ng/mL on a logarithmic scale. The open downward triangle marks donor 6550 at the recorded upper bound of 0.02 ng/mL. The clinical model tables give the adjusted tests.', ['clinical_input_points.csv'])


def render_individual_t1d():
    folder=OUT/'h10'
    filename='all_six_T1D_observations_and_predictions.csv'
    points=pd.read_csv(folder/'data'/filename).sort_values('case_id')
    assert len(points)==6 and points.C_peptide_censored.sum()==1
    x=np.arange(len(points));measured=~points.C_peptide_censored
    fig,ax=plt.subplots(figsize=(9.2,4.8))
    ax.scatter(x[measured]-.17,points.loc[measured,'C_peptide_ng_mL'],s=46,color='#222222',label='Measured')
    for delta,col,color,marker,title in [(0,'baseline','#4477AA','s','Baseline prediction'),(.17,'augmented','#CC6633','D','With spatial score')]:
        ax.scatter(x+delta,points[col+'_predicted_median_ng_mL'],s=43,color=color,marker=marker,label=title)
    bound=points.loc[~measured,'C_peptide_ng_mL'].iloc[0];i=int(x[~measured][0])
    ax.scatter(i-.17,bound,marker='v',s=65,facecolors='none',edgecolors='#222222',label='Below 0.02')
    ax.annotate('',xy=(i-.17,bound*.55),xytext=(i-.17,bound*.95),arrowprops={'arrowstyle':'->','color':'#222222'})
    extrema=points[['C_peptide_ng_mL','baseline_predicted_median_ng_mL','augmented_predicted_median_ng_mL']]
    lower=min(bound*.4,extrema.min().min()*.7);upper=extrema.max().max()*1.45
    ax.set(xticks=x,xticklabels=points.case_id.astype(str),xlabel='T1D donor',ylabel='C-peptide (ng/mL)',yscale='log',ylim=(lower,upper))
    ax.legend(frameon=False,ncol=2,fontsize=8,loc='upper center',bbox_to_anchor=(.5,1.18))
    stem='individual_T1D_predictions'
    approved.MANIFEST[:]=[row for row in approved.MANIFEST if row['stem']!=stem]
    approved.save(fig,folder,stem,
        'Each x-axis position is one T1D donor. Circles show measured C-peptide and the open downward triangle shows the recorded upper bound for donor 6550. Squares and diamonds show the exponentiated predictions of the baseline and score-augmented regressions, in ng/mL. Each measured donor’s prediction uses the other 18 measured donors. Donor 6550’s prediction uses all 19 measured donors and has no squared error. Model inputs and both score-component scales come from the appropriate training donors. The logarithmic axis includes every observed value, bound and prediction.', [filename])
    return {'n_T1D':len(points),'censored_case':int(points.loc[~measured,'case_id'].iloc[0]),
        'lower_axis_ng_mL':lower,'upper_axis_ng_mL':upper,'largest_displayed_value_ng_mL':extrema.max().max()}


def shared_contrast_text(support):
    if 'primary_estimate' not in support:return 'The shared-range design has no adjusted estimate with residual uncertainty.'
    return (f'The adjusted shared-range Aab+ minus T1D coefficient is {support["primary_estimate"]:.6f} '
        f'(95% CI {support["primary_lower_95"]:.6f} to {support["primary_upper_95"]:.6f}, two-sided p={support["primary_p_value"]:.6g}).')


def save_validation(t1d_check):
    manifest=json.loads((OUT/'figure_manifest.json').read_text())
    assert len({(row['family'],row['stem']) for row in manifest})==len(manifest)
    assert all((OUT/path).is_file() for fig in manifest for path in fig['figure_files']+fig['source_csv']+[fig['legend']])
    check={'n_figures':len(manifest),'all_figure_source_links_resolve':True,'T1D_display':t1d_check}
    independent=OUT/'h10/data/censored_independent_validation.csv'
    if independent.exists():
        r=pd.read_csv(independent)
        check['censored_max_likelihood_difference_R_vs_Python']=r.log_likelihood_difference.abs().max()
        check['censored_max_sigma_difference_R_vs_Python']=r.sigma_difference.abs().max()
    (OUT/'validation.json').write_text(json.dumps(check,indent=2)+'\n')


def run_models():
    donors,objects=donor_inputs()
    primary9,support=h9(donors,objects)
    primary10,ordinary,censored=approved.h10(donors)
    spec=OUT/'h10/analysis_specification.json'
    details=json.loads(spec.read_text())
    details.update(status='Approved clinical specification fitted to current component-v2 tissue measurements',
        score_aggregation=f'Donor means over {len(objects)} current H2-eligible immune-exposed objects',
        coverage_source='Nonvascular ±2 µm boundary area covered by the current ColIV polygon union',
        tissue_beta_quantity='Unique accepted component-v2 Beta cells in Tissue with current whole-cell and nuclear acquisition-edge eligibility, divided by actual Tissue area in mm²')
    spec.write_text(json.dumps(details,indent=2)+'\n')
    approved.clinical_plots(ordinary,censored)
    t1d_check=render_individual_t1d()
    clinical_quantity_plot(donors)
    population=donor_profiles(donors,objects)
    pd.DataFrame([primary9,primary10]).to_csv(OUT/'primary_comparisons.csv',index=False)
    paths=[META,APP/'uniform_release.json',APP/'census.csv',SHARED,H2_OBJECTS,H2_SLOPES,
        CACHE/'source_bindings.csv',Path(__file__),Path(approved.__file__),Path(approved.clinical.__file__)]
    provenance={'release_root':str(APP.relative_to(ROOT)),
        'sources':{str(path.resolve().relative_to(ROOT)):approved.sha(path) for path in paths},
        'clinical_metadata_identical_to_october':approved.sha(META)==approved.sha(ROOT/'data/development/uniform-20donor-20261022-v10/donor_metadata.csv'),
        'n_donors':len(donors),'n_h2_objects':len(objects),'state_profile_population':population,
        'unique_beta_census':'Edge-eligible current cell UUIDs whose centroids are covered by the component-v2 Tissue union',
        'fixed_score_inputs':['mean_boundary_coverage','mean_immune_localization'],
        'quantitative_INS_endpoints':0,'clinical_replicate':'donor'}
    (OUT/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    (OUT/'figure_manifest.json').write_text(json.dumps(approved.MANIFEST,indent=2)+'\n')
    old_conditions=ROOT/'output/app_hypotheses_20261026/h9_h10/original_if_then_conditions.json'
    (OUT/'original_if_then_conditions.json').write_bytes(old_conditions.read_bytes())
    audit=[{'hypothesis':'H9','item':'Current H2 slope difference at shared Beta density',
        'execution':primary9['status'],'details':support,'branch_decision':'unassigned'},
        {'hypothesis':'H9','item':'Supplementary all Aab+/T1D and age and regional immune covariate fits','execution':'computed','branch_decision':'unassigned'},
        {'hypothesis':'H10','item':'Approved partial F test and donor-held-out prediction error','execution':'computed','branch_decision':'unassigned'},
        {'hypothesis':'H10','item':'Disease-conditioned and censored-normal sensitivity fits','execution':'computed','branch_decision':'unassigned'},
        {'hypothesis':'H10','item':'Quantitative tissue INS follow-up','execution':'removed from approved specification','branch_decision':'unassigned'}]
    (OUT/'if_then_execution_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    primary=ordinary.iloc[0]
    report=['# Conditional coverage and donor C-peptide measurements','',
        f'The current analysis uses {len(objects)} immune-exposed H2 objects from {len(donors)} donors. Tissue Beta density uses the current release cell identities, current acquisition-edge eligibility and the actual component-v2 Tissue union.', '',
        f'The shared Beta-density range is {support["shared_beta_density_range"][0]:.4f} to {support["shared_beta_density_range"][1]:.4f} cells/mm². The eligible shared-range H9 comparison includes {primary9["n_donors"]} donors, {primary9["n_objects"]} objects, and {support["residual_df"]} residual degrees of freedom. Its computational status is {primary9["status"]}. The complete disease-specific observations and supplementary all-range estimates are in h9/data.', '',
        shared_contrast_text(support),'',
        f'The fixed score uses mean nonvascular ColIV coverage and immune core localization. Adding the score to the 19-donor measured C-peptide regression gives F(1,{int(primary.df_denominator)})={primary.statistic:.6f}, p={primary.p_value:.6g}. Baseline and augmented held-out RMSE are {primary.baseline_held_out_rmse:.6f} and {primary.augmented_held_out_rmse:.6f} natural-log C-peptide units. The full-sample censored-normal sensitivity uses 20 donors.', '',
        'Figures include raw donor Beta quantity, measured C-peptide, individual T1D observations and predictions, coverage and core immune densities, compartment profiles, and the current app composition states. Numerical source data and individual figure legends are beside each figure family. The original conditional branches remain unassigned.']
    (OUT/'README.md').write_text('\n'.join(report)+'\n')
    save_validation(t1d_check)
    print(pd.DataFrame([primary9,primary10]).to_string(index=False),flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('stage',choices=['precompute','census','models','refresh-display'])
    parser.add_argument('--workers',default=3,type=int)
    args=parser.parse_args()
    setup()
    if args.stage=='precompute':precompute(args.workers);return
    if args.stage=='census':final_census();return
    if args.stage=='refresh-display':
        manifest_path=OUT/'figure_manifest.json'
        approved.MANIFEST.extend(json.loads(manifest_path.read_text()))
        t1d_check=render_individual_t1d()
        manifest_path.write_text(json.dumps(approved.MANIFEST,indent=2)+'\n')
        support=json.loads((OUT/'h9/technical_estimability.json').read_text())
        report_path=OUT/'README.md';text=report_path.read_text();sentence=shared_contrast_text(support)
        if sentence not in text:report_path.write_text(text.replace('The fixed score uses',sentence+'\n\nThe fixed score uses',1))
        provenance_path=OUT/'provenance.json';source=json.loads(provenance_path.read_text());source['sources'][str(Path(__file__).resolve().relative_to(ROOT))]=approved.sha(__file__)
        provenance_path.write_text(json.dumps(source,indent=2)+'\n');save_validation(t1d_check);return
    run_models()


if __name__=='__main__':main()
