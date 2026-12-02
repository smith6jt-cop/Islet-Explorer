#!/usr/bin/env python3
"""Direct compartment-density comparisons on explicitly bound current typing.

The endpoint is cells/mm2. No immune-allocation fraction or regression slope is
computed, exported, or tested. Donors are the disease-comparison units.
"""
from __future__ import annotations

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.oneway import anova_oneway

GROUPS=("ND","Aab+","T1D")
CLASSES=("Islet","EndocrineCluster")
SIZES=("<50 um","50-<100 um",">=100 um")
REGIONS={"core":("n_immune_core","core_area_um2"),
         "peri20":("n_immune_peri","peri_area_um2"),
         "field20_100":("n_immune_field20_100","field20_100_area_um2")}
KEYS=["object_class","scope","subtype_id","subtype_label","compartment"]
DONOR_KEYS=["case_id","donor_status",*KEYS]


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def dump(path,value):
    def default(x):
        if isinstance(x,(np.integer,np.floating,np.bool_)):return x.item()
        if isinstance(x,Path):return str(x)
        raise TypeError(type(x).__name__)
    Path(path).write_text(json.dumps(value,indent=2,default=default)+"\n")


def _flag(frame,name):
    if name not in frame or not frame[name].dropna().isin([True,False,0,1]).all():
        raise ValueError(f"Missing or nonbinary completeness flag: {name}")
    return frame[name].eq(True).fillna(False)


def common_support(objects):
    """Same observed objects in all three regions; zero immune/Beta counts stay."""
    keep=objects.object_class.isin(CLASSES)
    for flag in ["core_complete","neighborhood_complete_20_corrected","neighborhood_complete_100_corrected"]:
        keep &= _flag(objects,flag)
    for area in [v[1] for v in REGIONS.values()]:
        keep &= np.isfinite(objects[area]) & objects[area].gt(0)
    return keep


def endpoint_support(objects,compartment):
    keep=objects.object_class.isin(CLASSES)&_flag(objects,"core_complete")
    area="core_area_um2"
    if compartment in ("peri20","field20_100"):
        keep &= _flag(objects,"neighborhood_complete_20_corrected")
        area=REGIONS[compartment][1]
    if compartment=="field20_100":keep &= _flag(objects,"neighborhood_complete_100_corrected")
    return keep&np.isfinite(objects[area])&objects[area].gt(0)


def read_source(inputs):
    inputs=Path(inputs)
    protocol=json.loads((inputs/"input_protocol.json").read_text())
    selected=protocol.get("source_selection",{})
    if selected.get("authorized_for_analysis") is not True:
        raise ValueError("Analysis source selection is pending")
    app=Path(selected["app_root"]).resolve()
    if app!=Path(protocol["app_root"]).resolve() or sha(app/"uniform_release.json")!=selected["uniform_release_sha256"]:
        raise ValueError("Authorized source binding changed")
    objects=pd.read_parquet(inputs/"objects.parquet")
    typed=pd.read_parquet(inputs/"subtypes.parquet")
    mapping=pd.read_csv(inputs/"subtype_mapping.csv")
    for frame in [objects,typed]:
        frame["case_id"]=frame.case_id.astype(str)
        if frame.case_id.eq("78").any() or not set(frame.donor_status).issubset(GROUPS):
            raise ValueError("Invalid cohort in source input")
    if not objects.islet_id.is_unique or typed.duplicated(["islet_id","subtype_id"]).any():
        raise ValueError("Duplicated physical object or subtype count")
    if not mapping.subtype_id.is_unique or not mapping.mutually_exclusive_leaf.isin([True,False]).all():
        raise ValueError("Invalid exclusive-category registry")
    if set(typed.subtype_id)!=set(mapping.subtype_id) or set(typed.islet_id)!=set(objects.islet_id) or not typed.groupby("islet_id").size().eq(len(mapping)).all():
        raise ValueError("Incomplete object-by-subtype input grid")
    source=objects.set_index("islet_id")
    for field in ["case_id","donor_status","object_class","n_beta_core","core_area_um2","peri_area_um2","field20_100_area_um2"]:
        if not typed[field].eq(typed.islet_id.map(source[field])).all():
            raise ValueError(f"Object/subtype metadata disagree: {field}")
    counts=[v[0] for v in REGIONS.values()]
    for frame,cols in [(objects,[*counts,"n_beta_core"]),(typed,counts)]:
        values=frame[cols].to_numpy(float)
        if not np.isfinite(values).all() or (values<0).any() or not np.equal(values,np.floor(values)).all():
            raise ValueError("Source counts must be finite nonnegative integers")
    ref=typed[typed.subtype_id.eq("all_immune")].set_index("islet_id").reindex(source.index)
    leaves=set(mapping.loc[mapping.mutually_exclusive_leaf,"subtype_id"])
    for count in counts:
        summed=typed[typed.subtype_id.isin(leaves)].groupby("islet_id")[count].sum().reindex(source.index)
        if not np.array_equal(ref[count],source[count]) or not np.array_equal(summed,source[count]):
            raise ValueError(f"Exclusive immune counts do not reconcile: {count}")
    for frame in [objects,typed]:
        frame["equivalent_diameter_um"]=np.sqrt(4*frame.core_area_um2/np.pi)
        frame["size_bin"]=pd.cut(frame.equivalent_diameter_um,[0,50,100,np.inf],right=False,labels=SIZES).astype("string")
    cohort=objects[["case_id","donor_status"]].drop_duplicates()
    if not cohort.case_id.is_unique:raise ValueError("Inconsistent disease assignment")
    return protocol,objects,typed,mapping,cohort


def endpoint_registry(mapping):
    rows=[]
    keep=mapping[mapping.subtype_id.eq("all_immune")|mapping.mutually_exclusive_leaf]
    for physical in CLASSES:
        for mr in keep.itertuples(index=False):
            for compartment in REGIONS:
                rows.append(dict(object_class=physical,scope="primary" if mr.subtype_id=="all_immune" else "secondary",subtype_id=mr.subtype_id,subtype_label=mr.subtype_label,compartment=compartment))
        rows.append(dict(object_class=physical,scope="primary",subtype_id="beta_cells",subtype_label="Beta cells",compartment="core"))
    return pd.DataFrame(rows)


def object_density_table(objects,typed,mapping,matched=True):
    """Counts/areas and density only; no old fraction or slope columns propagate."""
    ids=set(objects.loc[common_support(objects),"islet_id"])
    allowed=set(mapping.loc[mapping.subtype_id.eq("all_immune")|mapping.mutually_exclusive_leaf,"subtype_id"])
    use=typed[typed.subtype_id.isin(allowed)&typed.object_class.isin(CLASSES)]
    columns=["case_id","donor_status","islet_id","object_class","size_bin","n_beta_core","subtype_id","subtype_label"]
    rows=[]
    for compartment,(count,area) in REGIONS.items():
        part=use[use.islet_id.isin(ids)] if matched else use[endpoint_support(use,compartment)]
        d=part[columns].copy()
        d["scope"]=np.where(d.subtype_id.eq("all_immune"),"primary","secondary")
        d["compartment"]=compartment;d["count"]=part[count].to_numpy();d["area_um2"]=part[area].to_numpy()
        rows.append(d)
    part=objects[objects.islet_id.isin(ids)] if matched else objects[endpoint_support(objects,"core")]
    d=part[[c for c in columns if c not in ["subtype_id","subtype_label"]]].copy()
    d["scope"]="primary";d["subtype_id"]="beta_cells";d["subtype_label"]="Beta cells";d["compartment"]="core"
    d["count"]=part.n_beta_core.to_numpy();d["area_um2"]=part.core_area_um2.to_numpy();rows.append(d)
    result=pd.concat(rows,ignore_index=True)
    result["density_mm2"]=result["count"]*1e6/result.area_um2
    result["beta_density_mm2"]=result.n_beta_core*1e6/result.islet_id.map(objects.set_index("islet_id").core_area_um2)
    result["support"]="matched_all_three" if matched else "endpoint_specific"
    if result.duplicated(["islet_id","subtype_id","compartment"]).any() or not np.isfinite(result.density_mm2).all():
        raise ValueError("Invalid repeated or unobserved density rows")
    return result


def donor_density_table(long,cohort,endpoints,size="All sizes",beta_subset="all",support="matched_all_three"):
    data=long if size=="All sizes" else long[long.size_bin.eq(size)]
    if beta_subset=="positive":data=data[data.n_beta_core.gt(0)]
    elif beta_subset=="absent":data=data[data.n_beta_core.eq(0)]
    elif beta_subset!="all":raise ValueError("Unknown Beta subset")
    grouped=data.groupby(DONOR_KEYS,observed=True,dropna=False).agg(
        n_objects=("islet_id","size"),mean_density=("density_mm2","mean"),median_density=("density_mm2","median"),
        mean_count=("count","mean"),total_membership_count=("count","sum"),mean_area_um2=("area_um2","mean"),
        total_sampled_area_um2=("area_um2","sum"),n_zero=("count",lambda v:int(v.eq(0).sum()))).reset_index()
    grid=cohort.assign(_join=1).merge(endpoints.assign(_join=1),on="_join").drop(columns="_join")
    result=grid.merge(grouped,on=DONOR_KEYS,how="left",validate="one_to_one")
    for col in ["n_objects","total_membership_count","total_sampled_area_um2","n_zero"]:
        result[col]=result[col].fillna(0)
    for col in ["n_objects","total_membership_count","n_zero"]:result[col]=result[col].astype(int)
    result["area_weighted_density"]=result.total_membership_count*1e6/result.total_sampled_area_um2.where(result.n_objects.gt(0))
    result["size_bin"]=size;result["beta_subset"]=beta_subset;result["support"]=support
    if not result.loc[result.n_objects.eq(0),"mean_density"].isna().all():raise ValueError("Unobserved donor stratum became zero")
    return result


def density_group_summaries(donors):
    rows=[]
    for key,part in donors.groupby(KEYS,observed=True,sort=False):
        meta=dict(zip(KEYS,key))
        for group in GROUPS:
            q=part[part.donor_status.eq(group)&part.n_objects.gt(0)]
            x=q.mean_density.to_numpy(float);n=len(x)
            mean=float(x.mean()) if n else np.nan
            sd=float(np.std(x,ddof=1)) if n>1 else np.nan;se=sd/np.sqrt(n) if n>1 else np.nan
            margin=stats.t.ppf(.975,n-1)*se if n>1 else np.nan
            rows.append({**meta,"donor_status":group,"n_donors":n,"n_objects":int(q.n_objects.sum()),"mean_of_donor_means":mean,"sd":sd,"SE":se,"lower":mean-margin,"upper":mean+margin})
    return pd.DataFrame(rows)


def density_tests(donors,leaf_count):
    """Fixed primary8/24, secondary6*nleaf/18*nleaf; unavailable rows stay NA."""
    rows=[]
    for key,part in donors.groupby(KEYS,observed=True,sort=False):
        meta=dict(zip(KEYS,key));samples={g:part.loc[part.donor_status.eq(g)&part.n_objects.gt(0),"mean_density"].to_numpy(float) for g in GROUPS}
        comparisons=[("Welch ANOVA","ND vs Aab+ vs T1D",None)]+[("Welch t-test",f"{g} minus {h}",(g,h)) for g,h in itertools.combinations(GROUPS,2)]
        for test,comparison,pair in comparisons:
            groups=GROUPS if pair is None else pair
            x=[samples[g] for g in groups];n=[len(v) for v in x]
            row={**meta,"test":test,"comparison":comparison,"group_1":pair[0] if pair else "","group_2":pair[1] if pair else "",
                 "n_donors":sum(n),"n_1":n[0] if pair else np.nan,"n_2":n[1] if pair else np.nan,
                 "statistic":np.nan,"df_num":np.nan,"df_den":np.nan,"estimate":np.nan,"SE":np.nan,"lower":np.nan,"upper":np.nan,
                 "mean_A_minus_B":np.nan,"ci_lower":np.nan,"ci_upper":np.nan,"p_value":np.nan,"p_adjusted":np.nan,"status":"not_estimable","reason":""}
            if any(v<2 for v in n):row["reason"]="Fewer than two observed donors in a comparison group"
            elif any(not np.isfinite(np.var(v,ddof=1)) for v in x):row["reason"]="Nonfinite donor variance; Welch test unavailable"
            elif pair is None:
                if any(np.var(v,ddof=1)<=0 for v in x):
                    row["reason"]="Zero donor variance in a comparison group; Welch omnibus unavailable"
                else:
                    result=anova_oneway(x,use_var="unequal",welch_correction=True)
                    row.update(statistic=float(result.statistic),df_num=float(result.df_num),df_den=float(result.df_denom),p_value=float(result.pvalue),status="estimated")
            else:
                a,b=x;variance_a=a.var(ddof=1)/len(a);variance_b=b.var(ddof=1)/len(b);se=np.sqrt(variance_a+variance_b)
                if se<=0:
                    row["reason"]="Both donor variances are zero; pairwise Welch standard error unavailable"
                    rows.append(row)
                    continue
                df=(variance_a+variance_b)**2/(variance_a**2/(len(a)-1)+variance_b**2/(len(b)-1))
                difference=float(a.mean()-b.mean());t=difference/se;p=2*stats.t.sf(abs(t),df);margin=stats.t.ppf(.975,df)*se
                independent=stats.ttest_ind(a,b,equal_var=False)
                if not np.isclose(p,independent.pvalue,atol=1e-12):raise ValueError("Independent Welch verification failed")
                row.update(statistic=float(t),df_num=1.,df_den=float(df),estimate=difference,SE=float(se),lower=difference-margin,upper=difference+margin,
                           mean_A_minus_B=difference,ci_lower=difference-margin,ci_upper=difference+margin,p_value=float(p),status="estimated")
            rows.append(row)
    result=pd.DataFrame(rows)
    for (scope,test),idx in result.groupby(["scope","test"]).groups.items():
        slots=(8 if scope=="primary" else 6*leaf_count)*(1 if test=="Welch ANOVA" else 3)
        if len(idx)!=slots:raise ValueError(f"Planned family grid incomplete: {scope}/{test} {len(idx)}/{slots}")
        p=result.loc[idx,"p_value"].to_numpy(float);good=np.isfinite(p)
        if good.any():
            adjusted=multipletests(np.r_[p[good],np.ones(slots-int(good.sum()))],method="fdr_bh")[1][:good.sum()]
            result.loc[np.array(list(idx))[good],"p_adjusted"]=adjusted
        result.loc[idx,"planned_slots"]=slots
        result.loc[idx,"adjustment_family"]=f"{scope}; {test}; {slots} planned compartment/class comparisons"
    return result


def within_donor_correlations(long,cohort,endpoints):
    """Descriptive Spearman rho only: no object-level p or tests on correlations."""
    rows=[]
    for endpoint in endpoints[endpoints.subtype_id.ne("beta_cells")].to_dict("records"):
        frame=long
        for key,value in endpoint.items():frame=frame[frame[key].eq(value)]
        for donor in cohort.itertuples(index=False):
            q=frame[frame.case_id.eq(donor.case_id)]
            x=q.density_mm2.to_numpy(float);y=q.beta_density_mm2.to_numpy(float)
            row={**endpoint,"case_id":donor.case_id,"donor_status":donor.donor_status,"n_objects":len(q),"rho":np.nan,"status":"not_estimable","reason":""}
            if len(q)<5:row["reason"]="Fewer than five matched objects"
            elif np.ptp(x)==0 or np.ptp(y)==0:row["reason"]="At least one density has no variation"
            else:
                row.update(rho=float(np.corrcoef(stats.rankdata(x),stats.rankdata(y))[0,1]),status="estimated")
            rows.append(row)
    return pd.DataFrame(rows)


def run(inputs,output):
    inputs,output=Path(inputs),Path(output)
    if output.exists():raise FileExistsError("Use a fresh output directory")
    source,objects,typed,mapping,cohort=read_source(inputs)
    leaf_count=int(mapping.mutually_exclusive_leaf.sum());endpoints=endpoint_registry(mapping)
    output.mkdir(parents=True)
    for folder in ["data","statistics","audit"]:(output/folder).mkdir()
    protocol={"date":"2026-11-18","design":"Complete endpoint revision requested by owner; prior allocation-slope results remain historical",
              "source_binding":source["source_selection"],"source_input_protocol":source,"input_sha256":{str(p.resolve()):sha(p) for p in [inputs/"input_protocol.json",inputs/"objects.parquet",inputs/"subtypes.parquet",inputs/"subtype_mapping.csv"]},
              "script_sha256":sha(Path(__file__)),"primary":"Broad immune core/peri20/independentfield20_100 density plus Beta core density, separately for two physical classes",
              "cohort":"Identical core+20um+100um complete objects with all three actual areas positive; all Beta states and immune-zero objects retained",
              "unit":"Cells/mm2; one arithmetic mean of per-object density per donor/endpoint; equal donor weight",
              "no_ratio_or_slope_endpoint":True,"planned_families":{"primary_omnibus":8,"primary_pairs":24,"secondary_omnibus":6*leaf_count,"secondary_pairs":18*leaf_count},
              "secondary":"All current exclusive immune leaves, three compartments and two physical classes; pooled parent is not another additive category",
              "test":"Welch ANOVA and two-sided Welch pairs; >=2 observed donors per group. Omnibus requires positive variance in every group; a pair requires positive combined standard error and can include one observed constant-zero group. NA unsupported tests remain planned slots in BH",
              "correlation":"Descriptive within-donor Spearman Beta vs immune density; >=5 matched objects and both densities vary; no object-level p or tests on rho",
              "size_beta_subsets":"Three geometric bins and Beta-positive/absent donor summaries, descriptive only, same matched support",
              "sensitivity":"Endpoint-specific complete support and area-weighted density; descriptive only",
              "membership":"Object-associated neighborhoods can overlap; summed memberships/areas are not unique tissue censuses",
              "restrictions":["No biological interpretation","No INS intensity endpoint","No Prism export","No source/app/typing edit"],"endpoint_registry":endpoints.to_dict("records")}
    dump(output/"analysis_protocol.json",protocol)  # Before density calculation or testing.
    main=object_density_table(objects,typed,mapping,matched=True)
    donors=donor_density_table(main,cohort,endpoints)
    tests=density_tests(donors,leaf_count)
    groups=density_group_summaries(donors)
    main.to_parquet(output/"data/matched_object_densities.parquet",index=False)
    donors.to_csv(output/"statistics/donor_densities.csv",index=False)
    tests.to_csv(output/"statistics/disease_tests.csv",index=False)
    groups.to_csv(output/"statistics/group_density_summaries.csv",index=False)
    correlations=within_donor_correlations(main,cohort,endpoints)
    correlations.to_csv(output/"statistics/within_donor_spearman.csv",index=False)
    parts=[donor_density_table(main,cohort,endpoints,size,subset) for size in SIZES for subset in ["all","positive","absent"]]
    pd.concat(parts,ignore_index=True).to_csv(output/"statistics/size_donor_densities.csv",index=False)
    parts=[donor_density_table(main,cohort,endpoints,beta_subset=subset) for subset in ["all","positive","absent"]]
    pd.concat(parts,ignore_index=True).to_csv(output/"statistics/beta_present_absent_donor_densities.csv",index=False)
    separate=object_density_table(objects,typed,mapping,matched=False)
    sensitivity=donor_density_table(separate,cohort,endpoints,support="endpoint_specific")
    sensitivity.to_csv(output/"statistics/endpoint_support_sensitivity.csv",index=False)
    cohort_fields=["islet_id","case_id","donor_status","object_class","size_bin","n_beta_core","n_immune_core","n_immune_peri","n_immune_field20_100","core_area_um2","peri_area_um2","field20_100_area_um2","core_complete","neighborhood_complete_20_corrected","neighborhood_complete_100_corrected"]
    inventory=objects[cohort_fields].copy();inventory["matched_support"]=common_support(objects)
    inventory.to_csv(output/"audit/object_support.csv",index=False)
    membership=main[["islet_id","object_class"]].drop_duplicates()
    support=inventory.groupby(["object_class","donor_status"],observed=True).agg(source_objects=("islet_id","size"),matched_objects=("matched_support","sum")).reset_index()
    support.to_csv(output/"audit/support_counts.csv",index=False)
    # Exact object lists agree across the three immune compartments and Beta.
    common_ids=set(membership.islet_id)
    for row in endpoints.to_dict("records"):
        q=main
        for key,value in row.items():q=q[q[key].eq(value)]
        target=set(objects.loc[common_support(objects)&objects.object_class.eq(row["object_class"]),"islet_id"])
        if set(q.islet_id)!=target:raise ValueError("Endpoint object support differs within class")
    summary={"matched_objects":len(common_ids),"matched_islets":int(membership.object_class.eq("Islet").sum()),"matched_clusters":int(membership.object_class.eq("EndocrineCluster").sum()),
             "donors":len(cohort),"immune_leaf_categories":leaf_count,"donor_endpoint_rows":len(donors),"planned_test_rows":len(tests),"estimated_tests":int(tests.status.eq("estimated").sum()),
             "unavailable_tests":int(tests.status.ne("estimated").sum()),"descriptive_correlations":int(correlations.status.eq("estimated").sum()),"correlation_p_values":0,"size_tests":0,"Prism_exports":0,"source_modified":False}
    dump(output/"analysis_summary.json",summary)
    return summary


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    a=p.parse_args();print(json.dumps(run(a.inputs,a.output),indent=2))


if __name__=="__main__":main()
