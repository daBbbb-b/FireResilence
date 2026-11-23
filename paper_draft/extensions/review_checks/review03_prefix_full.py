from pathlib import Path
import json, sys, os, time
from collections import Counter
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import Point
from shapely.ops import substring

R=Path("/home/suwen02/boxa/runs/c263h-paper/20261118T010744Z-2948fff")
REPO=R/"repo"
E=Path("/home/suwen02/boxa/evidence/c263h-review/20261121T130840Z-454c8f8")
OUT=E/"scratch/03"
log=(OUT/"review03_prefix_full.log").open("x",encoding="utf-8")
def emit(key,data):
    line=key+" "+json.dumps(data,ensure_ascii=False,default=str)
    print(line,flush=True);log.write(line+"\n");log.flush()
sys.path.insert(0,str(REPO/"paper_draft/extensions"))
from extended_egress import load_context, local_network, closure, contacts, fire_rows
started=time.monotonic()
ctx=load_context(R/"v4data",REPO/"experiment_v4/output/square_boundary_gateways/gateways.json",
                 REPO/"experiment_v4/output/square_origin_population/node_population.csv")
idx=ctx["idx"]
grid=json.loads((R/"v4data/fires/grid.json").read_text())
x0,cell,_,yt,_,dy=grid["geotransform"]
emit("context",{"affinity":sorted(os.sched_getaffinity(0)),"shape":idx.grid_shape,"grid_shape":[grid["ny"],grid["nx"]],
 "radius":idx.contact_radius_m,"nodes":len(idx.node_ids),"edges":len(idx.edge_ids),"eligible_cells":len(idx.valid_cell_flat_indices),
 "travel_min":[float(np.nanmin(ctx["travel0"])),float(np.nanmax(ctx["travel0"]))],"travel_nonfinite":int((~np.isfinite(ctx["travel0"])).sum())})
urban_grid=R/"elm/urban/fp0_veg10_wn/common/grid.json"
if urban_grid.exists():
    ug=json.loads(urban_grid.read_text())
    emit("urban_grid_alignment",{"grid_json":str(urban_grid),"same_shape":(ug.get("nx"),ug.get("ny"))==(grid["nx"],grid["ny"]),
      "same_geotransform":ug.get("geotransform")==grid["geotransform"],"epsg":ug.get("epsg")})
ref=pd.read_csv(REPO/"paper_draft/urban_results/reference120_fires.csv")
M=["safety","connectivity","reliability","efficiency"]
vs=1-ref.groupby("grid_id")[M].mean().mean(axis=1,skipna=False)
draws=pd.read_csv(REPO/"experiment_v4/output/strict_local_v2_resampled/ignition_draws.csv")
prior_grids=pd.read_csv(OUT/"review03_prefix_grids.csv")
selected=[g for g in vs.index if g not in set(prior_grids.grid_id)]
emit("selection",{"rule":"remaining squares; reuse prior 8-square verified results; all 64 weighted samples per square","grids":selected})
records=pd.read_csv(OUT/"review03_prefix_cases.csv").to_dict("records"); witnesses=json.loads((OUT/"review03_prefix_witnesses.json").read_text()); gridsum=prior_grids.to_dict("records")
for gid in selected:
    net=local_network(ctx,gid)
    prefix_pos=np.flatnonzero(net["v_l"]>=len(net["origins"]))
    groups=[idx.edge_cell_indices[i] for i in net["original_ids"]]
    prefixes={}
    trimmed=0; removed=0
    for j in prefix_pos:
        e=int(net["original_ids"][j])
        line=ctx["geometry"].iloc[e]
        a=ctx["points"].loc[int(idx.edge_ids[e][0])]
        if Point(line.coords[-1]).distance(a)<Point(line.coords[0]).distance(a): line=shapely.reverse(line)
        sink_id=int(net["v_l"][j]-len(net["origins"]))
        approaches=ctx["gateways"][gid][sink_id]["approaches"]
        matching=[a for a in approaches if (a["u"],a["v"],a["key"])==idx.edge_ids[e]]
        assert len(matching)==1,(gid,j,matching)
        fraction=matching[0]["fraction_from_u"]
        prefix=substring(line,0,fraction,normalized=True)
        cells=groups[j]
        rr,cc=np.divmod(cells,grid["nx"])
        points=shapely.points(x0+(cc+0.5)*cell,yt-(rr+0.5)*cell)
        keep=shapely.distance(points,prefix)<=idx.contact_radius_m+1e-9
        groups[j]=cells[keep]
        prefixes[int(j)]=(prefix,float(fraction),cells)
        if not keep.all(): trimmed+=1;removed+=int((~keep).sum())
    alt=dict(net,ec=contacts(groups))
    weights=Counter(draws.loc[draws.grid_id==gid,"source_ignition_rank"].astype(int))
    weighted_delta=0.;weighted_unsafe=0.; affected=0; maxdelta=0.; shapes=set();nanmax=0
    for source_rank,multiplicity in sorted(weights.items()):
        for wind in ("diablo","onshore"):
            path=R/"elm/urban/fp0_veg10_wn/ref240/arrivals"/f"{gid}_r{source_rank:02d}_{wind}_W.npz"
            with np.load(path) as f: arr=f["arrival_min"]
            assert arr.shape==idx.grid_shape,(str(path),arr.shape,idx.grid_shape)
            shapes.add(arr.shape);flat=arr.ravel()
            nanmax=max(nanmax,int(np.isnan(flat).sum()))
            assert not np.any(np.isneginf(flat)) and not np.any(flat[np.isfinite(flat)]<0),str(path)
            old_close=closure(flat,net["ec"],120)
            new_close=closure(flat,alt["ec"],120)
            changed=np.flatnonzero(old_close<new_close)
            dv=du=0.
            if len(changed):
                affected+=multiplicity
                old=np.asarray(fire_rows(net,flat,120,range(0,121,10)),float)
                new=np.asarray(fire_rows(alt,flat,120,range(0,121,10)),float)
                old_auc=np.trapezoid(old[:,1:5],x=old[:,0],axis=0)/120
                new_auc=np.trapezoid(new[:,1:5],x=new[:,0],axis=0)/120
                dv=float((new_auc-old_auc).mean())
                du=float(old[-1,9]-new[-1,9])
                row=ref[(ref.grid_id==gid)&(ref.source_ignition_rank==source_rank)&(ref.wind==wind)].iloc[0]
                err=float(np.nanmax(np.abs(old_auc-row[M].to_numpy(dtype=float))))
                assert err<1e-6,(gid,source_rank,wind,err)
                assert np.allclose(old[:,8],new[:,8]),"node exposure unexpectedly changed"
                assert np.array_equal(np.isnan(old[:,1:5]),np.isnan(new[:,1:5]))
                assert np.all((new[:,1:5]>=old[:,1:5]-1e-10)|np.isnan(old[:,1:5])),"less closure worsened indicator"
                if dv>maxdelta:
                    maxdelta=dv
                    j=int(changed[np.argmax(np.nan_to_num(new_close[changed]-old_close[changed],posinf=10000))])
                    prefix,fraction,cells=prefixes[j]
                    chosen=int(cells[np.argmin(flat[cells])])
                    rr,cc=divmod(chosen,grid["nx"])
                    xy=(x0+(cc+0.5)*cell,yt-(rr+0.5)*cell)
                    witness={"grid":gid,"source_rank":int(source_rank),"wind":wind,"edge":idx.edge_ids[int(net["original_ids"][j])],
                      "prefix_fraction":fraction,"travel_prefix_min":float(net["travel_l"][j]),"full_contact_close":float(old_close[j]),
                      "prefix_contact_close":float(new_close[j]),"trigger_cell_flat":chosen,"trigger_cell_xy_m":xy,
                      "trigger_distance_to_prefix_m":Point(xy).distance(prefix),
                      "old_AUC":old_auc.tolist(),"new_AUC":new_auc.tolist(),"delta_V_reduction":dv,
                      "old_pop_unsafe_120":float(old[-1,9]),"new_pop_unsafe_120":float(new[-1,9]),
                      "reproduced_summary_max_error":err,"arrival_file":str(path)}
                    witnesses=[w for w in witnesses if w["grid"]!=gid]+[witness]
            weighted_delta+=multiplicity*dv if np.isfinite(dv) else 0.
            weighted_unsafe+=multiplicity*du
            records.append({"grid_id":gid,"source_rank":int(source_rank),"wind":wind,"multiplicity":int(multiplicity),
              "changed_prefix_deadlines":len(changed),"V_reduction":dv,"unsafe_residents_reduction":du})
    result={"grid_id":gid,"prefixes":len(prefix_pos),"prefixes_with_extra_cells":trimmed,"extra_contact_entries":removed,
      "weighted_cases":sum(weights.values())*2,"weighted_cases_with_early_closure":affected,
      "V_stored":float(vs[gid]),"V_prefix_only":float(vs[gid]-weighted_delta/64),
      "V_reduction":float(weighted_delta/64),"unsafe_residents_reduction_mean":float(weighted_unsafe/64),"arrival_nan_max":nanmax}
    gridsum.append(result);emit("grid_result",result)
pd.DataFrame(records).to_csv(OUT/"review03_prefix_full_cases.csv",index=False)
pd.DataFrame(gridsum).to_csv(OUT/"review03_prefix_full_grids.csv",index=False)
(OUT/"review03_prefix_full_witnesses.json").write_text(json.dumps(witnesses,ensure_ascii=False,indent=2),encoding="utf-8")
emit("witnesses_largest_V_effect",sorted(witnesses,key=lambda w:w["delta_V_reduction"],reverse=True)[:5])
emit("finished",{"unique_fire_cases":len(records),"weighted_cases":int(sum(r["multiplicity"] for r in records)),
 "cases_with_any_deadline_change":sum(r["changed_prefix_deadlines"]>0 for r in records),
 "cases_with_nonzero_V_change":sum(r["V_reduction"]>1e-12 for r in records),"seconds":time.monotonic()-started})

from scipy.stats import spearmanr
summary=pd.DataFrame(gridsum).set_index("grid_id").sort_index()
newv=summary.V_prefix_only.reindex(vs.index)
h=pd.read_csv(REPO/"experiment_v4/output/strict_local_v2_resampled/square_profile/square_indicators.csv").set_index("grid_id").fire_hazard_area_score
p=ref.groupby("grid_id").pop_closed.mean()
def classes(v):
    z=pd.DataFrame({"H":h,"P":p/p.max(),"V":v})
    return (z.ge(z.mean())*[4,2,1]).sum(axis=1).where(z.notna().all(axis=1))
oldclass,newclass=classes(vs),classes(newv)
valid=vs.notna()&newv.notna()
changed_class=(oldclass!=newclass)&valid
emit("all_square_impact",{"squares":len(summary),"defined_V":int(valid.sum()),
 "V_changed_squares":int((summary.V_reduction>1e-12).sum()),
 "V_mean_old":float(vs.mean()),"V_mean_prefix_only":float(newv.mean()),"V_median_old":float(vs.median()),
 "V_median_prefix_only":float(newv.median()),"spearman":float(spearmanr(vs[valid],newv[valid]).statistic),
 "top23_overlap":len(set(vs.nlargest(23).index)&set(newv.nlargest(23).index)),
 "classes_changed":int(changed_class.sum()),"class_change_grids":oldclass.index[changed_class].tolist(),
 "old_class_counts":oldclass.value_counts().sort_index().to_dict(),"new_class_counts":newclass.value_counts().sort_index().to_dict(),
 "sum_mean_unsafe_reduction":float(summary.unsafe_residents_reduction_mean.sum()),
 "largest_V_reductions":summary.nlargest(10,"V_reduction")[["V_stored","V_prefix_only","V_reduction"]].to_dict("index")})
