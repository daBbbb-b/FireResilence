from pathlib import Path
import math
import numpy as np
import pandas as pd
import geopandas as gpd
from scipy.stats import rankdata
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from src.line_b import load_v2_square

root=Path(__file__).resolve().parents[1] / "data"
p=root.parent/"output/strict_local_v2_resampled"
out=p/"square_profile"
figures=root.parent/"visualizations/final_result"
figures.mkdir(parents=True,exist_ok=True)
scores=pd.read_csv(out/"square_indicators.csv").set_index("grid_id").sort_index()
fields=["safety","connectivity","reliability","efficiency"]
scores["exposure_normalized"]=scores.exposed_population_120/scores.exposed_population_120.max()
scores["vulnerability"]=1-scores[fields].mean(axis=1,skipna=False)
keys=["fire_hazard_area_score","exposure_normalized","vulnerability"]
scores["composite_score"]=scores[keys].prod(axis=1,skipna=False)
threshold=scores[keys].mean()
scores["class"]=((scores[keys].ge(threshold)*[4,2,1]).sum(axis=1)
                 .where(scores[keys].notna().all(axis=1)).astype("Int64"))
threshold.rename("mean_threshold").to_csv(out/"composite_thresholds.csv")
scores["composite_normalized"]=scores.composite_score/scores.composite_score.max()
scores.to_csv(out/"square_composite_scores.csv")
fields=["safety","connectivity","reliability","efficiency"]
fires=pd.concat(pd.read_csv(p/f"{gid}.csv") for gid in scores.index)
def auc(g):
 g=g.sort_values("minute")
 assert np.array_equal(g.minute,np.arange(0,121,10))
 return pd.Series(np.trapezoid(g[fields],x=g.minute,axis=0)/120,index=fields)
fire_auc=fires.groupby(["grid_id","ignition_rank","wind"])[["minute",*fields]].apply(auc)
exposed=pd.read_csv(out/"exposed_population_by_fire.csv").set_index(fire_auc.index.names)
fire_auc=fire_auc.join(exposed[["exposed_population_120"]])
pair=fire_auc.groupby(level=[0,1]).agg(lambda a:a.mean(skipna=False))
assert len(pair)==111*32
array=pair.to_numpy().reshape(111,32,5)
den=scores.exposed_population_120.max()
haz=scores.fire_hazard_area_score.to_numpy()
def derived(x):
 vuln=1-x[...,:4].mean(axis=-1)
 exp=x[...,4]/den
 return np.stack([*[x[...,i] for i in range(5)],exp,vuln,haz*exp*vuln],axis=-1)
names=fields+["exposed_population_120","exposure_normalized","vulnerability","composite_score"]
assert np.allclose(derived(array.mean(axis=1)),scores[names],equal_nan=True)
def classify(x):
 return 4*(haz>=threshold["fire_hazard_area_score"])+2*(x[...,5]>=threshold["exposure_normalized"])+(x[...,6]>=threshold["vulnerability"])
rows=[]; classes=[]
for k in (8,10,16,32,64):
 n=k//2
 v=array[:,:n]
 reference=derived(v.mean(axis=1))
 rng=np.random.default_rng(20261106+k)
 idx=rng.integers(n,size=(111,2000,n))
 boot=derived(v[np.arange(111)[:,None,None],idx].mean(axis=2).transpose(1,0,2))
 for j,name in enumerate(names):
  valid=np.isfinite(reference[:,j])
  a=reference[valid,j]; b=boot[:,valid,j]
  if j<4: a,b=-a,-b
  ar=rankdata(a); br=rankdata(b,axis=1)
  ar-=ar.mean();br-=br.mean(axis=1,keepdims=True)
  norm=np.linalg.norm(ar)*np.linalg.norm(br,axis=1)
  rho=np.divide(br@ar,norm,out=np.full(2000,np.nan),where=norm>0)
  top=np.argsort(-a,kind="stable")[:23]
  bt=np.argsort(-b,axis=1,kind="stable")[:,:23]
  intersection=np.isin(bt,top).sum(axis=1)
  r=np.nanpercentile(rho,10); q=np.percentile(intersection/(46-intersection),10)
  cutoff=np.sort(a)[-23]
  rows.append((name,k,n,len(a),r,q,r>=.90,q>=.75,int((a==cutoff).sum())))
 valid=np.isfinite(reference[:,6])
 match=(classify(boot)[:,valid]==classify(reference)[valid])
 classes.append((k,n,valid.sum(),np.percentile(match.mean(axis=1),10),match.mean()))
table=pd.DataFrame(rows,columns=["metric","fires","ignition_pairs","squares","spearman_p10","jaccard_p10","overall_stable","top23_stable","tied_at_top23_cutoff"])
table.to_csv(out/"bootstrap_indicator_stability.csv",index=False)
pd.DataFrame(classes,columns=["fires","ignition_pairs","squares","agreement_p10","mean_agreement"]).to_csv(out/"bootstrap_class_stability.csv",index=False)
print(table[table.fires==64].to_string(index=False))
print(classes)
sq=gpd.GeoDataFrame(scores,geometry=[load_v2_square(root/"squares"/f"{i}.js") for i in scores.index],crs=26910)
x,y,X,Y=sq.total_bounds
roads=gpd.read_file(root/"roads/osm_drive_5km.gpkg",layer="edges",bbox=(x,y,X,Y))
roads.geometry=roads.geometry.simplify(25)
cols=fields+["edge_gini_population","rb_edge_BC_population","population_density","fire_hazard_area_score",
 "exposed_population_120","vulnerability","composite_normalized","class"]
titles=["Safety AUC","Connectivity AUC","Reliability AUC","Efficiency AUC","Road Gini | population",
 "BC edge robustness | population","Population density | people/km²","CAL FIRE hazard",
 "Exposed people | 120 min","Vulnerability","Composite | max-normalized","Hazard / exposure / vulnerability"]
fig,axs=plt.subplots(3,4,figsize=(18,14),layout="constrained")
colors=["#8dd3c7","#80b1d3","#bebada","#fb8072","#fdb462","#b3de69","#e78ac3","#762a83"]
for ax,col,title in zip(axs.flat,cols,titles):
 if col=="class":
  sq.plot(ax=ax,color=[colors[int(c)] if pd.notna(c) else "#ddd" for c in sq[col]],edgecolor="white",linewidth=.4)
  ax.legend(handles=[Patch(color=colors[c],label=" / ".join("H" if c&b else "L" for b in (4,2,1))) for c in range(8)],
            loc="lower right",fontsize=6,ncol=2,title="High / Low",title_fontsize=7)
 else:
  sq.plot(ax=ax,column=col,cmap="viridis",legend=True,legend_kwds={"shrink":.60},
          edgecolor="white",linewidth=.4,missing_kwds={"color":"#ddd"})
 roads.plot(ax=ax,color="#222",alpha=.20,linewidth=.19)
 ax.set(title=title,xlim=(x,X),ylim=(y,Y));ax.set_axis_off()
fig.suptitle("Wildfire egress and square profiles | 111 squares\nGray: undefined · Roads © OpenStreetMap contributors")
fig.savefig(figures/"all_twelve_indicators_map.png",dpi=170)
plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(12,5),layout="constrained")
for ax,col,bar in zip(axs,["spearman_p10","jaccard_p10"],[.90,.75]):
 for name,g in table[table.metric!="exposure_normalized"].groupby("metric"):
  ax.plot(g.fires,g[col],marker="o",label=name.replace("_"," "))
 ax.axhline(bar,color="gray",ls="--")
 ax.set(xticks=[8,10,16,32,64],xlabel="Fire samples per square",ylabel=col.replace("_"," "),ylim=(0,1.02))
 ax.grid(alpha=.2)
axs[1].legend(fontsize=8)
fig.savefig(figures/"bootstrap_indicator_stability.png",dpi=180)
