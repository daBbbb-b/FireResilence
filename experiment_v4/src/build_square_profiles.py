from pathlib import Path
import numpy as np, pandas as pd, geopandas as gpd, shapely
from src.line_b import load_v2_square
import argparse
parser = argparse.ArgumentParser(description="Compute final square attributes and fire exposure.")
parser.add_argument("--gdal-bin", type=Path, required=True)
args = parser.parse_args()
root=Path(__file__).resolve().parents[1] / "data"
out=root.parent/"output"
b=out/"strict_local_v2"
p=out/"strict_local_v2_resampled"
dest=p/"square_profile"
dest.mkdir(exist_ok=True)
d=pd.read_csv(p/"square_auc.csv").set_index("grid_id")
for path,column in [(b/"gini/baseline_population_exit_gini.csv","edge_gini_population"),
                    (b/"robustness/baseline_edge_robustness_auc.csv","rb_edge_BC_population")]:
 d=d.join(pd.read_csv(path).set_index("grid_id")[[column]])
sq=gpd.GeoDataFrame(d,geometry=[load_v2_square(root/"squares"/f"{i}.js") for i in d.index],crs=26910)
pop=pd.read_csv(out/"square_origin_population/grid_population_audit.csv").set_index("grid_id")
sq["population_density"]=pop.raster_population/(sq.area/1e6)
hazard=root/"hazard/cal_fire_fhsz.gpkg"
zones=pd.concat([gpd.read_file(hazard,layer=l).to_crs(sq.crs) for l in ("lra_2025_recommended","sra_2024_effective")])
covered=shapely.GeometryCollection()
risk=np.zeros(len(sq))
for level,weight in [(3,1),(2,.67),(1,.33)]:
 geom=shapely.union_all(zones.loc[zones.FHSZ==level,"geometry"].make_valid())
 exclusive=geom.difference(covered)
 risk+=weight*sq.geometry.intersection(exclusive).area.to_numpy()/sq.area.to_numpy()
 covered=covered.union(geom)
assert np.all((risk>=0)&(risk<=1+1e-8))
sq["fire_hazard_area_score"]=risk
from tempfile import TemporaryDirectory
import json
from pyproj import Transformer
from src.allocate_origin_population import read_population

work=root/"fires"
grid=json.loads((work/"grid.json").read_text())
fx,step,_,fy,_,_=grid["geotransform"]
draws=pd.read_csv(p/"ignition_draws.csv")
records=[]
with TemporaryDirectory(dir=root.parent/"temp") as tmp:
 values,meta=read_population(root/"population/berkeley_oakland_population_2020.tif",
                            args.gdal_bin,Path(tmp))
 project=Transformer.from_crs(sq.crs,meta["coordinateSystem"]["wkt"],always_xy=True)
 px,dx,_,py,_,dy=meta["geoTransform"]
 for gid,square in sq.geometry.items():
  a,b,c,d=square.bounds
  r0,r1=max(0,int(np.floor((fy-d)/step))),min(grid["ny"],int(np.ceil((fy-b)/step)))
  c0,c1=max(0,int(np.floor((a-fx)/step))),min(grid["nx"],int(np.ceil((c-fx)/step)))
  rr,cc=np.mgrid[r0:r1,c0:c1]
  left,top=fx+cc.ravel()*step,fy-rr.ravel()*step
  cells=shapely.intersection(shapely.box(left,top-step,left+step,top),square)
  areas=shapely.area(cells)
  native=shapely.transform(cells,project.transform,interleaved=False)
  a,b,c,d=shapely.total_bounds(native)
  ir0,ir1=int(np.floor((d-py)/dy)),int(np.ceil((b-py)/dy))
  ic0,ic1=int(np.floor((a-px)/dx)),int(np.ceil((c-px)/dx))
  assert 0<=ir0<ir1<=values.shape[0] and 0<=ic0<ic1<=values.shape[1]
  ir,ic=np.mgrid[ir0:ir1,ic0:ic1]
  pl,pt=px+ic.ravel()*dx,py+ir.ravel()*dy
  pixels=shapely.box(pl,pt+dy,pl+dx,pt)
  population=values[ir,ic].ravel()
  good=np.isfinite(population)&(population>0)
  pixels,population=pixels[good],population[good]
  i,j=shapely.STRtree(pixels).query(native,predicate="intersects")
  overlap=shapely.area(shapely.intersection(native[i],pixels[j]))
  weights=np.bincount(i,weights=overlap*population[j]/abs(dx*dy),minlength=len(cells))
  cache={}
  for draw in draws.loc[draws.grid_id==gid].itertuples():
   for wind in ("diablo","onshore"):
    key=(draw.source_ignition_rank,wind)
    if key not in cache:
     with np.load(work/"arrivals"/f"{gid}_r{key[0]:02d}_{wind}_W.npz") as fire:
      z=fire["arrival_min"][r0:r1,c0:c1].ravel()
     burned=(z>=0)&(z<=120)
     cache[key]=(weights[burned].sum(),areas[burned].sum())
    people,area=cache[key]
    records.append((gid,draw.ignition_rank,draw.source_ignition_rank,wind,people,area))
fires=pd.DataFrame(records,columns=["grid_id","ignition_rank","source_ignition_rank","wind","exposed_population_120","burned_area_m2_120"])
assert len(fires)==111*64 and fires.groupby("grid_id").size().eq(64).all()
fires.to_csv(dest/"exposed_population_by_fire.csv",index=False)
sq["exposed_population_120"]=fires.groupby("grid_id").exposed_population_120.mean()
metrics=sq.drop(columns="geometry")
metrics.to_csv(dest/"square_indicators.csv")
