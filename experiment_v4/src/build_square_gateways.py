"""Map the directed road crossings that serve as square evacuation exits."""
import argparse
import json
from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely import Point, get_parts, reverse
from shapely.ops import substring

from src.line_b import load_v2_square


def outward_offsets(line, square):
    """Find transitions from the square interior to its exterior in travel order."""
    cuts = {0.0, line.length}
    for part in get_parts(line.intersection(square.boundary)):
        cuts.update(line.project(Point(xy)) for xy in part.coords)
    previous = "inside" if square.covers(Point(line.coords[0])) else None
    cuts = sorted(cuts)
    for start, end in zip(cuts, cuts[1:]):
        if end - start <= 1e-7:
            continue
        midpoint = line.interpolate((start + end) / 2)
        if square.contains(midpoint):
            previous = "inside"
        elif not square.covers(midpoint):
            if previous == "inside":
                yield start
            previous = "outside"


def select(roads, nodes, squares):
    results = []
    for grid_id, square in squares.items():
        exits = {}
        for i in sorted(roads.sindex.query(square.boundary, predicate="intersects")):
            edge = roads.iloc[i]
            line = edge.geometry
            a = nodes[edge.u]
            if Point(line.coords[-1]).distance(a) < Point(line.coords[0]).distance(a):
                line = reverse(line)
            for offset in outward_offsets(line, square):
                point = line.interpolate(offset)
                xy = (round(point.x, 3), round(point.y, 3))
                exit_record = exits.setdefault(xy, dict(x_m=point.x, y_m=point.y, approaches=[]))
                exit_record["approaches"].append(dict(u=int(edge.u), v=int(edge.v), key=int(edge.key),
                    fraction_from_u=offset / line.length, distance_from_u_m=float(edge.length)*offset/line.length,
                    highway=edge.highway, arrow=substring(line, max(0,offset-38),
                        min(line.length,offset+24)).coords[:]))
        results.append(dict(grid_id=grid_id, status="ok" if exits else "no_exit",
                            exit_count=len(exits), exits=list(exits.values())))
    return results


def draw_examples(results, squares, roads, out):
    positive = sorted((r for r in results if r["exits"]), key=lambda r:r["exit_count"])
    empty = [r for r in results if not r["exits"]]
    examples = [positive[round((len(positive)-1)*q)] for q in (0,.25,.5,.75)]
    examples.append(empty[0] if empty else positive[-1])
    for n, result in enumerate(examples, 1):
        gid = result["grid_id"]
        square = squares[gid]
        neighborhood = square.buffer(175)
        fig, ax = plt.subplots(figsize=(7,7), layout="constrained")
        nearby = roads.iloc[roads.sindex.query(neighborhood,predicate="intersects")]
        if len(nearby):
            nearby.plot(ax=ax,color="#aab1b9",linewidth=.7)
        gpd.GeoSeries([square],crs=roads.crs).boundary.plot(ax=ax,color="#283c60",linewidth=1.5)
        for e in result["exits"]:
            for approach in e["approaches"]:
                tail, head = approach["arrow"][0], approach["arrow"][-1]
                ax.annotate("", head, tail, arrowprops=dict(arrowstyle="-|>",color="#087e56",lw=1.1))
            ax.scatter(e["x_m"],e["y_m"],s=16,color="#087e56",zorder=5)
        x0,y0,x1,y1 = neighborhood.bounds
        ax.set(xlim=(x0,x1),ylim=(y0,y1),xticks=[],yticks=[],aspect="equal")
        ax.set_title(f"{gid} | {result['exit_count']} boundary exits",loc="left")
        ax.set_xlabel("Green: outward crossing  |  Blue: square boundary  |  Roads: OSM")
        fig.savefig(out/f"{n:02d}_{gid}.png",dpi=160)
        plt.close(fig)
    return [r["grid_id"] for r in examples]


def main():
    here = Path(__file__).resolve().parents[1] / "data"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    road_file = here/"roads/osm_drive_5km.gpkg"
    roads = gpd.read_file(road_file,layer="edges").to_crs(26910)
    nodes = gpd.read_file(road_file,layer="nodes").to_crs(26910)
    squares = {p.stem:load_v2_square(p) for p in sorted((here/"squares").glob("G1500_*.js"))}
    results = select(roads,dict(zip(nodes.osmid,nodes.geometry)),squares)
    args.out.mkdir(parents=True,exist_ok=True)
    figures = here.parent/"visualizations/square_boundary_gateways"
    figures.mkdir(parents=True,exist_ok=True)
    examples = draw_examples(results,squares,roads,figures)
    for result in results:
        for e in result["exits"]:
            for approach in e["approaches"]:
                del approach["arrow"]
    (args.out/"gateways.json").write_text(json.dumps(results,indent=2),encoding="utf-8")
    print(examples)


if __name__ == "__main__":
    main()

