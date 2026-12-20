import json, numpy as np, rasterio
from rasterio.warp import reproject, Resampling, calculate_default_transform
from shapely.geometry import Polygon, LineString, MultiPolygon, shape
from shapely.ops import unary_union, polygonize, linemerge
from shapely import transform as shp_transform
from pyproj import Transformer
import os, tomllib
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CFG = tomllib.load(open(f"{ROOT}/config.toml", "rb"))
UTM = "EPSG:32610"
to_utm = Transformer.from_crs("EPSG:4326", UTM, always_xy=True)
to_ll = Transformer.from_crs(UTM, "EPSG:4326", always_xy=True)

def load_dem_utm(res=10.0):
    with rasterio.open(f"{ROOT}/data/raw/USGS_13_n38w122_site.tif") as src:
        tr, w, h = calculate_default_transform(src.crs, UTM, src.width, src.height, *src.bounds, resolution=res)
        out = np.full((h, w), np.nan, np.float32)
        reproject(rasterio.band(src, 1), out, dst_transform=tr, dst_crs=UTM, resampling=Resampling.bilinear, dst_nodata=np.nan)
    return out, tr

def _osm_poly(el):
    if el["type"] == "way":
        return Polygon([(p["lon"], p["lat"]) for p in el["geometry"]])
    lines = [LineString([(p["lon"], p["lat"]) for p in m["geometry"]]) for m in el["members"] if m.get("role") == "outer" and m.get("geometry")]
    return unary_union(list(polygonize(unary_union(lines))))

def boundaries_ll():
    d = json.load(open(f"{ROOT}/data/raw/osm/bounds.json"))
    g = {}
    for el in d["elements"]:
        n = el["tags"].get("name")
        p = _osm_poly(el)
        if n == "Carnegie State Vehicular Recreation Area":
            g["svra"] = unary_union([g.get("svra", Polygon()), p])
        elif n == "LLNL Site 300": g["site300"] = p
        elif n == "San Joaquin County": g["sjc"] = p
        elif n == "Alameda County": g["alameda"] = p
        elif n == "Stanislaus County": g["stanislaus"] = p
    return g

def ll2utm(geom): return shp_transform(geom, lambda xy: np.column_stack(to_utm.transform(xy[:, 0], xy[:, 1])))
def utm2ll(geom): return shp_transform(geom, lambda xy: np.column_stack(to_ll.transform(xy[:, 0], xy[:, 1])))
