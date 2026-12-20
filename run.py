#!/usr/bin/env python3
"""Corral Hollow concept circuit pipeline.

  .venv/bin/python run.py                 # export KML/map/profiles/summary from tracks/*.json (optimizes first if none)
  .venv/bin/python run.py --optimize      # re-optimize every zone in config.toml, then export
  .venv/bin/python run.py --optimize B_Long_Valley   # re-optimize one zone only (others kept)
                                          # (warm-starts from tracks/<zone>.json; add --fresh to start from scratch)
  .venv/bin/python run.py --refresh-data  # re-download DEM window and OSM boundaries
  .venv/bin/python run.py --utm 37.60 -121.42        # print UTM coords for a lat/lon (for zone boxes / hand edits)
  .venv/bin/python run.py --open          # open output/map.html when done
"""
import os, sys, glob, subprocess
ROOT = os.path.dirname(os.path.abspath(__file__)); PY = sys.executable; S = f"{ROOT}/scripts"
def step(script, *args):
    print(f"\n== {script} {' '.join(args)}", flush=True)
    subprocess.run([PY, "-I", f"{S}/{script}", *args], check=True, cwd=ROOT)
a = sys.argv[1:]
if "--utm" in a:
    i = a.index("--utm"); from pyproj import Transformer
    x, y = Transformer.from_crs("EPSG:4326", "EPSG:32610", always_xy=True).transform(float(a[i + 2]), float(a[i + 1])); print(f"UTM 10N: {x:.0f}, {y:.0f}"); sys.exit()
refresh = "--refresh-data" in a
step("00_fetch_osm.py", *(["--refresh"] if refresh else []))
if refresh or not os.path.exists(f"{ROOT}/data/raw/USGS_13_n38w122_site.tif"): step("01_fetch_dem.py")
if refresh or not os.path.exists(f"{ROOT}/data/dem_utm.npy"): step("02_terrain.py")
if "--optimize" in a or not glob.glob(f"{ROOT}/tracks/*.json"):
    zones = [z for z in a[a.index("--optimize") + 1:] if not z.startswith("--")] if "--optimize" in a else []
    step("04_optimize.py", *zones, *(["--fresh"] if "--fresh" in a else []))
step("05_export.py")
print(f"\nDone. Open {ROOT}/output/map.html  (KML: output/circuit.kml, summary: output/SUMMARY.md)")
if "--open" in a: subprocess.run(["open", f"{ROOT}/output/map.html"])
