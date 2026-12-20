"""Fetch exclusion/county boundaries and context (roads, residential) from OpenStreetMap Overpass, with backoff."""
import sys, os, time, json, urllib.request, urllib.parse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import ROOT
Q = {"bounds.json": '[out:json][timeout:150];(way(id:24054743,40261146,40261149,1391029833);relation(id:2455600);relation["boundary"="administrative"]["admin_level"="6"](37.55,-121.70,37.75,-121.35););out geom;',
     "context.json": '[out:json][timeout:180];(way["highway"~"motorway|trunk|primary|secondary|tertiary"](37.52,-121.66,37.76,-121.30);way["landuse"="residential"](37.52,-121.66,37.76,-121.30););out geom;'}
os.makedirs(f"{ROOT}/data/raw/osm", exist_ok=True)
for fn, q in Q.items():
    dst = f"{ROOT}/data/raw/osm/{fn}"
    if os.path.exists(dst) and "--refresh" not in sys.argv: continue
    for wait in (0, 30, 60, 120, 240):
        time.sleep(wait)
        try:
            req = urllib.request.Request("https://overpass-api.de/api/interpreter", urllib.parse.urlencode({"data": q}).encode(), {"User-Agent": "track-concept-script/0.1"})
            body = urllib.request.urlopen(req, timeout=200).read(); json.loads(body); open(dst, "wb").write(body); print("fetched", fn); break
        except Exception as e: print("overpass busy, retrying:", e)
    else: sys.exit(f"could not fetch {fn}")
