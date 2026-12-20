import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
dem = np.load(f"{ROOT}/data/dem_utm.npy"); tr = json.load(open(f"{ROOT}/data/dem_utm_tr.json"))
x0, y0 = tr[2], tr[5]; ext = [x0, x0 + dem.shape[1] * 10, y0 - dem.shape[0] * 10, y0]
b = {k: ll2utm(v) for k, v in boundaries_ll().items()}
ctx = json.load(open(f"{ROOT}/data/raw/osm/context.json"))
X0, X1, Y0, Y1 = 630500, 642500, 4158500, 4170000
hs = LightSource(315, 35).hillshade(np.nan_to_num(dem, nan=0), vert_exag=1.5, dx=10, dy=10)
fig, ax = plt.subplots(figsize=(15, 14.4), dpi=100)
ax.imshow(hs, cmap="gray", extent=ext); ax.imshow(dem, cmap="gist_earth", alpha=.5, extent=ext, vmin=50, vmax=600)
xs = np.linspace(ext[0], ext[1], dem.shape[1]); ys = np.linspace(ext[3], ext[2], dem.shape[0])
cs = ax.contour(xs, ys, dem, levels=range(100, 700, 20), colors="k", linewidths=.25); ax.clabel(cs, cs.levels[::5], fontsize=7, fmt="%d")
for e in ctx["elements"]:
    xy = np.array(to_utm.transform([p["lon"] for p in e["geometry"]], [p["lat"] for p in e["geometry"]])).T
    if e["tags"].get("landuse") == "residential": ax.fill(*xy.T, color="red", alpha=.4)
    else: ax.plot(*xy.T, color="yellow", lw=1.2)
for k, c in [("site300", "red"), ("svra", "orange"), ("sjc", "blue")]:
    g = b[k]
    for p in (g.geoms if hasattr(g, "geoms") else [g]): ax.plot(*p.exterior.xy, color=c, lw=2)
ax.set_xlim(X0, X1); ax.set_ylim(Y0, Y1)
ax.set_xticks(np.arange(X0 + 500, X1, 500)); ax.set_yticks(np.arange(Y0 + 500, Y1, 500))
ax.set_xticklabels([f"{v/1000:.1f}" for v in ax.get_xticks()], fontsize=7, rotation=90); ax.set_yticklabels([f"{v/1000:.1f}" for v in ax.get_yticks()], fontsize=7)
ax.grid(lw=.4, color="w", alpha=.6); plt.tight_layout(); plt.savefig(f"{ROOT}/data/terrain_zoom.png")
