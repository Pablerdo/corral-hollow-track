import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LightSource
dem, tr = load_dem_utm()
np.save(f"{ROOT}/data/dem_utm.npy", dem); json.dump(list(tr)[:6], open(f"{ROOT}/data/dem_utm_tr.json", "w"))
b = {k: ll2utm(v) for k, v in boundaries_ll().items()}
for k, v in b.items(): print(k, v.geom_type, round(v.area / 4046.86), "acres", v.is_valid)
x0, y0 = tr.c, tr.f; ext = [x0, x0 + dem.shape[1] * 10, y0 - dem.shape[0] * 10, y0]
hs = LightSource(315, 35).hillshade(np.nan_to_num(dem, nan=0), vert_exag=2, dx=10, dy=10)
fig, ax = plt.subplots(figsize=(16, 11.5), dpi=110)
ax.imshow(hs, cmap="gray", extent=ext); ax.imshow(dem, cmap="terrain", alpha=.45, extent=ext, vmin=0, vmax=900)
cs = ax.contour(np.linspace(ext[0], ext[1], dem.shape[1]), np.linspace(ext[3], ext[2], dem.shape[0]), dem, levels=range(0, 1100, 50), colors="k", linewidths=.3)
ax.clabel(cs, cs.levels[::2], fontsize=6)
for k, c in [("site300", "red"), ("svra", "orange"), ("sjc", "blue")]:
    g = b[k]; gs = g.geoms if hasattr(g, "geoms") else [g]
    for p in gs: ax.plot(*p.exterior.xy, color=c, lw=1.5)
cx, cy = to_utm.transform(-121.46, 37.63); ax.plot(cx, cy, "m*", ms=14)
ax.set_xlim(cx - 14000, cx + 12000); ax.set_ylim(cy - 10000, cy + 9000)
ax.set_xticks(np.arange(round(cx - 14000, -3), cx + 12000, 1000)); ax.set_yticks(np.arange(round(cy - 10000, -3), cy + 9000, 1000))
ax.tick_params(labelsize=6, rotation=90); ax.grid(lw=.3, color="w")
plt.tight_layout(); plt.savefig(f"{ROOT}/data/terrain_overview.png")
print("center utm", cx, cy)
