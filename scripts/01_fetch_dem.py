"""Fetch the site window of the USGS 3DEP 1/3" tile n38w122 (COG on prd-tnm S3) and save locally."""
import rasterio
from rasterio.windows import from_bounds
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import CFG, ROOT
URL = "/vsicurl/" + CFG["site"]["dem_url"]
W, S, E, N = CFG["site"]["dem_bbox_lonlat"]
with rasterio.open(URL) as src:
    win = from_bounds(W, S, E, N, src.transform).round_offsets().round_lengths()
    arr = src.read(1, window=win)
    prof = src.profile.copy()
    prof.update(width=arr.shape[1], height=arr.shape[0], transform=src.window_transform(win))
with rasterio.open(f"{ROOT}/data/raw/USGS_13_n38w122_site.tif", "w", **prof) as dst:
    dst.write(arr, 1)
print(arr.shape, arr.min(), arr.max())
