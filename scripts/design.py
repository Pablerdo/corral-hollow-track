"""Track model: closed periodic spline through control points + a forced straight; metrics & scoring."""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from scipy.interpolate import splprep, splev
from scipy.ndimage import map_coordinates, uniform_filter, gaussian_filter1d, gaussian_filter
from shapely.geometry import Point, box
from shapely.prepared import prep
from scipy.spatial import cKDTree

DEM = np.load(f"{ROOT}/data/dem_utm.npy"); TR = json.load(open(f"{ROOT}/data/dem_utm_tr.json"))
X0, Y0, RES = TR[2], TR[5], 10.0
DEMS = gaussian_filter(np.nan_to_num(DEM, nan=0), 1.0)
TPI = DEMS - uniform_filter(DEMS, 81)            # elev minus mean within ~400 m: <0 valley, >0 ridge
B = {k: ll2utm(v) for k, v in boundaries_ll().items()}
EXCL = unary_union([B["site300"], B["svra"]])
ALLOWED = B["sjc"].difference(EXCL.buffer(CFG["site"]["exclusion_setback_m"]))   # 400 m setback from Site 300 / SVRA
_ctx = json.load(open(f"{ROOT}/data/raw/osm/context.json"))
RESID = unary_union([Polygon(np.array(to_utm.transform([p["lon"] for p in e["geometry"]], [p["lat"] for p in e["geometry"]])).T)
                     for e in _ctx["elements"] if e["tags"].get("landuse") == "residential" and len(e["geometry"]) > 3]).buffer(0)
ROADS = unary_union([LineString(np.array(to_utm.transform([p["lon"] for p in e["geometry"]], [p["lat"] for p in e["geometry"]])).T)
                     for e in _ctx["elements"] if "highway" in e["tags"]])

def sample(arr, x, y):
    x, y = np.asarray(x, float), np.asarray(y, float); r = map_coordinates(arr, [np.atleast_1d((Y0 - y) / RES - .5), np.atleast_1d((x - X0) / RES - .5)], order=1, mode="nearest")
    return r if x.ndim else r[0]

def best_straight(region, L=1250, step=100):
    """Find a valley-floor straight in a region: low grade, negative TPI, flat cross-section."""
    best = None
    x0, y0, x1, y1 = region.bounds
    for cx in np.arange(x0 + 600, x1 - 600, step):
        for cy in np.arange(y0 + 600, y1 - 600, step):
            for ang in np.radians(np.arange(0, 180, 7.5)):
                d = np.array([np.cos(ang), np.sin(ang)]); t = np.linspace(-L / 2, L / 2, 26)
                xs, ys = cx + t * d[0], cy + t * d[1]
                z = sample(DEMS, xs, ys); g = np.abs(np.diff(z)) / (L / 25)
                if g.max() > .06 or abs(z[-1] - z[0]) / L > .045: continue
                n = np.array([-d[1], d[0]]); zl = sample(DEMS, xs + 40 * n[0], ys + 40 * n[1]); zr = sample(DEMS, xs - 40 * n[0], ys - 40 * n[1])
                cross = np.abs(zl - zr).mean() / 80
                s = sample(TPI, xs, ys).mean() + 30 * g.mean() + 40 * cross
                if best is None or s < best[0]:
                    best = (s, np.array([xs[0], ys[0]]), np.array([xs[-1], ys[-1]]))
    return best

TC = CFG["track"]
GMAX = TC["max_grade"]

class Track:
    def __init__(self, P, Q, ctrl):
        self.P, self.Q, self.ctrl = np.asarray(P, float), np.asarray(Q, float), np.asarray(ctrl, float)
    def points(self):
        n = max(3, int(np.linalg.norm(self.Q - self.P) // 120))
        st = self.P + np.linspace(0, 1, n + 1)[:, None] * (self.Q - self.P)
        return np.vstack([st, self.ctrl])
    def build(self, ds=5.0):
        pts = self.points(); pts = np.vstack([pts, pts[:1]])
        tck, _ = splprep(pts.T, s=0, per=1, k=3)
        u = np.linspace(0, 1, 6000, endpoint=False)
        x, y = splev(u, tck); dx, dy = splev(u, tck, der=1); ddx, ddy = splev(u, tck, der=2)
        sp = np.hypot(dx, dy); k = (dx * ddy - dy * ddx) / sp ** 3
        s = np.concatenate([[0], np.cumsum(sp[:-1] / 6000)]); L = s[-1] + sp[-1] / 6000
        S = np.arange(0, L, ds)
        self.s, self.L = S, L
        self.x, self.y = np.interp(S, s, x), np.interp(S, s, y)
        self.k = np.interp(S, s, k)
        # start/finish: middle of the forced straight
        mid = (self.P + self.Q) / 2; i0 = np.argmin(np.hypot(self.x - mid[0], self.y - mid[1]))
        self.x, self.y, self.k = (np.roll(a, -i0) for a in (self.x, self.y, self.k))
        # direction: run the straight P->Q
        if np.dot([self.x[2] - self.x[0], self.y[2] - self.y[0]], self.Q - self.P) < 0:
            self.x, self.y, self.k = self.x[::-1].copy(), self.y[::-1].copy(), -self.k[::-1].copy()
            self.x, self.y, self.k = (np.roll(a, 1) for a in (self.x, self.y, self.k))
        self.z = sample(DEMS, self.x, self.y)
        # design profile: periodic smoothing (sigma 45 m) approximates graded roadway; cut/fill = design - terrain
        # graded profile: mean of the grade-limited upper (cut) and lower (fill) envelopes of the terrain -> |grade| <= GMAX,
        # then light smoothing for vertical curves. Earthworks (design - terrain) become the cost instead of grade.
        n = len(self.z); zz = np.concatenate([self.z] * 3); ss = np.arange(3 * n) * ds; g = GMAX
        up = np.minimum(np.minimum.accumulate(zz - g * ss) + g * ss, (np.minimum.accumulate((zz + g * ss)[::-1])[::-1]) - g * ss)
        lo = np.maximum(np.maximum.accumulate(zz + g * ss) - g * ss, (np.maximum.accumulate((zz - g * ss)[::-1])[::-1]) + g * ss)
        self.zd = gaussian_filter1d((up + lo) / 2, TC["vertical_smoothing_m"] / ds)[n:2 * n]
        self.grade = np.gradient(np.concatenate([self.zd[-2:], self.zd, self.zd[:2]]), ds)[2:-2]
        return self

    def corners(self, r_enter=350.0):
        R = 1 / np.maximum(np.abs(self.k), 1e-9); hot = R < r_enter
        hot = np.convolve(np.concatenate([hot, hot[:10]]).astype(float), np.ones(7), "same")[:len(hot)] > 0  # bridge tiny gaps
        if hot.all(): return []
        start = np.argmin(hot); h = np.roll(hot, -start); out = []
        i = 0; n = len(h)
        while i < n:
            if h[i]:
                j = i
                while j < n and h[j]: j += 1
                idx = (np.arange(i, j) + start) % n
                turn = np.degrees(np.abs(np.sum(self.k[idx]) * 5.0))
                if turn >= 25:
                    out.append(dict(i0=int(idx[0]), i1=int(idx[-1]), s=float(self.s[idx[len(idx) // 2]]), rmin=float(R[idx].min()),
                                    turn=float(turn), dir="R" if np.sum(self.k[idx]) < 0 else "L", grade=float(np.abs(self.grade[idx]).mean())))
                i = j
            else: i += 1
        return out

    def straights(self, rmin=1500.0, minlen=300.0):
        st = 1 / np.maximum(np.abs(self.k), 1e-9) > rmin
        start = np.argmin(st); h = np.roll(st, -start); out = []; i = 0; n = len(h)
        while i < n:
            if h[i]:
                j = i
                while j < n and h[j]: j += 1
                if (j - i) * 5 >= minlen: out.append(((np.arange(i, j) + start) % n))
                i = j
            else: i += 1
        return sorted(out, key=len, reverse=True)

    def separation_violation(self, step=5):
        """Sum of (min_sep - d) over pairs of points < min_sep apart that are > 4*min_sep apart along the track."""
        sep = TC["min_separation_m"]; xy = np.column_stack([self.x[::step], self.y[::step]]); n = len(xy); ds = 5.0 * step
        pairs = cKDTree(xy).query_pairs(sep, output_type="ndarray")
        if len(pairs) == 0: return 0.0
        along = np.abs(pairs[:, 0] - pairs[:, 1]); along = np.minimum(along, n - along) * ds
        pairs = pairs[along > 4 * sep]
        if len(pairs) == 0: return 0.0
        d = np.linalg.norm(xy[pairs[:, 0]] - xy[pairs[:, 1]], axis=1)
        return float(np.sum(sep - d)) * ds / sep

    def metrics(self, region=None):
        line = LineString(np.column_stack([self.x, self.y]))
        c = self.corners(); st = self.straights()
        prom = 0; zd = self.zd
        for i in range(0, len(zd), 2):  # crests: local maxima with >=6 m prominence over +-250 m
            w = zd[np.arange(i - 50, i + 51) % len(zd)]
            if zd[i] == w.max() and zd[i] - w.min() >= 6: prom += 1
        vk = np.gradient(np.concatenate([self.grade[-3:], self.grade, self.grade[:3]]), 5.0)[3:-3]  # 1 / vertical radius
        m = dict(length=self.L, erange=float(zd.max() - zd.min()), maxgrade=float(np.abs(self.grade).max()),
                 cutfill_rms=float(np.sqrt(np.mean((zd - self.z) ** 2))), cutfill_max=float(np.abs(zd - self.z).max()),
                 ncorners=len(c), corners=c, rmin=min([x["rmin"] for x in c], default=9e9),
                 nslow=sum(x["rmin"] < 25 for x in c), ntight=sum(x["rmin"] < TC["min_hairpin_radius_m"] for x in c),
                 nfast=sum(x["rmin"] >= 120 for x in c), nmed=sum(45 <= x["rmin"] < 120 for x in c),
                 longest=len(st[0]) * 5.0 if st else 0.0, crests=prom, simple=line.is_simple,
                 outside=line.difference(ALLOWED).length + (line.difference(region).length if region is not None else 0),
                 straight_tpi=float(TPI[0, 0]) if not st else float(sample(TPI, self.x[st[0]], self.y[st[0]]).mean()),
                 resid_1mi=line.buffer(1609).intersection(RESID).area / 4046.86,
                 crest_viol=float(5.0 * np.sum(vk < -1 / TC["min_crest_radius_m"])), sag_viol=float(5.0 * np.sum(vk > 1 / TC["min_sag_radius_m"])),
                 kinks=sum(1 for x in c if x["rmin"] < 25 and x["turn"] < 60),
                 sep_viol=self.separation_violation(), shape=float(4 * np.pi * Polygon(np.column_stack([self.x, self.y])).buffer(0).area / self.L ** 2),
                 sweeper_grade=float(np.mean([x["grade"] for x in c if x["rmin"] >= 80])) if any(x["rmin"] >= 80 for x in c) else 0.0)
        return m

def score(m):
    """Lower is better. Hard-ish constraints as penalties, 'fun' as rewards."""
    p = 0.0
    lo, hi = TC["length_m"]; elo, ehi = TC["elevation_change_m"]
    p += 1e-3 * max(0, lo - m["length"]) ** 1.5 + 1e-3 * max(0, m["length"] - hi) ** 1.5
    p += 4000 * max(0, m["maxgrade"] - GMAX - .005)
    p += 30 * max(0, elo - m["erange"]) + 30 * max(0, m["erange"] - ehi)
    p += 25 * max(0, m["cutfill_rms"] - TC["earthworks_rms_m"]) + 6 * max(0, m["cutfill_max"] - TC["earthworks_max_m"])
    p += 0.15 * (m["crest_viol"] + m["sag_viol"]) + 50 * m["kinks"] + 0.5 * m["sep_viol"]
    p += 60 * m["ntight"] + 40 * max(0, m["nslow"] - TC["max_hairpins"])
    p += 0.2 * max(0, TC["min_straight_m"] - m["longest"])
    p += 0.5 * m["outside"] + (0 if m["simple"] else 300)
    p += 2 * max(0, m["straight_tpi"] + 3) + 0.5 * m["resid_1mi"]
    fun = (min(m["erange"], ehi - 10) / 4 + 6 * min(m["crests"], 4) + 5 * min(m["nfast"], 6) + 3 * min(m["nmed"], 6)
           + 8 * min(m["nslow"] + sum(1 for c in m["corners"] if 25 <= c["rmin"] < 45), 2)
           + 150 * min(m["shape"], .3) - 8 * max(0, m["ncorners"] - 20) - 8 * max(0, 11 - m["ncorners"]) - 150 * max(0, m["sweeper_grade"] - .08))
    return p - fun
