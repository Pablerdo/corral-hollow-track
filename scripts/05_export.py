import sys, os, glob, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from design import *
from shapely.affinity import rotate
import simplekml, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = f"{ROOT}/output"; MI = 1609.344
cands = {}
for f in sorted(glob.glob(f"{ROOT}/tracks/*.json")):
    j = json.load(open(f)); P, Q, C = (np.array(j[k], float) for k in ("straight_start", "straight_end", "control_points"))
    t = Track(P, Q, C).build(); cands[j["name"]] = dict(P=P, Q=Q, C=C, score=score(t.metrics(box(*j["zone_box_utm"]))))
# Nearby airports (runway lengths from FAA data as recalled; verify before relying on them)
AIRPORTS = [(a["name"], *a["latlon"], a["runways"]) for a in CFG["airports"]]
AC, PC = CFG["airstrip"], CFG["paddock"]; RINGS = CFG["buffers"]["rings_miles"]

def lapsim(t):
    """Point-mass GT3-ish lap: mu 1.6 lateral, 300 W/kg-ish power, 13 m/s2 braking, grade included."""
    R = 1 / np.maximum(np.abs(gaussian_filter1d(np.concatenate([t.k] * 3), 3)[len(t.k):2 * len(t.k)]), 1e-6)
    v = np.minimum(np.sqrt(1.6 * 9.81 * R), 290 / 3.6); ds = 5.0; n = len(v)
    for _ in range(2):
        for i in range(1, 2 * n):
            a, b = (i - 1) % n, i % n
            acc = min(8.0, 330 / max(v[a], 1)) - 9.81 * t.grade[a] - 4e-4 * v[a] ** 2
            v[b] = min(v[b], np.sqrt(max(v[a] ** 2 + 2 * acc * ds, 1)))
        for i in range(2 * n, 0, -1):
            a, b = i % n, (i - 1) % n
            dec = 13.0 + 9.81 * t.grade[b]
            v[b] = min(v[b], np.sqrt(v[a] ** 2 + 2 * dec * ds))
    return v, float(np.sum(ds / v))

def shielding(t, idx, ring):
    """% of sight lines from the main straight (car 1 m) to the 1-mile ring (listener 1.5 m) blocked by terrain."""
    blocked = tot = 0
    for i in idx[::10]:
        sx, sy, sz = t.x[i], t.y[i], t.zd[i] + 1.0
        for a in np.radians(np.arange(0, 360, 5)):
            ray = LineString([(sx, sy), (sx + 6000 * np.cos(a), sy + 6000 * np.sin(a))])
            hit = ray.intersection(ring.exterior)
            if hit.is_empty: continue
            d = min(Point(sx, sy).distance(g) for g in getattr(hit, "geoms", [hit]))
            tt = np.linspace(.03, .97, int(d // 20)); xs, ys = sx + tt * d * np.cos(a), sy + tt * d * np.sin(a)
            rz = sample(DEMS, sx + d * np.cos(a), sy + d * np.sin(a)) + 1.5
            tot += 1; blocked += np.any(sample(DEMS, xs, ys) > sz + tt * (rz - sz) + 0.5)
    return 100 * blocked / max(tot, 1)

def place_paddock(t, track_buf):
    FR = PC['frontage_m'] / 2; DP = PC['acres'] * 4046.86 / PC['frontage_m']
    i = 0; d = np.array([t.x[3] - t.x[0], t.y[3] - t.y[0]]); d /= np.linalg.norm(d); n = np.array([-d[1], d[0]])
    best = None
    for side in (1, -1):
        for shift in range(-700, 701, 50):
          for off in (30, 90, 160):
            c0 = np.array([t.x[i], t.y[i]]) + d * shift + side * n * off
            corners = [c0 - d * FR, c0 + d * FR, c0 + d * FR + side * n * DP, c0 - d * FR + side * n * DP]
            pg = Polygon(corners)
            if pg.intersects(track_buf) or not ALLOWED.contains(pg): continue
            g = np.array(pg.exterior.coords)[:4]; uu, vv = np.meshgrid(np.linspace(0, 1, 9), np.linspace(0, 1, 7))
            px = g[0][0] + uu * (g[1][0] - g[0][0]) + vv * (g[3][0] - g[0][0]); py = g[0][1] + uu * (g[1][1] - g[0][1]) + vv * (g[3][1] - g[0][1])
            z = sample(DEMS, px.ravel(), py.ravel()); A = np.column_stack([px.ravel(), py.ravel(), np.ones(z.size)])
            res = z - A @ np.linalg.lstsq(A, z, rcond=None)[0]; slope = np.hypot(*np.linalg.lstsq(A, z, rcond=None)[0][:2])
            sc = res.std() + 100 * max(0, slope - .04) + abs(shift) / 200 + off / 60
            if best is None or sc < best[0]: best = (sc, pg, c0, side, d, n, slope, res.std())
    if best is None: return None
    _, pg, c0, side, d, n, slope, rough = best
    pit = Polygon([c0 - d * FR, c0 + d * FR, c0 + d * FR + side * n * DP * .4, c0 - d * FR + side * n * DP * .4])
    lots = []
    rows = np.linspace(DP * .43, DP - 100, PC["villa_rows"]); pitch = (2 * FR - 30) / PC["villa_lots_per_row"]
    for off in rows:
        for k in range(PC["villa_lots_per_row"]):
            a = c0 - d * FR + d * (15 + k * pitch) + side * n * off
            lots.append(Polygon([a, a + d * (pitch - 5), a + d * (pitch - 5) + side * n * 90, a + side * n * 90]))
    return dict(poly=pg, pit=pit, lots=lots, slope=slope, rough=rough)

def place_airstrip(t, ring2, avoid):
    best = None; L, W = AC["length_ft"] * .3048, AC["width_ft"] * .3048
    xs = np.arange(ring2.bounds[0], ring2.bounds[2], 150); ys = np.arange(ring2.bounds[1], ring2.bounds[3], 150)
    road_buf = ROADS.buffer(AC["road_clearance_m"]); res_buf = RESID.buffer(AC["home_clearance_m"])
    for hdg in AC["headings_true_deg"]:  # true heading of runway, NW-SE family (prevailing NW wind)
        a = np.radians(90 - hdg); d = np.array([np.cos(a), np.sin(a)]); n = np.array([-d[1], d[0]])
        for cx in xs:
            for cy in ys:
                c = np.array([cx, cy]); e0, e1 = c - d * L / 2, c + d * L / 2
                if not (ring2.contains(Point(*e0)) and ring2.contains(Point(*e1))): continue
                strip = Polygon([e0 - n * 75, e1 - n * 75, e1 + n * 75, e0 + n * 75])
                if strip.intersects(avoid) or strip.intersects(road_buf) or strip.intersects(res_buf) or not ALLOWED.contains(strip): continue
                tt = np.linspace(0, 1, 40); z = np.concatenate([sample(DEMS, *(e0[:, None] + np.outer(d, tt * L) + o * n[:, None])) for o in (-40, 0, 40)])
                tl = np.tile(tt * L, 3); A = np.column_stack([tl, np.ones_like(tl)]); coef = np.linalg.lstsq(A, z, rcond=None)[0]
                rough = (z - A @ coef).std(); g = abs(coef[0])
                sc = rough + 400 * max(0, g - AC["max_grade"]) + abs(hdg - AC["headings_true_deg"][len(AC["headings_true_deg"]) // 2]) / 10
                if best is None or sc < best[0]: best = (sc, c, d, n, hdg, g, rough, strip)
    if best is None: return None
    _, c, d, n, hdg, g, rough, strip = best
    print("   airstrip best", np.round(to_ll.transform(*c), 4), "rough", round(rough, 1), "grade", round(g, 4))
    rw = Polygon([c - d * L / 2 - n * W / 2, c + d * L / 2 - n * W / 2, c + d * L / 2 + n * W / 2, c - d * L / 2 + n * W / 2])
    return dict(runway=rw, strip=strip, hdg=hdg, grade=g, rough=rough, center=c, elev=float(sample(DEMS, *c)))

GB = [(0.03, "ff3ca03c", "#3ca03c", "0–3%"), (0.06, "ff32cdb4", "#b4cd32", "3–6%"), (0.10, "ff00d7ff", "#ffd700", "6–10%"),
      (0.14, "ff008cff", "#ff8c00", "10–14%"), (9, "ff2020e0", "#e02020", ">14%")]
def gbin(g): return next(i for i, b in enumerate(GB) if abs(g) < b[0])

def runs(t):
    b = np.array([gbin(g) for g in t.grade]); out = []; s = 0
    for i in range(1, len(b) + 1):
        if i == len(b) or b[i] != b[s]:
            idx = list(range(s, min(i + 1, len(b)))) + ([0] if i == len(b) else []); out.append((b[s], idx)); s = i
    return out

def ll(g): return utm2ll(g)
def cidx(cn, n): return np.arange(cn["i0"], cn["i1"] + 1) if cn["i1"] >= cn["i0"] else np.r_[cn["i0"]:n, 0:cn["i1"] + 1]
def vmin(r, cn): return r["v"][cidx(cn, len(r["v"]))].min() * 3.6
def coords_ll(x, y): lon, lat = to_ll.transform(x, y); return list(zip(lon, lat))

results = {}
for name, c in cands.items():
    t = Track(c["P"], c["Q"], c["C"]).build(); m = t.metrics(); line = LineString(np.column_stack([t.x, t.y]))
    ring1, ring2 = line.buffer(RINGS[0] * MI, 64), line.buffer(RINGS[-1] * MI, 64)
    st = t.straights(); v, lap = lapsim(t)
    pad = place_paddock(t, line.buffer(20))
    avoid = line.buffer(250).union(pad["poly"].buffer(100) if pad else Polygon())
    air = place_airstrip(t, ring2, avoid)
    shield = shielding(t, st[0], ring1)
    corners = t.corners()
    flow = 100 * float(np.mean(v * 3.6 > 160))
    results[name] = dict(t=t, m=m, line=line, ring1=ring1, ring2=ring2, st=st, v=v, lap=lap, pad=pad, air=air, shield=shield, corners=corners, flow=flow,
                         score=c["score"])
    print(name, f"lap {lap:.1f}s avg {t.L / lap * 3.6:.0f} km/h top {v.max() * 3.6:.0f}  flow(>160kmh) {flow:.0f}%  shield {shield:.0f}%  "
          f"paddock slope {pad['slope']*100 if pad else -1:.1f}%  air {air['hdg'] if air else None} g={air['grade']*100 if air else -1:.2f}% rough={air['rough'] if air else -1:.1f}")

# pick best: composite of optimizer score (constraints + fun), flow, and elevation change in the 80–120 band
def rank(r):  # lower is better: constraint fit (score), flow, elevation change in band, and a lap that uses its land (not a drag strip + hairpin)
    m = r["m"]; return r["score"] - 0.4 * r["flow"] - 0.3 * min(m["erange"], 120) + 0.3 * max(0, m["erange"] - 120) - 300 * min(m["shape"], .3)
order = sorted(results, key=lambda k: rank(results[k])); best = order[0]
print("ranking:", order)
pickle.dump({k: {kk: vv for kk, vv in r.items() if kk != "t"} for k, r in results.items()}, open(f"{ROOT}/data/results.pkl", "wb"))

# ---------- profiles ----------
for name, r in results.items():
    t = r["t"]; fig, (a1, a2) = plt.subplots(2, 1, figsize=(12, 6.2), sharex=True, height_ratios=[3, 1.4], dpi=130)
    km = t.s / 1000
    a1.fill_between(km, t.zd.min() - 10, t.zd, color="#e9edf2")
    a1.plot(km, t.z, color="#9aa4b1", lw=.8, label="existing ground")
    for b, idx in runs(t): a1.plot(km[idx[:len(idx) - (1 if idx[-1] == 0 else 0)]], t.zd[idx[:len(idx) - (1 if idx[-1] == 0 else 0)]], color=GB[b][2], lw=2.4)
    for j, cn in enumerate(r["corners"], 1):
        i = (cn["i0"] + cn["i1"]) // 2 if cn["i1"] >= cn["i0"] else cn["i0"]
        a1.annotate(f"T{j}", (km[i], t.zd[i]), xytext=(0, 7), textcoords="offset points", ha="center", fontsize=7, color="#333")
    a1.set_ylabel("Elevation (m)"); a1.grid(alpha=.3)
    a1.set_title(f"{name.replace('_', ' ')}: {t.L/1000:.2f} km, {r['m']['erange']:.0f} m elevation change, max grade {r['m']['maxgrade']*100:.1f}%, "
                 f"{len(r['corners'])} corners", fontsize=11, loc="left")
    from matplotlib.lines import Line2D
    a1.legend(handles=[Line2D([], [], color="#9aa4b1", lw=1, label="existing ground")] + [Line2D([], [], color=g[2], lw=2.4, label=f"graded track {g[3]}") for g in GB],
              fontsize=7, ncol=6, loc="upper center", frameon=False, bbox_to_anchor=(.5, -0.02))
    a2.plot(km, r["v"] * 3.6, color="#2b5d9c", lw=1.2); a2.set_ylabel("Sim speed (km/h)"); a2.set_xlabel("Distance from start/finish (km)"); a2.grid(alpha=.3)
    a2.set_title(f"GT3-style point-mass sim: lap {r['lap']//60:.0f}:{r['lap']%60:04.1f}, avg {t.L/r['lap']*3.6:.0f} km/h", fontsize=8, loc="left")
    plt.tight_layout(); plt.savefig(f"{OUT}/profile_{name}.png"); plt.close()

# ---------- KML ----------
os.makedirs(OUT, exist_ok=True)
kml = simplekml.Kml(name=CFG["site"]["name"])
def kpoly(f, g, nm, line_c, fill_c, w=2, vis=1):
    for p in getattr(g, "geoms", [g]):
        pg = f.newpolygon(name=nm, outerboundaryis=list(ll(p).exterior.coords), visibility=vis)
        pg.style.linestyle.color, pg.style.linestyle.width, pg.style.polystyle.color = line_c, w, fill_c
        pg.altitudemode = simplekml.AltitudeMode.clamptoground; pg.tessellate = 1
fx = kml.newfolder(name="Exclusions (do not build)")
kpoly(fx, B["site300"], "LLNL Site 300", "ff0000ff", "300000ff"); kpoly(fx, B["svra"], "Carnegie SVRA", "ff0080ff", "300080ff")
fa = kml.newfolder(name="Nearby airports")
for nm, la, lo, rw in AIRPORTS: fa.newpoint(name=nm, coords=[(lo, la)], description=rw)
for name in order:
    r = results[name]; t = r["t"]; vis = 1 if name == best else 0
    f = kml.newfolder(name=f"{'★ ' if name == best else ''}{name.replace('_', ' ')}", visibility=vis)
    ft = f.newfolder(name="Track centerline (colored by grade)", visibility=vis)
    for b, idx in runs(t):
        ls = ft.newlinestring(name=GB[b][3], coords=coords_ll(t.x[idx], t.y[idx]), visibility=vis)
        ls.style.linestyle.color, ls.style.linestyle.width = GB[b][1], 5; ls.tessellate = 1
    fc = f.newfolder(name="Corners", visibility=vis)
    for j, cn in enumerate(r["corners"], 1):
        i = (cn["i0"] + cn["i1"]) // 2 if cn["i1"] >= cn["i0"] else cn["i0"]
        p = fc.newpoint(name=f"T{j}", coords=coords_ll([t.x[i]], [t.y[i]]), visibility=vis,
                        description=f"{cn['dir']}-hander, min radius {cn['rmin']:.0f} m, turn {cn['turn']:.0f}°, sim min speed {vmin(r, cn):.0f} km/h")
        p.style.iconstyle.scale = .6
    p = f.newpoint(name="Start / Finish", coords=coords_ll([t.x[0]], [t.y[0]]), visibility=vis)
    for ring, nm, col in ((r["ring1"], f"{RINGS[0]}-mile buffer", "ff00ffff"), (r["ring2"], f"{RINGS[-1]}-mile buffer", "ff00a5ff")):
        ls = f.newlinestring(name=nm, coords=list(ll(ring).exterior.coords), visibility=vis); ls.style.linestyle.color, ls.style.linestyle.width = col, 2; ls.tessellate = 1
    if r["air"]:
        kpoly(f, r["air"]["runway"], f"Airstrip {AC['length_ft']:,} ft, heading {r['air']['hdg']}°/{r['air']['hdg']-180}° true", "ffffffff", "c0404040", 2, vis)
        kpoly(f, r["air"]["strip"], "Runway safety strip", "80ffffff", "20ffffff", 1, vis)
    if r["pad"]:
        kpoly(f, r["pad"]["poly"], f"Paddock + garage-villa district ({PC['acres']} ac)", "ffff00ff", "30ff00ff", 2, vis)
        kpoly(f, r["pad"]["pit"], "Pit building / paddock (40 ac)", "ffff00ff", "60ff00ff", 1, vis)
        fl = f.newfolder(name="Garage-villa lots", visibility=vis)
        for k, lot in enumerate(r["pad"]["lots"], 1): kpoly(fl, lot, f"Villa lot {k}", "ffffffff", "50a0e0ff", 1, vis)
kml.save(f"{OUT}/circuit.kml")

# ---------- browsable map (Leaflet) ----------
def gj(g): return json.loads(json.dumps(ll(g).__geo_interface__))
data = {"title": CFG["site"]["name"], "rings": RINGS, "order": order, "best": best, "grades": [[g[2], g[3]] for g in GB], "airports": [[n, la, lo, rw] for n, la, lo, rw in AIRPORTS],
        "excl": {"LLNL Site 300": gj(B["site300"]), "Carnegie SVRA": gj(B["svra"])}, "c": {}}
for name in order:
    r = results[name]; t = r["t"]; m = r["m"]
    segs = [[GB[b][2], [[la, lo] for lo, la in coords_ll(t.x[idx], t.y[idx])], float(np.abs(t.grade[idx]).max())] for b, idx in runs(t)]
    corners = []
    for j, cn in enumerate(r["corners"], 1):
        i = (cn["i0"] + cn["i1"]) // 2 if cn["i1"] >= cn["i0"] else cn["i0"]; lo, la = to_ll.transform(t.x[i], t.y[i])
        corners.append([la, lo, f"T{j}", f"{cn['dir']}-hander · R{cn['rmin']:.0f} m · {cn['turn']:.0f}° · ~{vmin(r, cn):.0f} km/h min"])
    lo, la = to_ll.transform(t.x[0], t.y[0])
    cen = to_ll.transform(*np.array(r["line"].centroid.coords[0]))
    air = r["air"]
    dists = [[n, Point(*to_utm.transform(alo, ala)).distance(Point(*air["center"])) / MI if air else None] for n, ala, alo, _ in AIRPORTS]
    data["c"][name] = dict(segs=segs, corners=corners, sf=[la, lo], center=[cen[1], cen[0]], ring1=gj(r["ring1"]), ring2=gj(r["ring2"]),
        air=gj(air["runway"]) if air else None, strip=gj(air["strip"]) if air else None,
        pad=gj(r["pad"]["poly"]) if r["pad"] else None, pit=gj(r["pad"]["pit"]) if r["pad"] else None,
        lots=[gj(l) for l in r["pad"]["lots"]] if r["pad"] else [],
        stats={"Length": f"{t.L/1000:.2f} km ({t.L/MI:.2f} mi)", "Elevation change": f"{m['erange']:.0f} m ({m['erange']*3.281:.0f} ft)",
               "Max grade": f"{m['maxgrade']*100:.1f}%", "Corners": f"{len(r['corners'])} ({m['nslow']} hairpin <25 m, {m['nmed']} medium, {m['nfast']} fast ≥120 m)",
               "Tightest corner": f"R {m['rmin']:.0f} m", "Longest straight": f"{m['longest']:.0f} m", "Crests": str(m["crests"]), "Shape (4πA/L², higher = uses its land)": f"{m['shape']:.2f}",
               "Sim lap (GT3-ish)": f"{r['lap']//60:.0f}:{r['lap']%60:04.1f} · avg {t.L/r['lap']*3.6:.0f} km/h · top {r['v'].max()*3.6:.0f}",
               "Time above 160 km/h": f"{r['flow']:.0f}%", f"Straight noise shielded (to {RINGS[0]}-mi ring)": f"{r['shield']:.0f}% of sight lines blocked by terrain",
               "Earthworks (cut/fill)": f"RMS {m['cutfill_rms']:.1f} m, max {m['cutfill_max']:.0f} m",
               "Airstrip": f"{AC['length_ft']:,} ft, {air['hdg']}°/{air['hdg']-180}° true, grade {air['grade']*100:.1f}%, grading RMS {air['rough']:.1f} m, elev {air['elev']:.0f} m" if air else "no site found",
               "Paddock + villas": f"{PC['acres']} ac, {len(r['pad']['lots'])} garage-villa lots, ground slope {r['pad']['slope']*100:.1f}%" if r["pad"] else "no site found"},
        profile=f"profile_{name}.png")
import base64
for nm in data["c"]: data["c"][nm]["profile"] = "data:image/png;base64," + base64.b64encode(open(f"{OUT}/profile_{nm}.png", "rb").read()).decode()
html = open(f"{ROOT}/scripts/map_template.html").read()
html = html.replace('<link rel="stylesheet" href="vendor/leaflet.css">', "<style>" + open(f"{ROOT}/scripts/vendor/leaflet.css").read() + "</style>")
html = html.replace('<script src="vendor/leaflet.js"></script>', "<script>" + open(f"{ROOT}/scripts/vendor/leaflet.js").read() + "</script>")
html = html.replace("__DATA__", json.dumps(data))
open(f"{OUT}/map.html", "w").write(html)

# ---------- summary ----------
r = results[best]; t = r["t"]; m = r["m"]
lines = [f"# Corral Hollow concept circuit: summary\n", f"**Selected layout:** {best.replace('_', ' ')} (ranked by constraint fit, flow and elevation change)\n",
         "| | " + " | ".join(n.replace('_', ' ') + (" ★" if n == best else "") for n in order) + " |", "|---|" + "---|" * len(order)]
for key in data["c"][best]["stats"]:
    lines.append(f"| {key} | " + " | ".join(data["c"][n]["stats"][key] for n in order) + " |")
lines += ["", f"## Corners ({best.replace('_', ' ')})", "| # | Dir | Min radius | Turn | Sim speed |", "|---|---|---|---|---|"]
for j, cn in enumerate(r["corners"], 1):
    i = (cn["i0"] + cn["i1"]) // 2 if cn["i1"] >= cn["i0"] else cn["i0"]
    lines.append(f"| T{j} | {cn['dir']} | {cn['rmin']:.0f} m | {cn['turn']:.0f}° | {vmin(r, cn):.0f} km/h |")
open(f"{OUT}/SUMMARY.md", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))

# ---------- plan view of all candidates over hillshade ----------
from matplotlib.colors import LightSource
hs = LightSource(315, 35).hillshade(DEMS, vert_exag=1.5, dx=10, dy=10)
ext = [X0, X0 + DEMS.shape[1] * RES, Y0 - DEMS.shape[0] * RES, Y0]
fig, axs = plt.subplots(1, len(order), figsize=(6 * len(order), 6.4), dpi=110)
for ax, name in zip(np.atleast_1d(axs), order):
    r = results[name]; t = r["t"]
    ax.imshow(hs, cmap="gray", extent=ext); ax.imshow(DEMS, cmap="gist_earth", alpha=.35, extent=ext, vmin=50, vmax=600)
    for b, idx in runs(t): ax.plot(t.x[idx], t.y[idx], color=GB[b][2], lw=2.5)
    if r["pad"]: ax.fill(*r["pad"]["poly"].exterior.xy, color="m", alpha=.35)
    if r["air"]: ax.fill(*r["air"]["runway"].exterior.xy, color="k")
    ax.plot(*r["ring1"].exterior.xy, "y--", lw=1); ax.plot(t.x[0], t.y[0], "wo", mec="k", ms=8)
    for j, cn in enumerate(r["corners"], 1):
        i = (cn["i0"] + cn["i1"]) // 2 if cn["i1"] >= cn["i0"] else cn["i0"]; ax.text(t.x[i], t.y[i], f"T{j}", fontsize=7, color="w", weight="bold")
    x0, y0, x1, y1 = r["line"].buffer(700).bounds; c = ((x0 + x1) / 2, (y0 + y1) / 2); h = max(x1 - x0, y1 - y0) / 2
    ax.set_xlim(c[0] - h, c[0] + h); ax.set_ylim(c[1] - h, c[1] + h); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f"{'★ ' if name == best else ''}{name.replace('_', ' ')}: {t.L/1000:.1f} km, {r['m']['erange']:.0f} m", fontsize=11)
plt.tight_layout(); plt.savefig(f"{OUT}/layouts.png"); plt.close()
