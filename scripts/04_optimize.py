import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from design import *
OC = CFG["optimizer"]; rng = np.random.default_rng(OC["random_seed"])
ONLY = {a for a in sys.argv[1:] if not a.startswith("--")}; FRESH = "--fresh" in sys.argv
REGIONS = {z["name"]: box(*z["box_utm"]) for z in CFG["zones"] if not ONLY or z["name"] in ONLY}
def seed(P, Q, region, a=1350, b=1000, n=OC["control_points"]):
    d = (Q - P) / np.linalg.norm(Q - P); nrm = np.array([-d[1], d[0]]); mid = (P + Q) / 2
    best = None
    for sgn in (1, -1):  # pick the side with higher ground (the loop climbs away from the valley straight)
        c = mid + sgn * nrm * b * .85
        th = np.linspace(-np.pi / 2 + .5, 3 * np.pi / 2 - .5, n)
        pts = np.array([c + d * a * np.cos(t) + sgn * nrm * b * np.sin(t) for t in th])
        z = sample(DEMS, *pts.T).mean() - (0 if region.contains(Point(*c)) else 1e4)
        if best is None or z > best[0]: best = (z, pts)
    pts = best[1]
    # order so the loop leaves Q and returns to P
    if np.linalg.norm(pts[0] - Q) > np.linalg.norm(pts[-1] - Q): pts = pts[::-1]
    return pts
def evaluate(P, Q, C, region):
    try:
        t = Track(P, Q, C).build(); m = t.metrics(region); return score(m), m, t
    except Exception: return 1e9, None, None
TRK = f"{ROOT}/tracks"; os.makedirs(TRK, exist_ok=True)
for name, reg in REGIONS.items():
    t0 = time.time()
    s0, P, Q = best_straight(reg)
    C = seed(P, Q, reg); warm = 1.0
    fn = f"{TRK}/{name}.json"
    if os.path.exists(fn) and not FRESH:  # warm start from the saved layout (hand edits included)
        j = json.load(open(fn)); P, Q, C = (np.array(j[k], float) for k in ("straight_start", "straight_end", "control_points")); warm = 0.35
    cur = evaluate(P, Q, C, reg); best = (cur[0], P.copy(), Q.copy(), C.copy(), cur[1])
    N = OC["iterations"]; T0 = 40.0 * warm
    for it in range(N):
        T = T0 * (1 - it / N) ** 2 + .05; sig = 140 * warm * (1 - it / N) + 12
        P2, Q2, C2 = P.copy(), Q.copy(), C.copy()
        r = rng.random()
        if r < .08: sh = rng.normal(0, sig / 2, 2); P2 += sh; Q2 += sh
        elif r < .14:
            d = (Q2 - P2); d /= np.linalg.norm(d)
            if rng.random() < .5: Q2 += d * rng.normal(0, 60)
            else: P2 -= d * rng.normal(0, 60)
        elif r < .25:
            k = rng.integers(len(C2) + 1)
            C2 = np.insert(C2, k, (C2[k - 1] + C2[k % len(C2)]) / 2 + rng.normal(0, 20, 2), 0) if len(C2) < 22 and rng.random() < .5 else (np.delete(C2, rng.integers(len(C2)), 0) if len(C2) > 9 else C2)
        else: C2[rng.integers(len(C2))] += rng.normal(0, sig, 2)
        sc, m, _ = evaluate(P2, Q2, C2, reg)
        if sc < cur[0] or rng.random() < np.exp((cur[0] - sc) / T):
            P, Q, C, cur = P2, Q2, C2, (sc, m)
            if sc < best[0]: best = (sc, P.copy(), Q.copy(), C.copy(), m)
    sc, P, Q, C, m = best
    if not m["simple"]: print(f"WARNING {name}: layout crosses itself; try run.py --optimize {name} --fresh")
    json.dump(dict(name=name, zone_box_utm=list(reg.bounds), score=float(sc), straight_start=P.tolist(), straight_end=Q.tolist(),
                   control_points=np.round(C, 1).tolist()), open(f"{TRK}/{name}.json", "w"), indent=1)
    print(f"{name}: score {sc:.1f}  L={m['length']:.0f}  dz={m['erange']:.0f}  gmax={m['maxgrade']*100:.1f}%  corners={m['ncorners']} "
          f"(slow<25:{m['nslow']} med:{m['nmed']} fast:{m['nfast']}) rmin={m['rmin']:.0f}  straight={m['longest']:.0f}m tpi={m['straight_tpi']:.1f} "
          f"crests={m['crests']} cf_rms={m['cutfill_rms']:.1f} cf_max={m['cutfill_max']:.0f} out={m['outside']:.0f} simple={m['simple']} "
          f"resid1mi={m['resid_1mi']:.0f}ac sweepG={m['sweeper_grade']*100:.1f}%  [{time.time()-t0:.0f}s]", flush=True)
