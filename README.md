# Corral Hollow concept circuit

Concept racetrack + airstrip + paddock/garage-villa layout on real USGS 3DEP terrain in the hills
west of Tracy, CA (San Joaquin County, east of LLNL Site 300 and Carnegie SVRA).

## Quick start
```bash
cd ~/corral-hollow-track
.venv/bin/python run.py --open
```
Outputs land in `output/`:
- `map.html`: browsable satellite map in one self-contained file (only the imagery needs internet). Switch candidates, toggle buffers, airstrip, villas, airports.
- `layouts.png`: plan view of all candidates side by side
- `circuit.kml`: open in Google Earth (selected layout visible; the others are in hidden folders)
- `profile_<layout>.png`: elevation profile (graded vs existing ground, colored by grade) + simulated speed trace
- `SUMMARY.md`: comparison table + corner list for the selected layout

## How to change things
| Want to… | Do this |
|---|---|
| Change rules (length, grade cap, elevation band, hairpins, straight length, earthworks) | edit `[track]` in `config.toml`, then `run.py --optimize` |
| Try a new area | add a `[[zones]]` box (UTM metres; `run.py --utm LAT LON` converts), then `run.py --optimize <ZoneName>` |
| Refine one layout | `run.py --optimize B_Long_Valley` (warm-starts from its `tracks/` file, hand edits included) |
| Re-roll from scratch | `run.py --optimize B_Long_Valley --fresh` (change `random_seed` for a different result) |
| Hand-tweak a track | edit `tracks/<name>.json`: move `control_points` or the `straight_start`/`straight_end`, then `run.py` (no re-optimizing) |
| Airstrip length/heading, paddock size, villa lots, buffer distances | edit `[airstrip]`, `[paddock]`, `[buffers]` in `config.toml`, then `run.py` |
| Refresh terrain / boundaries | `run.py --refresh-data` |

## Pipeline (`scripts/`)
`00_fetch_osm` boundaries and context (Overpass) → `01_fetch_dem` 1/3″ DEM window (COG from prd-tnm S3) →
`02_terrain` reprojects to UTM 10N (10 m) → `04_optimize` simulated annealing per zone → `05_export` airstrip/paddock
placement, shielding, lap sim, KML, map, profiles, summary. Track model and scoring live in `scripts/design.py`.

## Method notes and caveats
- **Track**: closed periodic spline through control points, plus a forced valley-floor straight. Max grade applies to a
  *graded* profile (terrain clamped to the grade cap with balanced cut/fill, then smoothed), so earthworks are reported separately.
- **Shape**: 4πA/L² of the loop. Low values are a drag strip plus hairpin, or side-by-side legs; the ranking rewards layouts that use their land. Legs must also stay ≥ `min_separation_m` apart.
- **Vertical curves**: crest and sag radius limits keep cars planted over crests (no 16% roller-coaster humps).
- **Corners**: runs with radius < 350 m turning ≥ 25°. "Hairpin" means min radius < 25 m.
- **Noise shielding**: share of sight lines from the main straight (car at 1 m) to the inner buffer ring (listener at 1.5 m) blocked by terrain.
- **Lap sim**: point-mass GT3-like car (1.6 g lateral, ~300 W/kg, 13 m/s² braking, grade included). Use it to compare layouts, not to predict real lap times.
- Airport runway lengths are from memory of FAA data; verify them. Boundaries come from OpenStreetMap, not surveyed parcels.

## Data and credits
- Elevation: USGS 3D Elevation Program (3DEP) 1/3 arc-second, public domain.
- Boundaries, roads, residential areas: © OpenStreetMap contributors, ODbL (`data/raw/osm/`).
- Map: [Leaflet](https://leafletjs.com) (BSD-2, bundled in `scripts/vendor/`); imagery from Esri World Imagery and OpenTopoMap.

This is a concept study, not an engineering, zoning or environmental assessment.
