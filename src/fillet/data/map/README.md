# Basemap data for the site map

All files here are read by `fillet.wizard.sitemap_data` and drawn by the site map. The bundled files always work offline.
If a file is missing or unreadable, the matching layer is simply empty and the rest of the map keeps working
(land falls back to a few crude continent outlines).

## Level of detail by zoom

The map picks data by zoom (`fillet.wizard.maplod`, screen pixels per degree) and only draws what is in view:

| Layer | Tiers | Where the data come from |
|---|---|---|
| Land | 110m, then 50m from 8 px/deg, then 10m from 40 px/deg | 110m and 50m are bundled; 10m is an optional download |
| Political boundaries | 110m, then 50m (8 px/deg), then 10m (40 px/deg) | 110m bundled; 50m and 10m optional downloads |
| States and provinces | 50m (6 px/deg), 10m (40 px/deg) | optional downloads only (nothing bundled) |
| Major roads | 10m, from 10 px/deg (secondary highways from 25) | optional download only (nothing bundled) |
| Cities | bundled list (3 importance tiers), then Natural Earth populated places from 14 px/deg | list bundled; places pack optional |
| Elevation and bathymetry | bundled 0.25 degree ETOPO1, then Terrarium tiles (zoom 3 to 12) when zoomed in | tiles are an optional download |

The optional downloads are opt-in (default OFF) and happen only when the finer-map-detail check box (Layers panel and Map
page) is ticked, in the background, for the visible area only, and never block the window or raise when there is no network. Ticking it sends the
zoom level and tile numbers (z/x/y, no finer than the chosen granularity, 20 km by default) of the viewed area plus your IP
address, with the generic client string `Fillet-map/1.1` and nothing else, to Amazon S3 and fetches the Natural Earth packs
from GitHub; unticked, nothing is requested. Each request has a wall-clock limit (a tile 20 s, a pack 120 s), is abandoned
when the map is closed, and redirects must stay on https. They are cached
under `$XDG_CACHE_HOME/fillet/map` (`~/.cache/fillet/map`), capped at 400 MB (`FILLET_MAP_CACHE_MB` changes the cap), oldest
use removed first; once cached they also work offline. A source that cannot be reached leaves the bundled detail in place.

Online sources (all open, no key):

* Elevation and bathymetry tiles: AWS Open Data "Terrain Tiles" in Terrarium encoding,
  `https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png`. A composite of SRTM, GEBCO, ETOPO1, NED and
  other public sources; the registry (https://registry.opendata.aws/terrain-tiles/) licenses it as public data that
  requires attribution to those sources, which the map states. Used for map context only. Privacy: only z/x/y is sent,
  never finer than the "Finest online detail" limit (10, 20 or 50 km tiles; default 20), with the generic client string
  `Fillet-map/1.1`.
* Natural Earth GeoJSON packs (public domain), from the `nvkelso/natural-earth-vector` GitHub mirror
  (`https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/`): 10m land, 50m and 10m admin 0
  countries, 50m and 10m admin 1 states and provinces, 10m roads (major and secondary highways kept) and 10m populated
  places. Each download is slimmed before it is cached (needed properties only, coordinates rounded to 0.001 degree).

None of these files ship in the package; only the data in the table below are bundled.

| File | Layer | Source | Licence |
|---|---|---|---|
| `ne_110m_land.geojson` | land | Natural Earth 1:110m physical vectors, "Land" | public domain |
| `ne_50m_land.geojson` | land (drawn from 8 px/deg zoom; also used for the terrestrial / marine realm masks of the plausibility region) | Natural Earth 1:50m physical vectors, "Land" (copy bundled by PalaeoSCOPE, 1.26 MB, not modified) | public domain (Natural Earth asks for no attribution; credit "Made with Natural Earth" is given here) |
| `ne_110m_countries.geojson` | political boundaries | Natural Earth 1:110m cultural vectors, "Admin 0 - Countries" | public domain |
| `wwf_ecoregions_30n.geojson` | ecoregions | RESOLVE Ecoregions 2017 (Dinerstein et al. 2017; an update of the WWF Terrestrial Ecoregions of the World, Olson et al. 2001), simplified | CC BY 4.0 (attribution required) |
| `etopo1_025deg.npz` | elevation and bathymetry | NOAA NGDC ETOPO1 "ice surface" global relief, 0.25 degree subsample | public domain (US government work) |
| `places.csv` | capitals and major cities | written for this project from well-known public coordinates | public domain |

## Notes

- `ne_110m_land.geojson` is the copy PalaeoSCOPE (TackleBox) bundles. Only exterior rings are drawn.
- `ne_110m_countries.geojson` and `wwf_ecoregions_30n.geojson` are slimmed copies of the files PalaeoSCOPE bundles:
  unused properties are dropped and coordinates are rounded to 0.01 degree (the ecoregion rings are also simplified
  to about 0.1 degree). Natural Earth asks for no attribution.
- Ecoregions: the file covers terrestrial ecoregions north of about 30 degrees N, plus the Antarctic "Rock and Ice"
  region. Ecoregions that lie wholly south of 30 degrees N are not included. The data are the RESOLVE Ecoregions 2017 release,
  licensed CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/); this file is a modified (clipped, simplified,
  property-reduced) copy. Please cite: Dinerstein, E. et al. (2017) An ecoregion-based approach to protecting half the
  terrestrial realm. BioScience 67:534-545, doi:10.1093/biosci/bix014. The ecoregion system derives from Olson, D. M.
  et al. (2001) Terrestrial ecoregions of the world: a new map of life on Earth. BioScience 51:933-938. Source:
  https://ecoregions.appspot.com/ (verified 2026-11-30: the shapefile download there is labelled CC BY 4.0). Note: the
  original 2001 WWF release has been listed elsewhere (Data Basin) as CC BY-NC; this project ships the 2017 release
  only. See the NOTICE file at the repository root.
- Elevation: 721 x 1441 int16 metres (positive land, negative ocean depth), row 0 = 90 S, column 0 = 180 W, 0.25 degree
  cells (about 28 km), map context only. Please cite Amante, C. and Eakins, B. W. (2009) ETOPO1 1 Arc-Minute Global
  Relief Model: Procedures, Data Sources and Analysis. NOAA Technical Memorandum NESDIS NGDC-24,
  doi:10.7289/V5C8276M. The array is read with numpy; without numpy the layer is unavailable and everything else works.
- Places: positions are approximate (about 0.1 degree) and are for orientation only. Columns: name, country, lat, lon,
  kind (capital or city), tier (1 labelled when zoomed out, 3 only when zoomed in).
