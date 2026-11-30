# Basemap data for the site map

All files here are read by `fillet.wizard.sitemap_data` and drawn by the site map. Nothing is downloaded at run time.
If a file is missing or unreadable, the matching layer is simply empty and the rest of the map keeps working
(land falls back to a few crude continent outlines).

| File | Layer | Source | Licence |
|---|---|---|---|
| `ne_110m_land.geojson` | land | Natural Earth 1:110m physical vectors, "Land" | public domain |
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
