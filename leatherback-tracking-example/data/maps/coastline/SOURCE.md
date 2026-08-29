# Land polygon: `solomon-islands-land.gpkg`

Solomon Islands land area, clipped to the study region
(156.3–160.6 E, 9.6–6.9 S). 414 polygons, WGS84 (EPSG:4326).

## Source and licence

Derived from the Eurostat GISCO countries dataset at 1:1 million scale,
retrieved with the `giscoR` R package.

© EuroGeographics for the administrative boundaries.

Eurostat GISCO data are released for re-use — commercial and non-commercial —
provided the source is acknowledged, under the Creative Commons Attribution
4.0 International licence:
<https://ec.europa.eu/eurostat/web/gisco/licences>

Redistribution is permitted, which is why this file can live in a public
repository.

## How it was made

```r
library(giscoR); library(sf)
sf_use_s2(FALSE)
x <- gisco_get_countries(country = "SLB", resolution = "01", epsg = "4326") |>
  st_make_valid()
box <- st_as_sfc(st_bbox(c(xmin = 156.3, ymin = -9.6, xmax = 160.6, ymax = -6.9),
                         crs = 4326))
land <- st_intersection(st_union(x), box) |> st_make_valid() |> st_sf(geometry = _)
st_write(land, "solomon-islands-land.gpkg")
```

## Accuracy note

At 1:1M the coastline is generalised. About 7% of the retained turtle fixes
fall marginally inside the land polygon — a median of 286 m and at most 787 m
from the shoreline. This is small relative to the AKDE kernel bandwidths
(several km) and does not materially affect the home range estimates.

A finer coastline would reduce this, but the alternatives are either
non-redistributable (GADM) or far too coarse. Natural Earth, for comparison,
places about 30% of the same fixes on land, several km inland, because it does
not resolve the small islands and inshore passages these turtles use.
