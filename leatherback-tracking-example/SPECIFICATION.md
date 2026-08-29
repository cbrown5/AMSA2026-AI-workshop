# Specification: home ranges of nesting leatherback turtles

A reproducible exercise in agentic data analysis.

## 1. Objective

Estimate and map the nesting-season home ranges of three leatherback turtles
(*Dermochelys coriacea*) tagged at Sasakolo beach, Solomon Islands, using
satellite (Fastloc GPS) telemetry.

Produce:

1. A cleaned telemetry dataset, one record per location fix, for the nesting period only.
2. An autocorrelated kernel density estimate (AKDE) of the home range for each turtle.
3. A table of home range areas (50% and 95% utilisation distributions), with confidence intervals.
4. A map showing the three home ranges over land, with the raw locations and nesting beaches.

## 2. Packages

Use these and no others. All are on CRAN.

| Package | Purpose |
|---|---|
| `ctmm` | Movement model fitting and AKDE home ranges. |
| `sf` | Vector spatial data: land polygons, reprojection, area calculation |
| `tmap` | Mapping (version 4 syntax: `tm_polygons(fill = ...)`, `tm_scalebar()`) |
| `dplyr`, `tidyr`, `readr` | Data manipulation and file reading |
| `ggplot2` | Exploratory plots of raw locations |
| `lubridate` | Date-time parsing (optional; base `as.POSIXct` is sufficient) |

`ctmm` depends on `sp`, which `akde()` needs for the land barrier argument. Do
not write new `sp` code — only pass objects through where `ctmm` requires them.

Developed against R 4.6.1, `ctmm` 1.3.0, `sf` 1.1.2, `tmap` 4.4.1.

## 3. Input data

All paths are relative to this directory.

### 3.1 Track data — `data/tracks/`

Three CSV files, one per turtle, exported from Wildlife Computers Fastloc GPS tags:

- `242708-FastGPS.csv` — "Uke Sasakolo", 2454 raw fixes
- `242709-FastGPS.csv` — "Lady Pighi", 1686 raw fixes
- `242710-FastGPS.csv` — "Lady Sasakolo", 903 raw fixes

Columns (the full tag export has been cut down to these):

| Column | Description |
|---|---|
| `PTT` | Platform transmitter terminal ID — the turtle identifier |
| `Name` | Field name given to the turtle |
| `Day` | Date of fix, format `DD-MMM-YYYY` (e.g. `14-Dec-2023`) |
| `Time` | Time of fix, format `HH:MM:SS`, UTC |
| `Count` | Number of satellites used in the Fastloc solution. A quality proxy — higher is better |
| `Satellites` | Satellites acquired in the snapshot |
| `Latitude`, `Longitude` | Decimal degrees, WGS84 (EPSG:4326). May be `NA` where the fix failed to resolve |
| `Residual` | Fastloc solution residual; larger values indicate a poorer fix |

### 3.2 Deployment periods — `data/turtle-start-end-dates.csv`

| Column | Description |
|---|---|
| `PTT` | Turtle identifier, joins to the track files |
| `Tagged` | Date-time the tag was attached, format `DD/MM/YYYY HH:MM` |
| `Departed-nesting-grounds` | Date-time the turtle left the nesting grounds, same format |
| `Location` | Nesting beach where the turtle was tagged (all three are Sasakolo) |

These two date-times bracket the **nesting period**. Everything outside it is
migration, and is not part of the home range.

### 3.3 Nesting beaches — `data/nesting-beaches.csv`

Ten known leatherback nesting beaches: `name`, `lat`, `lon` (decimal degrees,
WGS84). Used as map annotation only. Sasakolo is the relevant beach here.

### 3.4 Land — `data/maps/coastline/solomon-islands-land.gpkg`

Solomon Islands land area, clipped to the study region. A GeoPackage in WGS84
(EPSG:4326), 414 polygons. Read with `sf::st_read()`.

Derived from Eurostat GISCO 1:1M, © EuroGeographics, CC BY 4.0 — see
`data/maps/coastline/SOURCE.md` for provenance, the exact code used to build
it, and an accuracy note.

The coastline is generalised at this scale: roughly 7% of retained fixes fall
a few hundred metres inside the land polygon. That is well below the AKDE
kernel bandwidth and does not distort the estimates. Do not "fix" it by
deleting those locations — they are valid at-sea positions.

### 3.5 Projection — `data/maps/Sols-CRS-UTM.RDS`

A saved `sf` CRS object: WGS 84 / UTM zone 57S (EPSG:32757). Read with
`readRDS()`. Use it for every step where distance or area matters. Do not
compute areas in degrees.

## 4. Method

### Step 1 — Read and clean the tracks

For each turtle:

1. Read the CSV and build a `date_time` column by pasting `Day` and `Time` and
   parsing with format `"%d-%b-%Y %H:%M:%S"`.
2. Drop rows with missing `Latitude` or `Longitude`.
3. Join the deployment dates on `PTT` and flag each fix as nesting or not:
   a fix is in the nesting period if `date_time` falls between `Tagged` and
   `Departed-nesting-grounds`, with a 2-hour tolerance at each end.
4. Keep only fixes with `Count > 4`. Fastloc positions from four or fewer
   satellites are unreliable.
5. Drop implausible fixes using `Residual`. One turtle has a single in-window
   fix sitting roughly 2000 km to the south-east; its `Residual` is over
   10000, against a maximum of about 30 for every other retained fix. A
   threshold of `Residual < 100` removes it and nothing else. Find this
   yourself rather than taking it on trust — plot the locations, or check the
   range of latitude and longitude per turtle, before and after.

Do not filter on a hardcoded coordinate cutoff. It happens to work on this
dataset and silently breaks on the next one.

### Step 2 — Collapse duplicate fixes

Fastloc tags often report several near-identical positions in quick succession.
These are pseudo-replicates and will bias the movement model.

Sort by time, then group consecutive fixes that are **both** within 5 minutes
**and** within 0.01 degrees in latitude and longitude of the previous fix.
Reduce each group to one record: mean latitude, mean longitude, first
date-time, maximum `Count`.

### Step 3 — Build `telemetry` objects

Subset to the nesting period and convert to `ctmm`'s `telemetry` class with
`ctmm::as.telemetry()`. It expects a plain `data.frame` with Movebank-style
column names:

- `individual.local.identifier` ← `PTT`
- `timestamp` ← `date_time`
- `location.long` ← `Longitude`
- `location.lat` ← `Latitude`

Expect 237, 448, and 258 usable fixes for 242708, 242709, and 242710
respectively. If your counts are close but not exact, check the tolerance and
grouping rules above rather than assuming an error.

Sanity check before modelling: plot the retained locations by turtle with
`ggplot2` and confirm they cluster around Sasakolo (-7.78, 158.66) rather
than scattering across the ocean.

### Step 4 — Prepare the land barrier

Turtles cannot use land, so the home range should be clipped to water.

1. Read the land shapefile and transform to the UTM CRS.
2. Build the inverse ("donut"): the difference between the bounding box of the
   land layer and the union of the land polygons. This is the water.
3. Convert to a `Spatial` object with `as(x, "Spatial")` — this is what
   `akde()`'s `SP` argument takes.

### Step 5 — Fit a movement model per turtle

For each `telemetry` object, in this order:

1. `variogram()` — inspect the semi-variance. Plot it. Does it reach an
   asymptote? An asymptote means range residency, which is the assumption a
   home range estimate rests on.
2. `ctmm.guess(..., interactive = FALSE)` — an automated starting model.
3. `ctmm.select(telemetry, GUESS)` — fit and select among candidate models by
   AICc. Record which model wins for each turtle (IID, OU, OUF, …). An IID
   result means no detectable autocorrelation, and the AKDE reduces to a
   conventional KDE.

### Step 6 — Estimate the home range

`akde(telemetry, model, weights = TRUE, SP = <water>)`

`weights = TRUE` gives optimal weighting, which corrects for irregular
sampling — Fastloc schedules are uneven, so this matters here. `SP` applies
the land barrier.

Extract contours at the 50% and 95% utilisation levels with
`SpatialPolygonsDataFrame.UD(UD, level.UD = <0.5|0.95>, level = <0.5|0.95>)`,
convert to `sf` with `st_as_sf()`, and transform to the UTM CRS.

The `name` field of the returned polygons is a string of the form
`"<identity> <level> <type>"` — split it into `identity`, `level` and `type`
columns. `type` distinguishes the point estimate (`est`) from the confidence
bounds (`low`, `high`). Use `type == "est"` when mapping.

Location points can be pulled out as `sf` with
`SpatialPointsDataFrame.telemetry()`.

### Step 7 — Outputs

**Table** — one row per turtle, written to `output/home-range-areas.csv`:

- `PTT`
- number of fixes used
- selected movement model
- 95% home range area with low/high CI (km²), from `summary(UD)$CI`
- 95% and 50% polygon areas from `sf::st_area()` (m², convert to km²)

The `ctmm` CI area and the polygon area will not match exactly — the polygon
is clipped by the land barrier. Note the difference rather than hiding it.

**Map** — `output/home-ranges-map.png`, built with `tmap` v4:

- Land as grey polygons, extent set to a bounding box covering all three home
  ranges plus Sasakolo beach
- 50% and 95% contours (`type == "est"`) filled by `level`, semi-transparent,
  faceted or coloured by turtle
- Raw retained locations as small points
- Sasakolo marked and labelled
- Scale bar; no graticule frame needed

## 5. Suggested layout

```
teaching-example/
├── SPECIFICATION.md
├── data/                     # provided, treat as read-only
│   ├── tracks/               # three turtle track CSVs
│   ├── maps/
│   │   ├── coastline/        # land polygon + SOURCE.md
│   │   └── Sols-CRS-UTM.RDS  # projection
│   ├── nesting-beaches.csv
│   └── turtle-start-end-dates.csv
├── R/                        # your code
└── output/                   # your results (create it)
```

Split the code so each stage can be re-run without redoing the one before —
model fitting is the slow step (a few minutes per turtle) and you will not
want to repeat it while iterating on the map. Save the fitted models and
home ranges to `output/` with `saveRDS()`.

## 6. Checks

The analysis is working if:

- Retained locations sit in the sea around Sasakolo, not inland or in the open Pacific.
- Each variogram is plotted and its shape commented on.
- The selected model is reported per turtle, not just assumed.
- Home ranges do not overlap land.
- The three turtles differ in home range area — they should, by roughly an
  order of magnitude — and the map makes that difference visible.
- Areas are in km², computed in the projected CRS.

## 7. Notes and pitfalls

- **Times are UTC.** The deployment dates are local field records. The 2-hour
  tolerance in Step 1 absorbs the offset; do not try to convert time zones.
- **`Count > 4` is a threshold worth questioning.** Try 3 and 5 and see what
  changes.
- **`Count` and `Residual` measure different things.** The bad fix in 242710
  has `Count = 10`, so a satellite-count filter alone will not catch it. Fixes
  can come from many satellites and still be wrong.
- **Post-nesting migration is in the raw files.** All three turtles head
  south-east after nesting, some as far as New Caledonia. Those fixes are real
  data, not errors, but they are outside the deployment window and outside the
  scope of a home range. The date filter in Step 1 removes them.
- **`ctmm.select()` is slow** and prints a lot. Run it once, save the result.
- **`akde()` with `SP` can fail** if the barrier geometry is invalid. If it
  errors, check `st_is_valid()` on the land layer and repair with
  `st_make_valid()`.
- **`tmap` v3 and v4 syntax differ.** v4 uses `fill =` and `fill_alpha =`
  inside `tm_polygons()`, and `tm_scalebar()` rather than `tm_scale_bar()`.
- **`st_read()` on a GeoPackage returns one multipolygon feature.** Use
  `st_cast()` if you need the individual islands; for the barrier you do not.
- **Transform to the projected CRS before building the barrier.** Once the
  land layer is in UTM, `st_difference()` behaves predictably. If you try the
  same operation in lon/lat you may need `sf::sf_use_s2(FALSE)` to avoid
  spherical-geometry errors.

## 8. Reference

Home range background and the AKDE workflow: the `ctmm` vignettes,
<https://ctmm-initiative.github.io/ctmm/> — in particular "Variograms and
Model Selection" and "Autocorrelated Kernel Density Estimation".

## 9. Licence and reuse

The land polygon is Eurostat GISCO data, © EuroGeographics, redistributed
under CC BY 4.0. See `data/maps/coastline/SOURCE.md`.

The turtle tracking data are the property of the project team. Check with the
data owners before reusing them outside this exercise.
