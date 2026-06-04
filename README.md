# tessera-mosaic

Geo-correct mosaic of [Tessera](https://github.com/ucam-eo/tessera) 0.1-degree
embedding tiles.

Each tile is a `(H, W, 128)` int8 embedding array stored per grid cell as
`<root>/grid_<lon>_<lat>/grid_<lon>_<lat>.npy`. This tool renders three of those
channels as RGB and stitches a rectangular block of tiles into a single image.

<p align="center">
  <img src="docs/example-amsterdam.png" width="300" alt="Amsterdam mosaic (first3, 60 m)"><br>
  <em>Amsterdam, 5×5 tiles, <code>--mode first3 --res 60</code>. The North Sea coast
  joins seamlessly across tile boundaries; the two black notches are sea cells with
  no tile.</em>
</p>

## Why a warp and not a paste

The tiles are stored in UTM (10 m pixels), each in the UTM zone appropriate to
its longitude. A 0.1-degree lon/lat box is a *skewed quadrilateral* in UTM, and
neighbouring tiles can fall in different zones, so abutting the raw arrays by
grid index leaves stepped seams (notably along coastlines).

Instead, each tile's georeferencing is **derived from its filename** — a tile
centred at `(lon, lat)` covers `[lon±0.05, lat±0.05]`; its CRS is the UTM zone
for that longitude; its geotransform is the UTM bounding box of that lon/lat box
at 10 m (validated to reproduce the source GeoTIFF exactly). Every tile is then
warped onto one common target grid with GDAL, so seams join — even across UTM
zone boundaries (e.g. the UK spans 29N/30N/31N).

No sidecar GeoTIFFs and no Python `osgeo` are required — only the GDAL C library
via [`ocaml-gdal`](https://github.com/mtelvers/ocaml-gdal).

## Build

```
dune build       # or: day10 build
```

## Usage

```
# size by tile count
tessera-mosaic --root <embeddings-root> \
  --lon0 4.45 --lat0 52.15 --nx 5 --ny 5 \
  --res 20 --mode first3 --out amsterdam.png

# or by a bounding box (any coordinates; snapped to whole tiles)
tessera-mosaic --root <embeddings-root> \
  --lon0 4.45 --lat0 52.15 --lon1 4.85 --lat1 52.55 \
  --mode pca --out amsterdam_pca.png
```

| flag | meaning |
|------|---------|
| `--root DIR` | root of the embeddings tree (`grid_<lon>_<lat>/` subdirs) |
| `--lon0/--lat0` | south-west corner of the bounding box (any value; snapped to the tile grid) |
| `--lon1/--lat1` | north-east corner of the bounding box (overrides `--nx/--ny`); every overlapped tile is included |
| `--nx/--ny` | number of tiles east / north (used when the NE corner is omitted) |
| `--res M` | output resolution in metres (default 20) |
| `--mode` | `first3` (default), `last3`, or `pca` |
| `--dst-epsg EPSG` | target CRS; `0` (default) auto-picks the UTM zone of the region centre. Use e.g. `27700` (OSGB) or `3857` for wide multi-zone regions |
| `--out PNG` | output path |

### Render modes

- **first3 / last3** — the chosen three int8 channels mapped directly `byte = int8 + 128`.
  No scales, no normalisation: the same absolute mapping for every tile (matches
  `genesis/bin/pca.ml`). Fast.
- **pca** — fits a *single* PCA basis once across a ~100k-pixel sample of all tiles
  in the region (dequantised by the per-pixel `_scales.npy`), then projects every
  tile onto the shared top-3 components with a shared 2–98 percentile stretch. Colours
  stay comparable across the whole mosaic (no per-tile seams). Heavier — the
  per-pixel projection costs ~3 s/tile, so it suits towns/cities rather than
  country-scale runs.

Cities sit inside one UTM zone, so the auto target is ideal. For a whole country,
pass an appropriate national/continental CRS via `--dst-epsg`.

### Notes

- **Coordinates are a bounding box, snapped to the tile grid.** Tile centres sit
  on the `x.x5` grid (`grid_4.65_52.15`), each covering the `0.1°` cell
  `[centre±0.05]`. Any `--lon0/--lat0`/`--lon1/--lat1` values are accepted: the
  tool selects every tile cell the box overlaps. The lower (SW) edge is inclusive
  and an upper (NE) edge landing exactly on a grid line belongs to the cell below
  it, so `--lat0 19.5 --lat1 19.7` selects the `19.55` and `19.65` rows (not
  `19.75`), and `19.61` falls in the `19.65` tile. The chosen centre box is
  printed at startup.
- **Negative coordinates** must use the `--opt=value` form (`--lon0=-8.05`), because
  cmdliner otherwise reads the leading `-` as an option.
- **Memory** is bounded by `--max-ram` (default: 70% of usable system RAM, detected
  via GDAL). If the requested canvas would exceed it, the tool refuses up front and
  prints a `--res` that fits, rather than risking an OOM. The whole UK at `--res 20`
  is ~7 GB; `--res 100 --dst-epsg 27700` gives a ~94 MP country overview in ~0.6 GB.
