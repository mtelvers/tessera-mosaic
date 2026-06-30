# tessera-mosaic

Geo-correct mosaic of [Tessera](https://github.com/ucam-eo/tessera) 0.1-degree
embedding tiles.

Each tile is a `(H, W, 128)` int8 embedding array stored per grid cell as
`<root>/grid_<lon>_<lat>/grid_<lon>_<lat>.npy`. This tool renders three of those
channels as RGB and stitches a rectangular block of tiles into a single image.

<p align="center">
  <img src="docs/example-british-isles-pca.png" width="360" alt="British Isles PCA mosaic (pca, 1 km)"><br>
  <em>British Isles &amp; Ireland — ~5,300 tiles, <code>--mode pca --res 1000</code> (Tessera
  v1, 2024). A single shared PCA basis is fit across the whole region, so colours stay
  comparable end to end: cyan uplands (Scottish Highlands, Welsh and Irish hills), pink/red
  lowland and urban areas, green farmland. Decimated reads and parallel rendering make a
  country-scale PCA mosaic a job of minutes.</em>
</p>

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
| `--oversample N` | samples per output pixel rendered before warping (default 3). Higher = smoother/slower; `1` ≈ output res; `0` forces full 10 m native |
| `--jobs N` | parallel workers (default: one per core) |
| `--engine` | `domain` (default, raw domains) or `eio` (Eio executor pool) |
| `--out PNG` | output path (`.png` → PNG; otherwise a georeferenced GeoTIFF) |

### Reading from S3

`--root` may be an `s3://bucket/prefix` URL instead of a local directory, in which
case tiles are streamed straight from object storage — only the decimated rows each
tile needs are fetched, via HTTP byte-range requests, so a coarse mosaic transfers a
few MB per tile rather than the whole ~150 MB object.

```
# the public Tessera bucket is in us-west-2; reads are anonymous
tessera-mosaic --root s3://tessera-embeddings/v1/global_0.1_degree_representation/2024 \
  --endpoint https://s3.us-west-2.amazonaws.com --region us-west-2 \
  --lon0=-11 --lat0=49.5 --lon1=2 --lat1=61 --mode pca --res 2000 --out uk.png
```

Point `--region`/`--endpoint` at the bucket's actual region. A wrong region still
works — the client follows S3's region redirect — but pays an extra round trip per
connection, so name the right one.

| flag | meaning |
|------|---------|
| `--endpoint URL` | S3 endpoint (required for `s3://`); e.g. an AWS or Ceph/RGW URL |
| `--region` | signing region (default `us-east-1`) |
| `--profile NAME` | AWS credentials profile (default: `AWS_PROFILE`, else anonymous for public buckets) |

### Render modes

- **first3 / last3** — the chosen three int8 channels mapped directly `byte = int8 + 128`.
  No scales, no normalisation: the same absolute mapping for every tile (matches
  `genesis/bin/pca.ml`). Fast.
- **pca** — fits a *single* PCA basis once from a ~100k-pixel sample of the region
  (dequantised by the per-pixel `_scales.npy`), then projects every tile onto the
  shared top-3 components with a shared 2–98 percentile stretch. Colours stay
  comparable across the whole mosaic (no per-tile seams). Country-scale is fine: the
  basis is sampled from a bounded subset of tiles (not every tile), the per-pixel
  projection is allocation-free, and tiles render in parallel (`--jobs`). For output
  much coarser than the native 10 m, `--oversample` decimates each tile on read so a
  2 km mosaic reads ~1/60th of each tile.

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
