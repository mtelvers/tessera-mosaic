(* Geo-correct Tessera mosaic.

   Reads embedding .npy tiles from a root tree (root/grid_<lon>_<lat>/grid_<lon>_<lat>.npy),
   renders RGB from the int8 channels, and mosaics them onto one common grid
   with GDAL warp.

   The per-tile georeferencing is DERIVED FROM THE FILENAME (no sidecar tiff
   needed): a tile centred at (lon,lat) covers the 0.1 deg box [lon+/-0.05,
   lat+/-0.05]; its native CRS is the UTM zone for that longitude; the
   geotransform is the UTM bounding box of that lon/lat box at 10 m.  Validated
   to reproduce the stored GeoTIFF geotransform exactly.

   Because each tile is warped from its own UTM zone onto a single target grid,
   regions spanning multiple UTM zones (e.g. the whole UK: 29N/30N/31N) mosaic
   seamlessly -- the warp does the zone bridging.

   Render modes:
   - first3 / last3 : raw int8 channels mapped byte = int8 + 128 (no scales,
     no normalisation; the same mapping for every tile, like genesis/bin/pca.ml).
   - pca : a single PCA basis is fit once across a sample of ALL tiles in the
     region (dequantised by the per-pixel scales), then every tile is projected
     onto the shared top-3 components and stretched by a shared 2-98 percentile
     range -- so colours stay comparable across the whole mosaic.  The fitted
     basis can be written with --pca-save and reused with --pca-load, so two
     datasets (e.g. v1.1 vs v1.1-mcd43) render with a common basis and their
     mosaics are colour-comparable to each other. *)

let ok = function Ok x -> x | Error m -> failwith m

(* "s3://bucket/prefix/..." -> ("bucket", "prefix/...") (prefix may be "") *)
let parse_s3_url s =
  let rest = String.sub s 5 (String.length s - 5) in
  match String.index_opt rest '/' with
  | None -> (rest, "")
  | Some i -> (String.sub rest 0 i, String.sub rest (i + 1) (String.length rest - i - 1))

let utm_epsg lon lat =
  let z = int_of_float (floor ((lon +. 180.) /. 6.)) + 1 in
  (if lat >= 0. then 32600 else 32700) + z

let r2 x = Float.round (x *. 100.) /. 100.
let fs = Printf.sprintf "%.6f"
let clamp_byte v = if v < 0 then 0 else if v > 255 then 255 else v

(* clockwise braille spinner frames for the live progress line *)
let spin = [| "\xe2\xa0\x8b"; "\xe2\xa0\x99"; "\xe2\xa0\xb9"; "\xe2\xa0\xb8";
              "\xe2\xa0\xbc"; "\xe2\xa0\xb4"; "\xe2\xa0\xa6"; "\xe2\xa0\xa7";
              "\xe2\xa0\x87"; "\xe2\xa0\x8f" |]
let fmt_dur s =
  let s = int_of_float (Float.max 0. s) in
  if s >= 3600 then Printf.sprintf "%dh%02dm" (s / 3600) (s / 60 mod 60)
  else Printf.sprintf "%dm%02ds" (s / 60) (s mod 60)

let wkt_of_epsg e = ok (Gdal.SpatialReference.to_wkt (ok (Gdal.SpatialReference.of_epsg e)))

(* Densified bbox transform from EPSG:4326 to [e]. *)
let bounds_4326_to e ~w ~s ~ee ~n =
  let src = ok (Gdal.SpatialReference.of_epsg 4326) in
  let dst = ok (Gdal.SpatialReference.of_epsg e) in
  let ct = ok (Gdal.CoordinateTransformation.create src dst) in
  let r = ok (Gdal.CoordinateTransformation.transform_bounds ct
                ~xmin:w ~ymin:s ~xmax:ee ~ymax:n ~density:50) in
  Gdal.CoordinateTransformation.destroy ct;
  Gdal.SpatialReference.destroy src; Gdal.SpatialReference.destroy dst;
  r

(* --- small vector ops (for PCA) ---------------------------------------- *)
let dot a b = let s = ref 0. in for i = 0 to Array.length a - 1 do s := !s +. a.(i) *. b.(i) done; !s
let norm v = sqrt (dot v v)
let normalize v = let n = norm v in Array.map (fun x -> x /. n) v
let scale s v = Array.map (fun x -> s *. x) v
let sub a b = Array.init (Array.length a) (fun i -> a.(i) -. b.(i))
let mat_vec m v = Array.map (fun row -> dot row v) m

type mode = First3 | Last3 | Pca_mode
let mode_to_string = function First3 -> "first3" | Last3 -> "last3" | Pca_mode -> "pca"

type renderer =
  | Channels of int array
  | Pca of { mean : float array; pcs : float array array;
             lo : float array; hi : float array }

(* Dequantised pixel vector (int8 * per-pixel scale) for pixel index [i]. *)
let pixel_scaled data scales c i =
  let s = Npy.get_float scales i in
  let off = i * c in
  Array.init c (fun j -> float_of_int (Npy.get_int data (off + j)) *. s)

let scales_path npy_path = Filename.remove_extension npy_path ^ "_scales.npy"

(* Fit a shared PCA basis from a sample of pixels.  The basis only needs to be
   representative, not exhaustive: sampling every tile in a large region means
   loading hundreds of GB to keep a few pixels each.  Instead draw the sample
   from a bounded random subset of [max_tiles] tiles, taking proportionally more
   pixels from each.

   [load key] returns a tile's (row-decimated) array, or [None] if it is absent
   or fails to load; [pmap] maps the sampler over the chosen tiles (sequentially
   for local files, concurrently for S3).  Tiles that fail to load are skipped,
   so an over-broad candidate set (e.g. an S3 region with sea cells) still
   yields a usable sample. *)
let compute_pca keys ~total_sample ~max_tiles ~load ~pmap =
  Random.init 42;
  let arr = Array.of_list keys in
  let n_all = Array.length arr in
  let n_use = min n_all (max 1 max_tiles) in
  (* partial Fisher-Yates: move [n_use] random tiles to the front *)
  for i = 0 to n_use - 1 do
    let j = i + Random.int (n_all - i) in
    let t = arr.(i) in arr.(i) <- arr.(j); arr.(j) <- t
  done;
  let per_tile = max 1 (total_sample / n_use) in
  let sample_tile key =
    match load key, load (scales_path key) with
    | Some data, Some scales ->
      let h, w, c = match data.Npy.shape with
        | [| h; w; c |] -> (h, w, c) | _ -> failwith "expected 3D array" in
      let np = h * w in
      let step = max 1 (np / per_tile) in
      let n = min per_tile (1 + (np - 1) / step) in
      Some (c, Array.init n (fun k -> pixel_scaled data scales c (k * step)))
    | _ -> None in
  let chosen = List.init n_use (fun i -> arr.(i)) in
  let batches = List.filter_map Fun.id (pmap sample_tile chosen) in
  let c = match batches with (c, _) :: _ -> c | [] -> 0 in
  let samples = Array.concat (List.map snd batches) in
  let ns = Array.length samples in
  Printf.printf "pca: sampled %d of %d candidate tiles\n%!" (List.length batches) n_use;
  if ns = 0 then
    failwith "pca: no sample tiles could be loaded -- is the region covered, \
              and (for s3://) are the endpoint/region/credentials correct?";
  Printf.printf "pca: %d sample pixels x %d channels\n%!" ns c;
  let mean = Array.make c 0. in
  Array.iter (fun px -> for j = 0 to c - 1 do mean.(j) <- mean.(j) +. px.(j) done) samples;
  let inv = 1. /. float_of_int ns in
  for j = 0 to c - 1 do mean.(j) <- mean.(j) *. inv done;
  let cov = Array.init c (fun _ -> Array.make c 0.) in
  Array.iter (fun px ->
    let ctr = sub px mean in
    for i = 0 to c - 1 do
      for j = i to c - 1 do
        let v = ctr.(i) *. ctr.(j) in
        cov.(i).(j) <- cov.(i).(j) +. v;
        if i <> j then cov.(j).(i) <- cov.(j).(i) +. v
      done
    done) samples;
  for i = 0 to c - 1 do for j = 0 to c - 1 do cov.(i).(j) <- cov.(i).(j) *. inv done done;
  let find_ev prev =
    let orth v = List.fold_left (fun v p -> sub v (scale (dot v p) p)) v prev in
    let rec iter n v = if n = 0 then normalize (orth v)
      else iter (n - 1) (normalize (orth (mat_vec cov v))) in
    iter 100 (normalize (Array.init c (fun _ -> Random.float 1. -. 0.5))) in
  let pc1 = find_ev [] in
  let pc2 = find_ev [pc1] in
  let pc3 = find_ev [pc1; pc2] in
  let pcs = [| pc1; pc2; pc3 |] in
  (* shared 2-98 percentile stretch range per component, from the sample *)
  let lo = Array.make 3 0. and hi = Array.make 3 0. in
  for d = 0 to 2 do
    let proj = Array.map (fun px -> dot (sub px mean) pcs.(d)) samples in
    Array.sort Float.compare proj;
    let idx p = max 0 (min (ns - 1) (int_of_float (p /. 100. *. float_of_int (ns - 1)))) in
    lo.(d) <- proj.(idx 2.); hi.(d) <- proj.(idx 98.)
  done;
  Pca { mean; pcs; lo; hi }

(* Plain-text basis file: a header with the channel count, then one
   space-separated row per vector.  %.17g round-trips doubles exactly, so a
   saved basis reloads bit-identical. *)
let write_pca path = function
  | Channels _ -> ()
  | Pca { mean; pcs; lo; hi } ->
    let oc = open_out path in
    let row name v =
      output_string oc name;
      Array.iter (fun x -> Printf.fprintf oc " %.17g" x) v;
      output_char oc '\n' in
    Printf.fprintf oc "tessera-pca 1 %d\n" (Array.length mean);
    row "mean" mean; row "pc0" pcs.(0); row "pc1" pcs.(1); row "pc2" pcs.(2);
    row "lo" lo; row "hi" hi;
    close_out oc

let read_pca path =
  let ic = open_in path in
  let c =
    try Scanf.sscanf (input_line ic) "tessera-pca 1 %d" Fun.id
    with _ -> failwith (path ^ ": not a tessera-pca v1 basis file") in
  let row name n =
    match String.split_on_char ' ' (input_line ic) with
    | tag :: rest when tag = name && List.length rest = n ->
      Array.of_list (List.map float_of_string rest)
    | _ -> failwith (Printf.sprintf "%s: malformed %s row" path name) in
  (* bind each row separately: array/`and` element order is unspecified and
     each [row] call consumes a line *)
  let mean = row "mean" c in
  let pc0 = row "pc0" c in
  let pc1 = row "pc1" c in
  let pc2 = row "pc2" c in
  let lo = row "lo" 3 in
  let hi = row "hi" 3 in
  close_in ic;
  Pca { mean; pcs = [| pc0; pc1; pc2 |]; lo; hi }

(* Build an in-memory georeferenced 3-band RGB dataset for one tile from its
   already-loaded (row-decimated) [data] array and, for PCA, [scales].

   [stride] is the decimation factor the arrays were loaded with: rows are
   already decimated by [stride] (so [data] has [h/stride] rows), and we keep
   every [stride]-th column here, giving a tile at [10*stride] m.  PCA/channel
   rendering is a per-pixel operation, so computing it on the decimated grid and
   letting the warp resample is equivalent in effect but reads ~stride x less
   data and does ~stride^2 x less work.  [stride = 1] is full native resolution.

   Loading is kept out of here so the bytes can come from a local file or from
   S3 range requests; only the (CPU-bound) render lives in this function. *)
let mem_tile ~renderer ~stride ~data ?scales lon lat =
  let hh, w, c = match data.Npy.shape with
    | [| hh; w; c |] -> (hh, w, c)
    | _ -> failwith "expected 3D array" in
  let ww = (w + stride - 1) / stride in        (* kept columns *)
  let col_of xx = xx * stride in               (* native column for kept col xx *)
  let px = float_of_int (10 * stride) in
  let e = utm_epsg lon lat in
  let (xmin, _, _, ymax) =
    bounds_4326_to e ~w:(lon -. 0.05) ~s:(lat -. 0.05) ~ee:(lon +. 0.05) ~n:(lat +. 0.05) in
  let drv = ok (Gdal.Driver.by_name "MEM") in
  let ds = ok (Gdal.Driver.create drv ~filename:"" ~width:ww ~height:hh ~bands:3 Gdal.Byte) in
  ok (Gdal.Dataset.set_geo_transform ds
        { origin_x = xmin; pixel_width = px; row_rotation = 0.;
          origin_y = ymax; col_rotation = 0.; pixel_height = -. px });
  ok (Gdal.Dataset.set_projection ds (wkt_of_epsg e));
  let bufs = Array.init 3 (fun _ ->
    Bigarray.Array2.create Bigarray.int8_unsigned Bigarray.c_layout hh ww) in
  (match renderer with
   | Channels idx ->
     for y = 0 to hh - 1 do
       for x = 0 to ww - 1 do
         let off = ((y * w) + col_of x) * c in
         for b = 0 to 2 do
           Bigarray.Array2.set bufs.(b) y x (clamp_byte (Npy.get_int data (off + idx.(b)) + 128))
         done
       done
     done
   | Pca { mean; pcs; lo; hi } ->
     (* Centering is pulled out algebraically so the per-pixel loop allocates
        nothing.  With px[j] = int8[j] * scale (scale a per-pixel scalar):
          proj_b = dot(px - mean, pc_b)
                 = scale * sum_j int8[j] * pc_b[j]  -  dot(mean, pc_b)
        so we precompute dot(mean, pc_b) once and accumulate the three
        component projections in a single pass over the channels. *)
     if Array.length mean <> c then
       failwith (Printf.sprintf "pca: basis has %d channels but tile has %d"
                   (Array.length mean) c);
     let sc = match scales with
       | Some s -> Npy.to_float_array s
       | None -> failwith "pca: scales required" in
     let p0 = pcs.(0) and p1 = pcs.(1) and p2 = pcs.(2) in
     let md0 = dot mean p0 and md1 = dot mean p1 and md2 = dot mean p2 in
     let stretch v lo hi = clamp_byte (int_of_float (255. *. (v -. lo) /. (hi -. lo +. 1e-9))) in
     for y = 0 to hh - 1 do
       for x = 0 to ww - 1 do
         let i = (y * w) + col_of x in
         let off = i * c in
         let s0 = ref 0. and s1 = ref 0. and s2 = ref 0. in
         for j = 0 to c - 1 do
           let d = float_of_int (Npy.get_int data (off + j)) in
           s0 := !s0 +. d *. p0.(j);
           s1 := !s1 +. d *. p1.(j);
           s2 := !s2 +. d *. p2.(j)
         done;
         let scale = sc.(i) in
         Bigarray.Array2.set bufs.(0) y x (stretch (scale *. !s0 -. md0) lo.(0) hi.(0));
         Bigarray.Array2.set bufs.(1) y x (stretch (scale *. !s1 -. md1) lo.(1) hi.(1));
         Bigarray.Array2.set bufs.(2) y x (stretch (scale *. !s2 -. md2) lo.(2) hi.(2))
       done
     done);
  Array.iteri (fun bi buf ->
    let band = ok (Gdal.Dataset.get_band ds (bi + 1)) in
    ok (Gdal.RasterBand.write_region Gdal.BA_byte band
          ~x_off:0 ~y_off:0 ~x_size:ww ~y_size:hh buf)
  ) bufs;
  ds

(* Tiles are centred at 0.1*k + 0.05 and cover the decidegree cell
   [0.1*k, 0.1*(k+1)].  We accept arbitrary bounding-box coordinates and select
   every cell the box overlaps.  An exact grid-line upper edge is treated as the
   boundary between cells (so 19.5..19.7 selects 19.55 and 19.65, not 19.75);
   the lower edge is inclusive.  A single value (no far corner) snaps to the one
   cell containing it, keeping the supplied --nx/--ny tile count. *)
let eps = 1e-9
let centre_of_index k = r2 (float_of_int k *. 0.1 +. 0.05)
let axis_range c0 c1_opt n =
  match c1_opt with
  | None -> (int_of_float (Float.floor (c0 *. 10. +. eps)), n)
  | Some c1 ->
    let lo = Float.min c0 c1 and hi = Float.max c0 c1 in
    let kmin = int_of_float (Float.floor (lo *. 10. +. eps)) in
    let kmax = int_of_float (Float.floor (hi *. 10. -. eps)) in
    (kmin, kmax - kmin + 1)

let run root lon0 lat0 lon1 lat1 nx ny res mode pca_save pca_load dst_epsg out max_ram jobs
    oversample engine endpoint region profile =
  if root = "" then (prerr_endline "--root is required"; exit 1);
  if (pca_save <> None || pca_load <> None) && mode <> Pca_mode then
    (prerr_endline "--pca-save/--pca-load require --mode pca"; exit 1);
  (* Keep GDAL's own warp/IO single-threaded per call -- we get our parallelism
     from running many tiles concurrently across domains instead. *)
  Unix.putenv "GDAL_NUM_THREADS" "1";
  Gdal.init ();

  (* Decimation stride: render each tile at ~[oversample]x the output resolution
     rather than full native 10 m, then let the warp resample.  This cuts both
     disk reads (only every stride-th row is loaded) and per-pixel work.  Capped
     so a tile keeps a usable number of samples for the warp kernel. *)
  let stride =
    if oversample <= 0 then 1
    else max 1 (min 200 (int_of_float (Float.floor (res /. 10. /. float_of_int oversample)))) in

  (* Resolve the RAM budget: <=0 means auto = 70% of usable system RAM,
     queried cross-platform via GDAL's CPLGetUsablePhysicalRAM. *)
  let max_ram =
    if max_ram > 0. then max_ram
    else
      let sys = Int64.to_float (Gdal.usable_physical_ram ()) /. 1.0e9 in
      if sys > 0. then begin
        let b = 0.7 *. sys in
        Printf.printf "auto RAM budget %.1f GB (70%% of %.1f GB usable)\n%!" b sys; b
      end else begin
        Printf.printf "RAM detection unavailable; defaulting budget to 4.0 GB\n%!"; 4.0
      end
  in

  (* Snap the requested box to whole tile cells; corners override --nx/--ny. *)
  let (kx0, nx) = axis_range lon0 lon1 nx in
  let (ky0, ny) = axis_range lat0 lat1 ny in
  let lon0 = centre_of_index kx0 and lat0 = centre_of_index ky0 in
  if nx < 1 || ny < 1 then (prerr_endline "empty region"; exit 1);

  let lon_of cx = r2 (lon0 +. 0.1 *. float_of_int cx) in
  let lat_of ry = r2 (lat0 +. 0.1 *. float_of_int ry) in
  let lon_max = lon_of (nx - 1) and lat_max = lat_of (ny - 1) in
  let depsg = if dst_epsg <> 0 then dst_epsg
              else utm_epsg ((lon0 +. lon_max) /. 2.) ((lat0 +. lat_max) /. 2.) in
  Printf.printf "mode=%s  region %dx%d centres [%.2f,%.2f]..[%.2f,%.2f]  \
                 target EPSG=%d  res=%.1fm  tile stride=%d (%dm)\n%!"
    (mode_to_string mode) nx ny lon0 lat0 lon_max lat_max depsg res stride (10 * stride);

  (* enumerate tiles, ordered SW->NE.  Each tile carries the string used to
     load it: a local file path, or an S3 object key.  Local presence is checked
     up front; for S3 every candidate cell is kept and absence is resolved when
     the fetch 404s (one cheap header request). *)
  let is_s3 = String.length root >= 5 && String.sub root 0 5 = "s3://" in
  let s3_bucket, s3_prefix =
    if is_s3 then parse_s3_url root else ("", "") in
  let tiles =
    List.init nx Fun.id |> List.concat_map (fun cx ->
      List.init ny Fun.id |> List.filter_map (fun ry ->
        let lon = lon_of cx and lat = lat_of ry in
        let name = Printf.sprintf "grid_%.2f_%.2f" lon lat in
        if is_s3 then
          let key =
            (if s3_prefix = "" then "" else s3_prefix ^ "/") ^ name ^ "/" ^ name ^ ".npy" in
          Some (lon, lat, key)
        else
          let path = Filename.concat (Filename.concat root name) (name ^ ".npy") in
          if Sys.file_exists path then Some (lon, lat, path) else None)) in
  if is_s3 then
    Printf.printf "%d candidate tiles (of %d cells; absent skipped at fetch)\n%!"
      (List.length tiles) (nx * ny)
  else
    Printf.printf "%d tiles present (of %d)\n%!" (List.length tiles) (nx * ny);

  let (x0, ymn, x1, ymx) =
    bounds_4326_to depsg ~w:(lon0 -. 0.05) ~s:(lat0 -. 0.05)
      ~ee:(lon_max +. 0.05) ~n:(lat_max +. 0.05) in
  let cw = int_of_float (ceil ((x1 -. x0) /. res)) in
  let ch = int_of_float (ceil ((ymx -. ymn) /. res)) in
  (* (a) refuse to allocate a canvas larger than the RAM budget.  Peak is the
     single in-RAM canvas (3 byte bands) plus a small per-tile working set. *)
  let est_gb = (3.0 *. float_of_int cw *. float_of_int ch +. 2.0e8) /. 1.0e9 in
  Printf.printf "canvas %dx%d  (~%.2f GB RAM)  extent [%.0f %.0f %.0f %.0f]\n%!"
    cw ch est_gb x0 ymn x1 ymx;
  if est_gb > max_ram then begin
    let res_fit = ceil (res *. sqrt (est_gb /. max_ram) /. 10.) *. 10. in
    Printf.eprintf
      "Refusing: estimated %.1f GB exceeds --max-ram %.1f GB.\n\
      \  Try a coarser --res %.0f, or raise --max-ram.\n" est_gb max_ram res_fit;
    exit 2
  end;
  let canvas = Array.init 3 (fun _ ->
    let a = Bigarray.Array2.create Bigarray.int8_unsigned Bigarray.c_layout ch cw in
    Bigarray.Array2.fill a 0; a) in

  let tiles = Array.of_list tiles in
  let total = Array.length tiles in

  (* resolve negative channel indices (last3) against a tile's channel count *)
  let resolve renderer data =
    match renderer with
    | Channels idx when Array.exists (fun i -> i < 0) idx ->
      let c = (match data.Npy.shape with [| _; _; c |] -> c | _ -> 0) in
      Channels (Array.map (fun i -> if i < 0 then c + i else i) idx)
    | r -> r in

  (* CPU-only: build the decimated MEM tile, warp it onto the target grid, and
     read back the bands ready to blit.  No I/O lives here. *)
  let compute ~renderer ~data ~scales lon lat =
    let src = mem_tile ~renderer ~stride ~data ?scales lon lat in
    let (tx0, ty0, tx1, ty1) =
      bounds_4326_to depsg ~w:(lon -. 0.05) ~s:(lat -. 0.05)
        ~ee:(lon +. 0.05) ~n:(lat +. 0.05) in
    let col0 = max 0 (int_of_float (floor ((tx0 -. x0) /. res))) in
    let col1 = min cw (int_of_float (ceil ((tx1 -. x0) /. res))) in
    let row0 = max 0 (int_of_float (floor ((ymx -. ty1) /. res))) in
    let row1 = min ch (int_of_float (ceil ((ymx -. ty0) /. res))) in
    let bw = col1 - col0 and bh = row1 - row0 in
    let result =
      if bw > 0 && bh > 0 then begin
        let te_xmin = x0 +. float_of_int col0 *. res in
        let te_xmax = x0 +. float_of_int col1 *. res in
        let te_ymax = ymx -. float_of_int row0 *. res in
        let te_ymin = ymx -. float_of_int row1 *. res in
        let opts = [ "-t_srs"; Printf.sprintf "EPSG:%d" depsg;
                     "-te"; fs te_xmin; fs te_ymin; fs te_xmax; fs te_ymax;
                     "-tr"; fs res; fs res; "-r"; "cubic"; "-of"; "MEM" ] in
        let dst = ok (Gdal.Dataset.warp src ~dst_filename:"" opts) in
        let bands = Array.init 3 (fun b ->
          let band = ok (Gdal.Dataset.get_band dst (b + 1)) in
          ok (Gdal.RasterBand.read_byte band ~x_off:0 ~y_off:0 ~x_size:bw ~y_size:bh)) in
        Gdal.Dataset.close dst;
        Some (row0, col0, bw, bh, bands)
      end else None in
    Gdal.Dataset.close src;
    result in

  let blit = function
    | None -> ()
    | Some (row0, col0, bw, bh, bands) ->
      for b = 0 to 2 do
        let arr = bands.(b) and dst = canvas.(b) in
        for r = 0 to bh - 1 do
          for c = 0 to bw - 1 do
            let v = Bigarray.Array2.get arr r c in
            if v <> 0 then Bigarray.Array2.set dst (row0 + r) (col0 + c) v
          done
        done
      done in

  (* Load + render one tile via a [load : key -> Npy.t option] backend.  Returns
     the blit payload, or None if the tile (or, for PCA, its scales) is absent. *)
  let process ~renderer ~load (lon, lat, key) =
    match load key with
    | None -> None
    | Some data ->
      let renderer = resolve renderer data in
      (match renderer with
       | Pca _ ->
         (match load (scales_path key) with
          | Some scales -> compute ~renderer ~data ~scales:(Some scales) lon lat
          | None -> None)
       | _ -> compute ~renderer ~data ~scales:None lon lat) in

  let n_dom = if jobs > 0 then jobs else Domain.recommended_domain_count () in
  let n_dom = max 1 (min n_dom (max 1 total)) in
  let t0 = Unix.gettimeofday () in
  let done_ = Atomic.make 0 in
  let report () =
    let d = Atomic.fetch_and_add done_ 1 + 1 in
    let el = Unix.gettimeofday () -. t0 in
    let rate = float_of_int d /. el in
    let eta = if rate > 0. then float_of_int (total - d) /. rate else 0. in
    Printf.printf "\r%s %d/%d tiles  %.1f tiles/s  ETA %s     %!"
      spin.(d mod Array.length spin) d total rate (fmt_dur eta) in

  let renderer_of ~load ~pmap =
    match mode with
    | Last3 -> Channels [| -3; -2; -1 |]
    | First3 -> Channels [| 0; 1; 2 |]
    | Pca_mode ->
      let r = match pca_load with
        | Some path ->
          Printf.printf "pca: loaded shared basis from %s\n%!" path;
          read_pca path
        | None ->
          let keys = Array.to_list (Array.map (fun (_, _, k) -> k) tiles) in
          compute_pca keys ~total_sample:100000 ~max_tiles:256 ~load ~pmap in
      Option.iter (fun path ->
        write_pca path r;
        Printf.printf "pca: saved basis to %s\n%!" path) pca_save;
      r in

  if is_s3 then begin
    (* S3 backend: Eio fibers stream each tile's strided rows; the (cheap, on a
       decimated tile) CPU render runs inline in the fiber.  Concurrency is the
       fiber/connection count -- the measured throughput sweet spot (~64). *)
    if endpoint = "" then (prerr_endline "--endpoint is required for s3:// roots"; exit 1);
    let conc = if jobs > 0 then jobs else 64 in
    Printf.printf "streaming from s3://%s  (%d concurrent, region=%s)\n%!"
      s3_bucket conc region;
    Eio_main.run @@ fun env ->
    Eio.Switch.run @@ fun sw ->
    let net = Eio.Stdenv.net env and clock = Eio.Stdenv.clock env in
    let credentials =
      match
        S3.Credentials.default_chain
          ?profile:(if profile = "" then None else Some profile) ()
      with
      | Ok c -> Some c | Error _ -> None in
    let cfg =
      S3.Client.make_config ~endpoint ~region ?credentials ~max_connections:conc ()
    in
    let client = S3.Client.create ~sw ~net ~clock cfg in
    let load key =
      let read ~offset ~len =
        match
          S3.Client.get_range client ~bucket:s3_bucket ~key ~first:offset
            ~last:(offset + len - 1) ()
        with
        | Ok s -> s
        | Error _ -> raise Exit
      in
      try match Npy.load_strided_reader ~read ~stride with Ok t -> Some t | Error _ -> None
      with _ -> None in
    let pmap f xs = Eio.Fiber.List.map ~max_fibers:conc f xs in
    let renderer = renderer_of ~load ~pmap in
    Eio.Fiber.List.iter ~max_fibers:conc
      (fun tile -> blit (process ~renderer ~load tile); report ())
      (Array.to_list tiles)
  end else begin
    let load key =
      try match Npy.load_strided key ~stride with Ok t -> Some t | Error _ -> None
      with _ -> None in
    let renderer = renderer_of ~load ~pmap:List.map in
    Printf.printf "rendering %d tiles across %d %s\n%!" total n_dom
      (match engine with `Domain -> "domains" | `Eio -> "Eio workers");
    (match engine with
     | `Domain ->
       (* Work-stealing across raw domains; blit + progress under a mutex. *)
       let next = Atomic.make 0 in
       let mtx = Mutex.create () in
       let worker () =
         let rec loop () =
           let i = Atomic.fetch_and_add next 1 in
           if i < total then begin
             let result = process ~renderer ~load tiles.(i) in
             Mutex.lock mtx; blit result; report (); Mutex.unlock mtx;
             loop ()
           end in
         loop () in
       let extra = Array.init (n_dom - 1) (fun _ -> Domain.spawn worker) in
       worker ();
       Array.iter Domain.join extra
     | `Eio ->
       (* CPU render on an Eio executor pool; fibers submit and blit results. *)
       Eio_main.run @@ fun env ->
       Eio.Switch.run @@ fun sw ->
       let pool =
         Eio.Executor_pool.create ~sw ~domain_count:n_dom (Eio.Stdenv.domain_mgr env)
       in
       Eio.Fiber.List.iter ~max_fibers:n_dom
         (fun tile ->
           let r =
             Eio.Executor_pool.submit_exn pool ~weight:1.0
               (fun () -> process ~renderer ~load tile)
           in
           blit r; report ())
         (Array.to_list tiles))
  end;
  if total > 0 then print_newline ();

  (* (b) write the canvas to a georeferenced GeoTIFF on disk (tiled+deflate),
     then emit the requested format from it.  No second full-size RAM copy. *)
  let want_png = Filename.check_suffix (String.lowercase_ascii out) ".png" in
  let tif = if want_png then out ^ ".tmp.tif" else out in
  let gtiff = ok (Gdal.Driver.by_name "GTiff") in
  let ods = ok (Gdal.Driver.create gtiff ~filename:tif ~width:cw ~height:ch ~bands:3
                  ~options:[ "TILED=YES"; "COMPRESS=DEFLATE" ] Gdal.Byte) in
  ok (Gdal.Dataset.set_geo_transform ods
        { origin_x = x0; pixel_width = res; row_rotation = 0.;
          origin_y = ymx; col_rotation = 0.; pixel_height = -. res });
  ok (Gdal.Dataset.set_projection ods (wkt_of_epsg depsg));
  for b = 0 to 2 do
    let band = ok (Gdal.Dataset.get_band ods (b + 1)) in
    ok (Gdal.RasterBand.write_region Gdal.BA_byte band
          ~x_off:0 ~y_off:0 ~x_size:cw ~y_size:ch canvas.(b))
  done;
  if want_png then begin
    let _ = ok (Gdal.Dataset.translate ods ~dst_filename:out [ "-of"; "PNG" ]) in
    Gdal.Dataset.close ods;
    (try Sys.remove tif with Sys_error _ -> ());
    (try Sys.remove (tif ^ ".aux.xml") with Sys_error _ -> ());
    Printf.printf "wrote %s (%dx%d)\n%!" out cw ch
  end else begin
    Gdal.Dataset.close ods;
    Printf.printf "wrote %s (%dx%d, georeferenced EPSG:%d)\n%!" out cw ch depsg
  end

(* --- cmdliner ---------------------------------------------------------- *)
open Cmdliner

let root =
  let doc = "Root of the embeddings tree (contains grid_<lon>_<lat>/ subdirs)." in
  Arg.(value & opt string "" & info [ "root" ] ~docv:"DIR" ~doc)

let lon0 =
  let doc = "South-west-corner longitude of the bounding box (any value; \
             snapped to the 0.1 deg tile grid)." in
  Arg.(value & opt float 0. & info [ "lon0" ] ~docv:"LON" ~doc)

let lat0 =
  let doc = "South-west-corner latitude of the bounding box (any value; \
             snapped to the 0.1 deg tile grid)." in
  Arg.(value & opt float 0. & info [ "lat0" ] ~docv:"LAT" ~doc)

let lon1 =
  let doc = "North-east-corner longitude of the bounding box (overrides --nx); \
             every tile the box overlaps is included." in
  Arg.(value & opt (some float) None & info [ "lon1" ] ~docv:"LON" ~doc)

let lat1 =
  let doc = "North-east-corner latitude of the bounding box (overrides --ny); \
             every tile the box overlaps is included." in
  Arg.(value & opt (some float) None & info [ "lat1" ] ~docv:"LAT" ~doc)

let nx =
  let doc = "Number of tiles east (columns); ignored if --lon1 given." in
  Arg.(value & opt int 1 & info [ "nx" ] ~docv:"N" ~doc)

let ny =
  let doc = "Number of tiles north (rows); ignored if --lat1 given." in
  Arg.(value & opt int 1 & info [ "ny" ] ~docv:"N" ~doc)

let res =
  let doc = "Output resolution in metres." in
  Arg.(value & opt float 20. & info [ "res" ] ~docv:"M" ~doc)

let mode =
  let modes = [ "first3", First3; "last3", Last3; "pca", Pca_mode ] in
  let doc = "RGB source: $(b,first3) (default), $(b,last3), or $(b,pca) \
             (shared PCA basis across the region)." in
  Arg.(value & opt (enum modes) First3 & info [ "mode" ] ~docv:"MODE" ~doc)

let pca_save =
  let doc = "Write the fitted PCA basis (mean, components, stretch range) to \
             $(docv) for reuse via $(b,--pca-load). Requires $(b,--mode pca)." in
  Arg.(value & opt (some string) None & info [ "pca-save" ] ~docv:"FILE" ~doc)

let pca_load =
  let doc = "Load the PCA basis from $(docv) instead of fitting one, so \
             different datasets (or runs) share a common basis and their \
             mosaics are colour-comparable. Requires $(b,--mode pca)." in
  Arg.(value & opt (some string) None & info [ "pca-load" ] ~docv:"FILE" ~doc)

let dst_epsg =
  let doc = "Target CRS EPSG code (0 = auto: UTM zone of region centre)." in
  Arg.(value & opt int 0 & info [ "dst-epsg" ] ~docv:"EPSG" ~doc)

let out =
  let doc = "Output path. A $(b,.png) extension emits PNG; otherwise a \
             georeferenced GeoTIFF is written." in
  Arg.(value & opt string "mosaic.png" & info [ "out"; "o" ] ~docv:"PATH" ~doc)

let max_ram =
  let doc = "Maximum canvas RAM budget in GB; refuses (suggesting a coarser \
             --res) rather than risk an OOM. 0 (default) = auto: 70% of usable \
             system RAM." in
  Arg.(value & opt float 0.0 & info [ "max-ram" ] ~docv:"GB" ~doc)

let jobs =
  let doc = "Number of worker domains for the per-tile render/warp. \
             0 (default) = auto (one per available core)." in
  Arg.(value & opt int 0 & info [ "jobs"; "j" ] ~docv:"N" ~doc)

let oversample =
  let doc = "Render each tile at this many samples per output pixel before \
             warping, instead of full 10 m native resolution. Higher = \
             smoother but slower and more I/O; lower = faster. 1 keeps the \
             tile near the output resolution; 0 forces full native resolution." in
  Arg.(value & opt int 3 & info [ "oversample" ] ~docv:"N" ~doc)

let engine =
  let engines = [ "domain", `Domain; "eio", `Eio ] in
  let doc = "Parallelism engine for the per-tile render: $(b,domain) (raw \
             domains, default) or $(b,eio) (Eio executor pool). Same result; \
             the Eio path is the basis for the S3 streaming backend." in
  Arg.(value & opt (enum engines) `Domain & info [ "engine" ] ~docv:"ENGINE" ~doc)

let endpoint =
  let doc = "S3 endpoint URL (e.g. http://host:8080) for an $(b,s3://) root. \
             Required when $(b,--root) is an s3:// URL." in
  Arg.(value & opt string "" & info [ "endpoint" ] ~docv:"URL" ~doc)

let region =
  let doc = "S3 signing region for an $(b,s3://) root." in
  Arg.(value & opt string "us-east-1" & info [ "region" ] ~docv:"REGION" ~doc)

let profile =
  let doc = "AWS credentials profile for an $(b,s3://) root (default: the \
             $(b,AWS_PROFILE) environment variable, else anonymous)." in
  Arg.(value & opt string "" & info [ "profile" ] ~docv:"NAME" ~doc)

let cmd =
  let doc = "Geo-correct Tessera embedding mosaic" in
  let info = Cmd.info "mosaic" ~doc in
  Cmd.v info
    Term.(const run $ root $ lon0 $ lat0 $ lon1 $ lat1 $ nx $ ny $ res $ mode
          $ pca_save $ pca_load $ dst_epsg $ out $ max_ram $ jobs $ oversample
          $ engine $ endpoint $ region $ profile)

let () = exit (Cmd.eval cmd)
