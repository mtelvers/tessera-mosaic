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
     range -- so colours stay comparable across the whole mosaic. *)

let ok = function Ok x -> x | Error m -> failwith m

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

(* Fit a shared PCA basis from a sample of pixels across all tiles. *)
let compute_pca tiles ~total_sample =
  Random.init 42;
  let n_tiles = max 1 (List.length tiles) in
  let per_tile = max 1 (total_sample / n_tiles) in
  let sample_tile path =
    let data = ok (Npy.load path) in
    let scales = ok (Npy.load (scales_path path)) in
    let h, w, c = match data.Npy.shape with
      | [| h; w; c |] -> (h, w, c) | _ -> failwith "expected 3D array" in
    let np = h * w in
    let step = max 1 (np / per_tile) in
    let n = min per_tile (1 + (np - 1) / step) in
    (c, Array.init n (fun k -> pixel_scaled data scales c (k * step))) in
  let batches = List.map (fun (_, _, path) -> sample_tile path) tiles in
  let c = match batches with (c, _) :: _ -> c | [] -> 0 in
  let samples = Array.concat (List.map snd batches) in
  let ns = Array.length samples in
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

(* Build an in-memory georeferenced 3-band RGB dataset for one tile. *)
let mem_tile ~renderer npy_path lon lat =
  let data = ok (Npy.load npy_path) in
  let h, w, c = match data.Npy.shape with
    | [| h; w; c |] -> (h, w, c)
    | _ -> failwith (npy_path ^ ": expected 3D array") in
  let e = utm_epsg lon lat in
  let (xmin, _, _, ymax) =
    bounds_4326_to e ~w:(lon -. 0.05) ~s:(lat -. 0.05) ~ee:(lon +. 0.05) ~n:(lat +. 0.05) in
  let drv = ok (Gdal.Driver.by_name "MEM") in
  let ds = ok (Gdal.Driver.create drv ~filename:"" ~width:w ~height:h ~bands:3 Gdal.Byte) in
  ok (Gdal.Dataset.set_geo_transform ds
        { origin_x = xmin; pixel_width = 10.; row_rotation = 0.;
          origin_y = ymax; col_rotation = 0.; pixel_height = -10. });
  ok (Gdal.Dataset.set_projection ds (wkt_of_epsg e));
  let bufs = Array.init 3 (fun _ ->
    Bigarray.Array2.create Bigarray.int8_unsigned Bigarray.c_layout h w) in
  (match renderer with
   | Channels idx ->
     for y = 0 to h - 1 do
       for x = 0 to w - 1 do
         let off = ((y * w) + x) * c in
         for b = 0 to 2 do
           Bigarray.Array2.set bufs.(b) y x (clamp_byte (Npy.get_int data (off + idx.(b)) + 128))
         done
       done
     done
   | Pca { mean; pcs; lo; hi } ->
     let scales = ok (Npy.load (scales_path npy_path)) in
     for y = 0 to h - 1 do
       for x = 0 to w - 1 do
         let i = (y * w) + x in
         let ctr = sub (pixel_scaled data scales c i) mean in
         for b = 0 to 2 do
           let v = dot ctr pcs.(b) in
           let byte = int_of_float (255. *. (v -. lo.(b)) /. (hi.(b) -. lo.(b) +. 1e-9)) in
           Bigarray.Array2.set bufs.(b) y x (clamp_byte byte)
         done
       done
     done);
  Array.iteri (fun bi buf ->
    let band = ok (Gdal.Dataset.get_band ds (bi + 1)) in
    ok (Gdal.RasterBand.write_region Gdal.BA_byte band
          ~x_off:0 ~y_off:0 ~x_size:w ~y_size:h buf)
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

let run root lon0 lat0 lon1 lat1 nx ny res mode dst_epsg out max_ram =
  if root = "" then (prerr_endline "--root is required"; exit 1);
  Gdal.init ();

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
                 target EPSG=%d  res=%.1fm\n%!"
    (mode_to_string mode) nx ny lon0 lat0 lon_max lat_max depsg res;

  (* enumerate present tiles, ordered SW->NE *)
  let tiles =
    List.init nx Fun.id |> List.concat_map (fun cx ->
      List.init ny Fun.id |> List.filter_map (fun ry ->
        let lon = lon_of cx and lat = lat_of ry in
        let name = Printf.sprintf "grid_%.2f_%.2f" lon lat in
        let path = Filename.concat (Filename.concat root name) (name ^ ".npy") in
        if Sys.file_exists path then Some (lon, lat, path) else None)) in
  Printf.printf "%d tiles present (of %d)\n%!" (List.length tiles) (nx * ny);

  let renderer = match mode with
    | Last3 -> Channels [| -3; -2; -1 |]   (* negative = resolved per-tile below *)
    | Pca_mode -> compute_pca tiles ~total_sample:100000
    | First3 -> Channels [| 0; 1; 2 |] in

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

  let total = List.length tiles in
  let t0 = Unix.gettimeofday () in
  List.iteri (fun i (lon, lat, path) ->
    (* resolve negative channel indices against this tile's channel count *)
    let renderer = match renderer with
      | Channels idx when Array.exists (fun i -> i < 0) idx ->
        let data = ok (Npy.load path) in
        let c = (match data.Npy.shape with [| _; _; c |] -> c | _ -> 0) in
        Channels (Array.map (fun i -> if i < 0 then c + i else i) idx)
      | r -> r in
    let src = mem_tile ~renderer path lon lat in
    let (tx0, ty0, tx1, ty1) =
      bounds_4326_to depsg ~w:(lon -. 0.05) ~s:(lat -. 0.05)
        ~ee:(lon +. 0.05) ~n:(lat +. 0.05) in
    let col0 = max 0 (int_of_float (floor ((tx0 -. x0) /. res))) in
    let col1 = min cw (int_of_float (ceil ((tx1 -. x0) /. res))) in
    let row0 = max 0 (int_of_float (floor ((ymx -. ty1) /. res))) in
    let row1 = min ch (int_of_float (ceil ((ymx -. ty0) /. res))) in
    let bw = col1 - col0 and bh = row1 - row0 in
    if bw > 0 && bh > 0 then begin
      let te_xmin = x0 +. float_of_int col0 *. res in
      let te_xmax = x0 +. float_of_int col1 *. res in
      let te_ymax = ymx -. float_of_int row0 *. res in
      let te_ymin = ymx -. float_of_int row1 *. res in
      let opts = [ "-t_srs"; Printf.sprintf "EPSG:%d" depsg;
                   "-te"; fs te_xmin; fs te_ymin; fs te_xmax; fs te_ymax;
                   "-tr"; fs res; fs res; "-r"; "cubic"; "-of"; "MEM" ] in
      let dst = ok (Gdal.Dataset.warp src ~dst_filename:"" opts) in
      for b = 0 to 2 do
        let band = ok (Gdal.Dataset.get_band dst (b + 1)) in
        let arr = ok (Gdal.RasterBand.read_byte band
                        ~x_off:0 ~y_off:0 ~x_size:bw ~y_size:bh) in
        for r = 0 to bh - 1 do
          for c = 0 to bw - 1 do
            let v = Bigarray.Array2.get arr r c in
            if v <> 0 then Bigarray.Array2.set canvas.(b) (row0 + r) (col0 + c) v
          done
        done
      done;
      Gdal.Dataset.close dst
    end;
    Gdal.Dataset.close src;
    let done_ = i + 1 in
    let el = Unix.gettimeofday () -. t0 in
    let rate = float_of_int done_ /. el in
    let eta = if rate > 0. then float_of_int (total - done_) /. rate else 0. in
    Printf.printf "\r%s %d/%d tiles  %.1f tiles/s  ETA %s     %!"
      spin.(i mod Array.length spin) done_ total rate (fmt_dur eta)
  ) tiles;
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

let cmd =
  let doc = "Geo-correct Tessera embedding mosaic" in
  let info = Cmd.info "mosaic" ~doc in
  Cmd.v info
    Term.(const run $ root $ lon0 $ lat0 $ lon1 $ lat1 $ nx $ ny $ res $ mode
          $ dst_epsg $ out $ max_ram)

let () = exit (Cmd.eval cmd)
