(* tessera-coverage: an independent, per-year world coverage map of a Tessera
   Zarr store (e.g. zarr/v1.1-dclimate on source.coop).

   It trusts nothing but the store's own objects -- not a migration's commit
   markers, state DB or job exit codes.  From the consolidated root metadata it
   learns each UTM zone group's geotransform and each array's shard/inner-chunk
   geometry, then:

   - lists the shard objects actually present for every (zone, array, time
     step) -- a shard is a 4096 x 4096 pixel (~41 km) block; and
   - optionally (--chunks) range-reads the index at the end of each scales
     shard to see which 32 x 32 (320 m) inner chunks really hold data, so a
     shard that exists but is mostly empty is not mistaken for coverage.

   That presence is sampled onto a lon/lat grid (each output pixel centre is
   projected into its standard UTM zone) and written as one PNG per year:

     sand    present in both scales and embeddings
     orange  present in only one of the two arrays (inconsistent)
     red     absent this year, but present in some other year (a gap)
     navy    absent in every year (ocean / never produced)

   A per-zone, per-year shard-count report accompanies the maps. *)

let ok = function Ok x -> x | Error e -> failwith e
let die fmt = Printf.ksprintf (fun s -> prerr_endline s; exit 1) fmt

(* --- UTM forward projection (WGS84, Krüger n-series to n^3) -------------- *)

(* Accurate to well under a millimetre within a zone -- far finer than the
   0.1 degree output grid needs.  No false northing: the store's zone grids
   run continuously across the equator with negative northings in the south. *)
let utm_forward =
  let a = 6378137.0 and f = 1.0 /. 298.257223563 and k0 = 0.9996 in
  let n = f /. (2. -. f) in
  let n2 = n *. n in
  let n3 = n2 *. n in
  let big_a = a /. (1. +. n) *. (1. +. (n2 /. 4.) +. (n2 *. n2 /. 64.)) in
  let alpha =
    [| (n /. 2.) -. (2. *. n2 /. 3.) +. (5. *. n3 /. 16.);
       (13. *. n2 /. 48.) -. (3. *. n3 /. 5.);
       61. *. n3 /. 240. |]
  in
  let c = 2. *. sqrt n /. (1. +. n) in
  let deg = Float.pi /. 180. in
  fun ~zone ~lon ~lat ->
    let lat = Float.max (-89.9) (Float.min 89.9 lat) in
    let phi = lat *. deg in
    let dl = (lon -. float_of_int ((zone * 6) - 183)) *. deg in
    let s = sin phi in
    let t = sinh (Float.atanh s -. (c *. Float.atanh (c *. s))) in
    let xi = atan2 t (cos dl) in
    let eta = Float.atanh (sin dl /. sqrt (1. +. (t *. t))) in
    let e = ref eta and nn = ref xi in
    Array.iteri
      (fun i al ->
        let j = 2. *. float_of_int (i + 1) in
        e := !e +. (al *. cos (j *. xi) *. sinh (j *. eta));
        nn := !nn +. (al *. sin (j *. xi) *. cosh (j *. eta)))
      alpha;
    (500000. +. (k0 *. big_a *. !e), k0 *. big_a *. !nn)

(* --- store geometry from the consolidated root metadata ------------------ *)

type arr = {
  name : string;
  ntime : int;
  shape_y : int;
  shape_x : int;
  shard_y : int;  (** outer (shard) chunk extent in pixels *)
  shard_x : int;
  inner_y : int;  (** inner chunk extent in pixels *)
  inner_x : int;
  index_bytes : int;  (** shard index size: 16 bytes per inner chunk + crc32c *)
  rank : int;
  inner_shape : int array;
  dtype : Zarr.Ztypes.Dtype.t;
  chain : Zarr.Codec.codec_chain;  (** decodes one inner chunk *)
}

type zone = {
  num : int;
  x0 : float;  (** geotransform origin and pixel size *)
  dx : float;
  y0 : float;
  dy : float;
  scales : arr;
  embeddings : arr;
}

let number = function
  | `Int i -> float_of_int i
  | `Float f -> f
  | j -> die "expected a number, got %s" (Yojson.Safe.to_string j)

(* The inner chunks are blosc-compressed; zarr-blosc supplies the codec. *)
let () = Zarr_blosc.Blosc.register ()

let error_message : Zarr.Ztypes.error -> string = function
  | `Invalid_metadata s | `Unsupported_dtype s | `Codec_error s | `Store_error s
  | `Not_found s | `Invalid_slice s | `Invalid_chunk_coords s | `Shape_mismatch s -> s
  | `Checksum_mismatch -> "checksum mismatch"

let parse_arr ~path name j =
  let m =
    match Zarr.Metadata.array_of_json (Yojson.Safe.to_string j) with
    | Ok m -> m
    | Error e -> die "%s: unparseable array metadata: %s" path (error_message e)
  in
  let rank = Array.length m.Zarr.Ztypes.shape in
  let outer =
    match m.Zarr.Ztypes.chunk_grid with Zarr.Ztypes.Regular { chunk_shape } -> chunk_shape
  in
  let inner, inner_specs, index_codecs, loc =
    match
      List.find_map
        (function
          | Zarr.Ztypes.Sharding { chunk_shape; codecs; index_codecs; index_location } ->
            Some (chunk_shape, codecs, index_codecs, index_location)
          | _ -> None)
        m.Zarr.Ztypes.codecs
    with
    | Some x -> x
    | None -> die "%s: not sharded" path
  in
  (match index_codecs, loc with
   | [ Zarr.Ztypes.Bytes _; Zarr.Ztypes.Crc32c ], Zarr.Ztypes.Index_location.End -> ()
   | _ -> die "%s: unsupported shard index layout (want bytes+crc32c at end)" path);
  (* Every leading (non-spatial) dimension must be one whole inner chunk per
     shard, so the index is a plain y-major grid of spatial inner chunks. *)
  for d = 1 to rank - 3 do
    if inner.(d) <> outer.(d) then die "%s: dim %d split within a shard" path d
  done;
  if outer.(0) <> 1 || inner.(0) <> 1 then die "%s: time not chunked singly" path;
  (* Inner chunks are read as raw little-endian C-order bytes after the
     bytes-to-bytes codecs, so require exactly that layout. *)
  (match inner_specs with
   | Zarr.Ztypes.Bytes { endian = None | Some Zarr.Ztypes.Endianness.Little } :: rest
     when List.for_all
            (function Zarr.Ztypes.Transpose _ | Zarr.Ztypes.Sharding _ -> false | _ -> true)
            rest -> ()
   | _ -> die "%s: inner codecs are not little-endian bytes + compressors" path);
  (match name, m.Zarr.Ztypes.data_type with
   | "scales", Zarr.Ztypes.Dtype.Float32 | "embeddings", Zarr.Ztypes.Dtype.Int8 -> ()
   | _ -> die "%s: unexpected data type" path);
  let n_inner =
    Array.fold_left ( * ) 1 (Array.mapi (fun d o -> (o + inner.(d) - 1) / inner.(d)) outer)
  in
  { name;
    ntime = m.Zarr.Ztypes.shape.(0);
    shape_y = m.Zarr.Ztypes.shape.(rank - 2);
    shape_x = m.Zarr.Ztypes.shape.(rank - 1);
    shard_y = outer.(rank - 2);
    shard_x = outer.(rank - 1);
    inner_y = inner.(rank - 2);
    inner_x = inner.(rank - 1);
    index_bytes = (n_inner * 16) + 4;
    rank;
    inner_shape = inner;
    dtype = m.Zarr.Ztypes.data_type;
    chain =
      (match Zarr.Codec.build_chain inner_specs m.Zarr.Ztypes.data_type inner with
       | Ok c -> c
       | Error e -> die "%s: inner codec chain: %s" path (error_message e)) }

(* Per-year RGB stretch published in the root attributes: which three bands,
   and the dequantised value range each maps from. *)
type stretch = { bands : int array; lo : float array; hi : float array }

let parse_root text =
  let open Yojson.Safe.Util in
  let root = Yojson.Safe.from_string text in
  let meta = root |> member "consolidated_metadata" |> member "metadata" in
  let zones =
    List.filter_map
      (fun (k, g) ->
        match Scanf.sscanf_opt k "utm%2d%!" Fun.id with
        | None -> None
        | Some num ->
          let attrs = member "attributes" g in
          let t = attrs |> member "spatial:transform" |> to_list |> List.map number in
          let x0, dx, dy, y0 =
            match t with
            | [ a; 0.; c; 0.; e; f ] -> (c, a, e, f)
            | _ -> die "%s: non-axis-aligned spatial:transform" k
          in
          (match attrs |> member "proj:code" |> to_string_option with
           | Some code when code = Printf.sprintf "EPSG:326%02d" num -> ()
           | code ->
             die "%s: unexpected proj:code %s" k (Option.value code ~default:"(none)"));
          let arr name =
            let path = k ^ "/" ^ name in
            match member path meta with
            | `Null -> die "%s: missing from consolidated metadata" path
            | j -> parse_arr ~path name j
          in
          Some { num; x0; dx; y0; dy; scales = arr "scales"; embeddings = arr "embeddings" })
      (to_assoc meta)
  in
  (* Year labels and colour stretches: the per-year stretch is keyed by year. *)
  let floats j = to_list j |> List.map number |> Array.of_list in
  let stretches =
    match root |> member "attributes" |> member "geoemb:stretch" with
    | `Assoc kv ->
      List.filter_map
        (fun (k, s) ->
          Option.map
            (fun y ->
              ( y,
                { bands = s |> member "bands" |> to_list |> List.map to_int |> Array.of_list;
                  lo = floats (member "min" s);
                  hi = floats (member "max" s) } ))
            (int_of_string_opt k))
        kv
      |> List.sort compare
    | _ -> []
  in
  (* the time coordinate array, for decoding the year labels *)
  let time_meta =
    List.find_map
      (fun (k, j) ->
        if String.length k = 10 && String.starts_with ~prefix:"utm" k
           && String.ends_with ~suffix:"/time" k
        then Some (k, j) else None)
      (to_assoc meta)
  in
  (zones, stretches, time_meta)

(* --- presence ------------------------------------------------------------ *)

(* Per (zone, array): shard key -> object size. *)
let shard_key ~t ~r ~c = (((t * 4096) + r) * 4096) + c

(* With --chunks: per scales shard, a [grid x grid] mask of which sub-blocks
   of the shard contain at least one non-empty inner chunk. *)
let grid = 16

type presence = {
  shards : (int * string, (int, int) Hashtbl.t) Hashtbl.t;  (** (zone, array) *)
  chunks : (int * int, Bytes.t) Hashtbl.t;  (** (zone, shard key) -> mask *)
}

let shard_table p zone name =
  match Hashtbl.find_opt p.shards (zone, name) with
  | Some h -> h
  | None ->
    let h = Hashtbl.create 1024 in
    Hashtbl.replace p.shards (zone, name) h;
    h

(* Parse ".../c/<t>/[0/...]<r>/<c>" into (t, r, c). *)
let parse_chunk_key key =
  match String.split_on_char '/' key |> List.rev with
  | c :: r :: rest -> (
    let rec time = function
      | t :: "c" :: _ -> int_of_string_opt t
      | "0" :: tl -> time tl
      | _ -> None
    in
    match int_of_string_opt r, int_of_string_opt c, time rest with
    | Some r, Some c, Some t -> Some (t, r, c)
    | _ -> None)
  | _ -> None

let object_key prefix z a ~t ~r ~c =
  let lead = String.concat "" (List.init (a.rank - 3) (fun _ -> "0/")) in
  Printf.sprintf "%sutm%02d/%s/c/%d/%s%d/%d" prefix z.num a.name t lead r c

let with_retries what f =
  let rec go n =
    match f () with
    | Ok x -> x
    | Error e when n > 1 ->
      Format.eprintf "retrying %s: %a@." what S3.Client.pp_error e;
      go (n - 1)
    | Error e -> die "FAILED %s: %s" what (Format.asprintf "%a" S3.Client.pp_error e)
  in
  go 4

(* Fetch and decode inner chunk [idx] of a shard: one ranged read of its
   16-byte index entry, then one of the chunk itself.  [None] if the chunk
   is empty (never written). *)
let read_inner s3 ~bucket ~key ~size a idx =
  let off = size - a.index_bytes + (idx * 16) in
  let e =
    with_retries key (fun () -> S3.Client.get_range s3 ~bucket ~key ~first:off ~last:(off + 15) ())
  in
  let offset = String.get_int64_le e 0 and nbytes = String.get_int64_le e 8 in
  if offset = -1L then None
  else begin
    let offset = Int64.to_int offset and nbytes = Int64.to_int nbytes in
    if offset < 0 || nbytes <= 0 || offset + nbytes > size - a.index_bytes then
      die "%s: corrupt index entry for inner chunk %d" key idx;
    let b =
      with_retries key (fun () ->
          S3.Client.get_range s3 ~bucket ~key ~first:offset ~last:(offset + nbytes - 1) ())
    in
    (* Run the store's bytes-to-bytes codecs (blosc) through ocaml-zarr, then
       read the little-endian C-order result directly: materialising it as a
       Zarr.Ndarray goes element by element and costs ~20 ms per chunk. *)
    let raw =
      List.fold_right
        (fun (c : Zarr.Codec_intf.bytes_to_bytes) b ->
          match c.decode b with
          | Ok b -> b
          | Error e -> die "%s: decoding inner chunk %d: %s" key idx (error_message e))
        a.chain.Zarr.Codec_intf.bytes_to_bytes (Bytes.of_string b)
    in
    let want = Array.fold_left ( * ) 1 a.inner_shape * Zarr.Data_type.size a.dtype in
    if Bytes.length raw <> want then
      die "%s: inner chunk %d decoded to %d bytes, expected %d" key idx (Bytes.length raw) want;
    Some raw
  end

(* Decode a small unsharded array stored as a single chunk "c/0". *)
let read_small s3 ~bucket ~prefix (path, j) =
  let m =
    match Zarr.Metadata.array_of_json (Yojson.Safe.to_string j) with
    | Ok m -> m
    | Error e -> die "%s: %s" path (error_message e)
  in
  let shape = m.Zarr.Ztypes.shape in
  let chain =
    match Zarr.Codec.build_chain m.Zarr.Ztypes.codecs m.Zarr.Ztypes.data_type shape with
    | Ok c -> c
    | Error e -> die "%s: %s" path (error_message e)
  in
  let key =
    Printf.sprintf "%s%s/c/%s" prefix path
      (String.concat "/" (Array.to_list (Array.map (fun _ -> "0") shape)))
  in
  let b = with_retries key (fun () -> S3.Client.get_string s3 ~bucket ~key ()) in
  match Zarr.Codec.decode chain shape m.Zarr.Ztypes.data_type (Bytes.of_string b) with
  | Ok a ->
    Array.init shape.(0) (fun i ->
        match Zarr.Ndarray.get a [| i |] with
        | `Int v -> v
        | `Int32 v -> Int32.to_int v
        | `Int64 v -> Int64.to_int v
        | _ -> die "%s: non-integer time values" path)
  | Error e -> die "%s: %s" path (error_message e)

(* Mean of the stretch bands over the chunk's valid (finite-scale) pixels,
   dequantised as int8 x scale, mapped to 0-255 by the year's stretch. *)
let sample_rgb st ~scales ~emb ~ny ~nx =
  (* scales: float32 [1, ny, nx]; emb: int8 [1, bands, ny, nx], both C-order *)
  let sum = Array.make 3 0. and n = ref 0 in
  for p = 0 to (ny * nx) - 1 do
    let s = Int32.float_of_bits (Bytes.get_int32_le scales (p * 4)) in
    if Float.is_finite s then begin
      incr n;
      Array.iteri
        (fun i b ->
          sum.(i) <- sum.(i) +. (float_of_int (Bytes.get_int8 emb ((b * ny * nx) + p)) *. s))
        st.bands
    end
  done;
  if !n = 0 then None
  else
    Some
      (Array.init 3 (fun i ->
           let v = sum.(i) /. float_of_int !n in
           let f = (v -. st.lo.(i)) /. (st.hi.(i) -. st.lo.(i)) in
           int_of_float (Float.round (255. *. Float.max 0. (Float.min 1. f)))))

(* --- rendering ------------------------------------------------------------ *)

let colour_covered = (232, 222, 190)
let colour_partial = (255, 140, 0)
let colour_gap = (220, 30, 40)
let colour_none = (14, 28, 56)
let colour_nodata = (70, 70, 80)
let colour_line = (60, 78, 110)

let write_png ~path ~width ~height rgb =
  let mem = ok (Gdal.Driver.by_name "MEM") in
  let ds = ok (Gdal.Driver.create mem ~filename:"" ~width ~height ~bands:3 Gdal.Byte) in
  ok (Gdal.Dataset.set_geo_transform ds
        { origin_x = -180.; pixel_width = 360. /. float_of_int width; row_rotation = 0.;
          origin_y = 90.; col_rotation = 0.; pixel_height = -180. /. float_of_int height });
  ok (Gdal.Dataset.set_projection ds
        (ok (Gdal.SpatialReference.to_wkt (ok (Gdal.SpatialReference.of_epsg 4326)))));
  Array.iteri
    (fun b plane ->
      let band = ok (Gdal.Dataset.get_band ds (b + 1)) in
      ok (Gdal.RasterBand.write_region Gdal.BA_byte band ~x_off:0 ~y_off:0 ~x_size:width
            ~y_size:height plane))
    rgb;
  let png = ok (Gdal.Driver.by_name "PNG") in
  Gdal.Dataset.close (ok (Gdal.Driver.create_copy png ~filename:path ~src:ds ()));
  Gdal.Dataset.close ds

(* --- main ---------------------------------------------------------------- *)

let run endpoint region bucket prefix out_dir width height chunks samples only_zones
    only_years conc first_year =
  if samples < 0 || samples > grid then die "--samples must be 0-%d" grid;
  let prefix = if String.ends_with ~suffix:"/" prefix then prefix else prefix ^ "/" in
  Gdal.init ();
  Eio_main.run @@ fun env ->
  Eio.Switch.run @@ fun sw ->
  let cfg = S3.Client.make_config ~endpoint ~region ~max_connections:conc () in
  let s3 =
    S3.Client.create ~sw ~net:(Eio.Stdenv.net env) ~clock:(Eio.Stdenv.clock env) cfg
  in
  let root_key = prefix ^ "zarr.json" in
  Printf.printf "reading s3://%s/%s\n%!" bucket root_key;
  let text =
    with_retries root_key (fun () ->
        S3.Client.get_string s3 ~bucket ~key:root_key ~max_size:(256 * 1024 * 1024) ())
  in
  let zones, stretches, time_meta = parse_root text in
  let zones =
    match only_zones with
    | [] -> zones
    | l -> List.filter (fun z -> List.mem z.num l) zones
  in
  if zones = [] then die "no utmNN zone groups found under %s" prefix;
  let ntime = (List.hd zones).scales.ntime in
  List.iter
    (fun z ->
      if z.scales.ntime <> ntime || z.embeddings.ntime <> ntime then
        die "utm%02d: time dimension differs between zones/arrays" z.num)
    zones;
  (* Year labels from the time coordinate: whole years, or else days or
     seconds since 1970 (read as the calendar year they fall in). *)
  let years =
    match time_meta with
    | Some tm ->
      let v = read_small s3 ~bucket ~prefix tm in
      if Array.length v <> ntime then die "%s: %d values for %d time steps" (fst tm)
          (Array.length v) ntime;
      let year x =
        let secs =
          if x >= 1900 && x <= 2200 then None
          else if abs x < 200_000 then Some (float_of_int x *. 86400.)
          else Some (float_of_int x)
        in
        match secs with
        | None -> x
        | Some s -> (Unix.gmtime s).Unix.tm_year + 1900
      in
      Printf.printf "time coordinate %s = [%s]\n" (fst tm)
        (String.concat " " (Array.to_list (Array.map string_of_int v)));
      Array.map year v
    | None ->
      Printf.printf "note: no time coordinate; labelling from %d\n" first_year;
      Array.init ntime (fun t -> first_year + t)
  in
  (* Colour stretch: the store's own for that year, else its nearest year. *)
  if samples > 0 && stretches = [] then die "store publishes no geoemb:stretch";
  let stretch_for y =
    match List.assoc_opt y stretches with
    | Some s -> s
    | None ->
      snd (List.fold_left
             (fun (by, bs) (sy, s) -> if abs (sy - y) < abs (by - y) then (sy, s) else (by, bs))
             (List.hd stretches) stretches)
  in
  if samples > 0 then
    Printf.printf "colour stretch published for: %s (others use the nearest)\n"
      (String.concat " " (List.map (fun (y, _) -> string_of_int y) stretches));
  Printf.printf "%d zones x %d years (%d-%d)\n%!" (List.length zones) ntime years.(0)
    years.(ntime - 1);
  (* time steps to draw; listing always covers every year, for the gap test *)
  let draw =
    List.filter
      (fun t -> only_years = [] || List.mem years.(t) only_years)
      (List.init ntime Fun.id)
  in
  if draw = [] then die "none of --years are in the store";

  (* 1. list every (zone, array, time) prefix *)
  let p = { shards = Hashtbl.create 128; chunks = Hashtbl.create 100_000 } in
  let jobs =
    List.concat_map
      (fun z ->
        List.concat_map
          (fun a -> List.init ntime (fun t -> (z, a, t)))
          [ z.scales; z.embeddings ])
      zones
  in
  let listed = ref 0 and objects = ref 0 in
  Eio.Fiber.List.iter ~max_fibers:conc
    (fun (z, a, t) ->
      let tbl = shard_table p z.num a.name in
      let pre = Printf.sprintf "%sutm%02d/%s/c/%d/" prefix z.num a.name t in
      let n =
        with_retries pre (fun () ->
            S3.Client.iter_objects s3 ~bucket ~prefix:pre
              ~f:(fun e ->
                match parse_chunk_key e.S3.Client.key with
                | Some (t', r, c) when t' = t ->
                  Hashtbl.replace tbl (shard_key ~t ~r ~c) e.S3.Client.size
                | _ -> Printf.eprintf "ignoring unexpected key %s\n%!" e.S3.Client.key)
              ())
      in
      incr listed;
      objects := !objects + n;
      Printf.printf "\rlisted %d/%d prefixes, %d shard objects%!" !listed
        (List.length jobs) !objects)
    jobs;
  print_newline ();

  (* 2. optionally read each scales shard's index *)
  if chunks then begin
    let todo =
      List.concat_map
        (fun z ->
          Hashtbl.fold (fun k sz acc -> (z, k, sz) :: acc) (shard_table p z.num "scales") [])
        zones
    in
    let total = List.length todo and read = ref 0 in
    Printf.printf "reading %d shard indexes (~%.1f GB)\n%!" total
      (float_of_int (total * (List.hd zones).scales.index_bytes) /. 1e9);
    Eio.Fiber.List.iter ~max_fibers:conc
      (fun (z, k, size) ->
        let a = z.scales in
        let key =
          object_key prefix z a ~t:(k / 4096 / 4096) ~r:(k / 4096 mod 4096) ~c:(k mod 4096)
        in
        let s =
          with_retries key (fun () ->
              S3.Client.get_range s3 ~bucket ~key ~first:(size - a.index_bytes)
                ~last:(size - 1) ())
        in
        let idx =
          match Zarr.Codecs.Crc32c.decode (Bytes.of_string s) with
          | Ok b -> b
          | Error _ -> die "%s: shard index crc32c mismatch" key
        in
        let per_y = a.shard_y / a.inner_y and per_x = a.shard_x / a.inner_x in
        let mask = Bytes.make (grid * grid) '\000' in
        for iy = 0 to per_y - 1 do
          for ix = 0 to per_x - 1 do
            if Bytes.get_int64_le idx (((iy * per_x) + ix) * 16) <> -1L then
              Bytes.set mask ((iy * grid / per_y * grid) + (ix * grid / per_x)) '\001'
          done
        done;
        Hashtbl.replace p.chunks (z.num, k) mask;
        incr read;
        if !read mod 500 = 0 || !read = total then
          Printf.printf "\rindexes %d/%d%!" !read total)
      todo;
    print_newline ()
  end;

  (* 2b. optionally decode real data: an N x N grid of inner chunks per shard
     present in both arrays, for the years being drawn *)
  let data : (int * int, Bytes.t) Hashtbl.t = Hashtbl.create 100_000 in
  if samples > 0 then begin
    let todo =
      List.concat_map
        (fun z ->
          let et = shard_table p z.num "embeddings" in
          Hashtbl.fold
            (fun k ssize acc ->
              match Hashtbl.find_opt et k with
              | Some esize when List.mem (k / 4096 / 4096) draw -> (z, k, ssize, esize) :: acc
              | _ -> acc)
            (shard_table p z.num "scales") [])
        zones
    in
    let total = List.length todo and done_ = ref 0 and bytes = ref 0 in
    Printf.printf "sampling %d x %d inner chunks in each of %d shards\n%!" samples samples
      total;
    Eio.Fiber.List.iter ~max_fibers:conc
      (fun (z, k, ssize, esize) ->
        let t = k / 4096 / 4096 and r = k / 4096 mod 4096 and c = k mod 4096 in
        let st = stretch_for years.(t) in
        let sa = z.scales and ea = z.embeddings in
        let per_y = sa.shard_y / sa.inner_y and per_x = sa.shard_x / sa.inner_x in
        let out = Bytes.make (samples * samples * 4) '\000' in
        for sy = 0 to samples - 1 do
          for sx = 0 to samples - 1 do
            let iy = (((2 * sy) + 1) * per_y) / (2 * samples)
            and ix = (((2 * sx) + 1) * per_x) / (2 * samples) in
            let idx = (iy * per_x) + ix in
            let skey = object_key prefix z sa ~t ~r ~c
            and ekey = object_key prefix z ea ~t ~r ~c in
            match
              Eio.Fiber.pair
                (fun () -> read_inner s3 ~bucket ~key:skey ~size:ssize sa idx)
                (fun () -> read_inner s3 ~bucket ~key:ekey ~size:esize ea idx)
            with
            | None, _ | _, None -> ()
            | Some scales, Some emb -> (
              (
                bytes := !bytes + (128 * sa.inner_y * sa.inner_x);
                match sample_rgb st ~scales ~emb ~ny:sa.inner_y ~nx:sa.inner_x with
                | None -> ()
                | Some rgb ->
                  let o = ((sy * samples) + sx) * 4 in
                  Array.iteri (fun i v -> Bytes.set_uint8 out (o + i) v) rgb;
                  Bytes.set_uint8 out (o + 3) 1))
          done
        done;
        Hashtbl.replace data (z.num, k) out;
        incr done_;
        if !done_ mod 200 = 0 || !done_ = total then
          Printf.printf "\rsampled %d/%d shards (~%.1f GB decoded)%!" !done_ total
            (float_of_int !bytes /. 1e9))
      todo;
    print_newline ()
  end;

  (* 3. project every output pixel centre into its zone once *)
  let zone_of = Array.make 61 None in
  List.iter (fun z -> zone_of.(z.num) <- Some z) zones;
  let npx = width * height in
  (* per pixel: zone number (0 = none), shard row/col, sub-block cell *)
  let pz = Array.make npx 0 and pr = Array.make npx 0 and pc = Array.make npx 0 in
  let pcell = Array.make npx 0 in
  for j = 0 to height - 1 do
    let lat = 90. -. ((float_of_int j +. 0.5) *. 180. /. float_of_int height) in
    for i = 0 to width - 1 do
      let lon = -180. +. ((float_of_int i +. 0.5) *. 360. /. float_of_int width) in
      let zn = min 60 (int_of_float ((lon +. 180.) /. 6.) + 1) in
      match zone_of.(zn) with
      | None -> ()
      | Some z ->
        let e, n = utm_forward ~zone:zn ~lon ~lat in
        let x = (e -. z.x0) /. z.dx and y = (n -. z.y0) /. z.dy in
        let a = z.scales in
        if x >= 0. && y >= 0. && x < float_of_int a.shape_x && y < float_of_int a.shape_y
        then begin
          let x = int_of_float x and y = int_of_float y in
          let px = (j * width) + i in
          pz.(px) <- zn;
          pr.(px) <- y / a.shard_y;
          pc.(px) <- x / a.shard_x;
          pcell.(px) <-
            (y mod a.shard_y * grid / a.shard_y * grid) + (x mod a.shard_x * grid / a.shard_x)
        end
    done
  done;

  let present zn name ~t ~r ~c ~cell =
    let k = shard_key ~t ~r ~c in
    Hashtbl.mem (shard_table p zn name) k
    && ((not chunks) || name <> "scales"
       || match Hashtbl.find_opt p.chunks (zn, k) with
          | Some m -> Bytes.get m cell = '\001'
          | None -> false)
  in
  (try Unix.mkdir out_dir 0o755 with Unix.Unix_error (Unix.EEXIST, _, _) -> ());
  let ever = Array.init npx (fun px ->
      let zn = pz.(px) in
      zn > 0
      && List.exists
           (fun t -> present zn "scales" ~t ~r:pr.(px) ~c:pc.(px) ~cell:pcell.(px))
           (List.init ntime Fun.id))
  in
  (* the data sample covering a pixel, if any *)
  let sample_at zn ~t ~r ~c ~cell =
    match Hashtbl.find_opt data (zn, shard_key ~t ~r ~c) with
    | None -> None
    | Some b ->
      let cy = cell / grid and cx = cell mod grid in
      let o = (((cy * samples / grid) * samples) + (cx * samples / grid)) * 4 in
      if Bytes.get_uint8 b (o + 3) = 1 then
        Some (Bytes.get_uint8 b o, Bytes.get_uint8 b (o + 1), Bytes.get_uint8 b (o + 2))
      else Some colour_nodata
  in
  List.iter (fun t ->
    let rgb = Array.init 3 (fun _ ->
        Bigarray.Array2.create Bigarray.int8_unsigned Bigarray.c_layout height width) in
    let set px (r, g, b) =
      let j = px / width and i = px mod width in
      rgb.(0).{j, i} <- r; rgb.(1).{j, i} <- g; rgb.(2).{j, i} <- b
    in
    for px = 0 to npx - 1 do
      let zn = pz.(px) in
      let s, e =
        if zn = 0 then (false, false)
        else
          let r = pr.(px) and c = pc.(px) and cell = pcell.(px) in
          (present zn "scales" ~t ~r ~c ~cell, present zn "embeddings" ~t ~r ~c ~cell)
      in
      set px
        (match s, e with
         | true, true when samples > 0 -> (
           match sample_at zn ~t ~r:pr.(px) ~c:pc.(px) ~cell:pcell.(px) with
           | Some colour -> colour
           | None -> colour_covered)
         | true, true -> colour_covered
         | true, false | false, true -> colour_partial
         | false, false -> if ever.(px) then colour_gap else colour_none)
    done;
    (* UTM zone boundaries and the equator, drawn over empty ocean only *)
    for px = 0 to npx - 1 do
      let j = px / width and i = px mod width in
      let on_meridian = i mod max 1 (width / 60) = 0 and on_equator = j = height / 2 in
      if (on_meridian || on_equator) && rgb.(0).{j, i} = (let r, _, _ = colour_none in r)
      then set px colour_line
    done;
    let path =
      Filename.concat out_dir
        (Printf.sprintf "%s-%d.png" (if samples > 0 then "data" else "coverage") years.(t))
    in
    write_png ~path ~width ~height rgb;
    Printf.printf "wrote %s\n%!" path)
    draw;

  (* 4. report: per-zone shard counts per year, flagging shortfalls *)
  let report = Filename.concat out_dir "coverage-report.txt" in
  let oc = open_out report in
  let both f = f stdout; f oc in
  let count zn name t =
    Hashtbl.fold (fun k _ n -> if k / 4096 / 4096 = t then n + 1 else n)
      (shard_table p zn name) 0
  in
  both (fun oc ->
      Printf.fprintf oc "\nscales shards per zone and year (* = under 90%% of that \
                         zone's best year, ! = scales/embeddings counts differ, normally a zone-year \
                         being written)\n\nzone ";
      Array.iter (Printf.fprintf oc "%10d") years;
      Printf.fprintf oc "\n");
  let totals = Array.make ntime 0 and etotals = Array.make ntime 0 in
  let flagged = ref 0 in
  List.iter
    (fun z ->
      let s = Array.init ntime (count z.num "scales")
      and e = Array.init ntime (count z.num "embeddings") in
      let best = Array.fold_left max 0 s in
      let line = Buffer.create 128 in
      Buffer.add_string line (Printf.sprintf "utm%02d" z.num);
      let bad = ref false in
      Array.iteri
        (fun t n ->
          totals.(t) <- totals.(t) + n;
          etotals.(t) <- etotals.(t) + e.(t);
          (* Early years genuinely hold a little less data, so only a large
             shortfall against the zone's best year counts as a gap. *)
          let short = float_of_int n < 0.9 *. float_of_int best in
          let mark =
            (if short then "*" else "") ^ if n <> e.(t) then "!" else ""
          in
          if mark <> "" then bad := true;
          Buffer.add_string line (Printf.sprintf "%8d%-2s" n mark))
        s;
      if !bad then incr flagged;
      both (fun oc -> Printf.fprintf oc "%s\n" (Buffer.contents line)))
    zones;
  both (fun oc ->
      Printf.fprintf oc "total";
      Array.iter (Printf.fprintf oc "%10d") totals;
      Printf.fprintf oc "\nembed";
      Array.iter (Printf.fprintf oc "%10d") etotals;
      Printf.fprintf oc "\n\n%d of %d zones have a short or inconsistent year\n" !flagged
        (List.length zones));
  if chunks then
    both (fun oc ->
        Printf.fprintf oc "(maps use inner-chunk presence of scales at 1/%d-shard cells)\n"
          grid);
  close_out oc;
  Printf.printf "wrote %s\n" report

(* --- cmdliner ------------------------------------------------------------- *)
open Cmdliner

let endpoint =
  let doc = "S3 endpoint URL." in
  Arg.(value & opt string "https://s3.us-west-2.amazonaws.com"
       & info [ "endpoint" ] ~docv:"URL" ~doc)

let region =
  let doc = "S3 region." in
  Arg.(value & opt string "us-west-2" & info [ "region" ] ~docv:"REGION" ~doc)

let bucket =
  let doc = "Bucket holding the Zarr store (read anonymously)." in
  Arg.(value & opt string "us-west-2.opendata.source.coop"
       & info [ "bucket" ] ~docv:"BUCKET" ~doc)

let prefix =
  let doc = "Key prefix of the Zarr store root (the directory holding the \
             consolidated $(b,zarr.json) and the $(b,utmNN/) groups)." in
  Arg.(value & opt string "tessera/tessera/zarr/v1.1-dclimate"
       & info [ "prefix" ] ~docv:"PREFIX" ~doc)

let out_dir =
  let doc = "Directory for $(b,coverage-YEAR.png) and $(b,coverage-report.txt)." in
  Arg.(value & opt string "coverage" & info [ "out"; "o" ] ~docv:"DIR" ~doc)

let width =
  let doc = "Map width in pixels (the map spans 360 degrees)." in
  Arg.(value & opt int 3600 & info [ "width" ] ~docv:"PX" ~doc)

let height =
  let doc = "Map height in pixels (the map spans 180 degrees)." in
  Arg.(value & opt int 1800 & info [ "height" ] ~docv:"PX" ~doc)

let chunks =
  let doc = "Also range-read each scales shard's index (256 KiB per shard) to \
             map inner-chunk (320 m) presence rather than whole-shard (41 km) \
             presence. Costs one request and 256 KiB of transfer per shard -- \
             roughly 25 GB per year for the whole world, so consider \
             $(b,--zones)." in
  Arg.(value & flag & info [ "chunks" ] ~doc)

let samples =
  let doc = "Decode real data: sample an $(docv) x $(docv) grid of inner chunks \
             (32 x 32 px, all 128 bands) in every shard and colour the map from \
             the store's own per-year RGB stretch, instead of flat presence \
             colours. Each sample costs ~105 KB of transfer, so $(b,1) is ~9 GB \
             per world-year; combine with $(b,--years) or $(b,--zones). 0 (the \
             default) draws presence only. Shards that exist but whose samples \
             hold no valid pixels are drawn grey." in
  Arg.(value & opt int 0 & info [ "samples" ] ~docv:"N" ~doc)

let only_years =
  let doc = "Draw only these years (comma-separated). Every year is still \
             listed, so gaps are judged against the whole store." in
  Arg.(value & opt (list int) [] & info [ "years" ] ~docv:"YEAR,..." ~doc)

let only_zones =
  let doc = "Restrict to these UTM zone numbers (comma-separated)." in
  Arg.(value & opt (list int) [] & info [ "zones" ] ~docv:"N,..." ~doc)

let conc =
  let doc = "Concurrent S3 requests." in
  Arg.(value & opt int 32 & info [ "jobs"; "j" ] ~docv:"N" ~doc)

let first_year =
  let doc = "Year of time index 0, used only if the store's per-year stretch \
             metadata does not name the years." in
  Arg.(value & opt int 2017 & info [ "first-year" ] ~docv:"YEAR" ~doc)

let cmd =
  let doc = "Independent per-year coverage map of a Tessera Zarr store" in
  Cmd.v (Cmd.info "tessera-coverage" ~doc)
    Term.(const run $ endpoint $ region $ bucket $ prefix $ out_dir $ width $ height
          $ chunks $ samples $ only_zones $ only_years $ conc $ first_year)

let () = exit (Cmd.eval cmd)
