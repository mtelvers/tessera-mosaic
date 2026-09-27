(lang dune 3.0)
(name tessera-mosaic)
(generate_opam_files true)

(source (github mtelvers/tessera-mosaic))
(license MIT)
(authors "Mark Elvers <mark.elvers@tunbury.org>")
(maintainers "Mark Elvers <mark.elvers@tunbury.org>")

(package
 (name tessera-mosaic)
 (synopsis "Geo-correct mosaic of Tessera 0.1-degree embedding tiles")
 (description
  "Reads Tessera embedding .npy tiles from a root tree, renders RGB from the \
   int8 channels, derives each tile's UTM georeferencing from its filename, \
   and warps them onto one common grid with GDAL -- seamless across UTM zones.")
 (depends
  (ocaml (>= 5.1))
  (dune (>= 3.0))
  gdal
  npy
  eio
  eio_main
  s3
  zarr
  zarr-blosc
  yojson
  (cmdliner (>= 2.0))))
