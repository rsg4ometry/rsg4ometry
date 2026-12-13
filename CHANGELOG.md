# Changelog

All notable changes to rsg4ometry are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
uses [semantic versioning](https://semver.org/).

## [Unreleased]

## [0.1.3] - 2026-12-12

### Added

- WebAssembly bindings for JavaScript, in `wasm/`, built with wasm-pack.
  A `Geometry` class reads GDML, FLUKA, MCNP, STL, STEP and ROOT from
  strings or bytes. It can report stats, the volume tree, extents and
  masses, check for overlaps, give per-volume triangle meshes for WebGL
  viewers such as three.js, and export to every output format of the
  command line. See [wasm/README.md](wasm/README.md).
- In-memory input and output in the library:
  - `convert::registry_from_bytes` and `convert::registry_to_bytes`, with
    the format lists `convert::INPUT_FORMATS` and
    `convert::OUTPUT_FORMATS`;
  - `convert::stl_bytes_to_registry`;
  - `visualisation::Scene::encode` and `Scene::FORMATS`;
  - `mesh::write_meshes_to`.

### Changed

- The two crates, rsg4ometry and rsg4ometry-wasm, share one version, set in
  the workspace. A version tag now publishes both to crates.io from the
  release workflow, after the binaries build, instead of
  `cargo publish` by hand.

## [0.1.2] - 2026-12-12

### Added

- Prebuilt binaries. Pushing a version tag builds the command-line tool for
  Linux (static, x86_64 and ARM64), macOS (Apple Silicon and Intel) and
  Windows, and attaches the archives and their SHA-256 checksums to the
  GitHub release.
- A web site, <https://rsg4ometry.github.io/rsg4ometry/>, with a live 3D view
  of an example detector. It is rebuilt from `main` after each release.
- Links to the [GDML Viewer](https://rsg4ometry.github.io/gdml-viewer/), a
  3D viewer for GDML files built on rsg4ometry.
- `rsg4ometry --version` prints the version, and the library has
  `rsg4ometry::VERSION`.
- `rsg4ometry convert --to` takes the mesh formats `stl`, `obj`, `ply` and
  `vtk`, so mesh files no longer need the matching extension. The library
  has `mesh::MeshFormat`, `mesh::write_meshes_as` and
  `convert::registry_to_mesh_file_as` for the same.
- `homepage` in the package metadata, pointing to the web site.

### Changed

- `rsg4ometry -i FILE -c` exits with status 1 when it finds overlaps, like
  the `check` subcommand, so scripts and CI can test for them. The other
  steps, such as `-o`, still run first. pyg4ometry, and rsg4ometry before
  this change, exit with 0.
- `rsg4ometry tree --depth N` shows N levels below the world. It showed
  N + 1 before, so `--depth 0` now shows the world alone.

### Fixed

- Writing a mesh to a file with an unknown extension no longer leaves an
  empty file behind.

## [0.1.1] - 2026-12-11

The first release on [crates.io](https://crates.io/crates/rsg4ometry). There
are no code changes from 0.1.0.

### Added

- Package metadata for crates.io: description, licence, repository,
  keywords and categories.
- Install instructions in the README (`cargo add` and `cargo install`).
- A CI check that the package builds on its own, as crates.io receives it.

### Changed

- The published package leaves out the test data and repository-only files.
  The data-driven tests skip themselves without the test data.

## [0.1.0] - 2026-12-11

The first release: a pure-Rust toolkit for Geant4 geometry and GDML,
modelled on [pyg4ometry](https://github.com/g4edge/pyg4ometry). Published on
GitHub only.

### Added

- GDML reading and writing: every GDML solid; placements with rotation,
  scale and reflection; assemblies, replicas, divisions and parameterised
  volumes; materials, including a NIST table; `<file>` includes, entities
  and loops. Expressions stay symbolic.
- Meshing with a BSP boolean engine, and `Mesh::is_watertight`.
- Overlap checking: overlapping daughters, protrusions from the mother and
  coplanar surfaces, each overlap confirmed by sampling points. Mass, volume
  and extent.
- Converters: FLUKA to and from Geant4, MCNP to and from FLUKA and Geant4,
  STEP import (B-rep tessellation, including B-spline surfaces) and faceted
  STEP export, ROOT `TGeoManager` import without ROOT, and STL in and out.
- Exports for viewing: STL, OBJ, PLY, VTK/VTP, VRML, glTF/GLB, USD/USDZ and
  HTML, plus plane cuts.
- Geometry comparison and feature extraction (flat edge loops of meshes).
- The `rsg4ometry` command-line tool, with subcommands (`info`, `tree`,
  `check`, `mass`, `extent`, `convert`) and pyg4ometry's option-style
  interface, including solid (`-s`) and material (`-m`) substitution and
  feature extraction (`-f`, `-F`).
- CI on GitHub Actions: build, the full test suite and no warnings.

Converted FLUKA geometry gets watertight region meshes, and the overlap
checker reports exactly the real overlaps of the TCC2 tunnel examples (43
and 2), each confirmed against the FLUKA regions.

[Unreleased]: https://github.com/rsg4ometry/rsg4ometry/compare/v0.1.3...HEAD
[0.1.3]: https://github.com/rsg4ometry/rsg4ometry/compare/v0.1.2...v0.1.3
[0.1.2]: https://github.com/rsg4ometry/rsg4ometry/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/rsg4ometry/rsg4ometry/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/rsg4ometry/rsg4ometry/releases/tag/v0.1.0
