# rsg4ometry

[![CI](https://github.com/rsg4ometry/rsg4ometry/actions/workflows/ci.yml/badge.svg)](https://github.com/rsg4ometry/rsg4ometry/actions/workflows/ci.yml)

**[rsg4ometry.github.io/rsg4ometry](https://rsg4ometry.github.io/rsg4ometry/)** ·
example: **[GDML Viewer](https://rsg4ometry.github.io/gdml-viewer/)**, a 3D
viewer for GDML files built on this package

A pure-Rust toolkit for Geant4 geometry and GDML, modelled on
[pyg4ometry](https://github.com/g4edge/pyg4ometry). It needs no Python,
Geant4, CGAL, OpenCascade, ROOT or VTK. Its dependencies are `roxmltree`,
`indexmap` and `thiserror`, plus pure-Rust decompressors for ROOT files
(`miniz_oxide`, `lz4_flex`, `ruzstd`, `lzma-rs`).

```rust
use rsg4ometry::{analysis, gdml, mesh::MeshOptions};

let reg = gdml::read_file("detector.gdml")?;
let world = reg.world_volume()?;
for o in analysis::check_overlaps(&reg, world, true, &Default::default())? {
    println!("{o}");
}
println!("{:.3} kg", analysis::mass(&reg, world, MeshOptions::default())?);
gdml::write_file(&reg, "out.gdml")?;
```

## Install

As a library:

```
cargo add rsg4ometry
```

The command-line tool:

```
cargo install rsg4ometry
```

or download a prebuilt binary for Linux, macOS or Windows from the
[releases](https://github.com/rsg4ometry/rsg4ometry/releases).

## Features

| pyg4ometry | rsg4ometry |
|---|---|
| `geant4.Registry` | `Registry` stores defines, isotopes, elements, materials, solids, logical volumes, assemblies, optical/skin/border surfaces, user info and world. It handles dependency ordering, `stats()`, and `add_volume_recursive` (merging with automatic renaming of clashing names). |
| `gdml.Constant/Variable/Quantity/Expression/Position/Rotation/Scale/Matrix` | `Define`. Expressions stay symbolic, so changing a define changes the geometry. The CLHEP-compatible evaluator supports units, math functions, `m[i,j]` and `**`. |
| Materials | `Isotope`, `Element` (simple or by isotope fractions), `Material` (NIST `G4_*`, single element, mass fractions, number of atoms), with T, P, MEE, state and properties. Includes a NIST table of all elements and common compounds. |
| Solids | All GDML solids: box, tube, cutTube, cone, para, trd, trap, sphere, orb, torus, polycone, genericPolycone, polyhedra, genericPolyhedra, eltube, ellipsoid, elcone, paraboloid, hype, tet, xtru, tessellated, twistedbox/trd/trap/tubs, arb8 (GenericTrap), union, subtraction, intersection, multiUnion, scaledSolid, opticalsurface |
| Volumes | Logical volumes, placements (position, rotation, scale and reflection), assemblies, replicas, divisions, parameterised volumes, auxiliary info |
| `gdml.Reader` / `gdml.Writer` | `gdml::read_file`, `read_str`, `write_file`, `write_string`. Also handles `<file>` includes, external `<!ENTITY ... SYSTEM>` files and Geant4 `<loop>`s. |
| `pycsg` / `pycgal` meshing | `mesh::Mesher` meshes every solid. `mesh::Csg` is a BSP boolean engine (union, subtract, intersect), with volume, area and bounding box. |
| `checkOverlaps(recursive, coplanar)` | `analysis::check_overlaps` reports daughter–daughter overlaps, protrusions from the mother, and coplanar touching surfaces |
| `extent`, `mass` | `analysis::extent`, `analysis::mass`, `analysis::solid_volume` |
| `visualisation` (VTK) | `analysis::scene_meshes` plus STL, OBJ, PLY and VTK export (open in ParaView or Blender) |
| `convert.stl` | `convert::stl_to_registry` (STL to tessellated solid), `convert::registry_to_mesh_file` |
| `fluka` | `fluka`: FLUKA input reader (fixed/free format, preprocessor, `$start_*` directives, `ROT-DEFI`, `LATTICE`, `MATERIAL`/`COMPOUND`/`ASSIGNMA`) and writer. `fluka::to_geant4` converts all bodies including `QUA`, and `fluka::from_geant4` converts every Geant4 solid to bodies and zones. Exact bodies are used where they exist, otherwise convex decompositions of meshes. |
| `mcnp` | `mcnp`: MCNP deck reader and writer (surfaces, macrobodies and facets, cells with `#` complements, `LIKE BUT`, `U`/`FILL`/`TRCL`, `TRn`, `Mn`). Converts to and from FLUKA and Geant4. |
| `pyoce` / `freecad` (STEP) | `step`: a STEP Part 21 parser and B-rep tessellator for planes, cylinders, cones, spheres, tori, surfaces of revolution and extrusion, and (rational) B-spline surfaces. Edges are lines, circles, ellipses, B-splines and polylines; faceted B-reps are also read. It handles assemblies (`NAUO`/`CDSR`/item-defined transformations, mapped items) and length units. Bodies become watertight tessellated solids, and products become assembly volumes. `step::write_file` exports faceted B-reps. |
| `io.ROOTTGeo` | `root`: a ROOT file reader driven by the file's own `TStreamerInfo` (zlib/LZ4/ZSTD/XZ), with no ROOT installation. It converts a `TGeoManager` to a registry: all TGeo shapes, composite shapes, matrices including reflections, assemblies, X/Y/Z division nodes, and materials, mixtures, elements and isotopes. |

### Command-line tool

```
rsg4ometry info     det.gdml           # contents summary
rsg4ometry tree     det.gdml --depth 3
rsg4ometry check    det.gdml           # overlaps / protrusions / coplanar surfaces
rsg4ometry mass     det.gdml --volume calo_lv
rsg4ometry extent   det.gdml
rsg4ometry convert  det.gdml det.vtk   # or .stl .obj .ply .gdml
rsg4ometry convert  det.gdml det.inp   # Geant4 -> FLUKA
rsg4ometry convert  deck.mcnp det.gdml # MCNP -> Geant4 (also .i)
rsg4ometry convert  part.step det.gdml --material G4_Al
rsg4ometry convert  geom.root det.gdml # TGeo -> Geant4
```

Every command accepts `.gdml`, `.inp` (FLUKA), `.mcnp`/`.i` (MCNP),
`.step`/`.stp`, `.root` and `.stl` inputs. Use `--format` / `--to` to
override the format chosen from the file extension.

pyg4ometry's option-style command line works too (`rsg4ometry -h` lists
every option):

```
rsg4ometry -i det.gdml -c                         # check overlaps
rsg4ometry -i det.gdml -o det.gltf                # convert / export
rsg4ometry -i det.gdml -s tube,rmax=10,z=50 -x target_lv -o new.gdml
rsg4ometry -i det.gdml -m '{"target_lv":"G4_Fe"}' -o new.gdml
rsg4ometry -i part.stl -f 0.1,300 -F features.dat # flat edge loops > 300 mm
```

`-s` takes a solid type (GDML `tube` or pyg4ometry `Tubs`) and GDML
attributes, rather than pyg4ometry's Python constructor code. `-m` and
`-f` / `-F` are implemented here; pyg4ometry raises `NotImplementedError`
for them.

## Conventions

* Internal units are CLHEP's: mm, ns, MeV and rad. Masses are returned in kg
  and densities in g/cm³.
* Solid parameters follow GDML exactly. For example `Box` and `Tubs::z` are
  *full* lengths, and `<rotation>` uses Geant4's inverse-rotation convention
  (`Mat3::from_gdml_rotation`).
* Mesh resolution is set with `MeshOptions { nslice, nstack }` (default
  16/16), or per solid with `Solid::with_mesh_resolution`.

## Verification

* `cargo test`: the meshed volume of every solid type matches its analytic
  value. Primitive meshes are checked to be closed and outward-facing.
  Booleans, expressions and units, GDML round-trip stability, replicas,
  divisions, parameterisations, `<file>` merging, entities, loops, overlap
  detection and mass are also tested.
* All 461 GDML files of the pyg4ometry test-data repository (`g4edge/testdata`)
  were run through read → write → re-read → identical rewrite → full-world
  meshing. 456 pass. The other 5 are expected failures: a deliberately
  malformed file, an unknown `<boom>` define, a non-GDML root element, and
  two files whose entity include is missing from that repository.
* Writer output validates against the official GDML XSD, apart from content
  passed through unchanged from input files that already violate the schema.
* FLUKA → Geant4: 216 of the 217 FLUKA files in the test data convert. The
  remaining one references an undefined body. Region membership of sampled
  points agrees with the FLUKA zone expressions to better than 0.5%.
* Geant4 → FLUKA → re-read: 224 of the 227 GDML test files tried convert
  (the 3 failures are invalid inputs). Point membership agrees with the
  Geant4 volume tree, apart from inputs with overlaps and about 1% on
  solids approximated by meshes (e.g. tori). Geant4 → MCNP → FLUKA reproduces the regions exactly (271
  files).
* STEP: all 10 test files are read with watertight bodies. Assembly
  placements, units and B-spline surfaces are checked. GDML → STEP → re-read
  preserves volumes.
* ROOT: the TGeo files of the test data reproduce the volumes and extents of
  the corresponding GDML files (`tests/root.rs`).

The pyg4ometry test data (`g4edge/testdata`, about 24 MB) is the `testdata`
git submodule. Fetch it with `git submodule update --init` (or clone with
`--recurse-submodules`) to run the data-driven tests. They are skipped
without it. `RSG4OMETRY_TESTDATA` can point at another checkout.

## Contributing

Contributions are welcome: see [CONTRIBUTING.md](CONTRIBUTING.md) for how
to build, test and send changes, and [CHANGELOG.md](CHANGELOG.md) for the
changes in each release.

The web site is `site/`: `python3 site/build.py OUT TAG` builds it (after
`cargo build --release`, with the test data). The Pages workflow publishes
it from main after each release.

## Not implemented (vs pyg4ometry)

* Writing ROOT files (TGeo is import only, as in pyg4ometry).
* IGES and the FreeCAD document format. STEP is read without a CAD kernel,
  so it covers B-rep surfaces but not CSG trees from CAD history.
* TGeo division patterns other than along x, y, z and radial
  (`TGeoNodeOffset` with other finders is skipped with a warning).
* Interactive VTK viewer. Export a mesh and use ParaView or Blender instead.
* Exact CGAL/NEF booleans. The BSP engine (as in pyg4ometry's `pycsg`
  backend) can leave slivers in degenerate configurations. Overlap
  tolerances are configurable.
* The NIST table has densities for all elements and about 60 common
  compounds. Other `G4_*` names still read and write fine, but `mass()`
  reports an error for them.
* Some divisions (Trd, Para, Polycone, Polyhedra, Cons along rho) are meshed
  as the mother intersected with slabs or wedges, which can differ from
  Geant4's exact per-copy solids in unusual cases.
