# rsg4ometry

[![CI](https://github.com/rsg4ometry/rsg4ometry/actions/workflows/ci.yml/badge.svg)](https://github.com/rsg4ometry/rsg4ometry/actions/workflows/ci.yml)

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

* **Documentation:** the [web site](https://rsg4ometry.github.io/rsg4ometry/)
  and the [API reference](https://docs.rs/rsg4ometry) on docs.rs.
* **Example:** [GDML Viewer](https://rsg4ometry.github.io/gdml-viewer/), a 3D
  viewer for GDML files built on this package.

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

For JavaScript, in web apps and Node.js: build the WebAssembly bindings in
[`wasm/`](wasm/README.md) with `wasm-pack build wasm`.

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

## Command line

`rsg4ometry` has two interfaces. Subcommands (`rsg4ometry check det.gdml`)
do one thing each. Options in pyg4ometry's style (`rsg4ometry -i det.gdml
-c`) combine loading, editing, reports and output in one run. A first
argument starting with `-` selects the option style.

```
rsg4ometry info     det.gdml           # contents summary
rsg4ometry tree     det.gdml --depth 3
rsg4ometry check    det.gdml           # overlaps / protrusions / coplanar surfaces
rsg4ometry mass     det.gdml --volume calo_lv
rsg4ometry convert  det.gdml det.inp   # Geant4 -> FLUKA
rsg4ometry convert  part.step det.gdml --material G4_Al

rsg4ometry -i det.gdml -c                         # check overlaps
rsg4ometry -i det.gdml -o det.gltf                # convert / export
rsg4ometry -i det.gdml -s tube,rmax=10,z=50 -x target_lv -o new.gdml
rsg4ometry -i det.gdml -m '{"target_lv":"G4_Fe"}' -o new.gdml
rsg4ometry -i part.stl -f 0.1,300 -F features.dat # flat edge loops > 300 mm
```

`rsg4ometry --version` prints the version, `rsg4ometry -h` lists the options
and `rsg4ometry -z` prints the pyg4ometry citation.

### Input formats

Both interfaces choose the input format from the file extension:

| Extension | Format |
|---|---|
| `.gdml` (and `.xml` with `-i`) | GDML |
| `.inp` | FLUKA, converted to Geant4 |
| `.mcnp`, `.i` | MCNP, converted to Geant4 |
| `.step`, `.stp` | STEP, tessellated into watertight bodies |
| `.root` | ROOT file with a `TGeoManager` |
| `.stl` | STL, as one tessellated solid of `G4_Galactic` |

Conversion warnings are printed to standard error (with `-i`, only with
`-V`).

### Subcommands

```
rsg4ometry COMMAND INPUT [OUTPUT] [options]
```

| Command | Does |
|---|---|
| `info INPUT` | Name of the world volume and counts of defines, materials, solids and volumes, solid types and material use. |
| `tree INPUT` | The volume tree: each placement as `name -> logical volume`, with its kind (replica, division, ...). |
| `check INPUT` | Overlaps between daughters, protrusions from the mother and coplanar surfaces, recursively. Prints each and the count. |
| `mass INPUT` | Mass of the world volume, or `--volume`, in kg. |
| `extent INPUT` | Bounding box of the world volume, or `--volume`, in mm. |
| `convert INPUT OUTPUT` | Write the geometry in the format of `OUTPUT`'s extension (see below). |

Options of the subcommands:

| Option | Commands | Meaning |
|---|---|---|
| `--format FORMAT` | all | Input format, instead of the extension: `gdml`, `fluka`, `mcnp`, `step`, `root` or `stl`. |
| `--volume LV` | `check`, `mass`, `extent`, `convert` | Logical volume to work on instead of the world. `convert` uses it for FLUKA and MCNP output only. |
| `--depth N` | `tree` | Show N levels below the world: 1 shows its daughters, 0 the world alone. |
| `--no-recursive` | `check` | Check only the daughters of the volume itself, not their daughters. |
| `--nslice N`, `--nstack N` | `check`, `mass`, `convert` | Mesh resolution of curved solids (default 16 and 16). |
| `--to FORMAT` | `convert` | Output format, instead of the extension: `gdml`, `fluka`, `mcnp`, `step`, `stl`, `obj`, `ply` or `vtk`. |
| `--with-world` | `convert` | Include the world volume in mesh output (`.stl`, `.obj`, `.ply`, `.vtk`). |
| `--material NAME` | STEP input | Material of all bodies (default `G4_Galactic`). |
| `--tolerance MM` | STEP input | Chord tolerance of the tessellation, in mm (default 0.05). |

`convert` writes `.gdml`, `.inp` (FLUKA), `.mcnp` or `.i` (MCNP), `.step` or
`.stp` (faceted B-reps), and meshes as `.stl`, `.obj`, `.ply` or `.vtk`.
ROOT files cannot be written.

Exit status: 0 on success; 1 if `check` finds overlaps, or for a missing
argument or unknown command (the usage is printed); 2 for an error.

### Options (pyg4ometry style)

```
rsg4ometry -i FILE [options]
```

Long options also take their value after `=`, as in `--output=det.gdml`.
Numbers can be expressions, such as `0,pi/6,0`.

**General**

| Option | Meaning |
|---|---|
| `-i`, `--file FILE` | Input file (required). |
| `-h`, `--help` | Show the options and exit. |
| `--version` | Print the version and exit. |
| `-z`, `--citation` | Print the pyg4ometry citation and exit. |
| `-V`, `--verbose` | Report each step, and print conversion warnings. |

**Selecting and editing the geometry**

| Option | Meaning |
|---|---|
| `-l`, `--logical NAME` | Use logical volume `NAME` as the world. |
| `-e`, `--append FILE` | Place the daughters of another file's world in this world. Clashing names are renamed. |
| `-C`, `--clip X,Y,Z` | Clip the geometry to a box with these full lengths in mm, centred on the world's origin (move it with `-r` and `-t`). The world keeps its own solid. |
| `-r`, `--rotation X,Y,Z` | Rotation (Tait-Bryan angles, rad) of the `-C` clip box or the `-s` solid. |
| `-t`, `--translation X,Y,Z` | Translation (mm) of the `-C` clip box or the `-s` solid. |
| `-x`, `--exchange NAME` | Logical volume that `-s` and `-m` change. |
| `-s`, `--solid TYPE,A=V,...` | Replace the solid of the `-x` volume. `TYPE` is a GDML solid (`box`, `tube`, ...) or a pyg4ometry class (`Box`, `Tubs`, ...), followed by its GDML attributes, plus optionally `name`, `lunit` and `aunit`. An unknown attribute is an error that lists the valid ones. `-r` and `-t` place the new solid relative to the volume's daughters, as pyg4ometry's `replaceSolid` does. |
| `-m`, `--material MAP` | Change materials: `{"lv1":"mat1","lv2":"mat2"}` (quotes and braces optional), or just a material for the `-x` volume. A material is one of the geometry's own, or a NIST material (`G4_Fe`, or `Fe` for it). |

**Reports**

| Option | Meaning |
|---|---|
| `-a`, `--analysis` | Contents summary, number of placed volumes and the world's mass. |
| `-I`, `--info reg\|tree\|instances` | Contents summary (`reg`), volume tree (`tree`) or number of placements of each logical volume (`instances`). |
| `-b`, `--bounding` | Bounding box of the world, in mm. |
| `-c`, `--checkoverlaps` | Check for overlaps, protrusions and coplanar surfaces, recursively. If any are found, the exit status is 1, once every other step has run. |
| `-n`, `--nullmesh` | List solids that mesh to nothing or cannot be meshed. |
| `-d`, `--compare FILE` | Compare the geometry with another file: names, solids, shapes (extent, volume, area), placements, copy numbers and materials, daughter by daughter. Prints the differences and their count. |
| `-f`, `--feature PQ,C` | Feature extraction: print the edge loops of the meshed geometry that are flat (plane quality below `PQ`) and longer than `C` mm, such as flanges and end faces. |
| `-F`, `--featureExtractOutput FILE` | Write the features to `FILE` (`.dat`): those selected by `-f`, or all of them without `-f`. |

**Output**

| Option | Meaning |
|---|---|
| `-o`, `--output FILE` | Write the geometry. The extension chooses the format: `.gdml`, `.inp` (FLUKA), `.mcnp`, `.step`/`.stp`, or a scene for viewing: `.gl`/`.gltf`/`.glb`, `.html` (three.js viewer), `.usd`/`.usda`/`.usdz`, `.stl`, `.obj`, `.ply`, `.vtk`, `.vtp`, `.wrl`/`.vrml`. |
| `-S`, `--gltfScale S` | Scale factor of glTF and HTML output (default 1: mm). |
| `-p`, `--planeCutter OX,OY,OZ,NX,NY,NZ` | Cut the geometry with the plane through point O (mm) with normal N. Needs `-P`. |
| `-P`, `--planeCutterOutput FILE` | Write the plane cut as VTK XML poly data (`.vtp`). |
| `-v`, `--view` | Mesh the scene and report it. No window is opened: write the scene with `-o file.html` or open a mesh in ParaView or Blender instead. |

The steps run in this order, whatever the order of the options: load,
`-l`, `-e`, `-C`, `-s`, `-m`, then the reports (`-I`, `-a`, `-b`, `-c`,
`-f`/`-F`, `-n`, `-d`), the plane cut, `-o` and `-v`. So `-o` writes the
edited geometry.

Exit status: 0 on success; 1 if `-c` finds overlaps (the other steps,
`-o` included, still run), or without `-i`; 2 for an error.

**Differences from pyg4ometry:** `-s` takes a solid type and GDML
attributes rather than Python constructor code; `-m`, `-f` and `-F` work,
where pyg4ometry raises `NotImplementedError`; `-c` exits with 1 when it
finds overlaps, where pyg4ometry exits with 0; `-v` opens no window; and
`--version` is new.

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

The WebAssembly bindings are `wasm/`, the second crate of the workspace,
`rsg4ometry-wasm`. It has the same version as rsg4ometry and is released
with it: see [wasm/README.md](wasm/README.md).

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
