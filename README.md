# rsg4ometry

A pure-Rust toolkit for Geant4 geometry and GDML, modelled on
[pyg4ometry](https://github.com/g4edge/pyg4ometry). It needs no Python,
Geant4, CGAL or VTK; its only dependencies are `roxmltree`, `indexmap` and
`thiserror`.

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

### Command-line tool

```
rsg4ometry info     det.gdml           # contents summary
rsg4ometry tree     det.gdml --depth 3
rsg4ometry check    det.gdml           # overlaps / protrusions / coplanar surfaces
rsg4ometry mass     det.gdml --volume calo_lv
rsg4ometry extent   det.gdml
rsg4ometry convert  det.gdml det.vtk   # or .stl .obj .ply .gdml; input may be .stl
```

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

## Not implemented (vs pyg4ometry)

* FLUKA, MCNP, FreeCAD/STEP and ROOT (TGeo) converters.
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
