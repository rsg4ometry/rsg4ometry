// Tests of the WebAssembly package in Node.js:
//
//   wasm-pack build wasm --target nodejs --out-dir pkg-node
//   node --test wasm/tests/node.mjs
//
// PKG (default wasm/pkg-node) is the package directory; DATA (default
// testdata/data, the test data submodule) holds the geometry files. Tests
// whose files are missing are skipped.

import { test } from "node:test";
import assert from "node:assert/strict";
import { existsSync, readFileSync } from "node:fs";
import { createRequire } from "node:module";
import { dirname, resolve } from "node:path";
import { fileURLToPath } from "node:url";

const root = resolve(dirname(fileURLToPath(import.meta.url)), "..", "..");
const pkg = resolve(process.env.PKG ?? resolve(root, "wasm", "pkg-node"));
const data = resolve(process.env.DATA ?? resolve(root, "testdata", "data"));
const { Geometry, version, inputFormats, outputFormats } = createRequire(import.meta.url)(resolve(pkg, "rsg4ometry_wasm.js"));

const file = (rel) => resolve(data, rel);
const has = (rel) => existsSync(file(rel));
const text = (rel) => readFileSync(file(rel), "utf8");
const bytes = (rel) => new Uint8Array(readFileSync(file(rel)));
const skip = (...rels) => (rels.every(has) ? false : `test data missing: ${rels.join(", ")}`);

const BOX = `<?xml version="1.0"?>
<gdml>
  <materials/>
  <solids>
    <box name="world_s" x="1000" y="1000" z="1000" lunit="mm"/>
    <box name="b_s" x="100" y="100" z="100" lunit="mm"/>
  </solids>
  <structure>
    <volume name="b"><materialref ref="G4_Fe"/><solidref ref="b_s"/></volume>
    <volume name="world">
      <materialref ref="G4_Galactic"/><solidref ref="world_s"/>
      <physvol name="b1"><volumeref ref="b"/><position name="p1" x="-30" unit="mm"/></physvol>
      <physvol name="b2"><volumeref ref="b"/><position name="p2" x="30" unit="mm"/></physvol>
    </volume>
  </structure>
  <setup name="Default" version="1.0"><world ref="world"/></setup>
</gdml>`;

test("version and formats", () => {
  const cargo = readFileSync(resolve(root, "Cargo.toml"), "utf8");
  assert.equal(version(), cargo.match(/^version = "(.*)"/m)[1]);
  for (const f of ["gdml", "inp", "mcnp", "stl", "step", "root"]) assert.ok(inputFormats().includes(f), f);
  for (const f of ["gdml", "inp", "mcnp", "step", "gltf", "glb", "html", "usdz", "obj", "ply", "vtk", "vtp", "wrl", "stl"]) {
    assert.ok(outputFormats().includes(f), f);
  }
});

test("GDML: inspect, overlaps, meshes, export", () => {
  const g = Geometry.fromGdml(BOX);
  assert.equal(g.world, "world");
  assert.deepEqual(g.warnings, []);
  assert.deepEqual(g.logicalVolumes(), ["b", "world"]);
  assert.deepEqual(g.solids(), ["world_s", "b_s"]);
  const s = g.stats();
  assert.equal(s.nLogicalVolumes, 2);
  assert.equal(s.nPhysicalVolumes, 2);
  assert.equal(s.solidTypes.Box, 2);
  assert.match(g.summary(), /logical volumes\s+: 2/);

  const t = g.tree();
  assert.equal(t.kind, "world");
  assert.equal(t.material, "G4_Galactic");
  assert.deepEqual(t.children.map((c) => [c.name, c.volume, c.kind, c.solid]), [
    ["b1", "b", "placement", "b_s"],
    ["b2", "b", "placement", "b_s"],
  ]);
  assert.equal(g.tree(0).children, undefined);

  const e = g.extent();
  assert.deepEqual(e.min, [-500, -500, -500]);
  assert.deepEqual(e.max, [500, 500, 500]);
  assert.deepEqual(g.extent("b"), { min: [-50, -50, -50], max: [50, 50, 50] });
  // 2 iron cubes of 1e-3 m3 at 7874 kg/m3 (the world is near vacuum)
  assert.ok(Math.abs(g.mass("b") - 7.874) < 1e-3, g.mass("b"));

  const o = g.checkOverlaps();
  assert.equal(o.length, 1);
  assert.equal(o[0].kind, "daughters");
  assert.equal(o[0].mother, "world");
  assert.deepEqual(o[0].volumes.sort(), ["b1", "b2"]);
  assert.ok(Math.abs(o[0].size - 40 * 100 * 100) < 1e-3, o[0].size);
  assert.match(o[0].message, /overlap/);
  assert.deepEqual(g.checkOverlaps({ volume: "b" }), []);

  const m = g.meshes();
  assert.deepEqual(m.map((x) => x.name), ["world/b1", "world/b2"]);
  assert.ok(m[0].positions instanceof Float32Array);
  assert.ok(m[0].indices instanceof Uint32Array);
  assert.equal(m[0].indices.length, 12 * 3);
  assert.equal(m[0].material, "G4_Fe");
  assert.equal(m[0].colour.length, 3);
  const xs = m[0].positions.filter((_, i) => i % 3 === 0);
  assert.deepEqual([Math.min(...xs), Math.max(...xs)], [-80, 20]);
  assert.equal(g.meshes({ includeRoot: true }).length, 3);
  assert.notDeepEqual(g.meshes({ colourBy: "volume" })[0].colour, m[0].colour);

  const back = Geometry.fromGdml(g.toGdml());
  assert.deepEqual(back.logicalVolumes(), g.logicalVolumes());
  const glb = g.toGlb();
  assert.ok(glb instanceof Uint8Array);
  assert.equal(new TextDecoder().decode(glb.subarray(0, 4)), "glTF");
  assert.equal(JSON.parse(g.toGltf()).asset.version, "2.0");
  for (const f of outputFormats()) assert.ok(g.export(f).length > 0, f);

  g.setWorld("b");
  assert.equal(g.world, "b");
});

test("FLUKA and MCNP conversions round trip", () => {
  const g = Geometry.fromGdml(BOX);
  const fluka = g.toFluka();
  assert.match(fluka, /GEOBEGIN/);
  const f = Geometry.fromFluka(fluka);
  assert.ok(f.logicalVolumes().length > 1);
  assert.ok(Array.isArray(f.warnings));
  const m = Geometry.fromMcnp(g.toMcnp());
  assert.ok(m.logicalVolumes().length > 1);
  assert.match(g.toStep(), /^ISO-10303-21;/);
});

test("STL from bytes and by file name", () => {
  const g = Geometry.fromStl(new TextEncoder().encode(Geometry.fromGdml(BOX).export("stl")), "boxes");
  assert.deepEqual(g.logicalVolumes(), ["boxes", "world_lv"]);
  const h = Geometry.fromFile("dir/part.STL", g.export("stl"));
  assert.ok(h.logicalVolumes().includes("part"));
});

test("errors are thrown as Error with the message", () => {
  assert.throws(() => Geometry.fromGdml("<nope/>"), (e) => e instanceof Error && /expected <gdml>/.test(e.message));
  assert.throws(() => Geometry.fromFile("x.docx", new Uint8Array()), /input format `docx`/);
  assert.throws(() => Geometry.fromFile("noext", new Uint8Array()), /no file extension/);
  const g = Geometry.fromGdml(BOX);
  assert.throws(() => g.export("pdf"), /output format `pdf`/);
  assert.throws(() => g.setWorld("missing"), /missing/);
  assert.throws(() => g.extent("missing"), /missing/);
  assert.throws(() => g.meshes({ colourBy: "rainbow" }), /colourBy/);
  assert.throws(() => g.meshes({ maxdepth: 1 }), /unknown option `maxdepth`/);
  assert.throws(() => g.checkOverlaps({ recursive: "yes" }), /bad options/);
});

test("Par02 detector from the test data", { skip: skip("gdml/Par02/Par02FullDetector.gdml") }, () => {
  const g = Geometry.fromFile("Par02FullDetector.gdml", bytes("gdml/Par02/Par02FullDetector.gdml"));
  // the command line's -c finds 2 overlaps in Par02
  assert.equal(g.checkOverlaps().filter((o) => !o.kind.startsWith("coplanar")).length, 2);
  assert.ok(g.meshes().length > 0);
});

test("STEP, STL and ROOT test files", { skip: skip("step/1_BasicSolids_Bodies.step", "stl/low_poly_human.stl", "root/T101_physical_logical.root") }, () => {
  const s = Geometry.fromStep(text("step/1_BasicSolids_Bodies.step"));
  assert.ok(s.solids().length > 0);
  const h = Geometry.fromFile("low_poly_human.stl", bytes("stl/low_poly_human.stl"));
  assert.ok(h.logicalVolumes().includes("low_poly_human"));
  const r = Geometry.fromRoot(bytes("root/T101_physical_logical.root"));
  assert.ok(r.logicalVolumes().length > 0);
});
