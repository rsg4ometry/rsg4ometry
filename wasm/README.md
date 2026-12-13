# rsg4ometry-wasm

WebAssembly bindings of [rsg4ometry](https://github.com/rsg4ometry/rsg4ometry),
for using Geant4 geometry in web apps and Node.js. You can read GDML, FLUKA,
MCNP, STL, STEP and ROOT geometry, inspect it, check it for overlaps, mesh it
for a WebGL viewer, and write it in any format the command-line tool knows.
Everything happens in memory: the module never uses a file system or the
network.

## Build

The npm package isn't published. The Rust crate goes to crates.io as
`rsg4ometry-wasm`, with the same version as rsg4ometry and released with
it, starting with the first release after 0.1.2. Build the npm package with
[wasm-pack](https://github.com/wasm-bindgen/wasm-pack) from a checkout of the
repository:

```
rustup target add wasm32-unknown-unknown   # once, if you use rustup
wasm-pack build wasm --release --target web       # ES module for browsers: wasm/pkg
wasm-pack build wasm --release --target bundler   # for webpack, Vite, ...
wasm-pack build wasm --release --target nodejs --out-dir pkg-node   # Node.js
```

The result is an npm package directory: copy it into your app, or add it with
`npm install ./wasm/pkg`. It includes TypeScript types.

## Use

In a browser (`--target web`):

```js
import init, { Geometry } from "./pkg/rsg4ometry_wasm.js";

await init();
const g = Geometry.fromGdml(await (await fetch("detector.gdml")).text());
console.log(g.world, g.stats().nPhysicalVolumes, g.mass(), "kg");
for (const o of g.checkOverlaps()) console.log(o.message);
```

Files the user picks are read by name, and the extension gives the format:

```js
input.onchange = async () => {
  const f = input.files[0];
  const g = Geometry.fromFile(f.name, new Uint8Array(await f.arrayBuffer()));
  g.warnings.forEach((w) => console.warn(w)); // from FLUKA, MCNP, STEP, ROOT conversion
};
```

In Node.js (`--target nodejs`):

```js
const { Geometry } = require("./pkg-node/rsg4ometry_wasm.js");
const fs = require("fs");
const g = Geometry.fromFile("detector.inp", fs.readFileSync("detector.inp"));
fs.writeFileSync("detector.gdml", g.toGdml());
```

### three.js

`meshes()` gives one triangle mesh per placed volume, in mm, in the frame
of the world:

```js
import * as THREE from "three";

for (const m of g.meshes()) {
  let geometry = new THREE.BufferGeometry();
  geometry.setAttribute("position", new THREE.BufferAttribute(m.positions, 3));
  geometry.setIndex(new THREE.BufferAttribute(m.indices, 1));
  geometry = geometry.toNonIndexed(); // flat normals: sharp edges
  geometry.computeVertexNormals();
  const material = new THREE.MeshStandardMaterial({ color: new THREE.Color(...m.colour) });
  scene.add(Object.assign(new THREE.Mesh(geometry, material), { name: m.name }));
}
```

Or load the whole scene as binary glTF:

```js
new GLTFLoader().parse(g.toGlb(0.001).buffer, "", (gltf) => scene.add(gltf.scene)); // mm to m
```

## API

Module functions: `version()`, `inputFormats()`, `outputFormats()`. The
`Geometry` class has these members:

| Member | Returns |
| --- | --- |
| `Geometry.fromFile(fileName, bytes)` | read by the file's extension (see `inputFormats()`) |
| `Geometry.fromBytes(format, bytes, name?)` | read in a format named by extension |
| `Geometry.fromGdml(text)`, `fromFluka(text)`, `fromMcnp(text)`, `fromStep(text)` | read text |
| `Geometry.fromStl(bytes, name?)`, `fromRoot(bytes)` | read binary files |
| `warnings` | conversion warnings (`string[]`) |
| `world`, `setWorld(name)` | the world logical volume |
| `stats()`, `summary()` | counts as an object, or as text (CLI `--info reg`) |
| `logicalVolumes()`, `assemblies()`, `solids()`, `materials()` | names |
| `tree(maxDepth?)` | the volume tree from the world |
| `extent(volume?)` | bounding box `{min, max}` in mm |
| `mass(volume?)` | mass in kg |
| `checkOverlaps({volume, recursive, coplanar, nslice, nstack}?)` | overlaps, protrusions and, optionally, touching surfaces |
| `meshes({volume, maxDepth, includeRoot, colourBy, seed, nslice, nstack}?)` | meshes of the placed volumes |
| `export(format, scale?)` | file contents (`Uint8Array`) in any of `outputFormats()` |
| `toGdml()`, `toFluka()`, `toMcnp()`, `toStep()`, `toGltf(scale?)` | text |
| `toGlb(scale?)` | binary glTF (`Uint8Array`) |

The TypeScript types (`rsg4ometry_wasm.d.ts`) document every option and
result. Errors are thrown as `Error`s with rsg4ometry's message. A GDML
file's `<file>` references and external entities can't be resolved, since
there is no file system.

The work runs on the calling thread, so overlap checks and meshing of large
geometries block it. Call the module from a Web Worker to keep a page
responsive.

## Test

```
wasm-pack build wasm --release --target nodejs --out-dir pkg-node
node --test wasm/tests/node.mjs
```

The tests use the test data submodule (`git submodule update --init`) where
they can, and skip those parts without it.

## License

MIT, as rsg4ometry.
