# Contributing to rsg4ometry

Thanks for your interest in rsg4ometry. Bug reports, fixes, new features and
test cases are all welcome.

## Reporting a problem

Open an [issue](https://github.com/rsg4ometry/rsg4ometry/issues) with:

- the rsg4ometry version (`rsg4ometry --version`, or from your
  `Cargo.toml`) and your platform;
- the command or code you ran, and what happened instead of what you
  expected;
- the geometry file, if you can share it. A small file that shows the
  problem is the most useful. If rsg4ometry and pyg4ometry or Geant4
  disagree, say which one you think is right and why.

## Setting up

You need a recent stable Rust toolchain (the crate uses edition 2024). Clone
the repository with its test data, which is the pyg4ometry test-data
repository (`g4edge/testdata`, about 24 MB) as a git submodule:

```
git clone --recurse-submodules https://github.com/rsg4ometry/rsg4ometry
cd rsg4ometry
```

In an existing clone, fetch it with `git submodule update --init`. To use
another checkout of the test data, point `RSG4OMETRY_TESTDATA` at it.

## Building and testing

```
cargo build --release
cargo test --release
```

Use `--release`: meshing and the overlap checks are slow in a debug build.
The data-driven tests skip themselves when the test data is missing, so a
run without the submodule passes while testing much less. CI fails if the
test data is not there.

CI (`.github/workflows/ci.yml`) runs on every push to `main` and every pull
request. Before you open a pull request, check that these pass locally:

```
RUSTFLAGS="-D warnings" cargo build --release --all-targets --locked
RUSTFLAGS="-D warnings" cargo test --release --locked
cargo package --locked
```

- **No warnings.** CI builds with `-D warnings`.
- **`--locked`.** If you add or update a dependency, commit the updated
  `Cargo.lock`.
- **The package must build on its own.** `cargo package` checks what
  crates.io would receive, which has no test data, no `site/` and no
  `wasm/`.

The WebAssembly bindings (`wasm/`) are tested in Node.js. You need
[wasm-pack](https://github.com/wasm-bindgen/wasm-pack) and the
`wasm32-unknown-unknown` target:

```
wasm-pack build wasm --release --target nodejs --out-dir pkg-node
node --test wasm/tests/node.mjs
```

If you add a public function that a web app could use, consider exposing it
in `wasm/src/lib.rs` too.

## Making changes

- **Dependencies.** rsg4ometry is pure Rust and has few dependencies. A new
  one needs a good reason, and must not need a C or C++ library, Python or
  another runtime.
- **Tests.** Add a test for each fix and each feature. Unit tests go next to
  the code; tests that read files go in `tests/`. Many of those are ports of
  pyg4ometry's test suites, so keep their names when you port more. Use
  `tests/common` to find test-data files, so that the test skips without
  the test data.
- **Check against a reference.** Compare geometry results with an
  independent answer: an analytic volume, Geant4's or pyg4ometry's result,
  or sampled points (as the FLUKA overlap tests do). Agreement with the code's
  own earlier output is not enough.
- **Conventions.** Internal units are CLHEP's (mm, ns, MeV, rad), and solid
  parameters follow GDML exactly. See "Conventions" in the README.
- **Style.** Match the code around your change. The code is not formatted
  with `rustfmt`, so don't reformat code you aren't otherwise changing.
  Public items get doc comments, and the docs must build without warnings:
  `RUSTDOCFLAGS="-D warnings" cargo doc --no-deps`.
- **Changelog.** Add a line under "Unreleased" in `CHANGELOG.md` for any
  change users would notice.

## Pull requests

Keep each pull request to one change, explain what it does and why, and
mention the issue it fixes, if any. CI must pass before it is merged.

By contributing, you agree that your contributions are licensed under the
project's [MIT License](LICENSE).

## The web site

The site at <https://rsg4ometry.github.io/rsg4ometry/> is in `site/`. To
build and preview it:

```
cargo build --release
python3 site/build.py _site v0.1.1      # any released tag
python3 -m http.server -d _site
```

The build needs the test data: the 3D view and the command-line output on
the page are made by the tool itself.

## Releasing (maintainers)

1. Move the "Unreleased" entries in `CHANGELOG.md` under the new version
   and date, and update the comparison links at the bottom.
2. Make sure the version in `Cargo.toml` is the one being released, commit,
   push to `main`, and wait for CI to pass.
3. Publish to crates.io: `cargo publish --locked`. A published version can
   be yanked, but it can never be deleted or uploaded again.
4. Tag the published commit and push the tag:

   ```
   git tag -a v0.1.2 -m "rsg4ometry 0.1.2"
   git push origin v0.1.2
   ```

   The release workflow checks that the tag matches `Cargo.toml`, builds
   the binaries and attaches them to the GitHub release. If you have
   already written the release, it keeps your notes; otherwise it creates
   one with notes generated from the commits. It then rebuilds the web site
   from `main`.
5. Bump the version in `Cargo.toml` and `wasm/Cargo.toml` (and
   `Cargo.lock`) to the next patch release, ready for the next change.
