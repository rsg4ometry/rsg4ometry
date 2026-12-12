#!/usr/bin/env python3
"""Build the web site into OUT.

    site/build.py OUT TAG

TAG is the release the site points to (its downloads and version badge).
Run from the repository root after `cargo build --release --bin rsg4ometry`,
with the test data submodule checked out: the detector model and the
command-line output on the page are made by the tool itself.
"""
import html
import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
SITE = ROOT / "site"
TOOL = ROOT / "target" / "release" / "rsg4ometry"
DETECTOR = ROOT / "testdata" / "data" / "gdml" / "Par02" / "Par02FullDetector.gdml"
STATIC = ["index.html", "style.css", "viewer.js", "favicon.svg"]


def run(*args):
    return subprocess.run(args, check=True, capture_output=True, text=True, cwd=ROOT).stdout


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, tag = pathlib.Path(sys.argv[1]), sys.argv[2]
    if not re.fullmatch(r"v\d+\.\d+\.\d+\S*", tag):
        sys.exit(f"not a version tag: {tag}")
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)

    for name in STATIC:
        shutil.copy(SITE / name, out / name)

    # the hero's 3D view
    run(str(TOOL), "-i", str(DETECTOR), "-o", str(out / "detector.glb"))

    # real output for the terminal example
    info = run(str(TOOL), "info", str(DETECTOR)).rstrip()

    commit = run("git", "rev-parse", "HEAD").strip()
    page = (out / "index.html").read_text()
    for k, v in {
        "TAG": tag,
        "INFO": html.escape(info),
        "COMMIT": commit,
        "COMMIT_SHORT": commit[:7],
    }.items():
        page = page.replace("{{" + k + "}}", v)
    if "{{" in page:
        sys.exit("unfilled placeholder: " + re.search(r"\{\{\w+\}\}", page)[0])
    (out / "index.html").write_text(page)
    # served as is: no Jekyll processing
    (out / ".nojekyll").touch()
    print(f"built {out} for {tag} from {commit[:7]}")


if __name__ == "__main__":
    main()
