// The hero's live view: the Par02 example detector, exported by rsg4ometry
// to glTF when the site is built, drawn with three.js and cut away to show
// the layers inside.
import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { GLTFLoader } from "three/addons/loaders/GLTFLoader.js";

const stage = document.getElementById("stage");
const canvas = document.getElementById("viewer");
const legend = document.getElementById("legend");
const cutToggle = document.getElementById("cut");

// detector subsystems, told apart by their volume names
const SYSTEMS = [
  { key: "Tracker", label: "Tracker", color: 0xf6c945 },
  { key: "ECal", label: "EM calorimeter", color: 0x4cc9f0 },
  { key: "HCal", label: "Hadron calorimeter", color: 0xff8a3d },
  { key: "Muon", label: "Muon system", color: 0xb388ff },
];
const OTHER = { key: "", label: "Other", color: 0x8b98a8 };

const reduceMotion = matchMedia("(prefers-reduced-motion: reduce)").matches;

let renderer;
try {
  renderer = new THREE.WebGLRenderer({ canvas, antialias: true, alpha: true });
} catch {
  stage.classList.add("no-webgl");
  throw new Error("WebGL is not available");
}
renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
renderer.localClippingEnabled = true;

const scene = new THREE.Scene();
scene.add(new THREE.HemisphereLight(0xdde8ff, 0x1a1f28, 1.1));
const key = new THREE.DirectionalLight(0xffffff, 1.6);
key.position.set(2, 3, 2);
scene.add(key);
const rim = new THREE.DirectionalLight(0x88aaff, 0.6);
rim.position.set(-3, -1, -2);
scene.add(rim);

const camera = new THREE.PerspectiveCamera(35, 1, 1, 1e7);
const controls = new OrbitControls(camera, canvas);
controls.enableDamping = true;
controls.autoRotate = !reduceMotion;
controls.autoRotateSpeed = 0.6;
controls.enablePan = false;
// a page scroll should not zoom the detector
controls.enableZoom = false;
canvas.addEventListener("dblclick", () => { controls.enableZoom = !controls.enableZoom; });
controls.addEventListener("start", () => { controls.autoRotate = false; });

// the cutaway: a quarter removed, so the nested layers show
const cutPlanes = [
  new THREE.Plane(new THREE.Vector3(0, 0, -1), 0),
  new THREE.Plane(new THREE.Vector3(0, -1, 0), 0),
];

const groups = new Map();
let radius = 0;
let moved = false;
controls.addEventListener("start", () => { moved = true; });

// fit the detector to the view, wide or tall, until someone turns it
function frame() {
  if (!radius || moved) return;
  const v = THREE.MathUtils.degToRad(camera.fov) / 2;
  const h = Math.atan(Math.tan(v) * camera.aspect);
  camera.position.setLength(0.8 * radius / Math.sin(Math.min(v, h)));
  camera.updateProjectionMatrix();
}

new GLTFLoader().load("detector.glb", (gltf) => {
  const root = new THREE.Group();
  // GDML's z (the beam) runs left to right, y stays up
  gltf.scene.rotation.y = Math.PI / 2;
  root.add(gltf.scene);

  gltf.scene.traverse((o) => {
    if (!o.isMesh) return;
    const name = o.name || o.parent?.name || "";
    const sys = SYSTEMS.find((s) => name.includes(s.key)) || OTHER;
    o.material = new THREE.MeshStandardMaterial({
      color: sys.color,
      metalness: 0.15,
      roughness: 0.55,
      side: THREE.DoubleSide,
      clippingPlanes: cutPlanes,
      clipIntersection: true,
      polygonOffset: true,
      polygonOffsetFactor: 1,
    });
    // edges give the layers a drafted look
    const edges = new THREE.LineSegments(
      new THREE.EdgesGeometry(o.geometry, 25),
      new THREE.LineBasicMaterial({
        color: 0x0b0f14, transparent: true, opacity: 0.35,
        clippingPlanes: cutPlanes, clipIntersection: true,
      }),
    );
    o.add(edges);
    if (!groups.has(sys)) groups.set(sys, []);
    groups.get(sys).push(o);
  });

  // centre on the detector and frame it
  const box = new THREE.Box3().setFromObject(root);
  const centre = box.getCenter(new THREE.Vector3());
  root.position.sub(centre);
  // nudged up, clear of the legend along the bottom
  root.position.y += box.getSize(new THREE.Vector3()).length() * 0.05;
  scene.add(root);
  const size = box.getSize(new THREE.Vector3()).length();
  radius = size / 2;
  camera.near = size / 100;
  camera.far = size * 20;
  camera.position.set(0.62, 0.36, 0.7);
  controls.minDistance = size * 0.3;
  controls.maxDistance = size * 3;
  frame();

  buildLegend();
  stage.classList.add("ready");
}, undefined, () => stage.classList.add("no-webgl"));

function buildLegend() {
  for (const sys of [...SYSTEMS, OTHER]) {
    const meshes = groups.get(sys);
    if (!meshes) continue;
    const b = document.createElement("button");
    b.type = "button";
    b.className = "chip";
    b.setAttribute("aria-pressed", "true");
    b.style.setProperty("--c", "#" + sys.color.toString(16).padStart(6, "0"));
    b.textContent = sys.label;
    b.addEventListener("click", () => {
      const on = b.getAttribute("aria-pressed") !== "true";
      b.setAttribute("aria-pressed", String(on));
      meshes.forEach((m) => { m.visible = on; });
    });
    b.addEventListener("pointerenter", () => highlight(sys));
    b.addEventListener("pointerleave", () => highlight(null));
    legend.appendChild(b);
  }
}

function highlight(only) {
  for (const [sys, meshes] of groups) {
    for (const m of meshes) {
      m.material.emissive.setHex(only === sys ? 0x222222 : 0x000000);
      m.material.opacity = only && only !== sys ? 0.25 : 1;
      m.material.transparent = !!only && only !== sys;
    }
  }
}

cutToggle.addEventListener("change", () => {
  for (const meshes of groups.values()) {
    for (const m of meshes) {
      const planes = cutToggle.checked ? cutPlanes : [];
      m.material.clippingPlanes = planes;
      m.children[0].material.clippingPlanes = planes;
    }
  }
});

// the canvas's own size, not the stage's: on narrow screens the caption
// sits under the canvas, inside the stage, and the stage's aspect would
// squash the view. setSize(..., false) leaves the CSS size alone, so
// watching the canvas cannot loop.
function resize() {
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  if (!width || !height) return;
  renderer.setSize(width, height, false);
  camera.aspect = width / height;
  camera.updateProjectionMatrix();
  frame();
}
new ResizeObserver(resize).observe(canvas);
resize();

// draw only while the view is on screen
let visible = true;
new IntersectionObserver(([e]) => { visible = e.isIntersecting; }).observe(stage);
renderer.setAnimationLoop(() => {
  if (!visible) return;
  controls.update();
  renderer.render(scene, camera);
});
