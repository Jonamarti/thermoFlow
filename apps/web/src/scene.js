// Isolated Three.js adapter. No physical computation.
import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";

const THICKNESS = 0.14;
const FLOOR_THICKNESS = 0.16;

function box(parent, material, width, height, depth, x, y, z) {
  if (width <= 0 || height <= 0 || depth <= 0) return;
  const mesh = new THREE.Mesh(new THREE.BoxGeometry(width, height, depth), material);
  mesh.position.set(x, y, z);
  parent.add(mesh);
  return mesh;
}

function wall(length, height, opening, materials) {
  const group = new THREE.Group();
  const part = (w, h, x, y) => box(group, materials.wall, w, h, THICKNESS, x, y, 0);
  if (!opening) {
    part(length, height, 0, height / 2);
    return group;
  }
  const { widthM: w, heightM: h, sillM: s, offsetM: x } = opening;
  const left = x - w / 2,
    right = x + w / 2;
  part(left + length / 2, height, (left - length / 2) / 2, height / 2);
  part(length / 2 - right, height, (right + length / 2) / 2, height / 2);
  part(w, s, x, s / 2);
  part(w, height - s - h, x, (s + h + height) / 2);
  const border = 0.065;
  const y = s + h / 2;
  for (const sign of [-1, 1]) {
    box(group, materials.frame, border, h, THICKNESS + 0.035, x + (sign * (w - border)) / 2, y, 0);
    box(group, materials.frame, w, border, THICKNESS + 0.035, x, y + (sign * (h - border)) / 2, 0);
  }
  if (opening.kind === "window") {
    box(group, materials.glass, w - 2 * border, h - 2 * border, 0.025, x, y, 0);
    box(group, materials.frame, border, h - 2 * border, THICKNESS, x, y, 0);
    box(group, materials.sill, w + 0.1, 0.035, THICKNESS + 0.14, x, s - 0.015, 0.04);
  } else {
    box(group, materials.door, w - 2 * border, h - 2 * border, 0.08, x, y, 0);
    box(group, materials.metal, 0.12, 0.025, 0.055, x + w / 2 - 0.16, 1.02, 0.065);
  }
  return group;
}

/** @param {HTMLElement} host @param {import("../../../packages/domain/src/index.js").SealedRoom} room */
export function createRoomView(host, room) {
  const { widthM: w, depthM: d, heightM: h } = room.dimensions;
  const scene = new THREE.Scene();
  scene.background = new THREE.Color(0xf1f6f8);
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  host.append(renderer.domElement);
  const camera = new THREE.OrthographicCamera(-4, 4, 4, -4, 0.1, 100);
  const controls = new OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true;
  controls.enablePan = false;
  controls.minPolarAngle = 0.15;
  controls.maxPolarAngle = Math.PI / 2 - 0.04;
  controls.minZoom = 0.65;
  controls.maxZoom = 2.6;
  function reset() {
    camera.position.set(6, 6, 6);
    camera.zoom = 1;
    controls.target.set(0, h * 0.42, 0);
    camera.updateProjectionMatrix();
    controls.update();
  }
  reset();
  scene.add(new THREE.HemisphereLight(0xffffff, 0xa2b4c3, 2.3));
  const light = new THREE.DirectionalLight(0xffffff, 2.1);
  light.position.set(3, 7, 5);
  scene.add(light);
  const material = (color) => new THREE.MeshStandardMaterial({ color, roughness: 0.85 });
  const materials = {
    wall: material(0xa6cde3),
    frame: material(0x754b36),
    door: material(0x986546),
    sill: material(0xe4e9e9),
    metal: new THREE.MeshStandardMaterial({ color: 0xb8c3cb, metalness: 0.65, roughness: 0.4 }),
    glass: new THREE.MeshStandardMaterial({
      color: 0x9ed4e8,
      transparent: true,
      opacity: 0.48,
      roughness: 0.14,
      depthWrite: false,
    }),
  };
  box(
    scene,
    material(0x805337),
    w + THICKNESS * 2,
    FLOOR_THICKNESS,
    d + THICKNESS * 2,
    0,
    -FLOOR_THICKNESS / 2,
    0,
  );
  const wood = [0xa76b41, 0xb77a4b, 0xbb8153, 0x9e663e, 0xc08959].map(material);
  const rows = 12;
  for (let i = 0; i < rows; i++) {
    const rowDepth = d / rows;
    const splits = i % 2 ? [-w / 2, -w / 6, w / 6, w / 2] : [-w / 2, -w / 3, 0, w / 3, w / 2];
    for (let j = 0; j < splits.length - 1; j++) {
      const a = splits[j],
        b = splits[j + 1];
      box(
        scene,
        wood[(i + j * 2) % wood.length],
        b - a - 0.009,
        0.026,
        rowDepth - 0.009,
        (a + b) / 2,
        0.013,
        -d / 2 + (i + 0.5) * rowDepth,
      );
    }
  }
  const walls = [];
  function addWall(side, length, x, z, rotation, outwardX, outwardZ) {
    const group = wall(
      length,
      h,
      room.openings.find((item) => item.wall === side),
      materials,
    );
    group.position.set(x, 0, z);
    group.rotation.y = rotation;
    scene.add(group);
    walls.push({ group, outwardX, outwardZ });
  }
  addWall("north", w, 0, -d / 2 - THICKNESS / 2, 0, 0, -1);
  addWall("west", d, -w / 2 - THICKNESS / 2, 0, Math.PI / 2, -1, 0);
  addWall("south", w, 0, d / 2 + THICKNESS / 2, Math.PI, 0, 1);
  addWall("east", d, w / 2 + THICKNESS / 2, 0, -Math.PI / 2, 1, 0);
  const ground = new THREE.GridHelper(16, 32, 0xc3d1db, 0xdce5eb);
  ground.position.y = -FLOOR_THICKNESS - 0.01;
  scene.add(ground);
  function resize() {
    const width = Math.max(1, host.clientWidth),
      height = Math.max(1, host.clientHeight);
    const aspect = width / height,
      half = Math.max(2.85, 3.8 / aspect);
    camera.left = -half * aspect;
    camera.right = half * aspect;
    camera.top = half;
    camera.bottom = -half;
    camera.updateProjectionMatrix();
    renderer.setSize(width, height, false);
  }
  const observer = new ResizeObserver(resize);
  observer.observe(host);
  resize();
  function draw() {
    controls.update();
    for (const item of walls) {
      item.group.visible =
        camera.position.x * item.outwardX + camera.position.z * item.outwardZ <= 0.03;
    }
    renderer.render(scene, camera);
  }
  draw();
  renderer.setAnimationLoop(draw);
  host.dataset.status = "ready";
  renderer.domElement.addEventListener("webglcontextlost", (event) => {
    event.preventDefault();
    renderer.setAnimationLoop(null);
    host.dataset.status = "error";
    host.dispatchEvent(new Event("scene-lost"));
  });
  return {
    reset,
    dispose() {
      observer.disconnect();
      renderer.setAnimationLoop(null);
      controls.dispose();
      const geometries = new Set(),
        allMaterials = new Set();
      scene.traverse((object) => {
        if (object.geometry) geometries.add(object.geometry);
        if (object.material) for (const m of [object.material].flat()) allMaterials.add(m);
      });
      for (const geometry of geometries) geometry.dispose();
      for (const m of allMaterials) m.dispose();
      renderer.dispose();
      renderer.domElement.remove();
    },
  };
}
