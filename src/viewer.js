import * as THREE from 'three';
import { GLTFLoader } from 'three/addons/loaders/GLTFLoader.js';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { createSkinOcclusion } from './skin-occlusion.js';

const views = {
  front: new THREE.Vector3(0.04, 0.01, 1).normalize(),
  side: new THREE.Vector3(-1, 0.01, 0.02).normalize(),
  back: new THREE.Vector3(0, 0.01, -1).normalize(),
  // Nearly axial from the feet. The slight anterior tilt keeps the Y-up orbit
  // camera stable, with anterior at the top and the subject's right on the left.
  axial: new THREE.Vector3(0, -1, 0.015).normalize(),
};
const contextOpacity = 0.22;
const selectedColor = new THREE.Color(0xdf8c16);
const hoveredColor = new THREE.Color(0xd99870);
const cutawayAxes = { sagittal: 'x', axial: 'y', coronal: 'z' };

function fitDistance(bounds, target, direction, camera, padding) {
  const right = new THREE.Vector3().crossVectors(camera.up, direction).normalize();
  const up = new THREE.Vector3().crossVectors(direction, right);
  const vertical = Math.tan(THREE.MathUtils.degToRad(camera.fov / 2));
  const horizontal = vertical * camera.aspect;
  const offset = new THREE.Vector3();
  let distance = 0;

  for (const x of [bounds.min.x, bounds.max.x]) {
    for (const y of [bounds.min.y, bounds.max.y]) {
      for (const z of [bounds.min.z, bounds.max.z]) {
        offset.set(x, y, z).sub(target);
        const extent = Math.max(
          Math.abs(offset.dot(right)) / horizontal,
          Math.abs(offset.dot(up)) / vertical,
        );
        distance = Math.max(distance, offset.dot(direction) + extent * padding);
      }
    }
  }

  return distance;
}

export function createViewer(container, {
  modelUrl = `${import.meta.env.BASE_URL}anatomy/skeleton/full-skeleton.glb`,
  modelUrls = [modelUrl],
  initialColors,
  onHover,
  onSelect,
  onReady,
  onError,
  onFrame,
} = {}) {
  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(36, 1, 0.001, 100);
  camera.position.set(0, 0, 2);
  const axialLight = new THREE.DirectionalLight(0xfff9f0, 0);
  axialLight.position.set(0, -3, 0.1);
  scene.add(axialLight);

  const meshes = new Map();
  const bounds = new Map();
  const meshIds = new WeakMap();
  const appearances = new WeakMap();
  const raycaster = new THREE.Raycaster();
  const pointer = new THREE.Vector2();
  const reducedMotion = window.matchMedia('(prefers-reduced-motion: reduce)');
  const baseMaterial = new THREE.MeshStandardMaterial({ color: 0xe4d3b5, roughness: 0.79 });
  const muscleMaterial = new THREE.MeshStandardMaterial({ color: 0x9e4f41, roughness: 0.76 });
  const ownedMaterials = new Set([baseMaterial, muscleMaterial]);
  const materialVariants = new WeakMap();
  const loader = new GLTFLoader();

  let renderer;
  let skinOcclusion;
  let skinReady = false;
  let skinOverlay = false;
  let opaqueSkinSurface = false;
  let controls;
  let resizeObserver;
  let disposed = false;
  let visibleMeshes = [];
  let isolation = null;
  let selectedId = null;
  let hoverId = null;
  let pointerId = null;
  let directionName = 'front';
  let focusedIds = null;
  let cutPlane = null;
  let frameRequest = 0;
  let transition;
  let width = 0;
  let height = 0;

  function requestDraw() {
    if (!disposed && renderer && !frameRequest) frameRequest = window.requestAnimationFrame(draw);
  }

  function draw(now) {
    frameRequest = 0;

    if (transition) {
      const { startTime, fromTarget, toTarget, fromOrbit, toOrbit, thetaDelta } = transition;
      const progress = Math.min((now - startTime) / 500, 1);
      const t = progress * progress * (3 - 2 * progress);
      const orbit = new THREE.Spherical(
        THREE.MathUtils.lerp(fromOrbit.radius, toOrbit.radius, t),
        THREE.MathUtils.lerp(fromOrbit.phi, toOrbit.phi, t),
        fromOrbit.theta + thetaDelta * t,
      );
      controls.target.lerpVectors(fromTarget, toTarget, t);
      camera.position.setFromSpherical(orbit).add(controls.target);

      if (progress === 1) transition = undefined;
      else requestDraw();
    }

    controls.update();
    if (opaqueSkinSurface) {
      const concealed = visibleMeshes.filter(part => !skinOcclusion.isSkin(part));
      for (const part of concealed) part.visible = false;
      try {
        renderer.render(scene, camera);
      } finally {
        for (const part of concealed) part.visible = true;
      }
    } else {
      if (skinOverlay) skinOcclusion.render(camera);
      renderer.render(scene, camera);
    }
    onFrame?.();
  }

  function measure() {
    const { clientWidth, clientHeight } = container;
    if (!clientWidth || !clientHeight || (clientWidth === width && clientHeight === height)) return;

    width = clientWidth;
    height = clientHeight;
    camera.aspect = width / height;
    camera.updateProjectionMatrix();
    renderer.setSize(width, height, false);
    if (bounds.size) focus(focusedIds, { animate: false });
    requestDraw();
  }

  function moveCamera(target, offset, animate) {
    if (!controls) return;

    transition = undefined;
    if (!animate || reducedMotion.matches) {
      controls.target.copy(target);
      camera.position.copy(target).add(offset);
      controls.update();
    } else {
      const fromOrbit = new THREE.Spherical().setFromVector3(camera.position.clone().sub(controls.target));
      const toOrbit = new THREE.Spherical().setFromVector3(offset);
      const thetaDelta = THREE.MathUtils.euclideanModulo(toOrbit.theta - fromOrbit.theta + Math.PI, 2 * Math.PI) - Math.PI;
      transition = {
        startTime: performance.now(),
        fromTarget: controls.target.clone(),
        toTarget: target.clone(),
        fromOrbit,
        toOrbit,
        thetaDelta,
      };
    }

    requestDraw();
  }

  function focus(ids = null, { animate = true, padding = 1.23 } = {}) {
    focusedIds = typeof ids === 'string' ? [ids] : (ids ? Array.from(ids) : null);
    const targets = focusedIds?.length ? focusedIds : (isolation ?? bounds.keys());
    const combined = new THREE.Box3();
    for (const id of targets) {
      const entry = bounds.get(id);
      if (entry) combined.union(entry);
    }
    if (combined.isEmpty()) return;

    const center = combined.getCenter(new THREE.Vector3());
    const direction = views[directionName];
    const distance = fitDistance(combined, center, direction, camera, padding);
    moveCamera(center, direction.clone().multiplyScalar(Math.max(controls.minDistance, distance)), animate);
  }

  function setCutaway({ enabled, plane, depth, flipped, coordinate }, ids) {
    if (!renderer || disposed) return;
    const axis = cutawayAxes[plane];
    const fraction = THREE.MathUtils.clamp(depth / 100, 0, 1);
    const box = new THREE.Box3();
    const explicitCoordinate = enabled && axis && Number.isFinite(coordinate);
    if (!explicitCoordinate && enabled && axis && (flipped ? fraction > 0 : fraction < 1)) {
      for (const id of ids) {
        const entry = bounds.get(id);
        if (entry) box.union(entry);
      }
    }
    if (!explicitCoordinate && box.isEmpty()) {
      cutPlane = null;
      renderer.clippingPlanes = [];
    } else {
      const position = explicitCoordinate ? coordinate : THREE.MathUtils.lerp(box.min[axis], box.max[axis], fraction);
      const normal = new THREE.Vector3();
      normal[axis] = flipped ? 1 : -1;
      cutPlane = new THREE.Plane(normal, -normal[axis] * position);
      renderer.clippingPlanes = [cutPlane];
    }
    const exterior = skinOverlay && !cutPlane && (!meshes.has(selectedId) || (isolation && !isolation.has(selectedId)));
    if (Boolean(exterior) !== opaqueSkinSurface) updateAppearance();
    clearPointer();
    requestDraw();
  }

  function materialVariant(material, style) {
    if (Array.isArray(material)) return material.map(part => materialVariant(part, style));
    if (!materialVariants.has(material)) materialVariants.set(material, new Map());
    const variants = materialVariants.get(material);
    if (variants.has(style)) return variants.get(style);

    const variant = material.clone();
    if (typeof style === 'number') {
      variant.color?.setHex(style);
      variant.vertexColors = false;
    } else if (style === 'selected') {
      variant.transparent = true;
      variant.color?.lerp(selectedColor, 0.92);
      if (variant.emissive) {
        variant.emissive.copy(selectedColor);
        variant.emissiveIntensity = 0.18;
      }
    } else if (style === 'faded') {
      variant.transparent = true;
      variant.opacity *= contextOpacity;
      variant.alphaTest *= contextOpacity;
      variant.depthWrite = false;
    } else {
      variant.color?.lerp(hoveredColor, 0.4);
    }
    variants.set(style, variant);
    ownedMaterials.add(variant);
    return variant;
  }

  function updateAppearance() {
    const lockedId = meshes.has(selectedId) && (!isolation || isolation.has(selectedId)) ? selectedId : null;
    skinOverlay = skinReady && visibleMeshes.some(skinOcclusion.isSkin)
      && visibleMeshes.some(part => !skinOcclusion.isSkin(part));
    opaqueSkinSurface = skinOverlay && !lockedId && !cutPlane;
    for (const [id, parts] of meshes) {
      for (const part of parts) {
        const { material, renderOrder } = appearances.get(part);
        let displayMaterial;
        const isSkin = skinOcclusion.isSkin(part);
        if (lockedId) {
          // Draw the selected mesh after the transparent context so nearby surfaces don't tint it.
          const selected = id === lockedId;
          displayMaterial = materialVariant(material, selected ? 'selected' : 'faded');
          part.renderOrder = selected ? 2 : isSkin ? 1 : 0;
        } else {
          displayMaterial = id === hoverId ? materialVariant(material, 'hovered') : material;
          part.renderOrder = renderOrder;
        }
        part.material = skinOverlay && !opaqueSkinSurface && part.visible && !isSkin
          ? skinOcclusion.mask(displayMaterial) : displayMaterial;
      }
    }
  }

  function setSkinReady(ready) {
    if (!skinOcclusion || ready === skinReady) return;
    skinReady = ready;
    updateAppearance();
    requestDraw();
  }

  function setHighlight(selection = null, hover = null) {
    if (selectedId === selection && hoverId === hover) return;
    selectedId = selection;
    hoverId = hover;
    updateAppearance();
    requestDraw();
  }

  function clearPointer() {
    if (pointerId === null) return;
    pointerId = null;
    onHover?.(null);
  }

  function setIsolated(ids = null) {
    isolation = ids == null ? null : new Set(typeof ids === 'string' ? [ids] : ids);
    visibleMeshes = [];
    for (const [id, parts] of meshes) {
      const visible = isolation === null || isolation.has(id);
      for (const part of parts) {
        part.visible = visible;
        if (visible) visibleMeshes.push(part);
      }
    }
    if (isolation && pointerId && !isolation.has(pointerId)) clearPointer();
    updateAppearance();
    requestDraw();
  }

  function setView(direction) {
    if (!Object.hasOwn(views, direction)) return;
    directionName = direction;
    axialLight.intensity = direction === 'axial' ? 2.8 : 0;
    focus(focusedIds);
  }

  function reset() {
    setIsolated();
    directionName = 'front';
    axialLight.intensity = 0;
    focus();
  }

  function zoom(factor) {
    if (!controls || !Number.isFinite(factor) || factor <= 0) return;
    const target = transition?.toTarget ?? controls.target;
    const offset = transition
      ? new THREE.Vector3().setFromSpherical(transition.toOrbit)
      : camera.position.clone().sub(target);
    const distance = THREE.MathUtils.clamp(offset.length() / factor, controls.minDistance, controls.maxDistance);
    moveCamera(target, offset.setLength(distance), true);
  }

  function project(id) {
    const entry = bounds.get(id);
    if (!entry || (isolation && !isolation.has(id)) || !width || !height) return null;

    camera.updateMatrixWorld();
    const center = entry.getCenter(new THREE.Vector3());
    const location = center.project(camera);
    if (Math.abs(location.x) > 1 || Math.abs(location.y) > 1 || Math.abs(location.z) > 1) return null;
    return { x: (location.x + 1) * width / 2, y: (1 - location.y) * height / 2 };
  }

  function dispose() {
    disposed = true;
    window.cancelAnimationFrame(frameRequest);
    resizeObserver?.disconnect();
    controls?.dispose();
    scene.traverse(part => part.geometry?.dispose());
    for (const material of ownedMaterials) material.dispose();
    skinOcclusion?.dispose();
    renderer?.dispose();
    renderer?.domElement.remove();
  }

  function registerModels(models, expectedModels, defaultMaterial, colorsByItemId) {
    const incoming = new Map();
    for (const { scene: model } of models) {
      model.updateMatrixWorld(true);
      const local = new Map();
      model.traverse(part => {
        if (!part.isMesh) return;
        const node = part.userData.anatomyId ?? part.name;
        if (!node) return;
        const id = expectedModels?.get(node) ?? node;
        if (incoming.has(id) || meshes.has(id)) throw new Error(`Duplicate anatomy ID across assets: ${id}`);
        if (!local.has(id)) local.set(id, []);
        local.get(id).push(part);
      });
      for (const [id, parts] of local) incoming.set(id, parts);
    }
    if (!incoming.size) throw new Error('The anatomy model contains no named meshes.');
    if (expectedModels && (incoming.size !== expectedModels.size
      || [...expectedModels.values()].some(id => !incoming.has(id)))) {
      throw new Error('The anatomy asset and catalog IDs do not match.');
    }

    for (const { scene: model } of models) scene.add(model);
    for (const [id, parts] of incoming) {
      const box = new THREE.Box3();
      const color = colorsByItemId?.get(id);
      for (const part of parts) {
        meshIds.set(part, id);
        if (part.userData.layer === 'skin') skinOcclusion.register(part);
        for (const material of [].concat(part.material)) ownedMaterials.add(material);
        const material = id.startsWith('MU-') ? muscleMaterial
          : id.startsWith('BO-') ? baseMaterial : defaultMaterial ?? part.material;
        appearances.set(part, {
          material: color === undefined ? material : materialVariant(material, color),
          renderOrder: part.renderOrder,
        });
        box.expandByObject(part);
      }
      meshes.set(id, parts);
      bounds.set(id, box);
    }
    setIsolated(isolation);
    return [...incoming.keys()];
  }

  async function addModel(url, expectedModels, colorsByItemId) {
    if (!renderer || disposed) return [];
    const model = await loader.loadAsync(url);
    return disposed ? [] : registerModels([model], expectedModels, undefined, colorsByItemId);
  }

  const viewer = {
    focus,
    setHighlight,
    setIsolated,
    setCutaway,
    setSkinReady,
    reset,
    zoom,
    setView,
    project,
    dispose,
    addModel,
    getState: () => ({
      selectedId,
      hoverId,
      focusedIds: focusedIds?.slice() ?? null,
      isolatedIds: isolation ? [...isolation] : null,
      view: directionName,
      position: camera.position.toArray(),
      target: controls?.target.toArray() ?? null,
    }),
  };

  try {
    renderer = new THREE.WebGLRenderer({ alpha: true, antialias: true });
  } catch (error) {
    queueMicrotask(() => onError?.(error));
    return viewer;
  }

  renderer.setClearColor(0, 0);
  skinOcclusion = createSkinOcclusion(renderer);
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  const canvas = renderer.domElement;
  canvas.className = 'anatomy-canvas';
  Object.assign(canvas.style, { display: 'block', width: '100%', height: '100%' });
  container.append(canvas);

  const keyLight = new THREE.DirectionalLight(0xfff0df, 2.45);
  keyLight.position.set(-2.5, 4, 5);
  const fillLight = new THREE.DirectionalLight(0xf1f5ff, 0.72);
  fillLight.position.set(3, 0.7, 2);
  const rimLight = new THREE.DirectionalLight(0xffebd5, 1.3);
  rimLight.position.set(2, 3, -4);
  scene.add(new THREE.HemisphereLight(0xfff9ef, 0x897365, 1.4), keyLight, fillLight, rimLight);

  controls = new OrbitControls(camera, canvas);
  controls.enableDamping = !reducedMotion.matches;
  controls.dampingFactor = 0.1;
  controls.addEventListener('change', requestDraw);

  function pick(event) {
    const rect = canvas.getBoundingClientRect();
    const x = event.clientX - rect.left;
    const y = event.clientY - rect.top;
    if (!rect.width || !rect.height || x < 0 || x > rect.width || y < 0 || y > rect.height) {
      return { id: null, x, y };
    }

    pointer.set(x / rect.width * 2 - 1, -(y / rect.height * 2 - 1));
    camera.updateMatrixWorld();
    raycaster.setFromCamera(pointer, camera);
    const pickable = opaqueSkinSurface ? visibleMeshes.filter(skinOcclusion.isSkin) : visibleMeshes;
    const intersections = raycaster.intersectObjects(pickable, false);
    const hits = cutPlane ? intersections.filter(hit => cutPlane.distanceToPoint(hit.point) >= 0) : intersections;
    const selectable = skinOverlay && !opaqueSkinSurface ? skinOcclusion.filterHits(raycaster, hits) : hits;
    const hit = (selectedId && selectable.find(result => meshIds.get(result.object) === selectedId)) || selectable[0];
    return { id: hit ? meshIds.get(hit.object) : null, x, y };
  }

  let press;
  canvas.addEventListener('pointerdown', (event) => {
    transition = undefined;
    clearPointer();
    if (press) press.dragged = true;
    else if (event.isPrimary && event.button === 0) {
      press = { id: event.pointerId, x: event.clientX, y: event.clientY, dragged: false };
    }
  });

  canvas.addEventListener('pointermove', (event) => {
    if (press) {
      if (Math.hypot(event.clientX - press.x, event.clientY - press.y) > 5) press.dragged = true;
      return;
    }
    if (event.pointerType === 'touch' || event.buttons) return;

    const { id, x, y } = pick(event);
    if (id || pointerId !== null) onHover?.(id, { x, y });
    pointerId = id;
  });

  canvas.addEventListener('pointerup', (event) => {
    if (press?.id !== event.pointerId) return;
    const click = !press.dragged && Math.hypot(event.clientX - press.x, event.clientY - press.y) <= 5;
    press = undefined;
    if (click) onSelect?.(pick(event).id);
  });

  canvas.addEventListener('pointerleave', clearPointer);
  canvas.addEventListener('pointercancel', () => {
    press = undefined;
    clearPointer();
  });
  canvas.addEventListener('lostpointercapture', () => { press = undefined; });
  canvas.addEventListener('wheel', () => {
    transition = undefined;
    clearPointer();
  }, { passive: true });

  resizeObserver = new ResizeObserver(measure);
  resizeObserver.observe(container);
  measure();

  Promise.all(modelUrls.map(url => loader.loadAsync(url))).then((models) => {
    if (disposed) return;
    const modelBounds = new THREE.Box3();
    for (const { scene: model } of models) modelBounds.expandByObject(model);
    const size = modelBounds.getSize(new THREE.Vector3()).length();
    if (!size) throw new Error('The anatomy model contains no surface geometry.');
    const ids = registerModels(models, null, baseMaterial, initialColors);

    camera.near = size / 2500;
    camera.far = size * 30;
    camera.updateProjectionMatrix();
    controls.minDistance = size / 160;
    controls.maxDistance = size * 10;
    focus(focusedIds, { animate: false });
    onReady?.(ids);
  }).catch((error) => {
    if (!disposed) onError?.(error);
  });

  return viewer;
}
