import {
  BackSide, DepthTexture, DoubleSide, FrontSide, Matrix4, Mesh, MeshDepthMaterial,
  Scene, UnsignedIntType, Vector2, WebGLRenderTarget,
} from 'three';

function makeDepthTarget() {
  const depthTexture = new DepthTexture(1, 1, UnsignedIntType);
  return new WebGLRenderTarget(1, 1, { depthTexture, stencilBuffer: false });
}

export function createSkinOcclusion(renderer) {
  const scene = new Scene();
  const parts = new Set();
  const materials = new Map();
  const faceDepth = new MeshDepthMaterial({ colorWrite: false, side: FrontSide });
  const reverseDepth = new MeshDepthMaterial({ colorWrite: false, side: BackSide });
  reverseDepth.onBeforeCompile = shader => {
    shader.fragmentShader = shader.fragmentShader.replace('#include <logdepthbuf_fragment>',
      '#include <logdepthbuf_fragment>\n gl_FragDepth = 1.0 - gl_FragCoord.z;');
  };
  reverseDepth.customProgramCacheKey = () => 'atlas-reversed-skin-depth';
  const hitMaterial = new MeshDepthMaterial({ side: DoubleSide });
  const front = makeDepthTarget();
  const back = makeDepthTarget();
  const size = new Vector2();
  const inverseSize = new Vector2();
  const lastView = new Matrix4();
  const lastProjection = new Matrix4();
  let current = false;

  function register(part) {
    parts.add(part);
    const proxy = new Mesh(part.geometry, hitMaterial);
    proxy.matrixAutoUpdate = false;
    proxy.matrix.copy(part.matrixWorld);
    scene.add(proxy);
    proxy.updateMatrixWorld(true);
    current = false;
  }

  function mask(material) {
    if (Array.isArray(material)) return material.map(mask);
    if (!materials.has(material)) {
      const masked = material.clone();
      masked.onBeforeCompile = (shader, activeRenderer) => {
        material.onBeforeCompile(shader, activeRenderer);
        shader.uniforms.atlasSkinFront = { value: front.depthTexture };
        shader.uniforms.atlasSkinBack = { value: back.depthTexture };
        shader.uniforms.atlasDepthResolution = { value: inverseSize };
        shader.fragmentShader = `
          uniform sampler2D atlasSkinFront;
          uniform sampler2D atlasSkinBack;
          uniform vec2 atlasDepthResolution;
        ` + shader.fragmentShader.replace('#include <clipping_planes_fragment>', `
          #include <clipping_planes_fragment>
          vec2 skinPixel = gl_FragCoord.xy * atlasDepthResolution;
          float frontDepth = texture2D(atlasSkinFront, skinPixel).r;
          float reverseBackDepth = texture2D(atlasSkinBack, skinPixel).r;
          const float depthStep = 1.0 / 16777215.0;
          if (frontDepth >= 1.0 && reverseBackDepth >= 1.0) discard;
          if (frontDepth < 1.0 && gl_FragCoord.z <= frontDepth + depthStep) discard;
          if (reverseBackDepth < 1.0 && gl_FragCoord.z >= 1.0 - reverseBackDepth - depthStep) discard;
        `);
      };
      masked.customProgramCacheKey = () => `atlas-skin-envelope:${material.customProgramCacheKey()}`;
      materials.set(material, masked);
    }
    return materials.get(material);
  }

  function render(camera) {
    renderer.getDrawingBufferSize(size);
    camera.updateMatrixWorld();
    const resized = size.x !== front.width || size.y !== front.height;
    if (current && !resized && lastView.equals(camera.matrixWorldInverse)
        && lastProjection.equals(camera.projectionMatrix)) return;
    if (resized) {
      front.setSize(size.x, size.y);
      back.setSize(size.x, size.y);
    }
    inverseSize.set(1 / size.x, 1 / size.y);

    const originalTarget = renderer.getRenderTarget();
    const originalClipping = renderer.clippingPlanes;
    // Cross-sections remove the visible skin, but the original outer boundary still bounds the underlying anatomy.
    renderer.clippingPlanes = [];
    try {
      renderer.setRenderTarget(front);
      scene.overrideMaterial = faceDepth;
      renderer.render(scene, camera);
      renderer.setRenderTarget(back);
      scene.overrideMaterial = reverseDepth;
      renderer.render(scene, camera);
    } finally {
      renderer.setRenderTarget(originalTarget);
      renderer.clippingPlanes = originalClipping;
      scene.overrideMaterial = null;
    }
    lastView.copy(camera.matrixWorldInverse);
    lastProjection.copy(camera.projectionMatrix);
    current = true;
  }

  function filterHits(raycaster, hits) {
    if (!hits.length) return hits;
    const shell = raycaster.intersectObjects(scene.children, false);
    const normal = raycaster.ray.direction.clone();
    let first = Infinity;
    let last = -Infinity;
    for (const hit of shell) {
      normal.copy(hit.face.normal).transformDirection(hit.object.matrixWorld);
      if (normal.dot(raycaster.ray.direction) < 0) first = Math.min(first, hit.distance);
      else last = Math.max(last, hit.distance);
    }
    return hits.filter(hit => parts.has(hit.object) || (
      (Number.isFinite(first) || Number.isFinite(last))
      && (!Number.isFinite(first) || hit.distance > first)
      && (!Number.isFinite(last) || hit.distance < last)
    ));
  }

  function dispose() {
    front.dispose();
    back.dispose();
    faceDepth.dispose();
    reverseDepth.dispose();
    hitMaterial.dispose();
    for (const material of materials.values()) material.dispose();
  }

  return { register, isSkin: part => parts.has(part), mask, render, filterHits, dispose };
}
