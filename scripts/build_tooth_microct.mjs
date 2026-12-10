import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { mkdir, readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';
import { Box3, BufferGeometry, Float32BufferAttribute, Scene, Vector3 } from 'three';
import { GLTFExporter } from 'three/addons/exporters/GLTFExporter.js';
import { MeshoptDecoder } from 'three/addons/libs/meshopt_decoder.module.js';
import { GLTFLoader } from 'three/addons/loaders/GLTFLoader.js';

const [input, output] = process.argv.slice(2);
assert.ok(input && output, 'Usage: node scripts/build_tooth_microct.mjs odonto-source.glb output-directory');

const sourceKey = 'odonto-microct-tomo1b';
const attribution = 'Pereira, A., Tonelli, S., Antunes, M. A., Miranda, A., Silveira, F. F. (2020), ds-uct-002 tomo1b. Density segmentation and surface adaptation by OdontoIQ.';
const source = {
  name: 'Pereira 等 · OdontoIQ 单根牙微型 CT',
  sourceUrl: 'https://doi.org/10.5281/zenodo.3877625',
  sourceGlbUrl: 'https://odontoliq.com/models/tooth-scan.glb',
  sourceCreditUrl: 'https://odontoliq.com/models/tooth-scan-LICENSE.txt',
  license: 'CC BY 4.0',
  licenseUrl: 'https://creativecommons.org/licenses/by/4.0/',
  attribution,
  sample: 'ds-uct-002 v1.0.0, tomo1b, extracted single-rooted tooth before simulated treatment',
  scanVoxelSizeMm: 0.02,
  adaptedVoxelSizeMm: 0.04,
  notes: '牙位和侧别未记录。OdontoIQ 按密度分割并平滑、减面。牙骨质并入牙本质。髓室与根管保留在同一连续腔面。',
};
const tissueEntries = [
  ['enamel', 'DI-096', '牙釉质', 'Tooth enamel', ['釉质'], '牙冠外层的密度分割表面。'],
  ['dentin', 'DI-097', '牙本质', 'Dentin including cementum', ['牙骨质', '牙质'], '牙本质的密度分割表面，包含扫描无法分开的牙根牙骨质。'],
  ['pulp', 'DI-098', '牙髓腔与根管', 'Pulp space and root canal', ['牙髓腔', '牙髓', '髓室', '根管'], '髓室和根管的连续腔面，显示腔隙形状。'],
];
const assetName = 'a-odonto-tooth-microct-tomo1b.glb';
const digest = bytes => createHash('sha256').update(bytes).digest('hex');
const sourceBytes = await readFile(input);
const sourceSha256 = digest(sourceBytes);
assert.equal(sourceSha256, '5beb4b03f2e9c5cebdf44b46b3ec34fcb271c8adbf4652549821f847afa6d95b');

const loader = new GLTFLoader().setMeshoptDecoder(MeshoptDecoder);
const { scene } = await loader.parseAsync(new Uint8Array(sourceBytes).buffer, '');
scene.updateMatrixWorld(true);
assert.deepEqual(scene.children.map(node => node.name).sort(), tissueEntries.map(([name]) => name).sort());

// The source is upright in normalized display units. Restore the published 19.2 mm height.
const sourceBounds = new Box3().setFromObject(scene, true);
const center = sourceBounds.getCenter(new Vector3());
const scale = 0.0192 / sourceBounds.getSize(new Vector3()).y;
assert.ok(Number.isFinite(scale) && scale > 0);
const outputScene = new Scene();
outputScene.name = 'Micro-CT single-rooted tooth reference';
outputScene.userData = { ...source, frame: 'sample-centered, Y-up, metres', sourceSha256 };
const models = tissueEntries.map(([sourceNode, taskId, nameZh, nameEn, aliases, description]) => {
  const mesh = scene.getObjectByName(sourceNode);
  const inputPosition = mesh.geometry.getAttribute('position');
  const indices = mesh.geometry.getIndex();
  assert.ok(mesh.isMesh && indices && indices.count % 3 === 0);
  const positions = new Float32Array(inputPosition.count * 3);
  const point = new Vector3();
  for (let index = 0; index < inputPosition.count; index++) {
    point.fromBufferAttribute(inputPosition, index).applyMatrix4(mesh.matrixWorld).sub(center).multiplyScalar(scale);
    point.toArray(positions, index * 3);
  }
  const geometry = new BufferGeometry();
  geometry.setAttribute('position', new Float32BufferAttribute(positions, 3));
  geometry.setIndex(indices.clone());
  geometry.computeVertexNormals();
  geometry.computeBoundingBox();
  const node = mesh.clone(false);
  node.geometry = geometry;
  node.position.set(0, 0, 0);
  node.quaternion.identity();
  node.scale.setScalar(1);
  node.name = taskId;
  node.userData = { anatomyId: taskId, sourceNode, label: nameEn };
  outputScene.add(node);
  return {
    id: `B-${taskId}`,
    taskIds: [taskId],
    nodeId: taskId,
    asset: assetName,
    nameZh,
    nameEn,
    side: '未记录',
    system: '消化系统',
    region: '头颈',
    subgroup: '牙内部 · 微型 CT',
    colorLayer: 'review',
    aliases: [taskId, nameZh, ...aliases, '单根牙', '微型CT', '牙内部'],
    description: `${description}来源为一颗牙位未记录的离体单根牙，使用标本局部坐标。`,
    reviewLabel: '标本分割参考 · 牙位未记录',
    registration: 'native-review',
    representation: 'source-derived-reference',
    sourceKey,
    sourceId: sourceNode,
    vertexCount: inputPosition.count,
    triangleCount: indices.count / 3,
    bounds: { min: geometry.boundingBox.min.toArray(), max: geometry.boundingBox.max.toArray() },
  };
});

// The exporter uses the browser FileReader API to produce a binary GLB.
globalThis.FileReader ??= class {
  async readAsArrayBuffer(blob) {
    this.result = await blob.arrayBuffer();
    this.onloadend();
  }
};
const glb = Buffer.from(await new GLTFExporter().parseAsync(outputScene, { binary: true }));
const asset = {
  path: assetName,
  sha256: digest(glb),
  byteLength: glb.length,
  modelCount: models.length,
  batchId: sourceKey,
  sourceGlbSha256: sourceSha256,
  sourceKey,
  sourceUrl: source.sourceGlbUrl,
  sourceFrame: 'OdontoIQ centered Y-up display units',
  frame: 'sample-centered Y-up, metres',
  registrationStatus: 'native-review',
  license: source.license,
};
await mkdir(output, { recursive: true });
await Promise.all([
  writeFile(join(output, assetName), glb),
  writeFile(join(output, 'patch.json'), `${JSON.stringify({
    supplementarySources: { [sourceKey]: source },
    asset,
    models,
  }, null, 2)}\n`),
]);
console.log(`${assetName}: ${models.map(model => `${model.nodeId} ${model.triangleCount} triangles`).join(', ')}`);
