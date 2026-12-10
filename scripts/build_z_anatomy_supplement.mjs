/** Rebuild the two published Z-Anatomy GLBs from their reviewed FBX selections. */
import { createHash } from 'node:crypto';
import { mkdir, readFile, writeFile } from 'node:fs/promises';
import { basename, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { Matrix3, Matrix4, REVISION, Vector3 } from 'three';
import { FBXLoader } from 'three/addons/loaders/FBXLoader.js';

const input = process.argv[2];
if (!input || process.argv.length > 4) {
  throw new Error('Usage: node scripts/build_z_anatomy_supplement.mjs <MuscularSystem100.fbx> [output-directory]');
}
const project = fileURLToPath(new URL('../', import.meta.url));
const muscleDirectory = join(project, 'public', 'anatomy', 'muscles');
const output = process.argv[3] ? resolve(process.argv[3]) : muscleDirectory;
const sourceKey = 'z-anatomy';
const sha256 = bytes => createHash('sha256').update(bytes).digest('hex');
const readJson = async path => JSON.parse(await readFile(path, 'utf8'));
const [reference, manifest, fbx, skeleton] = await Promise.all([
  readJson(join(project, 'reference', 'anatomy', 'z-anatomy-registration.json')),
  readJson(join(muscleDirectory, 'manifest.json')),
  readFile(input),
  readFile(join(project, 'public', 'anatomy', 'skeleton', 'full-skeleton.glb')),
]);
if (reference.frame !== manifest.frame || sha256(skeleton) !== reference.inputs.skeleton.sha256) {
  throw new Error('The current skeleton does not match the recorded registration reference.');
}
if (sha256(fbx) !== reference.sourceSha256 || reference.loader !== `Three.js r${REVISION} FBXLoader`) {
  throw new Error('The input FBX or Three.js loader revision does not match the reviewed triangle order.');
}

const requestedNodes = new Set(reference.models.flatMap(row => row.sourceSelectors.map(part => part.sourceNode)));
const originalMeshes = new Map();
const fbxBuffer = fbx.buffer.slice(fbx.byteOffset, fbx.byteOffset + fbx.byteLength);
const scene = new FBXLoader().parse(fbxBuffer, '');
scene.updateMatrixWorld(true);
scene.traverse(object => {
  if (!object.isMesh || !requestedNodes.has(object.name)) return;
  if (originalMeshes.has(object.name)) throw new Error(`Ambiguous FBX node ${object.name}.`);
  originalMeshes.set(object.name, object);
});
if (originalMeshes.size !== requestedNodes.size) throw new Error('A reviewed FBX mesh is missing.');

function extract(source, registration) {
  const object = originalMeshes.get(source.sourceNode);
  const position = object.geometry.getAttribute('position');
  const normal = object.geometry.getAttribute('normal');
  const index = object.geometry.getIndex();
  const total = (index?.count ?? position?.count) / 3;
  if (!position || !normal || !Number.isInteger(total) || total !== source.wholeNodeTriangleCount
      || source.sourceSha256 !== reference.sourceSha256) {
    throw new Error(`Source geometry changed for ${source.sourceNode}.`);
  }
  const triangles = source.triangleIndices ?? Array.from({ length: total }, (_, i) => i);
  if (triangles.length !== source.triangleCount || new Set(triangles).size !== triangles.length
      || triangles.some(i => !Number.isInteger(i) || i < 0 || i >= total)) {
    throw new Error(`Invalid reviewed triangle selection for ${source.sourceNode}.`);
  }

  const transform = registration.clone().multiply(object.matrixWorld);
  const normalTransform = new Matrix3().getNormalMatrix(transform);
  // A reflected source instance needs reversed winding once its transform is baked.
  const order = transform.determinant() < 0 ? [0, 2, 1] : [0, 1, 2];
  const point = new Vector3();
  const positions = [];
  const normals = [];
  for (const face of triangles) {
    for (const corner of order) {
      const entry = 3 * face + corner;
      const vertex = index ? index.getX(entry) : entry;
      point.fromBufferAttribute(position, vertex).applyMatrix4(transform);
      positions.push(Math.fround(point.x), Math.fround(point.y), Math.fround(point.z));
      point.fromBufferAttribute(normal, vertex).applyNormalMatrix(normalTransform);
      normals.push(Math.fround(point.x), Math.fround(point.y), Math.fround(point.z));
    }
  }
  if (![...positions, ...normals].every(Number.isFinite)) throw new Error(`Non-finite geometry in ${source.sourceNode}.`);
  return { positions, normals };
}

function meshFromReference(row, model) {
  const cells = row.fit?.zWorldToBodyPartsGlbRows?.flat();
  if (cells?.length !== 16 || !cells.every(Number.isFinite) || cells.slice(12).join(',') !== '0,0,0,1') {
    throw new Error(`Invalid registration matrix for ${row.id}.`);
  }
  const registration = new Matrix4().set(...cells);
  if (registration.determinant() <= 0) throw new Error(`Registration reflects ${row.id}.`);
  const pieces = row.sourceSelectors.map(source => extract(source, registration));
  const positions = pieces.flatMap(piece => piece.positions);
  const normals = pieces.flatMap(piece => piece.normals);
  const bounds = { min: [Infinity, Infinity, Infinity], max: [-Infinity, -Infinity, -Infinity] };
  for (let i = 0; i < positions.length; i++) {
    const axis = i % 3;
    bounds.min[axis] = Math.min(bounds.min[axis], positions[i]);
    bounds.max[axis] = Math.max(bounds.max[axis], positions[i]);
  }
  if (!model || model.nodeId !== row.id || model.asset !== row.asset || model.vertexCount !== positions.length / 3
      || model.triangleCount !== positions.length / 9 || JSON.stringify(bounds) !== JSON.stringify(row.bounds)) {
    throw new Error(`Reconstructed geometry does not match the published metadata for ${row.id}.`);
  }
  return { id: row.id, positions, normals, bounds };
}

function makeGlb(entries, copyright) {
  const gltf = {
    asset: { version: '2.0', generator: 'A atlas Z-Anatomy FBX selector', copyright },
    scene: 0, scenes: [{ nodes: [] }], nodes: [], meshes: [], buffers: [], bufferViews: [], accessors: [],
    materials: [{ name: 'Muscle', pbrMetallicRoughness: { baseColorFactor: [.38, .10, .06, 1], metallicFactor: 0, roughnessFactor: .8 } }],
  };
  const chunks = [];
  let length = 0;
  function accessor(values, bounds) {
    const bytes = Buffer.alloc(values.length * 4);
    values.forEach((value, i) => bytes.writeFloatLE(value, i * 4));
    gltf.bufferViews.push({ buffer: 0, byteOffset: length, byteLength: bytes.length, target: 34962 });
    gltf.accessors.push({ bufferView: gltf.bufferViews.length - 1, componentType: 5126, count: values.length / 3, type: 'VEC3', ...bounds });
    chunks.push(bytes);
    length += bytes.length;
    return gltf.accessors.length - 1;
  }
  for (const { id, positions, normals, bounds } of entries) {
    const position = accessor(positions, bounds);
    const normal = accessor(normals);
    gltf.scenes[0].nodes.push(gltf.nodes.length);
    gltf.nodes.push({ name: id, mesh: gltf.meshes.length, extras: { anatomyId: id, itemId: id, layer: 'muscle', sourceKey } });
    gltf.meshes.push({ name: id, primitives: [{ attributes: { POSITION: position, NORMAL: normal }, material: 0, mode: 4 }] });
  }
  gltf.buffers.push({ byteLength: length });
  const json = Buffer.from(JSON.stringify(gltf), 'utf8');
  const padding = Buffer.alloc((4 - json.length % 4) % 4, ' ');
  const header = Buffer.alloc(20);
  header.write('glTF');
  header.writeUInt32LE(2, 4);
  header.writeUInt32LE(28 + json.length + padding.length + length, 8);
  header.writeUInt32LE(json.length + padding.length, 12);
  header.write('JSON', 16);
  const binary = Buffer.alloc(8);
  binary.writeUInt32LE(length, 0);
  binary.write('BIN', 4);
  return Buffer.concat([header, json, padding, binary, ...chunks]);
}

const provenance = manifest.supplementarySources[sourceKey];
if (provenance?.license !== reference.license || !provenance.attribution) {
  throw new Error('The publication manifest lacks matching Z-Anatomy attribution.');
}
const models = new Map(manifest.models.filter(model => model.sourceKey === sourceKey).map(model => [model.id, model]));
const assets = manifest.assets.filter(asset => asset.sourceKey === sourceKey);
const reviewedIds = new Set(reference.models.map(row => row.id));
const reviewedAssets = new Set(reference.models.map(row => row.asset));
if (reviewedIds.size !== reference.models.length || reviewedIds.size !== models.size
    || reviewedAssets.size !== assets.length) throw new Error('The reference and publication inventories differ.');

const outputs = assets.map(asset => {
  if (asset.path !== basename(asset.path)) throw new Error(`Unexpected asset path ${asset.path}.`);
  const entries = reference.models.filter(row => row.asset === asset.path).map(row => meshFromReference(row, models.get(row.id)));
  const bytes = makeGlb(entries, provenance.attribution.replaceAll(' · ', ' | '));
  if (entries.length !== asset.modelCount || bytes.length !== asset.byteLength || sha256(bytes) !== asset.sha256) {
    throw new Error(`Rebuilt ${asset.path} does not match its published SHA-256.`);
  }
  return { path: asset.path, bytes };
});
await mkdir(output, { recursive: true });
for (const { path, bytes } of outputs) {
  await writeFile(join(output, path), bytes);
  console.log(`Rebuilt ${path} (${bytes.length} bytes, SHA-256 verified).`);
}
