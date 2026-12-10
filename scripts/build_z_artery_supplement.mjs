/** Bake the four reviewed Z-Anatomy vascular mesh selections without inventing junctions. */
import { createHash } from 'node:crypto';
import { mkdir, readFile, writeFile } from 'node:fs/promises';
import { join, resolve } from 'node:path';
import { Matrix3, Matrix4, REVISION, Vector3 } from 'three';
import { FBXLoader } from 'three/addons/loaders/FBXLoader.js';

const [input, destination] = process.argv.slice(2);
if (!input || !destination) {
  throw new Error('Usage: node scripts/build_z_artery_supplement.mjs <CardioVascular41.fbx> <staging-directory>');
}
const output = resolve(destination);
const referencePath = 'reference/anatomy/z-artery-registration.json';
const reference = JSON.parse(await readFile(new URL('../' + referencePath, import.meta.url), 'utf8'));
const catalog = JSON.parse(await readFile(new URL('../src/artery-catalog.json', import.meta.url), 'utf8'));
const [data, skeleton] = await Promise.all([
  readFile(input),
  readFile(new URL('../public/anatomy/skeleton/full-skeleton.glb', import.meta.url)),
]);
const sha256 = (bytes) => createHash('sha256').update(bytes).digest('hex');
if (sha256(data) !== reference.sourceSha256 || REVISION !== reference.threeRevision) {
  throw new Error('FBX hash or Three.js revision differs from the reviewed source');
}
if (sha256(skeleton) !== reference.inputs.targetSkeleton.sha256) {
  throw new Error('Current skeleton differs from the reviewed registration target');
}

const requested = new Map(reference.selections.map(selection => [selection.sourceNode, selection]));
const objects = new Map();
const scene = new FBXLoader().parse(data.buffer.slice(data.byteOffset, data.byteOffset + data.byteLength), '');
scene.updateMatrixWorld(true);
scene.traverse(object => {
  if (!object.isMesh || !requested.has(object.name)) return;
  if (objects.has(object.name)) throw new Error('Ambiguous FBX actor ' + object.name);
  objects.set(object.name, object);
});
if (objects.size !== requested.size) throw new Error('Missing reviewed FBX actor');

const gltf = {
  asset: { version: '2.0', generator: 'Z-Anatomy vascular source mesh selector', copyright: reference.supplementarySource.attribution },
  scene: 0,
  scenes: [{ nodes: [] }],
  nodes: [],
  meshes: [],
  accessors: [],
  bufferViews: [],
  buffers: [],
  materials: [{ name: 'Artery', pbrMetallicRoughness: { baseColorFactor: [.54, .15, .11, 1], roughnessFactor: .83 } }],
};
const segments = [];
let byteLength = 0;

function accessor(values, bounds) {
  const bytes = Buffer.alloc(values.length * 4);
  values.forEach((value, index) => bytes.writeFloatLE(value, index * 4));
  gltf.bufferViews.push({ buffer: 0, byteOffset: byteLength, byteLength: bytes.length, target: 34962 });
  segments.push(bytes);
  byteLength += bytes.length;
  gltf.accessors.push({
    bufferView: gltf.bufferViews.length - 1, componentType: 5126, count: values.length / 3, type: 'VEC3', ...bounds,
  });
  return gltf.accessors.length - 1;
}

function bake(selection) {
  const source = objects.get(selection.sourceNode);
  const coordinates = source.geometry.getAttribute('position');
  const directions = source.geometry.getAttribute('normal');
  const index = source.geometry.getIndex();
  const faceCount = (index?.count ?? coordinates.count) / 3;
  if (!directions || faceCount !== selection.sourceTriangleCount) {
    throw new Error('Reviewed triangle count differs for ' + selection.sourceNode);
  }

  const transform = new Matrix4().set(...selection.sourceToFrame.flat()).multiply(source.matrixWorld);
  const normalTransform = new Matrix3().getNormalMatrix(transform);
  const order = transform.determinant() < 0 ? [0, 2, 1] : [0, 1, 2];
  const vertex = new Vector3();
  const positions = [];
  const normals = [];
  const faces = [];
  const bounds = { min: [Infinity, Infinity, Infinity], max: [-Infinity, -Infinity, -Infinity] };
  for (let face = 0; face < faceCount; face += 1) {
    const indices = order.map(i => index ? index.getX(face * 3 + i) : face * 3 + i);
    const triangle = indices.map(i => Array.from(vertex.fromBufferAttribute(coordinates, i).applyMatrix4(transform)));
    if (selection.maximumSuperiorMetres && triangle.some(point => point[1] > selection.maximumSuperiorMetres)) continue;
    faces.push(face);
    for (let corner = 0; corner < 3; corner += 1) {
      const point = triangle[corner].map(Math.fround);
      for (let axis = 0; axis < 3; axis += 1) {
        bounds.min[axis] = Math.min(bounds.min[axis], point[axis]);
        bounds.max[axis] = Math.max(bounds.max[axis], point[axis]);
      }
      positions.push(...point);
      vertex.fromBufferAttribute(directions, indices[corner]).applyNormalMatrix(normalTransform);
      normals.push(vertex.x, vertex.y, vertex.z);
    }
  }

  if (!positions.length || ![...positions, ...normals].every(Number.isFinite)) {
    throw new Error('Invalid mesh ' + selection.id);
  }
  const faceOrdinals = Buffer.alloc(faces.length * 4);
  faces.forEach((face, index) => faceOrdinals.writeUInt32LE(face, index * 4));
  const id = selection.id;
  gltf.scenes[0].nodes.push(gltf.nodes.length);
  gltf.nodes.push({ name: id, mesh: gltf.meshes.length });
  gltf.meshes.push({
    name: id,
    primitives: [{ attributes: { POSITION: accessor(positions, bounds), NORMAL: accessor(normals) }, material: 0 }],
  });

  const metadata = catalog.find(item => item.id === id);
  if (!metadata) throw new Error('Vessel absent from existing atlas catalog: ' + id);
  return {
    ...metadata, nameEn: selection.nameEn,
    aliases: [...new Set([...metadata.aliases, ...selection.aliases])],
    description: selection.description, registration: 'regional-similarity',
    representation: 'atlas-location-reference', detailStatus: selection.detailStatus,
    modelScope: selection.scope, sourceKey: reference.sourceKey, nodeId: id, asset: reference.asset,
    vertexCount: positions.length / 3, triangleCount: faces.length, bounds,
    sourceParts: [{
      archive: 'Z-Anatomy', sourceFile: reference.sourceFile, sourceNode: selection.sourceNode,
      sourceSha256: reference.sourceSha256, wholeNodeTriangleCount: faceCount, triangleCount: faces.length,
      sourceFaceListSha256: sha256(faceOrdinals),
    }],
  };
}

const models = reference.selections.map(bake);
gltf.buffers.push({ byteLength });
const raw = Buffer.from(JSON.stringify(gltf), 'utf8');
const jsonBytes = Buffer.concat([raw, Buffer.alloc((4 - raw.length % 4) % 4, 0x20)]);
const header = Buffer.alloc(20);
header.write('glTF', 0, 'ascii');
header.writeUInt32LE(2, 4);
header.writeUInt32LE(28 + jsonBytes.length + byteLength, 8);
header.writeUInt32LE(jsonBytes.length, 12);
header.write('JSON', 16, 'ascii');
const binHeader = Buffer.alloc(8);
binHeader.writeUInt32LE(byteLength, 0);
binHeader.write('BIN\0', 4, 'ascii');
const glb = Buffer.concat([header, jsonBytes, binHeader, ...segments]);
const asset = {
  path: reference.asset,
  batchId: reference.asset.replace(/\.glb$/, ''),
  frame: reference.frame,
  modelCount: models.length,
  byteLength: glb.length,
  sha256: sha256(glb),
  registrationStatus: 'registered',
  referenceRevision: 'BodyParts3D4 BP3D4-GLB-v1; individual regional similarity fits',
  sourceUrl: reference.sourceUrl,
  sourceVersion: 'Z-Anatomy PC-Version, pinned CardioVascular41.fbx',
  sourceFrame: 'Z-Anatomy FBX world coordinates',
  transformPath: referencePath,
  alignmentEvidence: 'Registered to homologous BodyParts3D bones, compared to same-source branches and checked for bone interior samples. Carotid distal ends were excluded.',
  attribution: reference.supplementarySource.attribution,
  license: reference.supplementarySource.license,
  licenseUrl: reference.supplementarySource.licenseUrl,
};
await mkdir(output, { recursive: true });
await Promise.all([
  writeFile(join(output, reference.asset), glb),
  writeFile(join(output, 'artery-supplement-patch.json'), JSON.stringify({
    asset, models, supplementarySources: { [reference.sourceKey]: reference.supplementarySource },
  }, null, 2) + '\n'),
]);
for (const model of models) process.stdout.write(model.id + ' ' + model.triangleCount + '\n');

