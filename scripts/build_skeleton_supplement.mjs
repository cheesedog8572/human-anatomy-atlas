/** Assemble individually named Z-Anatomy bones with reviewed local registration. */
import { createHash } from 'node:crypto';
import { mkdir, readFile, writeFile } from 'node:fs/promises';
import { resolve, join } from 'node:path';
import { Box3, Group, Matrix4, Mesh, MeshStandardMaterial, REVISION } from 'three';
import { FBXLoader } from 'three/addons/loaders/FBXLoader.js';
import { GLTFExporter } from 'three/addons/exporters/GLTFExporter.js';

const args = process.argv.slice(2);
const nativeOssicles = args.includes('--native-ossicles');
const [input, destination] = args.filter(arg => arg !== '--native-ossicles');
if (!input) throw new Error('Usage: node scripts/build_skeleton_supplement.mjs <SkeletalSystem100.fbx> [output] [--native-ossicles]');
const output = resolve(destination ?? (nativeOssicles ? 'reference/anatomy/ossicles' : 'public/anatomy/skeleton-supplement'));
const readJson = async url => JSON.parse(await readFile(url, 'utf8'));
const digest = buffer => createHash('sha256').update(buffer).digest('hex');
const [reference, catalogue, baseline, fbx] = await Promise.all([
  readJson(new URL('../reference/anatomy/skeleton-z-registration.json', import.meta.url)),
  readJson(new URL('../src/skeleton-catalog.json', import.meta.url)),
  readFile(new URL('../public/anatomy/skeleton/full-skeleton.glb', import.meta.url)),
  readFile(input),
]);
if (digest(fbx) !== reference.sourceSha256 || digest(baseline) !== reference.referenceSha256 || REVISION !== reference.loaderRevision) {
  throw new Error('The skeletal FBX, baseline GLB, or loader revision differs from the registration record.');
}

globalThis.FileReader = class {
  readAsArrayBuffer(blob) {
    blob.arrayBuffer().then(result => {
      this.result = result;
      this.onloadend?.();
    });
  }
};

const rawScene = new FBXLoader().parse(fbx.buffer.slice(fbx.byteOffset, fbx.byteOffset + fbx.byteLength), '');
rawScene.updateMatrixWorld(true);
const items = nativeOssicles ? reference.ossicles : reference.items;
const requested = new Set(items.map(item => item.sourceNode));
const nodes = new Map();
rawScene.traverse(object => {
  if (!object.isMesh || !requested.has(object.name)) return;
  if (nodes.has(object.name)) throw new Error(`Ambiguous source node ${object.name}`);
  nodes.set(object.name, object);
});

const scene = new Group();
const material = new MeshStandardMaterial({ color: 0xe4d3b5, roughness: 0.79 });
const models = [];
const file = nativeOssicles ? 'native-ossicles.glb' : 'registered-bones.glb';
for (const item of items) {
  const entry = catalogue.find(row => row[0] === item.id);
  const source = nodes.get(item.sourceNode);
  if (!entry || entry[1] || !source) throw new Error(`Invalid supplemental bone ${item.id}`);
  const registration = nativeOssicles ? new Matrix4().makeScale(.01, .01, .01) : new Matrix4().set(...item.matrix.flat());
  if (registration.determinant() <= 0) throw new Error(`Registration reflects ${item.id}`);
  const mesh = new Mesh(source.geometry, material);
  mesh.name = item.id;
  mesh.userData = { anatomyId: item.id, layer: 'bone' };
  mesh.matrix.copy(registration).multiply(source.matrixWorld);
  mesh.matrixAutoUpdate = false;
  mesh.updateMatrixWorld(true);
  scene.add(mesh);
  const bounds = new Box3().setFromObject(mesh, true);
  if (entry[4] === '左' && bounds.min.x <= 0 || entry[4] === '右' && bounds.max.x >= 0) throw new Error(`Incorrect side for ${item.id}`);
  const position = source.geometry.getAttribute('position');
  const triangleCount = (source.geometry.getIndex()?.count ?? position.count) / 3;
  if (bounds.isEmpty() || !Number.isInteger(triangleCount) || triangleCount < 1) throw new Error(`Invalid bone geometry ${item.id}`);
  models.push({ id: item.id, nodeId: item.id, asset: file, nameZh: entry[2], nameEn: entry[3], side: entry[4],
    region: item.region, subgroup: entry[5], registration: nativeOssicles ? 'native-source' : 'regional-similarity', sourceKey: 'z-anatomy-skeleton',
    ...(nativeOssicles ? {} : item.detail),
    description: item.description, vertexCount: position.count, triangleCount,
    bounds: { min: bounds.min.toArray(), max: bounds.max.toArray() },
    sourceParts: [{ sourceFile: 'SkeletalSystem100.fbx', sourceNode: item.sourceNode, sourceSha256: reference.sourceSha256, triangleCount }],
  });
}

const result = Buffer.from(await new GLTFExporter().parseAsync(scene, { binary: true, onlyVisible: true }));
const planned = nativeOssicles ? items.length : catalogue.filter(row => !row[1]).length;
const manifest = {
  contractVersion: '1.0', owner: 'A', frame: nativeOssicles ? 'Z-Anatomy-FBX-native-metres' : 'BP3D4-GLB-v1',
  coverage: { planned, available: models.length, missing: planned - models.length },
  supplementarySources: { 'z-anatomy-skeleton': {
    name: 'Z-Anatomy', license: 'CC BY-SA 4.0',
    licenseUrl: 'https://creativecommons.org/licenses/by-sa/4.0/',
    sourceUrl: reference.sourceUrl, sourceArchiveUrl: reference.sourceUrl,
    attribution: 'Z-Anatomy – The libre 3D atlas of anatomy – CC BY-SA 4.0. BodyParts3D – The Database Center for Life Science – CC BY-SA 2.1 Japan.',
    changes: nativeOssicles ? 'Converted exact named source meshes to GLB in their original assembly after unit conversion.'
      : 'Transformed named source bone meshes using local skeleton landmarks. See the supplementary registration record.',
  } },
  assets: [{ path: file, sha256: digest(result), byteLength: result.length, modelCount: models.length }], models,
};
await mkdir(output, { recursive: true });
await writeFile(join(output, file), result);
await writeFile(join(output, 'manifest.json'), `${JSON.stringify(manifest, null, 2)}\n`);
console.log(`Exported ${models.length} ${nativeOssicles ? 'native reference' : 'registered'} bones to ${output}`);
