import { createHash } from 'node:crypto';
import { readFile, writeFile } from 'node:fs/promises';
import { basename, join } from 'node:path';
import { Matrix3, Matrix4, Vector3 } from 'three';
import { FBXLoader } from 'three/addons/loaders/FBXLoader.js';

const [sourcePath, sourceMapPath, outputDirectory] = process.argv.slice(2);
const sourceFile = basename(sourcePath);
const mappings = JSON.parse(await readFile(sourceMapPath, 'utf8'));
const rows = mappings.filter(row => row.sourceParts?.some(part => part.sourceFile === sourceFile));
const expectedNodes = new Set(rows.flatMap(row => row.sourceParts.map(part => part.node)));
const input = await readFile(sourcePath);
const sourceHash = createHash('sha256').update(input).digest('hex');
if (rows.some(row => row.sourceParts.some(part => part.sha256 !== sourceHash || !expectedNodes.has(part.node)))) {
  throw new Error(`FBX identity does not match the reviewed source map for ${sourceFile}`);
}

const fbx = new FBXLoader().parse(input.buffer.slice(input.byteOffset, input.byteOffset + input.byteLength), '');
const nodes = new Map();
fbx.updateMatrixWorld(true);
fbx.traverse(object => {
  if (!object.isMesh || !expectedNodes.has(object.name)) return;
  if (nodes.has(object.name)) throw new Error(`Duplicate FBX mesh name ${object.name}`);
  nodes.set(object.name, object);
});

function prepareSegments(registration, correction, object) {
  const ordinates = correction?.ordinatesSourceY ?? [];
  const translations = correction?.translationsMetres ?? [];
  if (correction && (correction.interpolation !== 'linear' || ordinates.length < 2 ||
      ordinates.length !== translations.length || ordinates.some((y, i) => !Number.isFinite(y) || i > 0 && y <= ordinates[i - 1]) ||
      translations.some(point => point.length !== 3 || !point.every(Number.isFinite)))) {
    throw new Error(`Invalid spinal correction for ${object.name}`);
  }
  const endIndices = [...ordinates.keys(), ordinates.length];
  const result = endIndices.map(end => {
    const matrix = registration.clone();
    if (ordinates.length) {
      const low = Math.max(0, end - 1);
      const high = Math.min(ordinates.length - 1, end);
      const length = ordinates[high] - ordinates[low];
      for (let axis = 0; axis < 3; axis++) {
        const slope = length ? (translations[high][axis] - translations[low][axis]) / length : 0;
        // Source-world Y drives the continuous spinal displacement field.
        matrix.elements[4 + axis] += slope;
        matrix.elements[12 + axis] += translations[low][axis] - slope * ordinates[low];
      }
    }
    if (matrix.determinant() <= 0) throw new Error(`Reflected spinal correction for ${object.name}`);
    matrix.multiply(object.matrixWorld);
    return { matrix, normalMatrix: new Matrix3().getNormalMatrix(matrix) };
  });
  return { ordinates, segments: result };
}

for (const row of rows) {
  for (const [partIndex, part] of row.sourceParts.entries()) {
    const registrationSpec = part.registration ?? row.registration;
    const transformRows = registrationSpec.zWorldToBodyPartsGlbRows.flat();
    if (transformRows.length !== 16 || !transformRows.every(Number.isFinite) ||
        transformRows.slice(12).join(',') !== '0,0,0,1') {
      throw new Error(`Invalid registration matrix for ${part.node}`);
    }
    const registration = new Matrix4().set(...transformRows);
    if (registration.determinant() <= 0) throw new Error(`Reflected registration for ${part.node}`);
    const object = nodes.get(part.node);
    if (!object) throw new Error(`Missing reviewed FBX mesh ${part.node}`);
    const position = object.geometry.getAttribute('position');
    const normal = object.geometry.getAttribute('normal');
    const index = object.geometry.getIndex();
    const total = index?.count ?? position?.count;
    if (!position || !normal || total !== part.triangleCount * 3) {
      throw new Error(`Unexpected geometry in ${part.node}`);
    }
    const { ordinates, segments } = prepareSegments(registration, registrationSpec.spinalCorrections, object);
    const winding = object.matrixWorld.determinant() < 0 ? [0, 2, 1] : [0, 1, 2];
    const world = object.matrixWorld.elements;
    const point = new Vector3();
    const bytes = Buffer.alloc(total * 6 * 4);
    let outIndex = 0;
    for (let face = 0; face < part.triangleCount; face++) {
      for (const corner of winding) {
        const vertex = index ? index.getX(face * 3 + corner) : face * 3 + corner;
        point.fromBufferAttribute(position, vertex);
        const y = point.x * world[1] + point.y * world[5] + point.z * world[9] + world[13];
        const boundary = ordinates.findIndex(value => y < value);
        const { matrix, normalMatrix } = segments[boundary < 0 ? segments.length - 1 : boundary];
        point.applyMatrix4(matrix);
        if (!point.toArray().every(Number.isFinite)) throw new Error(`Invalid position in ${part.node}`);
        bytes.writeFloatLE(point.x, outIndex * 12);
        bytes.writeFloatLE(point.y, outIndex * 12 + 4);
        bytes.writeFloatLE(point.z, outIndex * 12 + 8);
        point.fromBufferAttribute(normal, vertex).applyNormalMatrix(normalMatrix);
        if (!point.toArray().every(Number.isFinite) || point.lengthSq() < 0.99) {
          throw new Error(`Invalid normal in ${part.node}`);
        }
        bytes.writeFloatLE(point.x, (total + outIndex) * 12);
        bytes.writeFloatLE(point.y, (total + outIndex) * 12 + 4);
        bytes.writeFloatLE(point.z, (total + outIndex) * 12 + 8);
        outIndex++;
      }
    }
    await writeFile(join(outputDirectory, `${row.id}-${partIndex}.bin`), bytes);
  }
}
