import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFile } from 'node:fs/promises';
import { bones } from '../src/bones.js';

const base = new URL('../public/anatomy/', import.meta.url);
const archived = new URL('../reference/anatomy/', import.meta.url);

async function readJson(path, root = base) {
  return JSON.parse(await readFile(new URL(path, root), 'utf8'));
}

async function readGlb(path, root = base) {
  const file = await readFile(new URL(path, root));
  assert.equal(file.toString('ascii', 0, 4), 'glTF', path);
  assert.equal(file.readUInt32LE(4), 2, path);
  assert.equal(file.readUInt32LE(8), file.length, path);
  const jsonEnd = 20 + file.readUInt32LE(12);
  const data = JSON.parse(file.toString('utf8', 20, jsonEnd));
  const meshNodes = data.nodes.filter(node => node.mesh !== undefined);
  const nodes = new Map(meshNodes.map(node => [node.extras?.anatomyId ?? node.name, node]));
  assert.equal(nodes.size, meshNodes.length, `Duplicate node IDs in ${path}`);
  return { data, nodes, bytes: file.subarray(jsonEnd + 8) };
}

function checkIds(glb, ids) {
  assert.deepEqual([...glb.nodes.keys()].sort(), [...ids].sort());
}

function meshPart(glb, id, property) {
  const primitive = glb.data.meshes[glb.nodes.get(id).mesh].primitives[0];
  const accessor = glb.data.accessors[property === 'indices' ? primitive.indices : primitive.attributes[property]];
  const view = glb.data.bufferViews[accessor.bufferView];
  const offset = view.byteOffset ?? 0;
  return [accessor.count, accessor.componentType, glb.bytes.subarray(offset, offset + view.byteLength)];
}

const [directory, arm, skeleton, soft, skinThumb, skinBody, fullManifest, softManifest, thumbManifest, skinManifest] = await Promise.all([
  readJson('../src/skeleton-catalog.json', import.meta.url),
  readGlb('right-upper-limb.glb', archived),
  readGlb('skeleton/full-skeleton.glb'),
  readGlb('upper-limb-soft-tissue/right-upper-limb-soft-tissue.glb', archived),
  readGlb('c-reference/right-thumb-skin-reference.glb'),
  readGlb('skin-reference/full-body-outer-skin-reference.glb'),
  readJson('skeleton/manifest.json'),
  readJson('upper-limb-soft-tissue/manifest.json', archived),
  readJson('c-reference/right-thumb-skin-reference.manifest.json'),
  readJson('skin-reference/full-body-outer-skin-reference.manifest.json'),
]);

const skeletonIds = directory.map(row => row[1]).filter(Boolean);
assert.equal(directory.length, 206);
assert.equal(fullManifest.coverage.available, skeletonIds.length);
assert.equal(fullManifest.coverage.missing, directory.length - skeletonIds.length);
checkIds(skeleton, skeletonIds);
checkIds(skeleton, fullManifest.meshes.map(mesh => mesh.fmaId));

checkIds(arm, bones.map(bone => bone.id));
for (const id of arm.nodes.keys()) {
  for (const attribute of ['POSITION', 'NORMAL', 'indices']) {
    assert.deepEqual(meshPart(arm, id, attribute), meshPart(skeleton, id, attribute), `${id}: ${attribute} changed`);
  }
}

checkIds(soft, softManifest.meshes.map(mesh => mesh.node ?? mesh.fmaId));
assert.ok([...soft.nodes.keys()].every(id => !skeleton.nodes.has(id)), 'Soft tissue IDs overlap with bone IDs');
for (const manifest of [fullManifest, softManifest, thumbManifest, skinManifest]) {
  const coordinates = manifest.coordinates;
  assert.equal(coordinates.units, 'metres');
  assert.equal(coordinates.positiveX, 'subject left');
  assert.equal(coordinates.positiveY, 'superior');
  assert.equal(coordinates.positiveZ, 'anterior');
}
checkIds(skinThumb, ['A_REF_SKIN_THUMB_R_V1']);
checkIds(skinBody, ['A_REF_SKIN_BODY_V1']);
const bodyPositions = meshPart(skinBody, 'A_REF_SKIN_BODY_V1', 'POSITION')[2];
const bodyPoints = new Set();
for (let offset = 0; offset < bodyPositions.length; offset += 12) {
  bodyPoints.add(bodyPositions.subarray(offset, offset + 12).toString('hex'));
}
const thumbPositions = meshPart(skinThumb, 'A_REF_SKIN_THUMB_R_V1', 'POSITION')[2];
for (let offset = 0; offset < thumbPositions.length; offset += 12) {
  assert.ok(bodyPoints.has(thumbPositions.subarray(offset, offset + 12).toString('hex')), 'Thumb does not match body skin');
}

const [muscleDirectory, muscleManifest, muscleSourceMap, facialReference, footReference, ribReference, neckReference, recoveryReference] = await Promise.all([
  readJson('../src/muscle-catalog.json', import.meta.url),
  readJson('muscles/manifest.json'),
  readJson('muscle-source-map.json', archived),
  readJson('muscle-bp3d3-face.json', archived),
  readJson('muscle-bp3d3-foot.json', archived),
  readJson('muscle-bp3d3-ribs.json', archived),
  readJson('muscle-bp3d3-neck.json', archived),
  readJson('muscle-bp3d3-recovery.json', archived),
]);
assert.ok(muscleDirectory.length >= 412);
assert.deepEqual(muscleDirectory.map(item => item.id), Array.from({ length: muscleDirectory.length }, (_, index) => `MU-${String(index + 1).padStart(3, '0')}`));
assert.deepEqual(muscleManifest.coordinates, fullManifest.coordinates);
assert.equal(muscleManifest.frame, 'BP3D4-GLB-v1');
assert.deepEqual(muscleManifest.coverage, {
  planned: muscleDirectory.length,
  available: muscleManifest.models.length,
  missing: muscleDirectory.length - muscleManifest.models.length,
});

const musclesById = new Map(muscleDirectory.map(item => [item.id, item]));
const availableMuscles = new Map(muscleManifest.models.map(item => [item.id, item]));
const alternateReferences = new Map([
  ['bodyparts3d-3.0-face', facialReference],
  ['bodyparts3d-3.0-foot', footReference],
  ['bodyparts3d-3.0-rib-interspaces', ribReference],
  ['bodyparts3d-3.0-neck', neckReference],
  ...recoveryReference.packs.map(pack => [
    `bodyparts3d-3.0-${pack.id}`,
    { sourceArchiveSha256: recoveryReference.sourceArchiveSha256, registration: pack.registration, items: pack.items },
  ]),
]);
const alternateModels = new Map([...alternateReferences.values()].flatMap(reference => reference.items.map(item => [item.id, item])));
const zSource = muscleManifest.supplementarySources?.['z-anatomy'];
const zReference = zSource ? await readJson('z-anatomy-registration.json', archived) : null;
const zModels = new Map((zReference?.models ?? []).map(item => [item.id, item]));
assert.equal(availableMuscles.size, muscleManifest.models.length);
assert.deepEqual([...availableMuscles.keys()].sort(), [...Object.keys(muscleSourceMap), ...alternateModels.keys(), ...zModels.keys()].sort());
const skeletonHash = createHash('sha256').update(await readFile(new URL('skeleton/full-skeleton.glb', base))).digest('hex');
if (zReference) {
  assert.equal(zReference.frame, muscleManifest.frame);
  assert.equal(zSource.license, 'CC BY-SA 4.0');
  assert.match(zReference.sourceSha256, /^[a-f0-9]{64}$/);
  assert.equal(zModels.size, zReference.models.length);
  assert.equal(zReference.inputs.skeleton.sha256, skeletonHash);
}
for (const [sourceKey, reference] of alternateReferences) {
  const source = muscleManifest.supplementarySources?.[sourceKey];
  assert.equal(source?.license, 'CC BY-SA 2.1 JP');
  assert.equal(source.sourceArchiveSha256, reference.sourceArchiveSha256);
  assert.deepEqual(source.registration, reference.registration);
  assert.equal(source.registration.targetSkeletonSha256, skeletonHash);
}
assert.ok(Object.values(facialReference.registration.heldOutAnchors).length >= 7);
for (const registration of Object.values(footReference.registration.sides)) {
  assert.ok(registration.heldOut.length >= 6);
  assert.ok(registration.heldOut.every(anchor => anchor.centerMm < 1 && anchor.surfaceApprox.p95Mm < 3));
}
const sourceFiles = new Map();
const sourceSubsets = new Map();
const zSourceNodes = new Map();
const modelsByAsset = new Map();
for (const model of muscleManifest.models) {
  const item = musclesById.get(model.id);
  assert.ok(item && model.id === model.nodeId);
  for (const key of ['nameZh', 'nameEn', 'side', 'region', 'subgroup']) assert.equal(model[key], item[key], model.id);
  assert.ok(model.sourceParts.length > 0);
  assert.ok(model.triangleCount > 0 && model.vertexCount > 0);
  assert.equal(model.triangleCount, model.sourceParts.reduce((sum, part) => sum + part.triangleCount, 0));
  if (alternateReferences.has(model.sourceKey)) {
    const reference = alternateModels.get(model.id);
    assert.equal(model.registration, 'regional-similarity');
    assert.equal(model.sourceParts.length, reference.sourceParts.length);
    for (const [index, { archive, sourceSha256, sourceTriangleCount, ...part }] of model.sourceParts.entries()) {
      assert.equal(archive, 'BP3D-3.0');
      assert.match(sourceSha256, /^[a-f0-9]{64}$/);
      const { faceRanges, sourceSha256: originalSha256, ...sourcePart } = reference.sourceParts[index];
      if (faceRanges) {
        assert.equal(sourceSha256, originalSha256);
        assert.ok(sourceTriangleCount > part.triangleCount);
      }
      assert.deepEqual(part, sourcePart);
    }
  } else if (model.sourceKey === 'z-anatomy') {
    const reference = zModels.get(model.id);
    assert.ok(reference, model.id);
    assert.equal(reference.asset, model.asset);
    assert.equal(model.registration, 'regional-similarity');
    assert.equal(reference.sourceSelectors.length, model.sourceParts.length);
    assert.equal(reference.fit.zWorldToBodyPartsGlbRows.length, 4);
    assert.ok(reference.fit.zWorldToBodyPartsGlbRows.every(row => row.length === 4 && row.every(Number.isFinite)));
    for (const [index, part] of model.sourceParts.entries()) {
      const selector = reference.sourceSelectors[index];
      for (const field of ['sourceNode', 'sourceSha256', 'triangleCount', 'wholeNodeTriangleCount']) {
        assert.equal(part[field], selector[field], model.id);
      }
      assert.equal(part.sourceSha256, zReference.sourceSha256);
      const prior = zSourceNodes.get(part.sourceNode);
      if (selector.triangleIndices === null) {
        assert.equal(prior, undefined, part.sourceNode);
        assert.equal(part.triangleCount, part.wholeNodeTriangleCount);
        zSourceNodes.set(part.sourceNode, 'full');
      } else {
        assert.notEqual(prior, 'full', part.sourceNode);
        assert.equal(part.triangleCount, selector.triangleIndices.length);
        const subset = prior ?? new Set();
        for (const face of selector.triangleIndices) {
          assert.ok(Number.isSafeInteger(face) && 0 <= face && face < part.wholeNodeTriangleCount && !subset.has(face));
          subset.add(face);
        }
        zSourceNodes.set(part.sourceNode, subset);
      }
    }
  } else {
    assert.deepEqual([...new Set(model.sourceParts.map(part => part.fmaId))], muscleSourceMap[model.id].fmaIds);
  }
  for (const part of model.sourceParts) {
    if (model.sourceKey === 'z-anatomy') continue;
    const key = `${part.archive}/${part.sourceFile}`;
    const isSubset = Boolean(part.faceIndicesSha256);
    assert.ok(!sourceFiles.has(key) || isSubset && sourceFiles.get(key), `${key} was assigned to more than one model`);
    sourceFiles.set(key, isSubset);
    if (isSubset) {
      const elements = alternateModels.get(model.id)?.sourceParts ?? muscleSourceMap[model.id]?.elements;
      const element = elements?.find(element => element.sourceFile === part.sourceFile);
      assert.ok(element?.faceRanges.length && model.registrationEvidence, model.id);
      assert.equal(part.sourceSha256, element.sourceSha256);
      const selected = Buffer.alloc(part.triangleCount * 4);
      const previouslySelected = sourceSubsets.get(key) ?? new Set();
      let offset = 0;
      for (const [start, end] of element.faceRanges) {
        assert.ok(Number.isSafeInteger(start) && Number.isSafeInteger(end) && 0 <= start && start < end && end <= part.sourceTriangleCount);
        for (let face = start; face < end; face++) {
          assert.ok(!previouslySelected.has(face), `${key} face ${face} was assigned to more than one muscle`);
          previouslySelected.add(face);
          selected.writeUInt32LE(face, offset);
          offset += 4;
        }
      }
      assert.equal(offset, selected.length);
      assert.equal(createHash('sha256').update(selected).digest('hex'), part.faceIndicesSha256);
      assert.equal(part.faceIndicesSha256, element.faceIndicesSha256);
      sourceSubsets.set(key, previouslySelected);
    }
  }
  assert.ok(model.bounds.min.every((value, index) => Number.isFinite(value) && value < model.bounds.max[index]));
  if (!modelsByAsset.has(model.asset)) modelsByAsset.set(model.asset, []);
  modelsByAsset.get(model.asset).push(model);
}

assert.deepEqual(muscleManifest.assets.map(asset => asset.path).sort(), [...modelsByAsset.keys()].sort());
const muscleGlbs = new Map(await Promise.all(muscleManifest.assets.map(async asset => {
  const path = `muscles/${asset.path}`;
  const [glb, bytes] = await Promise.all([readGlb(path), readFile(new URL(path, base))]);
  assert.equal(bytes.length, asset.byteLength);
  assert.equal(createHash('sha256').update(bytes).digest('hex'), asset.sha256);
  const models = modelsByAsset.get(asset.path);
  assert.equal(models.length, asset.modelCount);
  checkIds(glb, models.map(model => model.id));
  for (const model of models) {
    assert.equal(model.region, asset.region);
    assert.equal(model.sourceKey, asset.sourceKey);
    const primitives = glb.data.meshes[glb.nodes.get(model.id).mesh].primitives;
    assert.ok(primitives.every(primitive => (primitive.mode ?? 4) === 4));
    assert.equal(primitives.reduce((count, primitive) => count + glb.data.accessors[primitive.indices ?? primitive.attributes.POSITION].count / 3, 0), model.triangleCount);
    assert.equal(primitives.reduce((count, primitive) => count + glb.data.accessors[primitive.attributes.POSITION].count, 0), model.vertexCount);
  }
  return [asset.path, glb];
})));

const pilotMuscles = softManifest.meshes.filter(model => model.layer === 'muscle');
for (const pilot of pilotMuscles) {
  const muscle = availableMuscles.get(pilot.itemId);
  assert.ok(muscle, `${pilot.itemId} was dropped from the integrated atlas`);
  const glb = muscleGlbs.get(muscle.asset);
  for (const attribute of ['POSITION', 'NORMAL']) {
    assert.deepEqual(meshPart(glb, muscle.id, attribute), meshPart(soft, pilot.node, attribute), `${pilot.itemId}: ${attribute} changed`);
  }
  const [count, type, indices] = meshPart(glb, muscle.id, 'indices');
  const [pilotCount, pilotType, pilotIndices] = meshPart(soft, pilot.node, 'indices');
  assert.equal(pilotType, 5125);
  assert.equal(count, pilotCount);
  for (let index = 0; index < count; index++) {
    assert.equal(type === 5123 ? indices.readUInt16LE(index * 2) : indices.readUInt32LE(index * 4), pilotIndices.readUInt32LE(index * 4));
  }
}
async function checkLayer(folder, itemIds, { allowNodeMapping = false, frame = muscleManifest.frame } = {}) {
  const manifest = await readJson(`${folder}/manifest.json`);
  assert.equal(manifest.frame, frame);
  const models = new Map(manifest.models.map(model => [model.id, model]));
  assert.equal(models.size, manifest.models.length);
  assert.deepEqual(manifest.coverage, { planned: itemIds.size, available: models.size, missing: itemIds.size - models.size });
  const verified = new Set();
  for (const asset of manifest.assets) {
    assert.match(asset.path, /^[a-z0-9.-]+\.glb$/i);
    const path = `${folder}/${asset.path}`;
    const [glb, bytes] = await Promise.all([readGlb(path), readFile(new URL(path, base))]);
    const rows = manifest.models.filter(model => model.asset === asset.path);
    assert.equal(bytes.length, asset.byteLength);
    assert.equal(createHash('sha256').update(bytes).digest('hex'), asset.sha256);
    assert.equal(rows.length, asset.modelCount);
    checkIds(glb, rows.map(row => row.nodeId));
    for (const row of rows) {
      assert.ok(!verified.has(row.id) && itemIds.has(row.id), row.id);
      if (!allowNodeMapping) assert.equal(row.nodeId, row.id);
      const node = glb.nodes.get(row.nodeId);
      const primitives = glb.data.meshes[node.mesh].primitives;
      assert.ok(primitives.every(primitive => (primitive.mode ?? 4) === 4));
      const triangleCount = primitives.reduce((total, primitive) =>
        total + glb.data.accessors[primitive.indices ?? primitive.attributes.POSITION].count / 3, 0);
      assert.equal(row.triangleCount, triangleCount);
      verified.add(row.id);
    }
  }
  assert.equal(verified.size, models.size);
  return manifest;
}

const [jointCatalog, skinCatalog, arteryCatalog, organCatalog] = await Promise.all([
  readJson('../src/joint-catalog.json', import.meta.url),
  readJson('../src/skin-catalog.json', import.meta.url),
  readJson('../src/artery-catalog.json', import.meta.url),
  readJson('../src/organ-catalog.json', import.meta.url),
]);
const jointIds = new Set(jointCatalog.map(row => row.id));
const skinIds = new Set(skinCatalog.map(row => row.id));
const arteryIds = new Set(arteryCatalog.map(row => row.id));
const organsById = new Map(organCatalog.map(row => [row.id, row]));
assert.equal(arteryIds.size, arteryCatalog.length);
assert.equal(organsById.size, organCatalog.length);
assert.ok([...organsById.keys()].every(id => !arteryIds.has(id)), 'Organ and blood-vessel IDs overlap');
assert.deepEqual([...jointIds].sort(), Array.from({ length: 144 }, (_, index) => `JT-${String(index + 1).padStart(3, '0')}`));
assert.deepEqual([...skinIds].sort(), Array.from({ length: 21 }, (_, index) => `IN-${String(index + 21).padStart(3, '0')}`));
const [extraBones, joints, skin, arteries, organs] = await Promise.all([
  checkLayer('skeleton-supplement', new Set(directory.filter(row => !row[1]).map(row => row[0]))),
  checkLayer('joints', jointIds),
  checkLayer('skin', skinIds),
  checkLayer('arteries', arteryIds, { allowNodeMapping: true }),
  checkLayer('organs', organsById, { allowNodeMapping: true }),
]);
for (const manifest of [arteries, organs]) {
  for (const [key, value] of Object.entries(fullManifest.coordinates)) {
    assert.equal(manifest.coordinates[key], value, key);
  }
  for (const asset of manifest.assets) {
    if (asset.registrationStatus === 'section-display-only') {
      assert.ok(asset.frame.endsWith('-DISPLAY-v1'), asset.path);
      assert.ok(manifest.models.filter(model => model.asset === asset.path).every(model => model.sectionOnly), asset.path);
    } else {
      assert.equal(asset.frame, manifest.frame, asset.path);
      assert.equal(asset.registrationStatus, 'registered', asset.path);
    }
    for (const key of ['batchId', 'referenceRevision', 'sourceUrl', 'sourceVersion', 'sourceFrame', 'attribution', 'license', 'alignmentEvidence']) {
      assert.ok(typeof asset[key] === 'string' && asset[key].trim(), `${asset.path}: ${key}`);
    }
    const matrix = asset.sourceToFrame;
    assert.ok(
      (Array.isArray(matrix) && matrix.length === 16 && matrix.every(Number.isFinite))
        || (typeof asset.transformPath === 'string' && asset.transformPath.trim()),
      `${asset.path}: sourceToFrame or transformPath`,
    );
  }
}
const overviewIds = new Set(organs.overviewGroups.map(group => group.overviewId));
const groupedOrganMembers = organs.overviewGroups.flatMap(group => group.memberIds);
assert.equal(overviewIds.size, organs.overviewGroups.length, 'Duplicate organ overviews');
assert.equal(new Set(groupedOrganMembers).size, groupedOrganMembers.length, 'Organ detail belongs to multiple overviews');
assert.ok(groupedOrganMembers.every(id => !overviewIds.has(id)), 'An organ overview cannot belong to a detail group');
assert.deepEqual(organs.overviewGroups.filter(group => !group.referenceOnly).map(group => group.overviewId).sort(),
  organs.models.filter(model => model.overviewOnly).map(model => model.id).sort());

const organBatchHashes = [
  ['B-brainstem-exact-v01', 'ebca8315dc18019ce683f83fb9d93c7ffa79429ccf305848dec0e4def9eef839'],
  ['B-digestive-exact-v01', '965af57a01efcc96d252b5664561b3c32ab9220a10f28bb4e62b8cf87a8a8590'],
  [
    'B-eye-exact-v01',
    'b586bff9dac4d25cb141dc3e7c93e8e278c38411473c6047eddb7356e8052751',
    '98093c55ac893e76141bb4424ebbbf624f0219d5f3fce7d9bab5d3fe486a3a6a',
  ],
  ['B-misc-exact-v01', 'ecfcfaec1ace976631026c69344c8b50459861b9f528a3d5bb297d991bc6ee62'],
  [
    'B-isa-teeth-glands-v01',
    '981fc0926acbc4f85b0bdac8d30cc71e885a5fbf6990638340170ee6a25018a6',
    '1723bb3d5dd62cde87299ced8f9760ed4b52321156df6feeb82f38672fc25806',
  ],
  ['B-isa-neuro-lymph-repro-eye-v01', '0aa938e62d18f18987c71d4d0c6d027254e703fb2d6f6e42f178d67179422f44'],
  ['A-heart-overview-v01', 'c7cf1f9b2e60cc4a106785c49286cabb284e56a9c81b8b3566d1b9af7419d44b'],
  ['B-papillary-v01', 'a9833439b4e291cf6485e4706a47f86b76014586e1828fc22a0852b2cd03fd62'],
];
for (const [batchId, sha256, originalSha256 = sha256] of organBatchHashes) {
  const asset = organs.assets.find(asset => asset.batchId === batchId);
  assert.equal(asset?.sha256, sha256, batchId);
  assert.equal(asset.sourceGlbSha256 ?? asset.sha256, originalSha256, batchId);
}
const anatomicalAnchors = new Set([...organs.models, ...arteries.models].map(model => model.id));
for (const model of organs.models) {
  const item = organsById.get(model.id);
  for (const key of ['nameZh', 'nameEn', 'side', 'region', 'subgroup']) {
    assert.equal(model[key], item[key], `${model.id}: ${key}`);
  }
  if (model.crossSection === 'cervical-c4-c5') {
    const source = organs.supplementarySources[model.sourceKey];
    assert.equal(model.registration, 'disc-level-display-registration', model.id);
    assert.ok(source?.sourceCommit && source.attribution && source.license, model.id);
    assert.ok(groupedOrganMembers.includes(model.id), model.id);
    assert.ok(model.sourceParts?.length >= 2, model.id);
    for (const part of model.sourceParts) {
      assert.equal(part.revision, source.sourceCommit, model.id);
      assert.match(part.sourceFile, /^[a-z0-9._-]+\.nii\.gz$/i, model.id);
      assert.match(part.sourceSha256, /^[a-f0-9]{64}$/, model.id);
      assert.ok(Number.isSafeInteger(part.slice), model.id);
    }
    continue;
  }
  if (model.representation === 'probabilistic-template-section') {
    const source = organs.supplementarySources[model.sourceKey];
    assert.ok(model.sectionOnly && source?.sourceCommit && source.attribution && source.license, model.id);
    assert.equal(model.registration, 'section-display-only', model.id);
    assert.ok(groupedOrganMembers.includes(model.id) && model.sourceParts.length === 5, model.id);
    for (const part of model.sourceParts) {
      assert.match(part.sourceFile, /(?:^|\/)PAM50_[a-z_]+\.nii\.gz$/, model.id);
      assert.match(part.sourceSha256, /^[a-f0-9]{64}$/, model.id);
      assert.equal(part.sourceUrl, source.sourceUrl, model.id);
    }
    continue;
  }
  if (model.representation === 'anatomy-scaffold-reference') {
    const source = organs.supplementarySources[model.sourceKey];
    assert.ok(model.sectionOnly && source?.attribution && source.license, model.id);
    assert.equal(model.registration, 'section-display-only', model.id);
    assert.equal(model.sourceParts.length, 1, model.id);
    assert.equal(model.sourceParts[0].sourceFile, source.sourceFile, model.id);
    assert.equal(model.sourceParts[0].sourceSha256, source.sourceSha256, model.id);
    assert.equal(model.sourceParts[0].triangleCount, model.triangleCount, model.id);
    continue;
  }
  if (['native-source-section', 'native-lumen-mri-reference', 'ct-colonography-lumen-reference'].includes(model.representation)) {
    const source = organs.supplementarySources[model.sourceKey];
    assert.ok(model.sectionOnly && source?.attribution && source.license, model.id);
    assert.equal(model.registration, 'section-display-only', model.id);
    assert.equal(model.sourceParts.length, 1, model.id);
    const [part] = model.sourceParts;
    if (model.representation === 'ct-colonography-lumen-reference') {
      const phase = model.id.split('-').at(-1).toLowerCase();
      assert.equal(part.archive, 'HQColon', model.id);
      assert.equal(part.sourceSha256, source.sourceFiles[phase], model.id);
    } else {
      assert.equal(part.sourceFile, source.sourceFile, model.id);
      assert.equal(part.sourceSha256, source.sourceSha256, model.id);
    }
    assert.match(part.sourceSha256, /^[a-f0-9]{64}$/, model.id);
    assert.equal(part.triangleCount, model.triangleCount, model.id);
    continue;
  }
  if (['anatomy-schematic', 'atlas-derived-region'].includes(model.representation)) {
    const anchors = model.construction?.anchorIds ?? model.anchorEvidence?.map(part => part.anchorId);
    assert.ok(anchors?.length && anchors.every(id => anatomicalAnchors.has(id)), model.id);
    assert.ok(model.construction?.referenceUrl || model.anatomyReference, model.id);
    assert.ok(organs.supplementarySources?.[model.sourceKey]?.attribution, model.id);
    assert.ok(groupedOrganMembers.includes(model.id), model.id);
    continue;
  }
  assert.ok(model.sourceParts.length > 0, model.id);
  for (const part of model.sourceParts) {
    if (part.archive === 'Z-Anatomy') {
      const source = organs.supplementarySources?.[model.sourceKey];
      const asset = organs.assets.find(asset => asset.path === model.asset);
      assert.ok(source?.attribution && source?.registrationEvidence, model.id);
      if (model.representation === 'atlas-location-reference') {
        assert.ok(['whole-body-similarity', 'regional-similarity'].includes(model.registration), model.id);
      } else {
        assert.equal(model.registration, 'regional-similarity', model.id);
      }
      assert.equal(asset.sourceUrl, source.sourceUrl, model.id);
      assert.equal(asset.license, source.license, model.id);
      assert.equal(part.sourceFile, source.sourceFile, model.id);
      assert.equal(part.sourceSha256, source.sourceSha256, model.id);
      assert.match(part.sourceFile, /^[a-z0-9._-]+\.fbx$/i, model.id);
      assert.ok(typeof part.sourceNode === 'string' && part.sourceNode.trim(), model.id);
    } else if (part.archive === 'HRA') {
      const source = organs.supplementarySources?.[model.sourceKey];
      const asset = organs.assets.find(asset => asset.path === model.asset);
      assert.equal(model.representation, 'atlas-location-reference', model.id);
      assert.equal(model.registration, source?.registrationMethod ?? 'canal-centerline-reference', model.id);
      assert.ok(source?.attribution && source?.registrationEvidence, model.id);
      assert.equal(asset.transformPath, source.registrationEvidence, model.id);
      assert.equal(asset.sourceUrl, source.sourceUrl, model.id);
      assert.equal(asset.license, source.license, model.id);
      assert.equal(part.sourceFile, source.sourceFile, model.id);
      assert.equal(part.sourceSha256, source.sourceSha256, model.id);
      assert.match(part.sourceFile, /^[a-z0-9._-]+\.glb$/i, model.id);
      assert.ok(typeof part.sourceNode === 'string' && part.sourceNode.trim(), model.id);
    } else {
      assert.match(part.fmaId, /^FMA\d+$/, model.id);
      assert.match(part.sourceFile, /^[a-z0-9._-]+\.obj$/i, model.id);
    }
    assert.match(part.sourceSha256, /^[a-f0-9]{64}$/, model.id);
    assert.ok(Number.isSafeInteger(part.triangleCount) && part.triangleCount > 0, model.id);
  }
  const adjustment = model.meshAdjustment;
  if (adjustment) {
    assert.ok(Number.isSafeInteger(adjustment.removedTriangleCount) && adjustment.removedTriangleCount > 0, model.id);
  }
  const sourceTriangles = model.sourceParts.reduce((sum, part) => sum + part.triangleCount, 0);
  assert.equal(model.triangleCount + (adjustment?.removedTriangleCount ?? 0), sourceTriangles, model.id);
}
const pilotArteryAsset = arteries.assets.find(asset => asset.path === 'right-arm-arteries.glb');
assert.equal(pilotArteryAsset?.batchId, 'B-forearm-pilot-v01');
assert.equal(pilotArteryAsset.sha256, '210eb075c26de104e2d7ccd3fabd5b2ef7f2c447fb3b6863e872f51085c4579f');
const pilotArteryModels = arteries.models.filter(model => model.asset === pilotArteryAsset.path);
assert.deepEqual(pilotArteryModels.map(model => [model.id, ...model.sourceParts.map(part => part.fmaId)]).sort(), [
  ['CV-067', 'FMA22691'],
  ['CV-069', 'FMA22733'],
  ['CV-071', 'FMA22797'],
]);
const femaleDirectory = await readJson('female-reference/manifest.json');
const femaleIds = new Set(femaleDirectory.models.map(model => model.id));
const femaleReference = await checkLayer('female-reference', femaleIds, { frame: 'HRA-VHFemale-native-metres' });
assert.equal(femaleReference.kind, 'native-reference');
assert.equal(femaleReference.defaultVisible, false);
assert.equal(femaleReference.models.filter(model => model.asset === 'hra-female-native.glb').length, 16);
for (const asset of femaleReference.assets) {
  assert.equal(asset.registrationStatus, 'native-reference-only', asset.path);
  assert.equal(asset.frame, femaleReference.frame, asset.path);
}
for (const model of femaleReference.models) {
  assert.match(model.id, /^HRA-/);
  assert.equal(model.registration, 'native-reference-only', model.id);
  assert.ok(!organsById.has(model.id) && !arteryIds.has(model.id), model.id);
}

const organModels = new Map(organs.models.map(model => [model.id, model]));
for (const [overviewId, side, first, count] of [['ORG-LUNG-R', '右', 35, 10], ['ORG-LUNG-L', '左', 45, 8]]) {
  const overview = organModels.get(overviewId);
  const group = organs.overviewGroups.find(entry => entry.overviewId === overviewId);
  const memberIds = Array.from({ length: count }, (_, index) => `RE-${String(first + index).padStart(3, '0')}`);
  assert.deepEqual(group?.memberIds.filter(id => memberIds.includes(id)), memberIds, overviewId);
  assert.equal(overview?.side, side, overviewId);
  for (const id of memberIds) {
    const segment = organModels.get(id);
    assert.equal(segment?.asset, overview.asset, id);
    assert.equal(segment.side, side, id);
    assert.equal(segment.sourceParts.length, ['RE-045', 'RE-050'].includes(id) ? 2 : 1, id);
    assert.ok(segment.sourceParts.every(part => overview.sourceParts.some(source => source.sourceNode === part.sourceNode)), id);
  }
}

const reviewManifest = await readJson('delivery-review/manifest.json');
const reviewIds = new Set(reviewManifest.models.map(model => model.id));
const deliveryReview = await checkLayer('delivery-review', reviewIds, {
  allowNodeMapping: true, frame: 'source-frames',
});
assert.equal(deliveryReview.kind, 'delivery-review');
assert.equal(deliveryReview.defaultVisible, false);
assert.equal(deliveryReview.overlayCompatible, false);
const releasedTaskIds = new Set([
  ...organs.models.map(model => model.id),
  ...arteries.models.map(model => model.id),
  ...femaleReference.models.flatMap(model => model.taskIds ?? []),
]);
const previewTaskIds = new Set();
for (const model of deliveryReview.models) {
  assert.ok(model.taskIds.length, model.id);
  assert.equal(model.id, `B-${model.taskIds[0]}`);
  if (model.taskIds.length > 1) {
    assert.equal(model.registration, 'native-review', model.id);
    assert.equal(model.representation, 'atlas-location-reference', model.id);
  }
  for (const taskId of model.taskIds) {
    assert.match(taskId, /^[A-Z]{2}-\d{3}$/);
    assert.ok(!releasedTaskIds.has(taskId) && !previewTaskIds.has(taskId), `Duplicate preview for ${taskId}`);
    assert.ok(model.aliases.includes(taskId), model.id);
    previewTaskIds.add(taskId);
  }
  assert.ok(['review-pending', 'native-review'].includes(model.registration), model.id);
  const source = deliveryReview.supplementarySources[model.sourceKey];
  assert.ok(source?.license && source.attribution, model.id);
}
for (const asset of deliveryReview.assets) {
  assert.match(asset.sourceGlbSha256, /^[a-f0-9]{64}$/);
  assert.ok(asset.batchId && asset.license);
}
const detailsById = new Map([...organs.models, ...deliveryReview.models, ...femaleReference.models].map(model => [model.id, model]));
for (const group of organs.overviewGroups) {
  const referenceIds = new Map((group.referenceMembers ?? []).map(member => [member.taskId, member.modelId]));
  assert.equal(referenceIds.size, group.referenceMembers?.length ?? 0, group.id);
  assert.ok([...referenceIds].every(([taskId, modelId]) => group.memberIds.includes(taskId)
    && detailsById.get(modelId)?.taskIds?.includes(taskId)), group.id);
  assert.ok(group.memberIds.every(taskId => detailsById.has(referenceIds.get(taskId) ?? taskId)), group.id);
  assert.ok(group.internalMemberIds?.length && group.internalMemberIds.every(id => group.memberIds.includes(id)), group.id);
  assert.ok(group.internalDefaultIds?.every(id => group.internalMemberIds.includes(id) && !referenceIds.has(id)) ?? true, group.id);
  assert.ok(group.internalIndependentIds?.every(id => group.internalMemberIds.includes(id) && !referenceIds.has(id)) ?? true, group.id);
  if (group.outsideSet) {
    const { memberIds } = group.outsideSet;
    assert.ok(memberIds.length && new Set(memberIds).size === memberIds.length, group.id);
    assert.ok(memberIds.every(id => group.memberIds.includes(id)
      && !group.internalMemberIds.includes(id) && !referenceIds.has(id) && organModels.has(id)), group.id);
  }
  for (const [aggregate, children] of Object.entries(group.internalComposites ?? {})) {
    assert.ok(group.internalMemberIds.includes(aggregate), group.id);
    assert.ok(new Set(children).size === children.length && !children.includes(aggregate), group.id);
    assert.ok(children.every(id => group.internalMemberIds.includes(id)), group.id);
  }
  if (group.insideSets) {
    const sections = group.insideSets;
    assert.equal(new Set(sections.map(section => section.id)).size, sections.length, group.id);
    for (const section of sections) {
      assert.ok(section.memberIds.length && section.memberIds.every(id => group.internalMemberIds.includes(id)), section.id);
      assert.ok(section.defaultIds.length && section.defaultIds.every(id => section.memberIds.includes(id)), section.id);
      for (const [aggregate, children] of Object.entries(section.composites ?? {})) {
        assert.ok(section.memberIds.includes(aggregate) && children.every(id => id !== aggregate && section.memberIds.includes(id)), section.id);
      }
    }
    const listed = sections.flatMap(section => section.memberIds);
    assert.deepEqual([...new Set(listed)].sort(), [...group.internalMemberIds].sort(), group.id);
  }
}
assert.ok(organs.models.filter(model => model.sectionOnly).every(model =>
  organs.overviewGroups.some(group => group.outsideSet?.memberIds.includes(model.id)
    || group.insideSets?.some(section => section.memberIds.includes(model.id)))));

const liverExteriorIds = organs.overviewGroups.find(group => group.id === 'liver').outsideSet.memberIds;
assert.deepEqual(liverExteriorIds, ['I', 'II', 'III', 'IVA', 'IVB', 'V', 'VI', 'VII', 'VIII']
  .map(segment => `HRA-LIVER-${segment}`));
const liverExteriorModels = liverExteriorIds.map(id => organModels.get(id));
assert.ok(liverExteriorModels.every(model => model.sectionOnly && model.registration === 'section-display-only'));
assert.equal(new Set(liverExteriorModels.map(model => model.asset)).size, 1);

const spinalPath = 'spinal-continuous/';
const spinal = await readJson(spinalPath + 'manifest.json');
const [spinalFields, spinalTracts] = await Promise.all([
  spinal.fieldsAsset, spinal.tractsAsset, spinal.meshAsset, spinal.contoursAsset,
].map(async asset => {
  const bytes = await readFile(new URL(spinalPath + asset.path, base));
  assert.equal(bytes.length, asset.byteLength, asset.path);
  assert.equal(createHash('sha256').update(bytes).digest('hex'), asset.sha256, asset.path);
  return bytes;
}));
const spinalMesh = await readGlb(spinalPath + spinal.meshAsset.path);
checkIds(spinalMesh, spinal.models.map(model => model.id));
const grid = spinal.grid;
const axialVoxels = grid.lateralCount * grid.anteriorCount;
const thresholdByte = spinal.fieldsAsset.thresholdByte;
assert.equal(spinal.sections.length, grid.sliceCount);
assert.equal(spinalFields.length, grid.sliceCount * axialVoxels * 2);
assert.equal(spinalTracts.length, grid.sliceCount * axialVoxels * 3);
assert.deepEqual(spinal.tractsAsset.channels.map(channel => channel.id),
  ['lateral-corticospinal-l', 'lateral-corticospinal-r', 'dorsal-columns']);
for (const [index, section] of spinal.sections.entries()) {
  assert.equal(section.sliceIndex, index);
  assert.equal(section.positionMm, index * grid.spacingMm[2]);
  assert.ok(spinal.segments.some(segment => section.segment === segment.id && index >= segment.fromSlice && index <= segment.toSlice));
  let hasCord = false, hasGray = false, hasWhite = false;
  const firstVoxel = index * axialVoxels;
  for (let voxel = firstVoxel; voxel < firstVoxel + axialVoxels; voxel++) {
    const cord = spinalFields[2 * voxel] >= thresholdByte;
    const gray = spinalFields[2 * voxel + 1] >= thresholdByte;
    hasCord ||= cord;
    hasGray ||= gray;
    hasWhite ||= cord && !gray;
    assert.ok(!gray || cord, index);
    if (!section.hasInterior) assert.equal(spinalTracts[3 * voxel] | spinalTracts[3 * voxel + 1] | spinalTracts[3 * voxel + 2], 0, index);
  }
  assert.ok(hasCord, index);
  assert.equal(hasGray, section.hasInterior, index);
  assert.ok(!section.hasInterior || hasWhite, index);
}
assert.equal(spinal.sections.filter(section => section.hasInterior).length, spinal.interiorCoverage.pairedSliceCount);

const organReferences = organs.models.filter(model => ['atlas-location-reference', 'anatomy-schematic', 'atlas-derived-region',
  'probabilistic-template-section', 'anatomy-scaffold-reference', 'native-source-section',
  'native-lumen-mri-reference', 'ct-colonography-lumen-reference'].includes(model.representation)).length;
console.log(`Verified ${spinal.sections.length} continuous spinal slices, ${spinal.interiorCoverage.pairedSliceCount} paired gray/white masks and ${spinal.tractsAsset.channels.length} tract probability fields.`);
const boneRegistration = await readJson('skeleton-z-registration.json', archived);
assert.equal(boneRegistration.referenceSha256, skeletonHash);
assert.deepEqual(extraBones.models.map(item => item.id), boneRegistration.items.map(item => item.id));
const nativeOssicles = await readJson('ossicles/manifest.json', archived);
const nativeOssicleAsset = nativeOssicles.assets[0];
const nativeOssiclePath = `ossicles/${nativeOssicleAsset.path}`;
const nativeOssicleBytes = await readFile(new URL(nativeOssiclePath, archived));
assert.equal(nativeOssicles.frame, 'Z-Anatomy-FBX-native-metres');
assert.equal(createHash('sha256').update(nativeOssicleBytes).digest('hex'), nativeOssicleAsset.sha256);
checkIds(await readGlb(nativeOssiclePath, archived), boneRegistration.ossicles.map(item => item.id));
assert.ok(joints.models.some(item => item.id === 'JT-081'), 'Previously verified right interosseous membrane is missing');
assert.ok(skin.partition.assignedExactlyOnce);
assert.equal(skin.partition.introducedUnmatchedEdgeCount, 0);
assert.equal(skin.partition.generatedTriangleCount, 0);
assert.equal(skin.models.reduce((total, model) => total + model.triangleCount, 0), skin.partition.sourceTriangleCount);
console.log(`Verified ${skeletonIds.length + extraBones.coverage.available}/${directory.length} bones, ${availableMuscles.size}/${muscleDirectory.length} muscles, ${joints.coverage.available}/${jointIds.size} joints and connective tissues, ${skin.coverage.available}/${skinIds.size} regional skin meshes, ${arteries.coverage.available}/${arteries.coverage.planned} registered blood vessels, ${organs.models.length}/${organs.coverage.planned} organ models including ${organReferences} reference representations, ${femaleReference.coverage.available} native-frame references and ${deliveryReview.coverage.available} delivery previews.`);
