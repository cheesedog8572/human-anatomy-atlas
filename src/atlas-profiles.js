import arteryCatalog from './artery-catalog.json';
import { bones as armBones } from './bones.js';
import fullMuscleCatalog from './muscle-catalog.json';
import { layerDirectories } from './layer-assets.js';
import skeletonCatalog from './skeleton-catalog.json';

const fullZoneDetails = [
  ['head', '头颈', 'Head and neck', ['脑颅骨', '面颅骨', '听小骨', '舌骨']],
  ['spine', '脊柱', 'Spine', ['颈椎', '胸椎', '腰椎', '脊柱（融合骨）']],
  ['chest', '胸廓', 'Thoracic cage', ['胸廓（骨性部分）', '肋骨']],
  ['upper-limbs', '上肢', 'Upper limbs', ['肩带', '上臂', '前臂', '腕骨', '掌骨', '指骨']],
  ['lower-limbs', '下肢', 'Lower limbs', ['髋带', '大腿', '膝部', '小腿', '跗骨', '跖骨', '趾骨']],
];
const fullZones = fullZoneDetails.map(([id, name, en, parents]) => ({
  id, name, en, collapsed: true, subgroups: parents.map(parent => [parent, parent]),
}));
const zoneByParent = new Map(fullZoneDetails.flatMap(([id, , , parents]) => parents.map(parent => [parent, id])));
const armDetails = new Map(armBones.map(bone => [bone.id, bone]));

const anatomyItems = skeletonCatalog.map(([itemId, sourceId, baseName, en, side, parent]) => {
  const local = armDetails.get(sourceId);
  return {
    id: sourceId || itemId,
    itemId,
    sourceId,
    baseName,
    name: side === '正中' ? baseName : `${side}${baseName}`,
    en,
    side: side === '正中' ? '正中' : `${side}侧`,
    zone: zoneByParent.get(parent),
    subgroup: parent,
    aliases: [baseName, ...(local?.aliases ?? [])],
    description: local?.description,
    hasMesh: sourceId !== null,
    loaded: sourceId !== null,
    layer: 'bone',
  };
});

export const fullSkeleton = {
  title: '全身骨骼',
  en: 'Human skeleton',
  items: anatomyItems,
  zones: fullZones,
  byId: new Map(anatomyItems.map(item => [item.id, item])),
  zoneById: new Map(fullZones.map(zone => [zone.id, zone])),
  modelIds: anatomyItems.filter(item => item.hasMesh).map(item => item.id),
  modelUrl: `${import.meta.env.BASE_URL}anatomy/skeleton/full-skeleton.glb`,
  description: '按头颈、脊柱、胸廓和四肢浏览，也可直接搜索骨名或编号。',
  sourceNote: '骨架以 BodyParts3D 4.0 成人参考网格为基础。胸骨的三个源网格作为一块骨定位。补充网格记录各自来源和局部对位依据。',
};

const regionNames = [
  ['head', '头颈', 'Head and neck'],
  ['spine', '背部', 'Back'],
  ['chest', '胸腹与盆底', 'Thoracoabdominal region and pelvic floor'],
  ['upper-limbs', '肩带与上肢', 'Shoulder girdle and upper limbs'],
  ['lower-limbs', '盆带与下肢', 'Pelvic girdle and lower limbs'],
];
const regionIds = new Map(regionNames.map(([id, name]) => [name, id]));
const reviewSystems = [
  ['NE', '神经系统', 'Nervous system'],
  ['SE', '感觉器官', 'Sensory organs'],
  ['CV', '心血管系统', 'Cardiovascular system'],
  ['LY', '淋巴与免疫系统', 'Lymphatic and immune systems'],
  ['RE', '呼吸系统', 'Respiratory system'],
  ['DI', '消化系统', 'Digestive system'],
  ['UR', '泌尿系统', 'Urinary system'],
  ['EN', '内分泌系统', 'Endocrine system'],
  ['RP', '生殖系统', 'Reproductive system'],
  ['IN', '皮肤及附属器', 'Integumentary system'],
  ['other', '其他结构', 'Other structures'],
];
const reviewSystemIds = new Set(reviewSystems.map(([id]) => id));
const heartOverview = {
  id: 'heart',
  label: '心脏',
  overviewId: 'ORG-HEART',
  memberIds: Array.from({ length: 17 }, (_, index) => `CV-${String(index + 25).padStart(3, '0')}`),
  region: '胸腹与盆底',
};

export function organOverviewGroups(manifest) {
  const byId = new Map([heartOverview, ...(manifest?.overviewGroups ?? [])].map(group => [group.id, group]));
  return [...byId.values()].map(group => ({
    ...group,
    zone: regionIds.get(group.region) ?? group.region,
    members: new Set(group.memberIds),
  }));
}
const extraCatalogs = import.meta.glob(['./joint-catalog.json', './skin-catalog.json', './organ-catalog.json'], { eager: true, import: 'default' });

function catalogRows(rows, layer) {
  return rows.map(row => ({
    id: row.id,
    itemId: layer === 'review' ? row.taskIds?.[0] ?? row.id : row.id,
    taskIds: layer === 'review' ? row.taskIds : undefined,
    baseName: row.nameZh,
    name: ['左', '右'].includes(row.side) && !row.nameZh.startsWith(row.side)
      ? `${row.side}${row.nameZh}` : row.nameZh,
    en: row.nameEn,
    side: ['左', '右'].includes(row.side) ? `${row.side}侧` : row.side,
    zone: regionIds.get(row.region) ?? row.region,
    subgroup: row.subgroup || row.region,
    aliases: [row.nameZh, ...(row.aliases ?? []), ...(row.taskIds ?? [])],
    description: row.description,
    layer,
  }));
}

const catalogs = {
  bone: fullSkeleton.items,
  muscle: catalogRows(fullMuscleCatalog, 'muscle'),
  joint: catalogRows(extraCatalogs['./joint-catalog.json'] ?? [], 'joint'),
  skin: catalogRows(extraCatalogs['./skin-catalog.json'] ?? [], 'skin'),
  artery: catalogRows(arteryCatalog, 'artery'),
  organ: catalogRows(extraCatalogs['./organ-catalog.json'] ?? [], 'organ'),
};
const femaleReferenceSections = { spine: ['中枢神经系统'], chest: ['女性生殖', '乳腺'] };
const layeredNames = ['头颈', '脊柱与背部', '胸腹与盆底', '上肢', '下肢'];

function withZones(profile, zones) {
  return { ...profile, zones, zoneById: new Map(zones.map(zone => [zone.id, zone])) };
}

const singleLayers = {
  bone: fullSkeleton,
  muscle: withZones({
    title: '全身肌肉', en: 'Human musculature', subject: '肌肉',
    description: '按部位浏览肌肉，也可直接搜索名称或编号。',
  }, zonesFor(['muscle'])),
  joint: withZones({
    title: '关节与结缔组织', en: 'Joints and connective tissue', subject: '关节与结缔组织',
    description: '按部位浏览关节、韧带、软骨和其他结缔组织。',
  }, zonesFor(['joint'])),
  skin: withZones({
    title: '区域皮肤', en: 'Regional skin surface', subject: '皮肤',
    description: '浏览同一人体外皮上划分的区域。可在叠加图层查看与骨骼和肌肉的相对位置。',
  }, zonesFor(['skin'])),
  artery: withZones({
    title: '全身血管', en: 'Blood vessels', subject: '血管',
    description: '按部位查看动脉和静脉目录。已有网格的血管可以定位，并与骨骼等图层叠加。',
  }, zonesFor(['artery']).filter(zone => zone.subgroups.length)),
  organ: {
    title: '器官与组织', en: 'Organs and tissues', subject: '器官与组织',
    description: '点击器官查看细部，也可按名称搜索。可与骨骼、血管一起看。',
  },
  female: withZones({
    title: '女性人体参考', en: 'Female anatomical reference', subject: '女性参考结构', reference: true,
    description: '按 Human Reference Atlas 女性体模的原始位置浏览生殖器官、乳腺和脊髓。',
  }, zonesFor(['female']).filter(zone => zone.subgroups.length)),
  review: {
    title: '交付预览', en: 'Delivered model preview', subject: '交付模型', reference: true, preview: true,
    description: '按系统浏览交付模型，点选一项即可独立查看。每个条目都标明配准或参考状态。',
  },
};

function zonesFor(layers, overviewGroups = []) {
  return regionNames.map(([id, name, en], index) => {
    const subgroups = layers.flatMap(layer => (catalogs[layer] ?? [])
      .filter(item => item.zone === id).map(item => item.subgroup));
    if (layers.includes('female')) subgroups.push(...(femaleReferenceSections[id] ?? []));
    if (layers.includes('organ')) {
      subgroups.push(...overviewGroups.filter(group => group.zone === id).map(group => group.label));
    }
    return {
      id, name: layers.length > 1 ? layeredNames[index] : name, en, collapsed: true,
      subgroups: [...new Set(subgroups)].map(group => [group, group]),
    };
  });
}

export function atlasProfile(layer, overlayLayers, overviewGroups = [], reviewItems = []) {
  if (layer === 'review') return withZones(singleLayers.review, reviewSystems.flatMap(([id, name, en]) => {
    const groups = [...new Set(reviewItems.filter(item => item.zone === id).map(item => item.subgroup))];
    return groups.length ? [{ id, name, en, collapsed: true, subgroups: groups.map(group => [group, group]) }] : [];
  }));
  if (layer === 'organ') return withZones(singleLayers.organ, zonesFor(['organ'], overviewGroups)
    .filter(zone => zone.subgroups.length));
  if (layer !== 'layered') return singleLayers[layer];
  return withZones({
    title: '全身图层叠加', en: 'Anatomy layers', subject: '结构',
    description: '选择需要同时显示的图层，浏览各结构的相对位置。',
  }, zonesFor(overlayLayers, overviewGroups));
}

export function layerCatalog(layer, manifest, loaded, overviewGroups = []) {
  const models = new Map((manifest?.models ?? []).map(row => [row.id, row]));
  const assets = new Map((manifest?.assets ?? []).map(row => [row.path, row]));
  const overviewItems = layer === 'organ' ? overviewGroups.map(group => {
    const existing = catalogs.organ.find(item => item.id === group.overviewId);
    return {
      ...existing,
      id: group.overviewId,
      itemId: group.overviewId,
      baseName: group.label,
      name: group.label,
      zone: group.zone,
      subgroup: group.label,
      side: existing?.side ?? '整体',
      aliases: [...(existing?.aliases ?? []), ...(group.aliases ?? []), group.label],
      layer: 'organ',
      overview: true,
      hasDetails: group.memberIds.some(id => models.get(id)?.asset) || Boolean(group.referenceMembers?.length),
    };
  }) : [];
  const overviewIds = new Set(overviewItems.map(item => item.id));
  let items = catalogs[layer];
  if (layer === 'organ') items = [...overviewItems, ...items.filter(item => !overviewIds.has(item.id))];
  if (singleLayers[layer]?.reference) items = catalogRows(manifest?.models ?? [], layer);
  return items.map(item => {
    const model = models.get(item.id);
    if (!model && layer === 'bone') return item;
    const sourceIds = [...new Set((model?.sourceParts ?? []).map(part => part.fmaId).filter(Boolean))];
    const firstPart = model?.sourceParts?.[0];
    const ownSource = manifest?.supplementarySources?.[model?.sourceKey];
    const creditedSource = manifest?.additionalSources?.find(source => source.sourceUrls?.includes(firstPart?.sourceUrl)
      || source.license === assets.get(model?.asset)?.license);
    const supplementarySource = ownSource ?? (creditedSource && { name: creditedSource.dataset, license: creditedSource.license });
    const detailStatus = model?.detailStatus ?? (model?.representation === 'anatomy-schematic' ? '建模参考'
      : model?.representation === 'atlas-derived-region' ? '源网格分区参考'
      : model?.registration === 'native-reference-only' ? '原位参考' : null);
    const locationReference = ['atlas-location-reference', 'anatomy-schematic', 'atlas-derived-region', 'atlas-landmark',
      'probabilistic-template-section', 'anatomy-scaffold-reference', 'native-source-section',
      'native-lumen-mri-reference', 'ct-colonography-lumen-reference'].includes(model?.representation)
      || model?.registration === 'native-reference-only';
    const reviewSystem = item.itemId.split('-')[0];
    const reviewStatus = layer === 'review' ? [
      model.reviewLabel || (locationReference ? '参考模型' : '配准待核'),
      model.registration === 'native-review' && '独立预览',
    ].filter(Boolean).join(' · ') : null;
    return {
      ...item,
      en: model?.nameEn || item.en,
      zone: layer === 'review' ? (reviewSystemIds.has(reviewSystem) ? reviewSystem : 'other') : item.zone,
      sourceId: sourceIds.join(' · '),
      sourceGroup: model?.sourceParts?.some(part => part.faceIndicesSha256 || part.triangleCount < part.wholeNodeTriangleCount),
      supplementarySource,
      locationReference,
      detailStatus,
      reviewStatus,
      registered: model?.registration === 'regional-similarity' || Boolean(model?.registration?.zWorldToBodyPartsGlbRows),
      aliases: [...item.aliases, ...sourceIds, reviewStatus].filter(Boolean),
      description: model?.description || item.description,
      asset: model?.asset,
      assetKey: model?.asset ? `${layer}/${model.asset}` : null,
      hasMesh: Boolean(model?.asset),
      loaded: loaded.has(item.id),
    };
  });
}

export async function loadLayerManifest(layer) {
  const embedded = document.getElementById(`embedded-${layer}-manifest`)?.textContent.trim();
  if (embedded) return JSON.parse(embedded);
  if (document.getElementById('embedded-model')) return { models: [] };
  const url = `${import.meta.env.BASE_URL}anatomy/${layerDirectories[layer]}/manifest.json`;
  const response = await fetch(url, { headers: { Accept: 'application/json' } });
  if ((layer === 'bone' || layer === 'review') && response.status === 404) return { models: [] };
  if (!response.ok) throw new Error(`Atlas manifest unavailable (${response.status}): ${layer}`);
  const manifest = await response.json();
  if (!Array.isArray(manifest.models)) throw new Error(`Atlas manifest has no model list: ${layer}`);
  return manifest;
}

export function layerModelUrl(layer, asset) {
  const embedded = document.getElementById(`embedded-${layer}-model-${asset}`)?.textContent.trim();
  return embedded || `${import.meta.env.BASE_URL}anatomy/${layerDirectories[layer]}/${encodeURIComponent(asset)}`;
}
