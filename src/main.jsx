import React, { useEffect, useMemo, useRef, useState } from 'react';
import { createRoot } from 'react-dom/client';
import {
  Activity, ArrowDownRight, ArrowLeft, Bone, ChevronDown, ChevronRight, CircleHelp, Crosshair,
  ExternalLink, Focus, GitFork, Heart, Layers3, Link2, Minus, Plus, RotateCcw, ScanLine, Search, X,
} from 'lucide-react';
import { atlasProfile, fullSkeleton, layerCatalog, layerModelUrl, loadLayerManifest, organOverviewGroups } from './atlas-profiles.js';
import { anatomyColor } from './anatomy-colors.js';
import { layerDirectories } from './layer-assets.js';
import { createViewer } from './viewer.js';
import { SpinalExplorer, SpinalInspector } from './spinal-explorer.jsx';
import './styles.css';

const views = [['front', '前面'], ['side', '侧面'], ['back', '后面']];
const layers = [
  ['bone', '骨骼', Bone], ['muscle', '肌肉', Activity], ['joint', '关节', Link2],
  ['skin', '皮肤', ScanLine], ['artery', '血管', GitFork], ['organ', '器官', Heart],
  ['layered', '叠加', Layers3],
];
const overlayChoices = layers.slice(0, -1);
const anatomyLayers = [...overlayChoices, ['female', '女性参考', Heart], ['review', '搜索', Search]];
const layerNames = new Map(anatomyLayers.map(([id, name]) => [id, name]));
const layerIcons = new Map(anatomyLayers.map(([id, , Icon]) => [id, Icon]));
const cutaways = [['axial', '横断'], ['coronal', '冠状'], ['sagittal', '矢状']];
const sourceUrl = 'https://dbarchive.biosciencedbc.jp/en/bodyparts3d/download.html';
const licenseUrl = 'https://dbarchive.biosciencedbc.jp/en/bodyparts3d/lic.html';

function normalize(value) {
  return value.normalize('NFKC').toLowerCase().replace(/[^\p{L}\p{N}]/gu, '');
}

function findItems(candidates, query, zoneById) {
  const key = normalize(query);
  if (!key) return candidates;
  return candidates.filter(bone => [
    bone.name, bone.en, bone.id, bone.itemId, bone.sourceId, ...bone.aliases,
    zoneById.get(bone.zone)?.name, zoneById.get(bone.zone)?.en, bone.subgroup,
  ].some(label => label && normalize(label).includes(key)));
}

function BoneRow({ bone, active, onChoose }) {
  const Icon = layerIcons.get(bone.layer) ?? Bone;
  let details = bone.hasMesh ? bone.en : '暂无可定位网格';
  if (bone.reviewStatus) details = `${bone.taskIds?.join(' / ') ?? bone.itemId} · ${bone.reviewStatus}`;
  else if (bone.detailStatus || bone.locationReference) details = bone.detailStatus ?? '位置参考';
  if (bone.overview) {
    details = [!bone.hasMesh && '参考入口', bone.hasDetails ? '查看细部' : '细部待补'].filter(Boolean).join(' · ');
  }
  return (
    <button className="bone-row" type="button" aria-pressed={active} onClick={() => onChoose(bone.id)}>
      <Icon size={15} aria-hidden="true" />
      <span className="bone-row-label"><strong>{bone.name}</strong><small>{details}</small></span>
      <ChevronRight className="bone-row-arrow" size={15} aria-hidden="true" />
    </button>
  );
}

function Catalog({ profile, layer, setLayer, overlayLayers, onToggleLayer, scope, setScope, query, setQuery, results, selectedId, onChoose, organGroup, organView, onOrganView, organSection, onOrganSection, spinalContinuous, onSpinalMode, onBackToOrgan, hasFemaleReference, hasDeliveryReview, organDirectoryPending }) {
  const [expanded, setExpanded] = useState({});
  const searchRef = useRef(null);
  const listing = bone => <BoneRow key={bone.id} bone={bone} active={bone.id === selectedId} onChoose={onChoose} />;
  const searchActive = Boolean(normalize(query));
  const locatable = results.filter(bone => bone.hasMesh).length;
  const subject = profile.subject ?? '骨骼';
  const unit = layer === 'bone' ? '块' : '项';
  return (
    <aside className="catalog" aria-label={`${subject}检索`}>
      <div className="catalog-controls">
        <div className="layer-switch" role="group" aria-label="解剖图层">
          {layers.map(([id, label, Icon]) => (
            <button type="button" key={id} aria-pressed={id === layer || (id === 'organ' && profile.reference)}
              onClick={() => setLayer(id)}>
              <Icon size={15} aria-hidden="true" />{label}
            </button>
          ))}
        </div>
        {layer === 'layered' && <div className="overlay-layers" role="group" aria-label="叠加图层">
          {overlayChoices.map(([id, label]) => <label key={id}>
            <input type="checkbox" checked={overlayLayers.includes(id)}
              disabled={overlayLayers.length === 1 && overlayLayers.includes(id)} onChange={() => onToggleLayer(id)} />{label}
          </label>)}
        </div>}
        {hasFemaleReference && layer === 'organ' && !organGroup && (
          <button type="button" className="organ-back" onClick={() => setLayer('female')}>
            <ChevronRight size={15} aria-hidden="true" />女性参考
          </button>
        )}
        {hasDeliveryReview && layer === 'organ' && !organGroup && (
          <button type="button" className="organ-back" onClick={() => {
            setLayer('review');
            searchRef.current?.focus();
          }}>
            <Search size={15} aria-hidden="true" />搜索
          </button>
        )}
        {profile.reference && (
          <button type="button" className="organ-back" onClick={() => setLayer('organ')}>
            <ArrowLeft size={15} aria-hidden="true" />返回器官图谱
          </button>
        )}
        {organGroup && <button type="button" className="organ-back" onClick={onBackToOrgan}>
          <ArrowLeft size={15} aria-hidden="true" />返回器官整体
        </button>}
        {organGroup?.internalMemberIds?.length > 0 && organGroup.internalMemberIds.length < organGroup.memberIds.length && (
          <div className="scope-tabs organ-detail-modes" role="group" aria-label="器官显示内容">
            <button type="button" aria-pressed={organView === 'inside'} onClick={() => onOrganView('inside')}>内部结构</button>
            <button type="button" aria-pressed={organView === 'regions'} onClick={() => onOrganView('regions')}>外形分区</button>
          </div>
        )}
        {organView === 'inside' && organGroup?.overviewId === 'NE-113' && (
          <div className="scope-tabs organ-detail-modes" role="group" aria-label="脊髓查看方式">
            <button type="button" aria-pressed={spinalContinuous} onClick={() => onSpinalMode(true)}>连续剖切</button>
            <button type="button" aria-pressed={!spinalContinuous} onClick={() => onSpinalMode(false)}>独立切片</button>
          </div>
        )}
        {!spinalContinuous && organView === 'inside' && organGroup?.insideSets?.length > 1 && (
          <div className="scope-tabs organ-detail-modes" role="group" aria-label="内部视图">
            {organGroup.insideSets.map(section => (
              <button key={section.id} type="button" aria-pressed={organSection?.id === section.id}
                onClick={() => onOrganSection(section.id)}>{section.label}</button>
            ))}
          </div>
        )}
        <form className="search-box" role="search" onSubmit={event => {
          event.preventDefault();
          if (results.length) onChoose(results[0].id);
        }}>
          <Search size={18} aria-hidden="true" />
          <input ref={searchRef} value={query} onChange={event => setQuery(event.target.value)}
            aria-label={`搜索${subject}`} placeholder={`搜索${subject}`}
            type="search" autoComplete="off" />
          {query && <button type="button" className="icon-button" title="清除搜索" aria-label="清除搜索" onClick={() => {
            setQuery('');
            searchRef.current?.focus();
          }}><X size={16} /></button>}
        </form>
        <div className="scope-tabs" data-layer={layer} aria-label="搜索范围" role="group">
          {[{ id: 'all', name: '全部' }, ...profile.zones].map(zone => (
            <button type="button" key={zone.id} aria-pressed={zone.id === scope} onClick={() => setScope(zone.id)}>{zone.name}</button>
          ))}
        </div>
      </div>
      <div className="catalog-list">
        {spinalContinuous && !searchActive ? (
          <>
            <div className="catalog-title"><h2>脊髓内部结构</h2></div>
            <p className="spinal-catalog-help">选择脊髓节段，或拖动切面。直接点击灰质、白质和可用的纤维束概率区域。</p>
          </>
        ) : <>
        <div className="catalog-title"><h2>{searchActive ? '搜索结果' : organGroup ? `${organGroup.label}细部` : '解剖目录'}</h2><span>{locatable === results.length ? results.length : `${locatable} / ${results.length}`} {unit}</span></div>
        {results.length === 0 ? (
          organDirectoryPending ? <p className="no-results" role="status">正在加载器官目录…</p> :
            <p className="no-results">{organGroup && !searchActive
              ? `${organGroup.label}细部待补。` : `当前范围内没有匹配的${subject}。`}</p>
        ) : searchActive || organGroup ? (
          results.map(listing)
        ) : (
          profile.zones.filter(zone => scope === 'all' || zone.id === scope).map(zone => {
            const zoneBones = results.filter(bone => bone.zone === zone.id);
            if (!zoneBones.length) return null;
            const folded = zone.collapsed && scope === 'all';
            const open = !folded || expanded[zone.id];
            return (
              <section key={zone.id} className="catalog-section">
                {folded ? (
                  <button type="button" className="catalog-disclosure" aria-expanded={Boolean(open)} onClick={() => setExpanded(current => ({ ...current, [zone.id]: !open }))}>
                    {open ? <ChevronDown size={15} /> : <ChevronRight size={15} />}{zone.name}<span>{zoneBones.length} {unit}</span>
                  </button>
                ) : <h3>{zone.name}</h3>}
                {open && (zone.subgroups ? zone.subgroups.map(([id, name]) => {
                  const rows = zoneBones.filter(bone => bone.subgroup === id);
                  return rows.length > 0 && <div key={id} className="hand-group"><h4>{name}</h4>{rows.map(listing)}</div>;
                }) : zoneBones.map(listing))}
              </section>
            );
          })
        )}
        </>}
      </div>
    </aside>
  );
}

function Inspector({ profile, bone, scope, isolated, onIsolate, onChoose, onClearSelection, ready, visibleItems, assetStatus, viewSource }) {
  const zone = bone ? profile.zoneById.get(bone.zone) : profile.zoneById.get(scope);
  const group = zone?.subgroups?.find(([id]) => id === bone?.subgroup)?.[1];
  const related = bone && visibleItems.find(other => other.id !== bone.id && other.layer === bone.layer
    && other.baseName === bone.baseName && other.side !== bone.side);
  const readyCount = visibleItems.filter(item => item.hasMesh).length;
  const previewSelection = profile.preview || bone?.layer === 'review' || (bone?.layer === 'female' && !profile.reference);
  const readyLabel = previewSelection ? '模型已加载' : bone?.locationReference ? '已定位参考' : '已锁定';
  const viewCredit = profile.preview ? '3D 模型 · 独立参考' : profile.reference ? '3D 模型 · Human Reference Atlas' : '3D 模型 · BodyParts3D';
  const credit = bone?.supplementarySource ?? viewSource;
  const missing = '该结构已收录，当前没有经核验的同空间网格。';
  return (
    <aside className="inspector" aria-label="结构详情">
      <div className="inspector-summary" aria-live="polite">
        <div className="selection-status">
          <span />{ready ? readyLabel : bone ? '已选结构' : '当前视图'}
          {bone && <button type="button" className="clear-selection" onClick={onClearSelection}>取消选中</button>}
        </div>
        <h2>{bone?.name ?? zone?.name ?? profile.title}</h2>
        <p className="english-name" lang="en">{bone?.en ?? zone?.en ?? profile.en}</p>
        <dl className="facts">
          {bone && <div><dt>侧别</dt><dd>{bone.side}</dd></div>}
          <div><dt>解剖层级</dt><dd>{[profile.title, zone?.name, group].filter(Boolean).join(' / ')}</dd></div>
          {bone?.itemId && <div><dt>{profile.reference && !profile.preview ? '参考编号' : '任务编号'}</dt><dd className="source-id">{bone.taskIds?.join(' / ') ?? bone.itemId}</dd></div>}
          {bone?.reviewStatus && <div><dt>预览状态</dt><dd>{bone.reviewStatus}{!profile.preview && !bone.reviewStatus.includes('独立预览') ? ' · 独立预览' : ''}</dd></div>}
          {bone?.detailStatus && <div><dt>模型类型</dt><dd>{bone.detailStatus}</dd></div>}
          {bone?.sourceId && <div><dt>{bone.sourceGroup ? '源肌群编号' : '图谱编号'}</dt><dd className="source-id">{bone.sourceId}</dd></div>}
          {bone?.supplementarySource && <div><dt>模型来源</dt><dd>{bone.supplementarySource.name}{bone.registered ? ' · 局部配准' : ''}</dd></div>}
          {!bone && <div><dt>{profile.preview ? '可预览' : profile.reference ? '参考结构' : '可定位'}</dt><dd>{readyCount} / {visibleItems.length} 项</dd></div>}
        </dl>
        <div className="anatomy-description">
          <h3>{bone ? '结构信息' : '浏览模型'}</h3>
          <p>{bone ? (bone.hasMesh ? bone.description ?? `属于${group ?? zone?.name ?? profile.title}。` : missing) : profile.description}</p>
          {bone?.sourceGroup && <p>按骨骼位置从源肌群分离，保留对应的原始网格。</p>}
          {bone?.asset && !bone.loaded && <p role="status">{assetStatus === 'error' ? '网格载入失败。' : '正在加载网格…'}</p>}
        </div>
      </div>
      {bone?.hasMesh && !previewSelection && <button type="button" className="isolate-button" aria-pressed={isolated} disabled={!ready} onClick={onIsolate}>
        {isolated ? <Layers3 size={17} /> : <Focus size={17} />}
        {isolated ? (profile === fullSkeleton ? '恢复周围骨骼' : '恢复周围结构') : '单独显示'}
      </button>}
      {related && <div className="related"><h3>同一部位</h3><BoneRow bone={related} active={false} onChoose={onChoose} /></div>}
      <div className="model-credit">{credit
        ? `${credit.name} / ${credit.license}`
        : viewCredit}</div>
    </aside>
  );
}

function App() {
  const [layer, setLayer] = useState('bone');
  const [overlayLayers, setOverlayLayers] = useState(['bone', 'muscle', 'joint']);
  const [scope, setScope] = useState('all');
  const [organGroupId, setOrganGroupId] = useState(null);
  const [organView, setOrganView] = useState('inside');
  const [organSectionId, setOrganSectionId] = useState(null);
  const [spinalReference, setSpinalReference] = useState(false);
  const [spinalCurrent, setSpinalCurrent] = useState(null);
  const [query, setQuery] = useState('');
  const [selectedId, setSelectedId] = useState(null);
  const [focusId, setFocusId] = useState(null);
  const [hover, setHover] = useState(null);
  const [isolated, setIsolated] = useState(false);
  const [orientation, setOrientation] = useState('front');
  const [cutaway, setCutaway] = useState({ enabled: false, plane: 'coronal', depth: 50, flipped: false });
  const [loading, setLoading] = useState(true);
  const [loadError, setLoadError] = useState(false);
  const [manifests, setManifests] = useState({});
  const [manifestErrors, setManifestErrors] = useState(new Set());
  const [loadedIds, setLoadedIds] = useState(new Set());
  const [assetStates, setAssetStates] = useState(new Map());
  const host = useRef(null);
  const viewer = useRef(null);
  const callout = useRef(null);
  const sourceDialog = useRef(null);
  const pickBone = useRef(null);
  const catalogForPicking = useRef(fullSkeleton.byId);
  const requestedAssets = useRef(new Set());
  const selection = useRef(selectedId);
  const overviews = useMemo(() => organOverviewGroups(manifests.organ), [manifests.organ]);
  const groupsByOverview = useMemo(() => new Map(overviews.map(group => [group.overviewId, group])), [overviews]);
  const groupsByMember = useMemo(() => new Map(overviews.flatMap(group => group.memberIds.map(id => [id, group]))), [overviews]);
  const supersededRegions = useMemo(() => new Set(overviews.flatMap(group => group.outsideSet
    ? group.memberIds.filter(id => !group.internalMemberIds.includes(id) && !group.outsideSet.memberIds.includes(id))
    : [])), [overviews]);
  const supplementarySources = [...new Map(Object.values(manifests)
    .flatMap(manifest => [
      ...Object.values(manifest.supplementarySources ?? {}),
      ...(manifest.additionalSources ?? []).map(source => ({ ...source, name: source.dataset, sourceUrl: source.sourceUrls?.[0] })),
    ])
    .map(source => [source.sourceArchiveUrl ?? source.sourceUrl, source])).values()];
  const catalogs = useMemo(() => Object.fromEntries(anatomyLayers.map(([id]) =>
    [id, layerCatalog(id, manifests[id], loadedIds, overviews)])), [manifests, loadedIds, overviews]);
  const profile = useMemo(() => atlasProfile(layer, overlayLayers, overviews, catalogs.review),
    [layer, overlayLayers, overviews, catalogs.review]);
  const allItems = useMemo(() => Object.values(catalogs).flat(), [catalogs]);
  const itemsById = useMemo(() => new Map(allItems.map(item => [item.id, item])), [allItems]);
  const activeLayers = useMemo(() => layer === 'layered' ? overlayLayers : [layer], [layer, overlayLayers]);
  const organDirectoryPending = activeLayers.includes('organ') && !manifests.organ && !manifestErrors.has('organ');
  const activeItems = useMemo(() => activeLayers
    .filter(id => id !== 'organ' || !organDirectoryPending)
    .flatMap(id => catalogs[id]), [activeLayers, catalogs, organDirectoryPending]);
  const organGroup = activeLayers.includes('organ') ? overviews.find(group => group.id === organGroupId) : null;
  const spinalContinuous = organGroup?.overviewId === 'NE-113' && organView === 'inside' && !spinalReference;
  const organSection = organGroup?.insideSets?.find(section => section.id === organSectionId) ?? organGroup?.insideSets?.[0];
  const organInsideView = organSection?.view ?? organGroup?.insideView;
  const scopedItems = useMemo(() => activeItems.filter(item => !supersededRegions.has(item.id)
    && (scope === 'all' || item.zone === scope)), [activeItems, scope, supersededRegions]);
  const organDetails = useMemo(() => {
    if (!organGroup) return null;
    const references = new Map((organGroup.referenceMembers ?? []).map(member => [member.taskId, itemsById.get(member.modelId)]));
    return organGroup.memberIds.filter(id => !supersededRegions.has(id))
      .map(id => references.get(id) ?? itemsById.get(id)).filter(Boolean);
  }, [itemsById, organGroup, supersededRegions]);
  const visibleOrganDetails = useMemo(() => {
    if (!organGroup?.internalMemberIds?.length) return organDetails;
    const ownership = new Map((organGroup.referenceMembers ?? []).map(({ taskId, modelId }) => [modelId, taskId]));
    const internal = new Set(organGroup.internalMemberIds);
    const section = organView === 'inside' ? organSection : organGroup.outsideSet;
    const sectionMembers = section ? new Set(section.memberIds) : null;
    return organDetails.filter(item => {
      const memberId = ownership.get(item.id) ?? item.id;
      return internal.has(memberId) === (organView === 'inside') && (!sectionMembers || sectionMembers.has(memberId));
    });
  }, [organDetails, organGroup, organView, organSection]);
  const visibleItems = useMemo(() => scopedItems.filter(item => {
    if (item.layer !== 'organ') return true;
    return !organGroup && !groupsByMember.has(item.id);
  }), [scopedItems, groupsByMember, organGroup]);
  const renderableItems = useMemo(() => {
    if (spinalContinuous) return [];
    if (layer === 'review') return visibleItems.filter(item => item.id === selectedId);
    if (!visibleOrganDetails) return visibleItems;
    const reference = visibleOrganDetails.find(item => item.layer !== 'organ' && item.id === selectedId);
    if (organView === 'inside' && organGroup?.nativeInterior && (!reference || reference.layer === 'female')) {
      const native = visibleOrganDetails.filter(item => item.layer === 'female' && item.hasMesh);
      if (native.length) return native;
    }
    if (reference) return [reference];
    const primary = visibleOrganDetails.filter(item => item.layer === 'organ' && item.hasMesh);
    if (!primary.length) {
      const firstReference = visibleOrganDetails.find(item => item.hasMesh);
      return firstReference ? [firstReference] : [];
    }
    const defaultIds = organSection?.defaultIds ?? organGroup?.internalDefaultIds;
    const composites = organSection?.composites ?? organGroup?.internalComposites;
    if (organView === 'inside' && defaultIds?.length) {
      const selectedDetail = primary.find(item => item.id === selectedId);
      const defaults = primary.filter(item => defaultIds.includes(item.id));
      if (!selectedDetail) return defaults;
      if (!composites || organGroup.internalIndependentIds?.includes(selectedId)) return [selectedDetail];
      const representedBySelection = composites[selectedId] ?? [];
      return [selectedDetail, ...defaults.filter(item => item.id !== selectedId
        && !representedBySelection.includes(item.id)
        && !composites[item.id]?.includes(selectedId))];
    }
    return primary;
  }, [layer, organGroup, organView, organSection, visibleOrganDetails, selectedId, visibleItems, spinalContinuous]);
  const scopedModelIds = useMemo(() => renderableItems.filter(item => item.hasMesh && item.loaded).map(item => item.id), [renderableItems]);
  const scopeAssets = useMemo(() => {
    const loadable = activeLayers.includes('skin') ? [...renderableItems, ...catalogs.skin] : renderableItems;
    return [...new Map(loadable.filter(item => item.assetKey)
      .map(item => [item.assetKey, { key: item.assetKey, layer: item.layer, file: item.asset }])).values()];
  }, [activeLayers, catalogs.skin, renderableItems]);
  const assetMaps = useMemo(() => {
    const assets = new Map();
    for (const [layerId, manifest] of Object.entries(manifests)) {
      for (const model of manifest.models) {
        const key = `${layerId}/${model.asset}`;
        if (!assets.has(key)) assets.set(key, { ids: new Map(), colors: new Map() });
        const { ids, colors } = assets.get(key);
        ids.set(model.nodeId ?? model.id, model.id);
        const colorLayer = layerId === 'review' ? model.colorLayer ?? 'organ' : layerId;
        const colorModel = layerId === 'review' ? { ...model, id: model.taskIds?.[0] ?? model.id } : model;
        colors.set(model.id, anatomyColor(colorLayer, colorModel));
      }
    }
    return assets;
  }, [manifests]);
  const selected = itemsById.get(selectedId);
  const scopeZone = profile.zoneById.get(scope);
  const searchableItems = normalize(query) ? organDetails ?? scopedItems : visibleOrganDetails ?? visibleItems;
  const results = findItems(searchableItems, query, profile.zoneById);
  const viewTitle = organGroup ? `${organGroup.label}细部` : scopeZone?.name ?? profile.title;
  const ready = !loading && !loadError;
  const selectedReady = ready && selected?.hasMesh && selected.loaded;
  const skinReady = Boolean(manifests.skin?.models.length) && catalogs.skin.every(item => !item.hasMesh || item.loaded);
  const loadingAssets = activeLayers.some(id => !manifests[id] && !manifestErrors.has(id))
    || scopeAssets.some(asset => !['ready', 'error'].includes(assetStates.get(asset.key)));
  const failedAssets = activeLayers.some(id => manifestErrors.has(id))
    || scopeAssets.some(asset => assetStates.get(asset.key) === 'error');

  function changeOrganGroup(id) {
    const next = overviews.find(group => group.id === id);
    const nextInsideView = next?.insideSets?.[0]?.view ?? next?.insideView;
    if (nextInsideView || organInsideView) changeOrientation(nextInsideView ?? 'front');
    setOrganGroupId(id);
    setOrganView('inside');
    setOrganSectionId(null);
    setSpinalReference(false);
    setSpinalCurrent(null);
    setCutaway(current => current.enabled ? { ...current, enabled: false } : current);
  }

  function changeOrientation(direction) {
    setOrientation(direction);
    setHover(null);
    viewer.current?.setView(direction);
  }

  function showOrganView(nextView) {
    if (nextView === organView) return;
    setOrganView(nextView);
    setQuery('');
    setCutaway(current => current.enabled ? { ...current, enabled: false } : current);
    if (organInsideView) changeOrientation(nextView === 'inside' ? organInsideView : 'front');
    clearSelection();
  }

  function showOrganSection(id) {
    if (id === organSection?.id) return;
    const nextInsideView = organGroup.insideSets.find(section => section.id === id)?.view ?? organGroup.insideView;
    setOrganSectionId(id);
    setQuery('');
    setCutaway(current => current.enabled ? { ...current, enabled: false } : current);
    clearSelection();
    if (nextInsideView || organInsideView) changeOrientation(nextInsideView ?? 'front');
  }

  function showSpinalMode(continuous) {
    setSpinalReference(!continuous);
    setSpinalCurrent(null);
    setQuery('');
    clearSelection();
    if (!continuous) changeOrientation('axial');
  }

  function showLayer(nextLayer) {
    if (nextLayer === layer) return;
    const nextProfile = atlasProfile(nextLayer, overlayLayers, overviews, catalogs.review);
    if (profile.reference || nextProfile.reference) setQuery('');
    setLayer(nextLayer);
    if (scope !== 'all' && !nextProfile.zoneById.has(scope)) setScope('all');
    if (organGroup) {
      changeOrganGroup(null);
      clearSelection();
    }
    setHover(null);
    setIsolated(false);
    if (selected && (nextLayer !== 'layered' ? selected.layer !== nextLayer : !overlayLayers.includes(selected.layer))) clearSelection();
  }

  function toggleOverlayLayer(id) {
    const enabled = overlayLayers.includes(id);
    if (enabled && overlayLayers.length === 1) return;
    setOverlayLayers(enabled ? overlayLayers.filter(value => value !== id) : [...overlayLayers, id]);
    setHover(null);
    if (organGroup) {
      changeOrganGroup(null);
      clearSelection();
    } else if (enabled && selected?.layer === id) clearSelection();
  }

  function showScope(nextScope) {
    if (organGroup) {
      changeOrganGroup(null);
      clearSelection();
    } else if (nextScope === scope && !focusId && scopedModelIds.length) {
      viewer.current?.focus(scopedModelIds);
    }
    setScope(nextScope);
    setHover(null);
    setIsolated(false);
    setFocusId(null);
    if (nextScope !== 'all' && selected?.zone !== nextScope) setSelectedId(null);
  }

  function clearSelection() {
    setSelectedId(null);
    setFocusId(null);
    setIsolated(false);
    setHover(null);
  }

  function returnToOrganOverview() {
    const overview = itemsById.get(organGroup?.overviewId);
    changeOrganGroup(null);
    setQuery('');
    clearSelection();
    if (overview?.hasMesh) setFocusId(overview.id);
  }

  function chooseBone(id) {
    if (id === null) {
      clearSelection();
      return;
    }
    const bone = itemsById.get(id);
    if (!bone) return;
    const overview = bone.layer === 'organ' && groupsByOverview.get(id);
    if (overview) {
      changeOrganGroup(overview.id);
      setQuery('');
      clearSelection();
      return;
    }
    const group = bone.layer === 'organ' ? groupsByMember.get(id) : undefined;
    if (group && group.id !== organGroupId) {
      changeOrganGroup(group.id);
      setQuery('');
    }
    const referenceId = group?.referenceMembers?.find(member => member.taskId === id)?.modelId;
    const target = (referenceId && itemsById.get(referenceId)) || bone;
    const targetGroup = group ?? organGroup;
    if (targetGroup?.internalMemberIds?.length) {
      const memberId = targetGroup.referenceMembers?.find(member => member.modelId === target.id)?.taskId ?? id;
      setOrganView(targetGroup.internalMemberIds.includes(memberId) ? 'inside' : 'regions');
      if (targetGroup.overviewId === 'NE-113') setSpinalReference(true);
      const matchingSection = targetGroup.insideSets?.find(section => section.memberIds.includes(memberId));
      if (matchingSection) {
        setOrganSectionId(matchingSection.id);
        const nextInsideView = matchingSection.view ?? targetGroup.insideView;
        if ((targetGroup.id !== organGroupId || matchingSection.id !== organSection?.id || organView !== 'inside')
            && (nextInsideView || organInsideView)) changeOrientation(nextInsideView ?? 'front');
      }
    }
    setSelectedId(target.id);
    setHover(null);
    if (target.id !== selectedId) setIsolated(false);
    if (target.hasMesh) {
      // Repeat selection also refocuses an object after manually orbiting or zooming.
      if (focusId === target.id && target.loaded) viewer.current?.focus([target.id]);
      setFocusId(target.id);
    } else {
      setIsolated(false);
      setFocusId(null);
    }
  }

  useEffect(() => {
    pickBone.current = chooseBone;
    catalogForPicking.current = itemsById;
  });

  useEffect(() => {
    const element = host.current;
    const modelUrl = document.getElementById('embedded-model')?.textContent.trim() || fullSkeleton.modelUrl;
    function showError(error) {
      setLoadError(true);
      setLoading(false);
      console.error(error);
    }
    try {
      viewer.current = createViewer(element, {
        modelUrl,
        onHover: (id, point) => {
          const bone = catalogForPicking.current.get(id);
          setHover(bone && point ? { bone, x: Math.min(point.x, element.clientWidth - 143), y: point.y } : null);
        },
        onSelect: id => pickBone.current?.(id),
        onReady: ids => {
          const loaded = new Set(ids);
          if (loaded.size !== fullSkeleton.modelIds.length || fullSkeleton.modelIds.some(id => !loaded.has(id))) {
            showError(new Error('Bone model and catalog IDs do not match.'));
          } else {
            setLoading(false);
          }
        },
        onError: showError,
        onFrame: () => {
          const label = callout.current;
          if (!label) return;
          const point = selection.current && viewer.current?.project(selection.current);
          label.hidden = !point;
          if (!point) return;
          const flip = point.x > element.clientWidth - 130;
          label.dataset.flip = String(flip);
          label.style.left = `${point.x}px`;
          label.style.top = `${point.y}px`;
        },
      });
    } catch (error) {
      showError(error);
    }
    return () => viewer.current?.dispose?.();
  }, []);

  useEffect(() => {
    let live = true;
    for (const id of Object.keys(layerDirectories)) {
      loadLayerManifest(id).then(data => {
        if (live) setManifests(previous => ({ ...previous, [id]: data }));
      }).catch(() => {
        if (live) setManifestErrors(previous => new Set([...previous, id]));
      });
    }
    return () => { live = false; };
  }, []);

  useEffect(() => {
    if (!ready || !viewer.current) return;
    const activeViewer = viewer.current;
    for (const asset of scopeAssets) {
      if (requestedAssets.current.has(asset.key)) continue;
      requestedAssets.current.add(asset.key);
      setAssetStates(previous => new Map(previous).set(asset.key, 'loading'));
      const { ids: expectedIds, colors } = assetMaps.get(asset.key);
      activeViewer.addModel(layerModelUrl(asset.layer, asset.file), expectedIds, colors).then(ids => {
        if (viewer.current !== activeViewer || !ids.length) return;
        setLoadedIds(previous => new Set([...previous, ...ids]));
        setAssetStates(previous => new Map(previous).set(asset.key, 'ready'));
      }).catch(error => {
        if (viewer.current !== activeViewer) return;
        setAssetStates(previous => new Map(previous).set(asset.key, 'error'));
        console.warn(error);
      });
    }
  }, [ready, scopeAssets, assetMaps]);

  useEffect(() => {
    if (ready) viewer.current?.setIsolated(isolated && selectedReady ? [selectedId] : scopedModelIds);
  }, [ready, isolated, selectedReady, selectedId, scopedModelIds]);

  useEffect(() => {
    if (ready) viewer.current?.setSkinReady(skinReady);
  }, [ready, skinReady]);

  useEffect(() => {
    if (ready) viewer.current?.setCutaway(cutaway, scopedModelIds);
  }, [cutaway, ready, scopedModelIds]);

  const focusInScope = focusId ? scopedModelIds.includes(focusId) : false;
  const focusScopeIds = focusId ? null : scopedModelIds;
  useEffect(() => {
    if (!ready) return;
    if (focusId) {
      if (focusInScope) viewer.current?.focus([focusId]);
    } else if (focusScopeIds.length) {
      viewer.current?.focus(focusScopeIds);
    }
  }, [ready, focusId, focusInScope, focusScopeIds]);

  useEffect(() => {
    selection.current = selectedReady ? selectedId : null;
    viewer.current?.setHighlight(selection.current, hover?.bone.id ?? null);
  }, [selectedReady, selectedId, hover?.bone.id]);

  function toggleIsolation() {
    const nextIsolated = !isolated;
    setIsolated(nextIsolated);
    setHover(null);
    setFocusId(selectedId);
  }

  function resetView() {
    changeOrientation(organView === 'inside' ? organInsideView ?? 'front' : 'front');
    setCutaway(current => ({ ...current, enabled: false }));
    setFocusId(isolated ? selectedId : null);
  }

  return (
    <>
      <header className="topbar">
        <button type="button" className="brand" title="返回全景" onClick={() => {
          showScope('all');
          clearSelection();
        }}>
          <span className="brand-icon"><Crosshair size={19} /></span>人体图谱
        </button>
        <nav className="breadcrumbs" aria-label="当前解剖位置">
          <span>{profile.reference ? '器官' : layerNames.get(layer) ?? '解剖图层'}</span><ChevronRight size={13} />
          <button type="button" onClick={() => showScope('all')} aria-current={scope === 'all' ? 'location' : undefined}>{profile.title}</button>
          {scopeZone && <><ChevronRight size={13} /><span aria-current="location">{scopeZone.name}</span></>}
        </nav>
        <button type="button" className="source-button" onClick={() => sourceDialog.current.showModal()}><CircleHelp size={16} />数据来源</button>
      </header>
      <main className="atlas">
        <Catalog profile={profile} layer={layer} setLayer={showLayer} overlayLayers={overlayLayers} onToggleLayer={toggleOverlayLayer} scope={scope} setScope={showScope}
          query={query} setQuery={setQuery} results={results} selectedId={selectedId} onChoose={chooseBone}
          organGroup={organGroup} organView={organView} onOrganView={showOrganView} onBackToOrgan={returnToOrganOverview} hasFemaleReference={Boolean(manifests.female?.models.length)}
          organSection={organSection} onOrganSection={showOrganSection}
          spinalContinuous={spinalContinuous} onSpinalMode={showSpinalMode}
          hasDeliveryReview={Boolean(manifests.review?.models.length)} organDirectoryPending={organDirectoryPending} />
        <section className="viewport" aria-label={`${viewTitle}三维模型`}>
          <div className="model-host" ref={host} hidden={spinalContinuous} />
          {spinalContinuous ? <SpinalExplorer onInspect={setSpinalCurrent} /> : <>
          <div className="viewport-inset" aria-hidden="true"><i/><i/><i/><i/></div>
          <div className="viewport-heading">
            <h1>{viewTitle}</h1>
            {!organGroup && <p lang="en">{scopeZone?.en ?? profile.en}</p>}
            {organView === 'inside' && (organSection?.caption || organGroup?.sectionLabel)
              && <p>{organSection?.caption ?? organGroup.sectionLabel}</p>}
            {organView === 'regions' && organGroup?.outsideSet?.caption && <p>{organGroup.outsideSet.caption}</p>}
          </div>
          <div className="view-controls" role="group" aria-label="模型观察方向">
            {[...views, ...(organInsideView === 'axial' ? [['axial', '横断']] : [])]
              .map(([id, label]) => <button key={id} type="button" aria-pressed={orientation === id}
                disabled={!ready} onClick={() => changeOrientation(id)}>{label}</button>)}
          </div>
          {selectedReady && <div ref={callout} className="selected-callout" aria-hidden="true" hidden><span>{selected.name}</span></div>}
          {hover && <div className="hover-label" role="tooltip" style={{ left: Math.max(4, hover.x) + 12, top: Math.max(40, hover.y) - 35 }}>{hover.bone.name}<span lang="en">{hover.bone.en}</span></div>}
          {loading && <div className="model-message" role="status">正在加载三维模型…</div>}
          {loadError && <div className="model-message" role="alert">模型加载失败。请检查资源文件和浏览器 WebGL 支持。</div>}
          {ready && loadingAssets && <div className="layer-message" role="status">正在加载图层网格…</div>}
          {ready && !loadingAssets && failedAssets && <div className="layer-message" role="alert">部分图层网格未能载入，可继续查看目录。</div>}
          {ready && !loadingAssets && !failedAssets && !scopedModelIds.length && (
            <div className="model-message" role="status">{profile.preview ? '点选目录条目加载模型。' :
              organGroup ? `${organGroup.label}细部暂无可显示模型。` : '此范围暂无可定位网格。'}</div>
          )}
          <div className="viewport-footer">
            {cutaway.enabled && <div className="cutaway-controls" role="group" aria-label="剖切设置">
              <label>切面<select value={cutaway.plane} onChange={event => setCutaway({ ...cutaway, plane: event.target.value })}>
                {cutaways.map(([id, label]) => <option key={id} value={id}>{label}</option>)}
              </select></label>
              <label>深度<input type="range" min="0" max="100" value={cutaway.depth}
                onChange={event => setCutaway({ ...cutaway, depth: Number(event.target.value) })} /></label>
              <button type="button" aria-pressed={cutaway.flipped} onClick={() => setCutaway({ ...cutaway, flipped: !cutaway.flipped })}>翻转</button>
            </div>}
            <div className="zoom-controls" role="group" aria-label="视图缩放">
              <button type="button" title="放大" aria-label="放大" disabled={!ready} onClick={() => viewer.current?.zoom(1.25)}><Plus size={19} /></button>
              <button type="button" title="缩小" aria-label="缩小" disabled={!ready} onClick={() => viewer.current?.zoom(0.8)}><Minus size={19} /></button>
              <button type="button" title="重置视图" aria-label="重置视图" disabled={!ready} onClick={resetView}><RotateCcw size={16} /></button>
              <button type="button" className="cutaway-toggle" aria-pressed={cutaway.enabled} disabled={!ready || !scopedModelIds.length}
                onClick={() => { setHover(null); setCutaway({ ...cutaway, enabled: !cutaway.enabled }); }}><ScanLine size={15} />剖切</button>
            </div>
            <p>拖动旋转 · 滚动缩放 · 点击选中</p>
          </div>
          </>}
        </section>
        {spinalContinuous ? <SpinalInspector current={spinalCurrent} /> :
          <Inspector profile={profile} bone={selected} scope={scope} visibleItems={visibleOrganDetails ?? visibleItems} isolated={isolated}
          ready={selectedReady} onIsolate={toggleIsolation} onChoose={chooseBone} onClearSelection={clearSelection}
          viewSource={organView === 'regions' && organGroup?.outsideSet ? visibleOrganDetails[0]?.supplementarySource : null}
          assetStatus={assetStates.get(selected?.assetKey)} />}
      </main>
      <dialog className="sources-dialog" ref={sourceDialog} aria-labelledby="sources-title">
        <header><h2 id="sources-title">数据来源</h2><form method="dialog"><button className="icon-button" aria-label="关闭数据来源"><X size={20} /></button></form></header>
        <p>{fullSkeleton.sourceNote}</p>
        {anatomyLayers.map(([id, name]) => {
          const items = catalogs[id];
          if (id === 'female') return <p key={id}>女性参考含 {items.length} 项，可在器官入口打开。</p>;
          if (id === 'review') return <p key={id}>搜索入口含 {items.length} 项参考结构。各条目独立显示，详情记录配准与来源状态。</p>;
          const meshes = items.filter(item => item.hasMesh && !item.locationReference).length;
          const locationReferences = items.filter(item => item.locationReference).length;
          return <p key={id}>{name}目录含 {items.length} 项，其中 {meshes} 项有可定位网格{locationReferences > 0 && `，另有 ${locationReferences} 项位置参考`}。</p>;
        })}
        <p lang="en">BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International.</p>
        <div className="source-links">
          <a href={sourceUrl} target="_blank" rel="noreferrer"><ArrowDownRight size={15} /> BodyParts3D 官方数据 <ExternalLink size={13} /></a>
          <a href={licenseUrl} target="_blank" rel="noreferrer"><ArrowDownRight size={15} /> 数据许可 <ExternalLink size={13} /></a>
        </div>
        {supplementarySources.map(source => (
          <section key={source.sourceArchiveUrl ?? source.sourceUrl}>
            <h3>{source.name} 补充网格</h3>
            <p lang="en">{source.attribution}</p>
            <p>{source.registrationNote ?? '原始网格和对位依据见各图层的资产清单。'}</p>
            <div className="source-links">
              <a href={source.sourceUrl} target="_blank" rel="noreferrer"><ArrowDownRight size={15} /> 来源档案 <ExternalLink size={13} /></a>
              <a href={source.licenseUrl} target="_blank" rel="noreferrer"><ArrowDownRight size={15} /> {source.license} <ExternalLink size={13} /></a>
            </div>
          </section>
        ))}
      </dialog>
    </>
  );
}

const appUrl = new URL(location.href);
if (['arm', 'layers'].includes(appUrl.searchParams.get('view'))) {
  appUrl.searchParams.delete('view');
  history.replaceState(null, '', appUrl);
}

createRoot(document.getElementById('root')).render(<App />);
