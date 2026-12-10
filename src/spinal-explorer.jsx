import React, { useEffect, useMemo, useRef, useState } from 'react';
import { createViewer } from './viewer.js';
import { spinalDataDirectory, spinalEmbeddedIds } from './layer-assets.js';

const paper = [242, 225, 192];
const gray = [133, 69, 83];
const outline = [160, 135, 111];
const tracts = {
  corticospinalLeft: ['左皮质脊髓侧束', 0, [47, 104, 120]],
  corticospinalRight: ['右皮质脊髓侧束', 1, [47, 104, 120]],
  posterior: ['双侧后索', 2, [75, 99, 139]],
};
const names = { white: '脊髓白质', gray: '脊髓灰质', outline: '脊髓轮廓',
  ...Object.fromEntries(Object.entries(tracts).map(([id, [name]]) => [id, name])) };
const tractThreshold = 64;
const modelIds = { outline: 'SPINAL-CORD-OUTLINE', gray: 'SPINAL-CORD-GRAY', white: 'SPINAL-CORD-WHITE' };
const colorById = new Map([[modelIds.outline, 0xcab89e], [modelIds.gray, 0x965165], [modelIds.white, 0xe4cb98]]);
const assetBase = `${import.meta.env.BASE_URL}anatomy/${spinalDataDirectory}/`;
const canvasSize = 416;
const clamp = (value, low, high) => Math.min(high, Math.max(low, value));

async function readSpinalAsset(id, name, read) {
  const embedded = id && document.getElementById(id)?.textContent.trim();
  const response = await fetch(embedded || `${assetBase}${name}`);
  if (!response.ok) throw new Error(`Unable to load spinal asset ${name}`);
  return response[read]();
}

let dataPromise;
function spinalData() {
  if (!dataPromise) {
    const embedded = document.getElementById(spinalEmbeddedIds.manifest)?.textContent;
    dataPromise = Promise.resolve().then(async () => {
      const data = embedded ? JSON.parse(embedded) : await readSpinalAsset(null, 'manifest.json', 'json');
      const buffer = await readSpinalAsset(spinalEmbeddedIds.fields, data.fieldsAsset.path, 'arrayBuffer');
      const fields = new Uint8Array(buffer);
      const { lateralCount, anteriorCount, sliceCount, spacingMm } = data.grid;
      if (data.sections.length !== sliceCount || fields.length !== lateralCount * anteriorCount * sliceCount * 2
        || spacingMm.length !== 3 || !spacingMm.every(value => value > 0)) {
        throw new Error('Spinal geometry does not match its source grid');
      }
      return { ...data, fields };
    }).catch(error => {
      dataPromise = undefined;
      throw error;
    });
  }
  return dataPromise;
}

function sample(data, x, a, index, channel, fields = data.fields, channels = 2) {
  const { lateralCount: nx, anteriorCount: na } = data.grid;
  if (x < 0 || a < 0 || x >= nx - 1 || a >= na - 1) return 0;
  const ix = Math.floor(x), ia = Math.floor(a);
  const lower = Math.floor(index), upper = Math.min(data.sections.length - 1, lower + 1);
  const row = nx * channels, stride = na * row;
  const offset = ia * row + ix * channels + channel;
  const u = x - ix, v = a - ia;
  function inSlice(sliceIndex) {
    const i = sliceIndex * stride + offset;
    const top = fields[i] * (1 - u) + fields[i + channels] * u;
    const bottom = fields[i + row] * (1 - u) + fields[i + row + channels] * u;
    return top * (1 - v) + bottom * v;
  }
  const lo = inSlice(lower);
  return lo + (inSlice(upper) - lo) * (index - lower);
}

function hasInterior(data, index) {
  return data.sections[Math.floor(index)].hasInterior && data.sections[Math.ceil(index)].hasInterior;
}

function axialProjection(data, x, y) {
  const { lateralCount: nx, anteriorCount: na, spacingMm } = data.grid;
  const width = (nx - 1) * spacingMm[0], height = (na - 1) * spacingMm[1];
  const extent = Math.max(width, height) * 1.14;
  return [(x - .5) * extent / spacingMm[0] + (nx - 1) / 2,
    (.5 - y) * extent / spacingMm[1] + (na - 1) / 2];
}

function tissueAt(data, index, x, y, tract, tractFields) {
  const [lateral, anterior] = axialProjection(data, x, y);
  const threshold = data.fieldsAsset.thresholdByte;
  if (sample(data, lateral, anterior, index, 0) < threshold) return null;
  if (!hasInterior(data, index)) return 'outline';
  if (sample(data, lateral, anterior, index, 1) >= threshold) return 'gray';
  if (tract && tractFields && sample(data, lateral, anterior, index, tracts[tract][1], tractFields, 3) >= tractThreshold) {
    return tract;
  }
  return 'white';
}

function paintSection(canvas, data, index, selected, tract, tractFields) {
  const context = canvas.getContext('2d');
  if (!context) return;
  const image = context.createImageData(canvasSize, canvasSize);
  const threshold = data.fieldsAsset.thresholdByte;
  const paired = hasInterior(data, index);
  const dominant = paired ? paper : outline;
  const activeTract = paired && tract && tractFields ? tracts[tract] : null;
  const baseOpacity = selected && selected !== 'white' && selected !== 'outline' ? .27 : 1;
  const grayOpacity = selected && selected !== 'gray' ? .27 : 1;
  for (let y = 0; y < canvasSize; y++) {
    for (let x = 0; x < canvasSize; x++) {
      const [lateral, anterior] = axialProjection(data, (x + .5) / canvasSize, (y + .5) / canvasSize);
      const outerField = sample(data, lateral, anterior, index, 0);
      const opacity = clamp(.5 + (outerField - threshold) / 7, 0, 1);
      if (!opacity) continue;
      const innerField = paired ? sample(data, lateral, anterior, index, 1) : 0;
      const grayFraction = clamp(.5 + (innerField - threshold) / 8, 0, 1);
      const probability = activeTract ? sample(data, lateral, anterior, index, activeTract[1], tractFields, 3) : 0;
      const tractWeight = (1 - grayFraction) * clamp((probability - tractThreshold) / 140, 0, .92)
        * (selected && selected !== tract ? .38 : 1);
      const grayWeight = grayFraction * grayOpacity;
      const whiteWeight = (1 - grayFraction - tractWeight) * baseOpacity;
      const opacitySum = whiteWeight + grayWeight + tractWeight;
      const edge = clamp(1 - Math.abs(outerField - threshold - 5) / 13, 0, 1) * .29;
      const pixel = (y * canvasSize + x) * 4;
      for (let color = 0; color < 3; color++) {
        image.data[pixel + color] = (dominant[color] * whiteWeight + gray[color] * grayWeight
          + (activeTract?.[2][color] ?? 0) * tractWeight)
          / opacitySum * (1 - edge);
      }
      image.data[pixel + 3] = opacity * opacitySum * 255;
    }
  }
  context.putImageData(image, 0, 0);
}

function longitudinalPath(data) {
  const { lateralCount: nx, anteriorCount: na, sliceCount } = data.grid;
  const threshold = data.fieldsAsset.thresholdByte;
  const right = [], left = [];
  for (let k = 0; k < sliceCount; k++) {
    let lo = na - 1, hi = 0;
    for (let a = 0; a < na; a++) {
      for (let x = 0; x < nx; x++) {
        if (data.fields[((k * na + a) * nx + x) * 2] >= threshold) {
          lo = Math.min(lo, a);
          hi = Math.max(hi, a);
        }
      }
    }
    const y = sliceCount - 1 - k;
    left.push(`${lo - .5},${y}`);
    right.push(`${hi + .5},${y}`);
  }
  return `M${left.join('L')}L${right.reverse().join('L')}Z`;
}

function SpinalVolume({ data, index, selected, onSelect }) {
  const host = useRef(null);
  const instance = useRef(null);
  const select = useRef(onSelect);
  const [ready, setReady] = useState(false);
  const [failed, setFailed] = useState(false);
  const [cut, setCut] = useState(false);
  select.current = onSelect;

  useEffect(() => {
    const embedded = document.getElementById(spinalEmbeddedIds.mesh)?.textContent.trim();
    let viewer;
    try {
      viewer = createViewer(host.current, {
        modelUrl: embedded || `${assetBase}${data.meshAsset.path}`,
        initialColors: colorById,
        onReady: () => setReady(true),
        onSelect: id => select.current(Object.keys(modelIds).find(key => modelIds[key] === id) ?? null),
        onError: () => setFailed(true),
      });
    } catch {
      setFailed(true);
      return;
    }
    instance.current = viewer;
    return () => {
      viewer.dispose();
      instance.current = null;
    };
  }, [data.meshAsset.path]);

  useEffect(() => {
    if (!ready) return;
    const viewer = instance.current;
    const paired = hasInterior(data, index);
    viewer.setIsolated(cut && paired ? [modelIds.white, modelIds.gray] : [modelIds.outline]);
    viewer.setCutaway({ enabled: cut, plane: 'axial', coordinate: index * data.grid.spacingMm[2] / 1000, flipped: true }, [modelIds.outline]);
    viewer.setHighlight(modelIds[selected] ?? null);
  }, [ready, data, index, selected, cut]);

  return (
    <div className="spinal-volume">
      <div className="spinal-volume-canvas" ref={host} />
      {failed ? <p role="alert">三维网格未能加载，仍可查看横断面。</p> :
        !ready && <p role="status">正在加载三维脊髓…</p>}
      <button type="button" className="spinal-volume-switch" aria-pressed={cut} onClick={() => setCut(value => !value)}>三维剖切</button>
    </div>
  );
}

export function SpinalExplorer({ onInspect }) {
  const [data, setData] = useState(null);
  const [failed, setFailed] = useState(false);
  const [index, setIndex] = useState(null);
  const [selected, setSelected] = useState(null);
  const [volume, setVolume] = useState(false);
  const [tract, setTract] = useState('');
  const [tractFields, setTractFields] = useState(null);
  const [tractError, setTractError] = useState(false);
  const canvas = useRef(null);
  const [hover, setHover] = useState(null);
  const profile = useMemo(() => data ? longitudinalPath(data) : null, [data]);

  useEffect(() => {
    let live = true;
    spinalData().then(result => {
      if (live) {
        setData(result);
        setIndex(result.segments.find(segment => segment.id === 'C5')?.midpointSlice ?? result.interiorCoverage.toSlice);
      }
    }).catch(() => { if (live) setFailed(true); });
    return () => { live = false; };
  }, []);

  const section = data && index !== null ? data.sections[Math.round(index)] : null;
  const paired = section && hasInterior(data, index);

  useEffect(() => {
    if (!tract || !data?.tractsAsset || tractFields) return;
    let live = true;
    readSpinalAsset(spinalEmbeddedIds.tracts, data.tractsAsset.path, 'arrayBuffer').then(buffer => {
      if (buffer.byteLength !== data.fields.length / 2 * 3) throw new Error('Tract fields do not match the spinal grid');
      if (live) setTractFields(new Uint8Array(buffer));
    }).catch(() => { if (live) setTractError(true); });
    return () => { live = false; };
  }, [tract, data, tractFields]);

  useEffect(() => {
    if (!section) return;
    if (canvas.current) paintSection(canvas.current, data, index, selected, tract, tractFields);
    onInspect({
      segment: section.segment, position: index * data.grid.spacingMm[2], paired, selected,
      spacing: data.grid.spacingMm[2], source: data.source, tract: paired ? tract : '',
    });
  }, [section, data, index, paired, selected, tract, tractFields, onInspect]);

  if (failed) return <p className="model-message" role="alert">连续脊髓数据未能加载，可切换到独立切片。</p>;
  if (!section) return <p className="model-message" role="status">正在加载连续脊髓图谱…</p>;

  const max = data.grid.sliceCount - 1;
  const pointerY = max - index;
  const position = index * data.grid.spacingMm[2];
  const lookup = (event) => {
    const rect = event.currentTarget.getBoundingClientRect();
    return tissueAt(data, index, (event.clientX - rect.left) / rect.width,
      (event.clientY - rect.top) / rect.height, tract, tractFields);
  };
  function jump(value) {
    const next = clamp(value, 0, max);
    setIndex(next);
    setHover(null);
    const nextPaired = hasInterior(data, next);
    if (nextPaired !== paired) setSelected(null);
  }
  const tissues = paired ? ['white', 'gray'] : ['outline'];
  return (
    <div className="spinal-explorer">
      <header className="spinal-explorer-heading">
        <div>
          <h1>脊髓全长剖切</h1>
          <p>PAM50 拉直模板 · 0.5 mm 源采样</p>
        </div>
        <button type="button" aria-pressed={volume} onClick={() => setVolume(value => !value)}>三维全长</button>
      </header>
      <div className={`spinal-section-area${volume ? ' spinal-section-area-volume' : ''}`}>
        {volume ? <SpinalVolume data={data} index={index} selected={selected} onSelect={setSelected} /> : (
          <div className="spinal-longitudinal">
            <span>头端</span>
            <div className="spinal-longitudinal-map">
              <svg viewBox={`-3 0 ${data.grid.anteriorCount + 6} ${max}`} preserveAspectRatio="none" aria-hidden="true">
                <path d={profile} fill="#c5b29c" />
                <rect x="-3" y={max - data.interiorCoverage.fromSlice} width={data.grid.anteriorCount + 6}
                  height={data.interiorCoverage.fromSlice} fill="#aa775a" opacity=".21" />
                <line x1="-3" x2={data.grid.anteriorCount + 3} y1={pointerY} y2={pointerY}
                  stroke="#a24d43" strokeWidth="2" vectorEffect="non-scaling-stroke" />
              </svg>
              <input type="range" className="spinal-vertical-slider" aria-label="沿脊髓全长移动切面"
                min="0" max={max} step="1" value={index} aria-valuetext={`${section.segment} 节段`}
                onChange={event => jump(Number(event.target.value))} />
            </div>
            <span>尾端</span>
            <small>纵向定位图</small>
          </div>
        )}
        <div className="spinal-axial">
          <div className="spinal-axial-heading">
            <strong>{section.segment} 节段</strong>
            <span>{paired ? '灰质与白质' : '源资料仅有外轮廓'}</span>
          </div>
          <figure className="spinal-section-figure">
            <div className="spinal-section-image">
            <span className="spinal-axis spinal-axis-front">前</span>
            <span className="spinal-axis spinal-axis-back">后</span>
            <span className="spinal-axis spinal-axis-right">右</span>
            <span className="spinal-axis spinal-axis-left">左</span>
            <canvas ref={canvas} width={canvasSize} height={canvasSize}
              aria-label={`${section.segment} 节段轴向切面`}
              onPointerMove={event => {
                const tissue = lookup(event);
                setHover(tissue);
                event.currentTarget.style.cursor = tissue ? 'pointer' : 'default';
              }}
              onPointerLeave={() => setHover(null)}
              onClick={event => setSelected(lookup(event))} />
            {hover && <span className="spinal-hover-label" role="tooltip">{names[hover]}</span>}
            </div>
          </figure>
          <div className="spinal-tissues" aria-label="点选切面结构" role="group">
            {tissues.map(tissue => (
              <button key={tissue} type="button" aria-pressed={selected === tissue}
                onClick={() => setSelected(value => value === tissue ? null : tissue)}>
                <i data-tissue={tissue} aria-hidden="true" />{names[tissue]}
              </button>
            ))}
          </div>
          {data.tractsAsset && paired && (
            <label className="spinal-segment">白质束概率
              <select value={tract} onChange={event => {
                setTract(event.target.value);
                setTractError(false);
                setSelected(null);
              }}>
                <option value="">关闭</option>
                {Object.entries(tracts).map(([id, [name]]) => <option key={id} value={id}>{name}</option>)}
              </select>
            </label>
          )}
          {tractError && <p role="status">白质束数据暂不可用。</p>}
        </div>
      </div>
      <footer className="spinal-explorer-controls">
        <label className="spinal-segment">脊髓节段
          <select value={section.segment} onChange={event => {
            const target = data.segments.find(segment => segment.id === event.target.value);
            if (target) jump(target.midpointSlice);
          }}>
            {data.segments.map(segment => <option key={segment.id} value={segment.id}>{segment.id}</option>)}
          </select>
        </label>
        <label className="spinal-position">切面位置 <output>{position.toFixed(1)} mm</output>
          <input type="range" aria-label="脊髓切面位置" min="0" max={max} step=".5" value={index}
            onChange={event => jump(Number(event.target.value))} />
        </label>
      </footer>
    </div>
  );
}

export function SpinalInspector({ current }) {
  if (!current) return <aside className="inspector" aria-label="脊髓结构详情"><h2>脊髓</h2></aside>;
  const { segment, position, paired, selected, spacing, source, tract } = current;
  return (
    <aside className="inspector spinal-inspector" aria-label="脊髓结构详情">
      <div className="inspector-summary" aria-live="polite">
        <div className="selection-status"><span />{selected ? '已选结构' : '当前切面'}</div>
        <h2>{selected ? names[selected] : `${segment} 节段`}</h2>
        <dl className="facts">
          <div><dt>脊髓节段</dt><dd>{segment}</dd></div>
          <div><dt>距模板尾端</dt><dd>{position.toFixed(1)} mm</dd></div>
          <div><dt>轴向采样</dt><dd>{spacing} mm</dd></div>
          <div><dt>结构覆盖</dt><dd>{paired ? '灰质与白质' : '仅外轮廓'}</dd></div>
        </dl>
        <h3>模型依据</h3>
        <p>PAM50 人群概率图谱。灰白质位于拉直的模板坐标，节段编号依据图谱。两张源切片之间以插值显示。</p>
        {tract && <p>白质束着色从约 25% 的图谱体素占比开始，表示模板中的概率分布。</p>}
        {!paired && (
          <p>距 PAM50 模板尾端约 20 mm 的切面缺少成对的灰白质分割，目前显示模板外轮廓。</p>
        )}
        <a href={source.paperUrl} target="_blank" rel="noreferrer">PAM50 论文</a>
      </div>
    </aside>
  );
}
