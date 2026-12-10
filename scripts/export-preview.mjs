import { readFile, writeFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { layerDirectories, spinalDataDirectory, spinalEmbeddedIds } from '../src/layer-assets.js';

const dist = new URL('../dist/', import.meta.url);
const document = await readFile(new URL('index.html', dist), 'utf8');
const entry = document.match(/<script\b[^>]*\bsrc="([^"]+)"[^>]*><\/script>/);
const sheet = document.match(/<link\b[^>]*\brel="stylesheet"[^>]*\bhref="([^"]+)"[^>]*>/);
if (!entry || !sheet) throw new Error('The build must include a script and a stylesheet.');

const [script, css, mesh, embeddedSpinal, ...embeddedLayers] = await Promise.all([
  readFile(new URL(entry[1], dist), 'utf8'),
  readFile(new URL(sheet[1], dist), 'utf8'),
  readFile(new URL('anatomy/skeleton/full-skeleton.glb', dist)),
  embedSpinalAssets(),
  ...Object.entries(layerDirectories).map(async ([layer, directory]) => {
    const base = new URL(`anatomy/${directory}/`, dist);
    let manifest;
    try {
      manifest = JSON.parse(await readFile(new URL('manifest.json', base), 'utf8'));
    } catch (error) {
      if (error.code === 'ENOENT' && layer !== 'muscle') return [];
      throw error;
    }
    const meshes = await Promise.all(manifest.assets.map(async ({ path }) => {
      const asset = await readFile(new URL(path, base));
      return `  <script type="application/octet-stream" id="embedded-${layer}-model-${path}">data:model/gltf-binary;base64,${asset.toString('base64')}</script>`;
    }));
    const data = JSON.stringify(manifest).replaceAll('<', '\\u003C');
    return [`  <script type="application/json" id="embedded-${layer}-manifest">${data}</script>`, ...meshes];
  }),
]);

async function embedSpinalAssets() {
  const base = new URL(`anatomy/${spinalDataDirectory}/`, dist);
  const manifest = JSON.parse(await readFile(new URL('manifest.json', base), 'utf8'));
  const binaryAssets = await Promise.all([
    [spinalEmbeddedIds.fields, manifest.fieldsAsset, 'application/octet-stream'],
    [spinalEmbeddedIds.mesh, manifest.meshAsset, 'model/gltf-binary'],
    [spinalEmbeddedIds.tracts, manifest.tractsAsset, 'application/octet-stream'],
  ].filter(([, asset]) => asset).map(async ([id, asset, mime]) => {
    const bytes = await readFile(new URL(asset.path, base));
    return `  <script type="application/octet-stream" id="${id}">data:${mime};base64,${bytes.toString('base64')}</script>`;
  }));
  const data = JSON.stringify(manifest).replaceAll('<', '\\u003C');
  return [`  <script type="application/json" id="${spinalEmbeddedIds.manifest}">${data}</script>`, ...binaryAssets];
}

const html = document
  .replace(entry[0], () => `<script type="module">${script.replace(/<\/script/gi, '<\\/script')}</script>`)
  .replace(sheet[0], () => `<style>${css.replace(/<\/style/gi, '<\\/style')}</style>`)
  .replace('</body>', () => [
    `  <script type="application/octet-stream" id="embedded-model">data:model/gltf-binary;base64,${mesh.toString('base64')}</script>`,
    ...embeddedLayers.flat(),
    ...embeddedSpinal,
    '  </body>',
  ].join('\n'));

const output = process.argv[2] || fileURLToPath(new URL('full-atlas.html', dist));
await writeFile(output, html, 'utf8');
console.log(`Offline preview saved to ${output}`);
