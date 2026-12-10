"""Register separately licensed BodyParts3D 3.0 muscle meshes to the atlas."""

import argparse
from array import array
import hashlib
import json
from math import hypot
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

from build_muscles import add_geometry, glb_bytes, model_document, read_mesh, select_triangles


ATTRIBUTION = ('BodyParts3D, Copyright© The Database Center for Life Science licensed by CC Attribution-Share Alike 2.1 Japan.')
SOURCE = {
    'name': 'BodyParts3D 3.0', 'license': 'CC BY-SA 2.1 JP',
    'licenseUrl': 'https://creativecommons.org/licenses/by-sa/2.1/jp/deed.en',
    'sourceUrl': 'https://dbarchive.biosciencedbc.jp/data/bodyparts3d/20110915/',
    'sourceArchiveUrl': 'https://dbarchive.biosciencedbc.jp/data/bodyparts3d/20110915/BodyParts3D_3.0_obj_99.zip',
    'sourceLicenseUrl': 'https://dbarchive.biosciencedbc.jp/data/bodyparts3d/20110915/README_e.html',
    'attribution': ATTRIBUTION,
    'changes': 'Converted source meshes to GLB and locally registered the meshes using matched anatomical bones.',
}


def load(path):
    return json.loads(path.read_text(encoding='utf8'))


def register_mesh(coords, normals, evidence, side):
    if 'sides' not in evidence:
        scale, translation = evidence['scale'], evidence['translationMetres']
        return [scale * value + translation[index % 3] for index, value in enumerate(coords)], normals

    matrix = evidence['sides'][side]['sourceToFrame']
    # read_mesh converts OBJ millimetres first. Express the registered matrix in that converted basis.
    axes = [(1000 * matrix[row], 1000 * matrix[row + 2], -1000 * matrix[row + 1]) for row in (0, 4, 8)]
    qualified_coords, qualified_normals = [], []
    for index in range(0, len(coords), 3):
        vertex = coords[index:index + 3]
        normal = normals[index:index + 3]
        rotated = [sum(a * b for a, b in zip(axis, normal)) for axis in axes]
        qualified_normals.extend(value / hypot(*rotated) for value in rotated)
        qualified_coords.extend(sum(a * b for a, b in zip(axis, vertex)) + matrix[offset]
                                for axis, offset in zip(axes, (3, 7, 11)))
    return qualified_coords, qualified_normals


def export(archive_path, catalog_path, reference_path, output, pack, region):
    export_pack(archive_path, catalog_path, load(reference_path), output, pack, region)


def export_pack(archive_path, catalog_path, evidence, output, pack, region):
    source_key, filename = f'bodyparts3d-3.0-{pack}', f'bodyparts3d-3.0-{pack}.glb'
    manifest_path = output / 'manifest.json'
    manifest = load(manifest_path)
    catalog = {row['id']: row for row in load(catalog_path)}
    with archive_path.open('rb') as data:
        archive_hash = hashlib.file_digest(data, 'sha256').hexdigest()
    if archive_hash != evidence['sourceArchiveSha256']:
        raise ValueError('BodyParts3D 3.0 archive does not match the registration reference')
    base_models = [row for row in manifest['models'] if row.get('sourceKey') != source_key]
    used_items = {row['id'] for row in base_models}
    used_sources = {}
    raw_meshes = {}
    document = model_document('A atlas registered BodyParts3D 3.0 muscle converter', ATTRIBUTION)
    binary = bytearray()
    models = []
    with ZipFile(archive_path) as archive:
        for definition in evidence['items']:
            item = catalog[definition['id']]
            if item['id'] in used_items or item['region'] != region or item['side'] != definition['side']:
                raise ValueError(f'Unexpected BodyParts3D 3.0 source assignment for {item["id"]}')
            used_items.add(item['id'])
            positions, normals, indices, sources = array('f'), array('f'), [], []
            for part in definition['sourceParts']:
                member = part['sourceFile']
                ranges = part.get('faceRanges')
                if PurePosixPath(member).stem != part['fmaId']:
                    raise ValueError(f'Unexpected BodyParts3D 3.0 element {member}')
                if member in used_sources and (not ranges or not used_sources[member]):
                    raise ValueError(f'{member} was already used as a whole mesh')
                if member not in raw_meshes:
                    raw = archive.read(member)
                    raw_meshes[member] = (read_mesh(raw.decode('utf-8-sig')), hashlib.sha256(raw).hexdigest())
                (coords, directions, triangles), source_hash = raw_meshes[member]
                if part.get('sourceSha256', source_hash) != source_hash:
                    raise ValueError(f'{member} does not match the source used to identify the subset')
                source_metadata = {key: value for key, value in part.items() if key != 'faceRanges'}
                if ranges:
                    used = used_sources.setdefault(member, [])
                    if any(start < old_end and old_start < end for start, end in ranges for old_start, old_end in used):
                        raise ValueError(f'{member} overlaps an already assigned subset')
                    used.extend(ranges)
                    source_metadata['sourceTriangleCount'] = len(triangles) // 3
                    coords, directions, triangles = select_triangles(coords, directions, triangles, ranges)
                else:
                    used_sources[member] = []
                if len(triangles) // 3 != part['triangleCount']:
                    raise ValueError(f'{member} does not match the source triangle count')
                registered, directions = register_mesh(coords, directions, evidence['registration'], item['side'])
                x = registered[::3]
                if item['side'] in ('左', '右') and (sum(x) > 0) != (item['side'] == '左'):
                    raise ValueError(f'{member} has an incompatible registered side')
                offset = len(positions) // 3
                positions.extend(registered)
                normals.extend(directions)
                indices.extend(index + offset for index in triangles)
                sources.append({**source_metadata, 'archive': 'BP3D-3.0', 'sourceSha256': source_hash})
            model = add_geometry(document, binary, item, filename, positions, normals, indices, sources)
            model.update(sourceKey=source_key, registration='regional-similarity')
            if 'registrationEvidence' in definition:
                model['registrationEvidence'] = definition['registrationEvidence']
            if 'description' in definition:
                model['description'] = definition['description']
            models.append(model)

    glb = glb_bytes(document, binary)
    asset = {'path': filename, 'region': region, 'sha256': hashlib.sha256(glb).hexdigest(), 'byteLength': len(glb),
             'modelCount': len(models), 'sourceKey': source_key}
    manifest['assets'] = [row for row in manifest['assets'] if row['path'] != filename] + [asset]
    manifest['models'] = sorted(base_models + models, key=lambda row: row['id'])
    manifest['coverage']['available'] = len(manifest['models'])
    manifest['coverage']['missing'] = manifest['coverage']['planned'] - len(manifest['models'])
    manifest.setdefault('supplementarySources', {})[source_key] = {
        **SOURCE, 'sourceArchiveSha256': archive_hash, 'registration': evidence['registration'],
    }
    (output / filename).write_bytes(glb)
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
    print(f'Registered {len(models)} muscle models in {filename}.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='Official BodyParts3D_3.0_obj_99.zip')
    parser.add_argument('--catalog', type=Path, default=Path('src/muscle-catalog.json'))
    parser.add_argument('--face-reference', type=Path, default=Path('reference/anatomy/muscle-bp3d3-face.json'))
    parser.add_argument('--foot-reference', type=Path, default=Path('reference/anatomy/muscle-bp3d3-foot.json'))
    parser.add_argument('--rib-reference', type=Path, default=Path('reference/anatomy/muscle-bp3d3-ribs.json'))
    parser.add_argument('--neck-reference', type=Path, default=Path('reference/anatomy/muscle-bp3d3-neck.json'))
    parser.add_argument('--output', type=Path, default=Path('public/anatomy/muscles'))
    args = parser.parse_args()
    export(args.archive, args.catalog, args.face_reference, args.output, 'face', '头颈')
    export(args.archive, args.catalog, args.foot_reference, args.output, 'foot', '盆带与下肢')
    export(args.archive, args.catalog, args.rib_reference, args.output, 'rib-interspaces', '胸腹与盆底')
    export(args.archive, args.catalog, args.neck_reference, args.output, 'neck', '头颈')
