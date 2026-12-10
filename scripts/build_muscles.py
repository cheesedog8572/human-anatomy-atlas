"""Export the reviewed project muscle mappings from BodyParts3D 4.0."""

import argparse
from array import array
from contextlib import ExitStack
import csv
import hashlib
from itertools import islice
import json
from math import isfinite
from pathlib import Path, PurePosixPath
import struct
from zipfile import ZipFile

from build_skeleton import ARCHIVES, ARCHIVE_URL, ATTRIBUTION, COORDINATES, DOWNLOAD_URL, LICENSE_URL, add_accessor, index_archive
from build_upper_limb_soft_tissue import read_mesh


REGIONS = {
    '头颈': 'head-neck.glb',
    '背部': 'back.glb',
    '胸腹与盆底': 'thorax-abdomen-pelvis.glb',
    '肩带与上肢': 'upper-limbs.glb',
    '盆带与下肢': 'lower-limbs.glb',
}
SIDES = {'左': 'left', '右': 'right'}


def select_triangles(coords, directions, faces, ranges):
    vertex_map = {}
    selected_coords, selected_directions, selected_faces = [], [], []
    end_previous = -1
    for start, end in ranges:
        if not 0 <= start < end <= len(faces) // 3 or start < end_previous:
            raise ValueError(f'Invalid face range [{start}, {end})')
        end_previous = end
        for vertex_id in faces[start * 3:end * 3]:
            if vertex_id not in vertex_map:
                vertex_map[vertex_id] = len(vertex_map)
                offset = vertex_id * 3
                selected_coords.extend(coords[offset:offset + 3])
                selected_directions.extend(directions[offset:offset + 3])
            selected_faces.append(vertex_map[vertex_id])
    return selected_coords, selected_directions, selected_faces


class SourceSubsets:
    def __init__(self, archive, table):
        self.archive = archive
        self.files = {PurePosixPath(name).name: name for name in archive.namelist() if name.endswith('.obj')}
        self.cache = {}
        self.used_ranges = {}
        self.concepts = {}
        if table:
            with table.open(encoding='utf-8-sig', newline='') as source:
                for row in csv.DictReader(source, delimiter='\t'):
                    key = (row['concept id'], row['element file id'] + '.obj')
                    self.concepts[key] = row['name']

    def read(self, element, side):
        fma_id, filename = element['fmaId'], element['sourceFile']
        if (fma_id, filename) not in self.concepts:
            raise ValueError(f'{fma_id}/{filename} is missing from the official IS-A element table')
        if filename not in self.cache:
            raw_source = self.archive.read(self.files[filename])
            source = raw_source.decode('utf-8-sig')
            headers = dict(line[2:].split(' : ', 1) for line in islice(source.splitlines(), 15)
                           if line.startswith('# ') and ' : ' in line)
            if headers.get('File ID', '') + '.obj' != filename:
                raise ValueError(f'Source header does not identify {filename}')
            self.cache[filename] = (read_mesh(source), headers, hashlib.sha256(raw_source).hexdigest())
        (coords, directions, faces), headers, source_hash = self.cache[filename]
        if source_hash != element['sourceSha256']:
            raise ValueError(f'{filename} does not match the source used to identify the subsets')
        name = headers.get('English name') or self.concepts[(fma_id, filename)]
        source_side = set(name.lower().split()) & {'left', 'right'}
        if source_side and source_side != {SIDES[side]}:
            raise ValueError(f'{filename} identifies the opposite side: {name}')
        ranges = element['faceRanges']
        used = self.used_ranges.setdefault(filename, [])
        if any(start < old_end and old_start < end for start, end in ranges for old_start, old_end in used):
            raise ValueError(f'{filename} has triangles assigned to more than one structure')
        selected_coords, selected_directions, selected_faces = select_triangles(coords, directions, faces, ranges)
        if not selected_faces or any(coordinate * (1 if side == '左' else -1) <= 0 for coordinate in selected_coords[::3]):
            raise ValueError(f'{filename} has an empty selection or vertices outside the chosen side')
        used.extend(ranges)
        indices = array('I', (index for start, end in ranges for index in range(start, end)))
        if struct.pack('=I', 1)[0] != 1:
            indices.byteswap()
        selection_hash = hashlib.sha256(indices.tobytes()).hexdigest()
        if selection_hash != element['faceIndicesSha256']:
            raise ValueError(f'{filename} selected face indices do not match the recorded evidence')
        source_data = {
            'fmaId': fma_id, 'nameEn': name, 'archive': 'IS-A', 'sourceFile': filename,
            'representationId': headers.get('Representation ID') or None,
            'sourceTriangleCount': len(faces) // 3, 'triangleCount': len(selected_faces) // 3,
            'sourceSha256': source_hash, 'faceIndicesSha256': selection_hash,
        }
        return selected_coords, selected_directions, selected_faces, source_data


def find_element(fma_id, filename, side, archives, indexes):
    for archive_name, (by_file, by_fma) in indexes.items():
        candidates = by_fma.get(fma_id, [])
        if filename is not None:
            candidates = [by_file[filename]] if filename in by_file else []
        if not candidates:
            continue
        archive = archives[archive_name]
        contents = [(member, header, archive.read(member)) for member, header in candidates]
        if len(contents) > 1:
            primitives = {tuple(line for line in source.splitlines() if line.startswith((b'v ', b'vn ', b'f ')))
                          for _, _, source in contents}
            if len(primitives) != 1:
                raise ValueError(f'{fma_id} has multiple different geometries in {archive_name}')
        _, header, source = min(contents, key=lambda item: item[0].filename)
        if header['Concept ID'] != fma_id:
            raise ValueError(f'{filename} does not identify {fma_id} in {archive_name}')
        source_side = set(header['English name'].lower().split()) & {'left', 'right'}
        if side in SIDES and source_side != {SIDES[side]}:
            raise ValueError(f'{fma_id} has an incompatible source side: {header["English name"]}')
        if side not in SIDES and source_side:
            raise ValueError(f'{fma_id} is sided, but its catalog entry is not: {side}')
        coords, directions, faces = read_mesh(source.decode('utf-8-sig'))
        if side in SIDES:
            x = coords[::3]
            if (sum(x) / len(x) > 0) != (side == '左'):
                raise ValueError(f'{fma_id}: {header["File ID"]} geometry falls in the opposite half of the body')
        source_data = {
            'fmaId': fma_id,
            'nameEn': header['English name'],
            'archive': archive_name,
            'sourceFile': header['File ID'] + '.obj',
            'representationId': header['Representation ID'],
            'triangleCount': len(faces) // 3,
        }
        return coords, directions, faces, source_data
    raise ValueError(f'No official OBJ with Concept ID {fma_id}')


def add_model(document, binary, item, mapping, filename, archives, indexes, subsets):
    positions, normals, triangles, sources = array('f'), array('f'), [], []
    elements = mapping.get('elements', [{'fmaId': fma_id} for fma_id in mapping['fmaIds']])
    if {element['fmaId'] for element in elements} != set(mapping['fmaIds']):
        raise ValueError(f'{item["id"]} lists files for unexpected concepts')
    for element in elements:
        if 'faceRanges' in element:
            coords, directions, faces, source = subsets.read(element, item['side'])
        else:
            coords, directions, faces, source = find_element(element['fmaId'], element.get('sourceFile'), item['side'], archives, indexes)
        offset = len(positions) // 3
        positions.extend(coords)
        normals.extend(directions)
        triangles.extend(index + offset for index in faces)
        sources.append(source)

    model = add_geometry(document, binary, item, filename, positions, normals, triangles, sources)
    if 'registrationEvidence' in mapping:
        model['registrationEvidence'] = mapping['registrationEvidence']
    return model


def add_geometry(document, binary, item, filename, positions, normals, triangles, sources):
    if not positions or len(positions) != len(normals) or not all(map(isfinite, positions)):
        raise ValueError(f'{item["id"]} has invalid mesh coordinates')
    if not triangles or len(triangles) % 3 or not 0 <= min(triangles) <= max(triangles) < len(positions) // 3:
        raise ValueError(f'{item["id"]} has invalid mesh topology')
    position = add_accessor(document, binary, positions, 5126, 'VEC3', 34962, bounds=True)
    normal = add_accessor(document, binary, normals, 5126, 'VEC3', 34962)
    index_type, index_code = ('H', 5123) if max(triangles) < 65535 else ('I', 5125)
    index = add_accessor(document, binary, array(index_type, triangles), index_code, 'SCALAR', 34963)
    item_id = item['id']
    document['scenes'][0]['nodes'].append(len(document['nodes']))
    document['nodes'].append({'name': item_id, 'mesh': len(document['meshes']),
                              'extras': {'anatomyId': item_id, 'itemId': item_id, 'layer': 'muscle'}})
    document['meshes'].append({'name': item_id, 'primitives': [{
        'attributes': {'POSITION': position, 'NORMAL': normal}, 'indices': index, 'material': 0,
    }]})
    bounds = document['accessors'][position]
    return {
        **{key: item[key] for key in ('id', 'nameZh', 'nameEn', 'region', 'subgroup', 'side')},
        'nodeId': item_id,
        'asset': filename,
        'sourceParts': sources,
        'triangleCount': len(triangles) // 3,
        'vertexCount': len(positions) // 3,
        'bounds': {'min': bounds['min'], 'max': bounds['max']},
    }


def model_document(generator, attribution):
    return {
        'asset': {'version': '2.0', 'generator': generator, 'copyright': attribution},
        'scene': 0, 'scenes': [{'nodes': []}], 'nodes': [], 'meshes': [], 'bufferViews': [], 'accessors': [],
        'materials': [{'name': 'Muscle', 'pbrMetallicRoughness': {
            'baseColorFactor': [.45, .16, .12, 1], 'roughnessFactor': .78, 'metallicFactor': 0,
        }}],
    }


def glb_bytes(document, binary):
    document['buffers'] = [{'byteLength': len(binary)}]
    binary.extend(b'\0' * (-len(binary) % 4))
    data = json.dumps(document, ensure_ascii=False, separators=(',', ':')).encode('utf8')
    data += b' ' * (-len(data) % 4)
    header = struct.pack('<4s4I', b'glTF', 2, 28 + len(data) + len(binary), len(data), 0x4E4F534A)
    return header + data + struct.pack('<2I', len(binary), 0x004E4942) + binary


def export(catalog, source_map, archive_paths, output, isa_elements=None):
    by_id = {item['id']: item for item in catalog}
    expected_ids = {f'MU-{index:03d}' for index in range(1, len(catalog) + 1)}
    if len(catalog) < 412 or len(catalog) != len(by_id) or by_id.keys() != expected_ids:
        raise ValueError('Catalog must retain the 412 original IDs and use sequential supplemental IDs')
    if not source_map.keys() <= expected_ids:
        raise ValueError('Source map contains unknown muscle IDs')
    if any(not value['fmaIds'] or len(value['fmaIds']) != len(set(value['fmaIds'])) for value in source_map.values()):
        raise ValueError('Each muscle must contain a non-empty set of distinct FMA entries')

    assets, models, outputs = [], [], {}
    with ExitStack() as stack:
        archives = {name: stack.enter_context(ZipFile(path)) for name, path in archive_paths.items()}
        indexes = {name: index_archive(archive) for name, archive in archives.items()}
        subsets = SourceSubsets(archives['IS-A'], isa_elements)
        for region, filename in REGIONS.items():
            document = model_document('A atlas BodyParts3D muscle converter', ATTRIBUTION)
            binary = bytearray()
            region_models = [add_model(document, binary, item, source_map[item['id']], filename, archives, indexes, subsets)
                             for item in catalog if item['region'] == region and item['id'] in source_map]
            models.extend(region_models)
            if region_models:
                glb = glb_bytes(document, binary)
                outputs[filename] = glb
                assets.append({'path': filename, 'region': region, 'sha256': hashlib.sha256(glb).hexdigest(),
                               'modelCount': len(region_models), 'byteLength': len(glb)})

    if len(models) != len(source_map):
        raise ValueError('The catalog includes muscle regions without an asset name')
    source_archives = {}
    for name, path in archive_paths.items():
        with path.open('rb') as data:
            source_archives[name] = {'url': f'{ARCHIVE_URL}{ARCHIVES[name]}', 'sha256': hashlib.file_digest(data, 'sha256').hexdigest()}
    manifest = {
        'contractVersion': '1.0', 'owner': 'A', 'frame': 'BP3D4-GLB-v1',
        'dataset': 'BodyParts3D 4.0, 99% polygon-reduction distributions', 'license': 'CC BY 4.0',
        'attribution': ATTRIBUTION, 'sourceUrl': DOWNLOAD_URL, 'licenseUrl': LICENSE_URL,
        'sourceArchives': source_archives, 'coordinates': COORDINATES,
        'coverage': {'planned': len(catalog), 'available': len(models), 'missing': len(catalog) - len(models)},
        'assets': assets, 'models': models,
    }
    output.mkdir(parents=True, exist_ok=True)
    for filename, glb in outputs.items():
        (output / filename).write_bytes(glb)
    (output / 'manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
    print(f'Exported {len(models)}/{len(catalog)} muscle models to {output} in {len(assets)} GLBs.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('isa', type=Path, help='Official isa_BP3D_4.0_obj_99.zip')
    parser.add_argument('partof', type=Path, help='Official partof_BP3D_4.0_obj_99.zip')
    parser.add_argument('--catalog', type=Path, default=Path('src/muscle-catalog.json'))
    parser.add_argument('--source-map', type=Path, default=Path('reference/anatomy/muscle-source-map.json'))
    parser.add_argument('--isa-elements', type=Path, help='Official isa_element_parts.txt for subset provenance')
    parser.add_argument('--output', type=Path, default=Path('public/anatomy/muscles'))
    args = parser.parse_args()
    export(json.loads(args.catalog.read_text(encoding='utf8')), json.loads(args.source_map.read_text(encoding='utf8')),
           {'IS-A': args.isa, 'PART-OF': args.partof}, args.output, args.isa_elements)
