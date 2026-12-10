"""Convert selected BodyParts3D 4.0 IS-A OBJ assets to the A atlas frame."""

import argparse
import csv
import hashlib
import json
import math
import struct
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from zipfile import ZipFile


SOURCE = 'https://dbarchive.biosciencedbc.jp/data/bodyparts3d/LATEST/'
DATASET = 'BodyParts3D 4.0 IS-A, 99% polygon-reduction distribution'
ATTRIBUTION = 'BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International'
FRAME = 'BP3D4-GLB-v1'
MODEL_FILE = 'right-upper-limb-soft-tissue.glb'


@dataclass(frozen=True)
class Entry:
    item_id: str
    name: str
    name_en: str
    region: str
    parts: tuple[str, ...]
    description: str
    layer: str = 'muscle'


ENTRIES = (
    Entry('MU-200', '三角肌', 'Right deltoid', 'shoulder',
          ('FMA34680', 'FMA34682', 'FMA34684'), '三角肌覆于肩关节外侧，选中时显示锁骨部、肩峰部及肩胛冈部。'),
    Entry('MU-202', '冈上肌', 'Right supraspinatus', 'shoulder', ('FMA32544',),
          '位于肩胛冈上窝，肌腱向外经过肩关节上方。'),
    Entry('MU-204', '冈下肌', 'Right infraspinatus', 'shoulder', ('FMA32547',),
          '位于肩胛冈下窝，由肩胛骨后面向肱骨近端外侧延伸。'),
    Entry('MU-206', '小圆肌', 'Right teres minor', 'shoulder', ('FMA32553',),
          '沿肩胛骨外侧缘，位于冈下肌下方、大圆肌上方。'),
    Entry('MU-208', '大圆肌', 'Right teres major', 'shoulder', ('FMA32551',),
          '从肩胛骨下部延伸至肱骨近端，位置较小圆肌偏下。'),
    Entry('MU-210', '肩胛下肌', 'Right subscapularis', 'shoulder', ('FMA13414',),
          '覆盖肩胛骨肋面的肩胛下窝，肌腱向肱骨近端前方延伸。'),
    Entry('MU-212', '肱二头肌', 'Right biceps brachii', 'upper-arm', ('FMA37684', 'FMA37686'),
          '位于上臂前侧，选中时显示长头和短头的源网格。'),
    Entry('MU-214', '肱肌', 'Right brachialis', 'upper-arm', ('FMA37668',),
          '位于肱二头肌深面，从肱骨前面延伸至尺骨近端。'),
    Entry('MU-216', '喙肱肌', 'Right coracobrachialis', 'upper-arm', ('FMA37665',),
          '从肩胛骨喙突延伸至肱骨内侧。'),
    Entry('MU-218', '肱三头肌', 'Right triceps brachii', 'upper-arm', ('FMA37695', 'FMA37697', 'FMA37699'),
          '位于上臂后侧，选中时显示内侧头、外侧头和长头的源网格。'),
    Entry('MU-220', '肘肌', 'Right anconeus', 'upper-arm', ('FMA37705',),
          '小片肌位于肘后外侧，介于肱骨外上髁与尺骨近端之间。'),
    Entry('MU-222', '肱桡肌', 'Right brachioradialis', 'forearm', ('FMA38486',),
          '沿前臂桡侧走行，从肱骨外侧向桡骨远端延伸。'),
    Entry('MU-224', '旋前圆肌', 'Right pronator teres', 'forearm', ('FMA38560', 'FMA38562'),
          '位于近端前臂前侧，选中时显示肱骨头和尺骨头的源网格。'),
    Entry('MU-226', '桡侧腕屈肌', 'Right flexor carpi radialis', 'forearm', ('FMA38460',),
          '位于前臂掌侧偏桡侧，肌腱通向腕掌侧。'),
    Entry('MU-228', '掌长肌', 'Right palmaris longus', 'forearm', ('FMA38463',),
          '该成人参考体有此肌，位于前臂掌侧浅层。'),
    Entry('MU-240', '桡侧腕长伸肌', 'Right extensor carpi radialis longus', 'forearm', ('FMA38495',),
          '位于前臂桡侧伸肌群，近端起自肱骨外侧髁上嵴。'),
    Entry('MU-242', '桡侧腕短伸肌', 'Right extensor carpi radialis brevis', 'forearm', ('FMA38498',),
          '位于桡侧腕长伸肌附近，近端起自肱骨外上髁区。'),
    Entry('MU-250', '旋后肌', 'Right supinator', 'forearm', ('FMA38513',),
          '位于前臂近端深层，围绕桡骨近端。'),
    Entry('JT-081', '前臂骨间膜', 'Interosseous membrane of right forearm', 'forearm', ('FMA23707',),
          '连接桡骨与尺骨骨干之间的纤维性膜。', 'joint'),
)


def read_mesh(source):
    positions, normals, faces = [], [], []
    for line in source.splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] in ('v', 'vn'):
            x, y, z = map(float, fields[1:4])
            if fields[0] == 'v':
                positions.append((x * 0.001, z * 0.001, -y * 0.001))
            else:
                length = math.hypot(x, y, z)
                normals.append((x / length, z / length, -y / length))
        elif fields[0] == 'f':
            if len(fields) != 4:
                raise ValueError('Expected only triangles in the selected BodyParts3D OBJ.')
            faces.extend(fields[1:])

    coordinates, directions, indices, corners = [], [], [], {}
    for corner in faces:
        vertex, _, normal = corner.split('/')
        key = int(vertex) - 1, int(normal) - 1
        if key not in corners:
            corners[key] = len(coordinates) // 3
            coordinates.extend(positions[key[0]])
            directions.extend(normals[key[1]])
        indices.append(corners[key])
    if not indices or not all(map(math.isfinite, coordinates + directions)):
        raise ValueError('Missing or non-finite mesh coordinates.')
    return coordinates, directions, indices


def add_buffer(document, binary, values, component, shape, target, bounds=None):
    fmt, byte_size = {5125: ('I', 4), 5126: ('f', 4)}[component]
    document['bufferViews'].append({
        'buffer': 0, 'byteOffset': len(binary), 'byteLength': len(values) * byte_size, 'target': target,
    })
    accessor = {
        'bufferView': len(document['bufferViews']) - 1, 'componentType': component,
        'count': len(values) // (3 if shape == 'VEC3' else 1), 'type': shape,
    }
    if bounds:
        accessor.update(min=bounds[0], max=bounds[1])
    document['accessors'].append(accessor)
    binary.extend(struct.pack(f'<{len(values)}{fmt}', *values))
    return len(document['accessors']) - 1


def bounds_of(positions):
    axes = [positions[index::3] for index in range(3)]
    return [min(values) for values in axes], [max(values) for values in axes]


def export(archive_path, map_path, output):
    by_concept = defaultdict(list)
    with map_path.open(encoding='utf-8-sig', newline='') as mapping:
        for row in csv.DictReader(mapping, delimiter='\t'):
            by_concept[row['concept id']].append((row['element file id'], row['name']))

    document = {
        'asset': {'version': '2.0', 'generator': 'A atlas BodyParts3D soft tissue converter', 'copyright': ATTRIBUTION},
        'scene': 0, 'scenes': [{'nodes': []}], 'nodes': [], 'meshes': [], 'bufferViews': [], 'accessors': [],
        'materials': [
            {'name': 'Muscle', 'pbrMetallicRoughness': {'baseColorFactor': [.45, .16, .12, 1], 'roughnessFactor': .78, 'metallicFactor': 0}},
            {'name': 'Connective tissue', 'pbrMetallicRoughness': {'baseColorFactor': [.72, .65, .47, 1], 'roughnessFactor': .84, 'metallicFactor': 0}},
        ],
    }
    binary = bytearray()
    metadata = []
    with ZipFile(archive_path) as archive:
        entries = {PurePosixPath(name).name: name for name in archive.namelist()}
        for entry in ENTRIES:
            positions, normals, indices, sources = [], [], [], []
            for part in entry.parts:
                if not by_concept[part]:
                    raise ValueError(f'No official element mapping for {part}.')
                for element, official_name in by_concept[part]:
                    if 'right' not in official_name.lower():
                        raise ValueError(f'Non-right source for {part}: {official_name}')
                    filename = f'{element}.obj'
                    source = archive.read(entries[filename]).decode('utf-8-sig')
                    header = dict(line[2:].split(' : ', 1) for line in source.splitlines()[:14]
                                  if line.startswith('# ') and ' : ' in line)
                    if header.get('Concept ID') != part or header.get('File ID') != element:
                        raise ValueError(f'OBJ source identity disagrees with the catalog for {filename}.')
                    coords, directions, faces = read_mesh(source)
                    offset = len(positions) // 3
                    positions.extend(coords)
                    normals.extend(directions)
                    indices.extend(index + offset for index in faces)
                    sources.append({'fmaId': part, 'sourceFile': filename, 'nameEn': official_name,
                                    'representationId': header['Representation ID'],
                                    'triangleCount': len(faces) // 3})

            fma_id = entry.parts[0] if len(entry.parts) == 1 else None
            node = fma_id or entry.item_id
            bounds = bounds_of(positions)
            position = add_buffer(document, binary, positions, 5126, 'VEC3', 34962, bounds)
            normal = add_buffer(document, binary, normals, 5126, 'VEC3', 34962)
            index = add_buffer(document, binary, indices, 5125, 'SCALAR', 34963)
            document['scenes'][0]['nodes'].append(len(document['nodes']))
            document['nodes'].append({'name': node, 'mesh': len(document['meshes']),
                                      'extras': {'anatomyId': node, 'itemId': entry.item_id, 'layer': entry.layer}})
            document['meshes'].append({'name': node, 'primitives': [{
                'attributes': {'POSITION': position, 'NORMAL': normal}, 'indices': index,
                'material': 1 if entry.layer == 'joint' else 0,
            }]})
            metadata.append({
                'itemId': entry.item_id, 'node': node, 'fmaId': fma_id, 'name': entry.name,
                'nameEn': entry.name_en, 'layer': entry.layer, 'region': entry.region, 'side': '右',
                'description': entry.description, 'vertexCount': len(positions) // 3,
                'triangleCount': len(indices) // 3, 'bounds': {'min': bounds[0], 'max': bounds[1]},
                'sourceParts': sources,
            })

    document['buffers'] = [{'byteLength': len(binary)}]
    encoded = json.dumps(document, ensure_ascii=False, separators=(',', ':')).encode('utf-8')
    encoded += b' ' * (-len(encoded) % 4)
    header = struct.pack('<4s4I', b'glTF', 2, 28 + len(encoded) + len(binary), len(encoded), 0x4E4F534A)
    glb = header + encoded + struct.pack('<2I', len(binary), 0x004E4942) + binary
    with archive_path.open('rb') as archive_file:
        archive_hash = hashlib.file_digest(archive_file, 'sha256').hexdigest()
    manifest = {
        'contractVersion': '1.0', 'owner': 'A', 'batchId': 'a-right-upper-limb-soft-tissue-01',
        'referenceAsset': '../right-upper-limb.glb', 'asset': MODEL_FILE,
        'dataset': DATASET, 'license': 'CC BY 4.0', 'attribution': ATTRIBUTION,
        'sourceUrl': 'https://dbarchive.biosciencedbc.jp/en/bodyparts3d/download.html',
        'sourceArchiveUrl': f'{SOURCE}isa_BP3D_4.0_obj_99.zip', 'sourceArchiveSha256': archive_hash,
        'sourceMappingUrl': f'{SOURCE}isa_element_parts.txt',
        'licenseUrl': 'https://dbarchive.biosciencedbc.jp/en/bodyparts3d/lic.html',
        'frame': FRAME, 'sourceFrame': 'BodyParts3D 4.0 reference origin, millimetres',
        'sourceToFrame': [.001, 0, 0, 0, 0, 0, .001, 0, 0, -.001, 0, 0, 0, 0, 0, 1],
        'coordinates': {
            'units': 'metres', 'origin': 'BodyParts3D reference origin', 'positiveX': 'subject left',
            'positiveY': 'superior', 'positiveZ': 'anterior',
        },
        'changes': 'Selected right-sided source elements, wrote indexed GLB in the existing bone frame, '
                   'and combined verified source parts as selectable whole units without welding.',
        'sha256': hashlib.sha256(glb).hexdigest(), 'meshes': metadata,
    }
    output.mkdir(parents=True, exist_ok=True)
    (output / MODEL_FILE).write_bytes(glb)
    (output / 'manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f'Exported {len(metadata)} selectable structures to {output / MODEL_FILE}.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='Official isa_BP3D_4.0_obj_99.zip')
    parser.add_argument('element_table', type=Path, help='Official isa_element_parts.txt')
    parser.add_argument('--output', type=Path, default=Path('reference/anatomy/upper-limb-soft-tissue'))
    args = parser.parse_args()
    export(args.archive, args.element_table, args.output)
