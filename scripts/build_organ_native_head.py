"""Stage independently selectable head anatomy from the original BodyParts3D 4.0 IS-A archive."""

import argparse
from array import array
from collections import defaultdict
from dataclasses import dataclass
from hashlib import file_digest, sha256
import json
from math import isfinite
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

from build_skeleton import (
    ARCHIVE_URL, ARCHIVES, ATTRIBUTION, COORDINATES, LICENSE_URL, add_accessor, pack_glb,
)
from build_upper_limb_soft_tissue import read_mesh


ASSET = 'A-bp3d-head-details-v01.glb'
SOURCE_URL = ARCHIVE_URL + ARCHIVES['IS-A']
FRAME = 'BP3D4-GLB-v1'
REGION = '头颈'
MATERIALS = {
    '脑回': [0.60, 0.50, 0.43, 1],
    '视觉通路': [0.83, 0.69, 0.38, 1],
    '听觉通路': [0.62, 0.49, 0.58, 1],
    '中脑结构': [0.55, 0.46, 0.35, 1],
    '喉软骨': [0.52, 0.67, 0.61, 1],
    '鼻软骨': [0.52, 0.67, 0.61, 1],
    '外耳': [0.67, 0.46, 0.39, 1],
}


@dataclass(frozen=True)
class Structure:
    id: str
    name: str
    side: str
    parent: str
    subgroup: str
    fma: str
    file: str
    inside: bool = False
    sided_component: bool = False


def pair(id_stem, name, parent, subgroup, left, right, *, inside=False):
    return [Structure(id_stem + '-' + suffix, name, side, parent, subgroup, *source, inside)
            for suffix, side, source in [('L', '左', left), ('R', '右', right)]]


STRUCTURES = [
    *pair('ORG-BRAIN-PRECENTRAL', '中央前回', 'brain', '脑回', ('72662', '1800'), ('72661', '1801')),
    *pair('ORG-BRAIN-POSTCENTRAL', '中央后回', 'brain', '脑回', ('72666', '1797'), ('72665', '1798')),
    *pair('ORG-BRAIN-INF-FRONTAL', '额下回', 'brain', '脑回', ('72658', '1744'), ('72657', '1745')),
    *pair('ORG-BRAIN-CINGULATE', '扣带回', 'brain', '脑回', ('72718', '1739'), ('72717', '1740'), inside=True),
    *pair('ORG-BRAIN-PARAHIPPOCAMPAL', '海马旁回', 'brain', '脑回', ('72706', '1785'), ('72705', '1786'), inside=True),
    *pair('ORG-BRAIN-OPTIC-TRACT', '视束', 'brain', '视觉通路', ('67936', '1773'), ('62382', '1820'), inside=True),
    *pair('ORG-BRAIN-LGN', '外侧膝状体', 'brain', '视觉通路', ('73304', '1766'), ('73303', '1813'), inside=True),
    *pair('ORG-BRAIN-MGN', '内侧膝状体', 'brain', '听觉通路', ('73310', '1816M'), ('73309', '1816'), inside=True),
    *pair('ORG-MIDBRAIN-SUP-COLLICULUS', '上丘', 'brainstem', '中脑结构', ('73423', '1779'), ('73422', '1826')),
    *pair('ORG-MIDBRAIN-INF-COLLICULUS', '下丘', 'brainstem', '中脑结构', ('73435', '1762'), ('73434', '1810')),
    *pair('ORG-MIDBRAIN-INF-COLLICULUS-BRACHIUM', '下丘臂', 'brainstem', '听觉通路', ('73464', '1761'), ('73463', '1809')),
    Structure('ORG-LARYNX-EPIGLOTTIS', '会厌', '正中', 'larynx', '喉软骨', '55130', '2770'),
    Structure('ORG-LARYNX-THYROID-CARTILAGE', '甲状软骨', '正中', 'larynx', '喉软骨', '55099', '2808'),
    Structure('ORG-LARYNX-CRICOID', '环状软骨', '正中', 'larynx', '喉软骨', '9615', '2769'),
    *pair('ORG-LARYNX-ARYTENOID', '杓状软骨', 'larynx', '喉软骨', ('55114', '2775'), ('55113', '2792')),
    *pair('ORG-LARYNX-CORNICULATE', '小角软骨', 'larynx', '喉软骨', ('55116', '2776'), ('55115', '2793')),
    *pair('ORG-LARYNX-CUNEIFORM', '楔状软骨', 'larynx', '喉软骨', ('55118', '2773'), ('55117', '2795')),
    Structure('ORG-NOSE-SEPTAL-CARTILAGE', '鼻中隔软骨', '正中', 'nasal-cavity', '鼻软骨', '59503', '2557'),
    *pair('ORG-NOSE-LATERAL-CARTILAGE', '鼻外侧软骨', 'nasal-cavity', '鼻软骨', ('59513', '2556'), ('59512', '2558')),
    *pair('ORG-NOSE-MAJOR-ALAR', '大翼软骨', 'nasal-cavity', '鼻软骨', ('59506', '2555'), ('59505', '2554')),
    Structure('SE-021', '耳廓', '左', 'left-ear', '外耳', '52781', '2811', sided_component=True),
    Structure('SE-022', '耳廓', '右', 'right-ear', '外耳', '52781', '2811', sided_component=True),
]


def accession(source, archive, members):
    name = 'FJ' + source.file + '.obj'
    raw = archive.read(members[name])
    text = raw.decode('utf-8-sig')
    header = dict(line[2:].split(' : ', 1) for line in text.splitlines()[:12]
                  if line.startswith('# ') and ' : ' in line)
    if header['Concept ID'] != 'FMA' + source.fma or header['File ID'] + '.obj' != name:
        raise ValueError(f'{source.id}: source geometry identity changed')
    coords, normals, faces = read_mesh(text)
    evidence = {'fmaId': header['Concept ID'], 'nameEn': header['English name'],
                'representationId': header['Representation ID'], 'archive': 'IS-A', 'sourceFile': name,
                'sourceSha256': sha256(raw).hexdigest(), 'triangleCount': len(faces) // 3}
    if source.sided_component:
        coords, normals, faces, subset = select_ear_component(coords, normals, faces, source.side)
        evidence.update(subset)
    return coords, normals, faces, evidence


def select_ear_component(coords, normals, faces, side):
    source_face_count = len(faces) // 3
    sides = {'左': 1, '右': -1}
    triangle_ranges = {key: [] for key in sides}
    for triangle in range(source_face_count):
        corners = faces[triangle * 3:(triangle + 1) * 3]
        x = [coords[index * 3] for index in corners]
        side_of_triangle = next((key for key, sign in sides.items() if min(sign * v for v in x) > .05), None)
        if side_of_triangle is None:
            raise ValueError('FJ2811 no longer consists of two independently sided ear surfaces')
        triangle_ranges[side_of_triangle].append(triangle)
    if [len(triangle_ranges[s]) for s in sides] != [1498, 1412]:
        raise ValueError('FJ2811 component triangle counts changed')
    indices = triangle_ranges[side]
    remap, parts, directions, triangles = {}, [], [], []
    for triangle in indices:
        for vertex in faces[triangle * 3:(triangle + 1) * 3]:
            if vertex not in remap:
                remap[vertex] = len(remap)
                parts.extend(coords[vertex * 3:vertex * 3 + 3])
                directions.extend(normals[vertex * 3:vertex * 3 + 3])
            triangles.append(remap[vertex])
    subset = {'triangleCount': len(indices), 'wholeNodeTriangleCount': source_face_count,
              'method': 'Complete original side component; original faces and positions retained',
              'faceIndicesSha256': sha256(','.join(map(str, indices)).encode('ascii')).hexdigest()}
    return parts, directions, triangles, subset


def metadata(item, source):
    if item.sided_component:
        english = ('Left' if item.side == '左' else 'Right') + ' auricle'
        description = '取 BodyParts3D 双侧外耳源网格的同侧完整独立曲面。'
    else:
        english = source['nameEn']
        description = 'BodyParts3D 独立结构表面，保留图谱的原始位置和侧别。'
    aliases = [item.name, source['fmaId'], english]
    if item.subgroup == '脑回':
        description += '显示宏观解剖范围。'
    if item.id.endswith('PRECENTRAL-L') or item.id.endswith('PRECENTRAL-R'):
        description += '中央前回含初级运动皮层的主要分布区。'
    if item.id.endswith('INF-FRONTAL-L'):
        description += '左额下回邻近部分经典语言相关区域。'
    if item.sided_component:
        aliases.extend(['外耳', '耳郭', item.side + '耳'])
    return {'id': item.id, 'nameZh': item.name, 'nameEn': english, 'region': REGION,
            'side': item.side, 'subgroup': item.subgroup, 'aliases': aliases, 'description': description}


def document():
    return {'asset': {'version': '2.0', 'copyright': ATTRIBUTION}, 'scene': 0,
            'scenes': [{'nodes': []}], 'nodes': [], 'meshes': [], 'buffers': [], 'bufferViews': [], 'accessors': [],
            'materials': [{'name': name, 'pbrMetallicRoughness': {'baseColorFactor': color, 'roughnessFactor': .82,
                                                                   'metallicFactor': 0}}
                          for name, color in MATERIALS.items()]}


def add(gltf, binary, item, coords, normals, faces):
    points = array('f', coords)
    normals = array('f', normals)
    if not points or not all(map(isfinite, points)) or not all(map(isfinite, normals)):
        raise ValueError(f'{item.id}: empty or invalid vertices')
    if len(points) != len(normals) or len(faces) % 3 or not 0 <= min(faces) <= max(faces) < len(points) // 3:
        raise ValueError(f'{item.id}: invalid indexed geometry')
    x, y, z = points[::3], points[1::3], points[2::3]
    if min(y) < 1.37 or max(y) > 1.66 or max(map(abs, x)) > .12 or min(z) < 0 or max(z) > .25:
        raise ValueError(f'{item.id}: coordinates are outside the expected reference head envelope')
    if item.side in ('左', '右') and (sum(x) > 0) != (item.side == '左'):
        raise ValueError(f'{item.id}: source mesh position contradicts its side')

    position_id = add_accessor(gltf, binary, points, 5126, 'VEC3', 34962, bounds=True)
    normal_id = add_accessor(gltf, binary, normals, 5126, 'VEC3', 34962)
    index_type, component_type = ('H', 5123) if max(faces) < 65536 else ('I', 5125)
    index_id = add_accessor(gltf, binary, array(index_type, faces), component_type, 'SCALAR', 34963)
    gltf['scenes'][0]['nodes'].append(len(gltf['nodes']))
    gltf['nodes'].append({'name': item.id, 'mesh': len(gltf['meshes']),
                          'extras': {'anatomyId': item.id, 'layer': 'organ'}})
    gltf['meshes'].append({'name': item.id, 'primitives': [{'attributes': {'POSITION': position_id, 'NORMAL': normal_id},
        'indices': index_id, 'material': list(MATERIALS).index(item.subgroup)}]})
    return {k: gltf['accessors'][position_id][k] for k in ('min', 'max')}


def build(archive_path, output):
    gltf, binary = document(), bytearray()
    catalog, models, groups = [], [], defaultdict(lambda: {'members': [], 'internal': [], 'replaceReferences': []})
    with open(archive_path, 'rb') as f:
        archive_sha = file_digest(f, 'sha256').hexdigest()
    with ZipFile(archive_path) as archive:
        members = {PurePosixPath(member).name: member for member in archive.namelist() if member.endswith('.obj')}
        for item in STRUCTURES:
            coords, normals, faces, source = accession(item, archive, members)
            row = metadata(item, source)
            bounds = add(gltf, binary, item, coords, normals, faces)
            catalog.append(row)
            models.append({**row, 'nodeId': item.id, 'asset': ASSET, 'registration': 'same-template',
                           'sourceParts': [source], 'bounds': bounds, 'vertexCount': len(coords) // 3,
                           'triangleCount': len(faces) // 3})
            group = groups[item.parent]
            group['members'].append(item.id)
            if item.inside:
                group['internal'].append(item.id)
            if item.sided_component:
                group['replaceReferences'].append(item.id)
    glb = pack_glb(gltf, binary)
    asset = {'path': ASSET, 'region': REGION, 'frame': FRAME, 'sha256': sha256(glb).hexdigest(),
             'byteLength': len(glb), 'modelCount': len(models), 'sourceUrl': SOURCE_URL,
             'sourceVersion': 'BodyParts3D 4.0 IS-A', 'sourceArchiveSha256': archive_sha,
             'registrationStatus': 'registered', 'license': 'CC BY 4.0', 'licenseUrl': LICENSE_URL,
             'attribution': ATTRIBUTION}
    manifest = {'frame': FRAME, 'coordinates': COORDINATES, 'asset': asset, 'models': models,
                'catalogRows': catalog, 'overviewGroupUpdates': groups}
    output.mkdir(parents=True, exist_ok=True)
    (output / ASSET).write_bytes(glb)
    (output / 'organ-native-head-patch.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f'Staged {len(models)} models in {ASSET} ({len(glb):,} bytes).')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--isa', type=Path, required=True, help='Official BodyParts3D 4.0 IS-A OBJ ZIP.')
    parser.add_argument('--output', type=Path, required=True, help='Directory for the staged GLB and JSON patch.')
    args = parser.parse_args()
    build(args.isa, args.output)
