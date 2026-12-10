"""Stage exact eye and cerebral interior meshes from BodyParts3D 4.0 IS-A."""

import argparse
from array import array
from collections import defaultdict
from dataclasses import dataclass
from hashlib import file_digest, sha256
import json
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

from build_organ_native_head import FRAME, REGION, SOURCE_URL
from build_skeleton import ATTRIBUTION, COORDINATES, LICENSE_URL, add_accessor, pack_glb
from build_upper_limb_soft_tissue import read_mesh


ASSET = 'A-bp3d-eye-brain-interior-v01.glb'


@dataclass(frozen=True)
class Structure:
    id: str
    name: str
    group: str
    side: str
    fma: str
    source: str
    aliases: tuple = ()
    keep_only_right_components: bool = False


STRUCTURES = [
    Structure('ORG-EYE-ZONULE-L', '晶状体悬韧带', 'eye-l', '左', 'FMA58840', 'FJ1320.obj', ('睫状小带', '晶状体悬带')),
    Structure('ORG-EYE-ZONULE-R', '晶状体悬韧带', 'eye-r', '右', 'FMA58839', 'FJ1371.obj', ('睫状小带', '晶状体悬带'), True),
    Structure('ORG-EYE-CILIARY-CORONA-L', '睫状冠', 'eye-l', '左', 'FMA58484', 'FJ1287.obj', ('睫状突冠',)),
    Structure('ORG-EYE-CILIARY-CORONA-R', '睫状冠', 'eye-r', '右', 'FMA58483', 'FJ1338.obj', ('睫状突冠',)),
    Structure('ORG-BRAIN-ANTERIOR-COMMISSURE', '前连合', 'brain', '正中', 'FMA61961', 'FJ1734.obj', ('前联合',)),
    Structure('ORG-BRAIN-POSTERIOR-COMMISSURE', '后连合', 'brain', '正中', 'FMA62072', 'FJ1799.obj', ('后联合',)),
    Structure('ORG-BRAIN-FORNIX-L', '穹隆', 'brain', '左', 'FMA72925', 'FJ1756.obj'),
    Structure('ORG-BRAIN-FORNIX-R', '穹隆', 'brain', '右', 'FMA72924', 'FJ1804.obj'),
]


def remove_detached_opposite_eye(positions, normals, triangles):
    kept, omitted = [], []
    for face_id in range(len(triangles) // 3):
        vertices = triangles[face_id * 3:face_id * 3 + 3]
        x = [positions[v * 3] for v in vertices]
        if max(x) < 0:
            kept.append(face_id)
        elif min(x) > 0:
            omitted.append(face_id)
        else:
            raise ValueError('The source no longer consists of detached side-specific fragments')
    if not omitted or len(omitted) >= len(kept) * .02:
        raise ValueError('The expected small contralateral remnants changed')
    mapping, out_positions, out_normals, out_faces = {}, [], [], []
    for face_id in kept:
        for vertex in triangles[face_id * 3:face_id * 3 + 3]:
            if vertex not in mapping:
                mapping[vertex] = len(mapping)
                out_positions.extend(positions[vertex * 3:vertex * 3 + 3])
                out_normals.extend(normals[vertex * 3:vertex * 3 + 3])
            out_faces.append(mapping[vertex])
    evidence = {'wholeNodeTriangleCount': len(triangles) // 3, 'removedOppositeSideTriangleCount': len(omitted),
                'method': 'Removed only detached opposite-side remnants; no source positions or retained faces changed',
                'faceIndicesSha256': sha256(','.join(map(str, kept)).encode('ascii')).hexdigest()}
    return out_positions, out_normals, out_faces, evidence


def add_mesh(gltf, binary, item, positions, normals, faces):
    points = array('f', positions)
    if len(points) != len(normals) or not 0 <= min(faces) <= max(faces) < len(points) // 3:
        raise ValueError(f'Invalid source geometry for {item.id}')
    x, y, z = points[::3], points[1::3], points[2::3]
    if not 1.49 <= min(y) < max(y) <= 1.6 or not .05 <= min(z) < max(z) <= .19:
        raise ValueError(f'{item.id} lies outside the expected orbital or deep cerebral envelope')
    if item.side in ('左', '右') and (sum(x) > 0) != (item.side == '左'):
        raise ValueError(f'{item.id} has the wrong coordinate laterality')
    p = add_accessor(gltf, binary, points, 5126, 'VEC3', 34962, bounds=True)
    n = add_accessor(gltf, binary, array('f', normals), 5126, 'VEC3', 34962)
    index_type, component_type = ('H', 5123) if max(faces) < 65536 else ('I', 5125)
    i = add_accessor(gltf, binary, array(index_type, faces), component_type, 'SCALAR', 34963)
    gltf['scenes'][0]['nodes'].append(len(gltf['nodes']))
    gltf['nodes'].append({'name': item.id, 'mesh': len(gltf['meshes']),
                          'extras': {'anatomyId': item.id, 'layer': 'organ'}})
    gltf['meshes'].append({'name': item.id, 'primitives': [{'attributes': {'POSITION': p, 'NORMAL': n},
                                                        'indices': i, 'material': int(item.group == 'brain')}]})
    return {key: gltf['accessors'][p][key] for key in ('min', 'max')}


def build(archive_path, output):
    gltf = {'asset': {'version': '2.0', 'copyright': ATTRIBUTION}, 'scene': 0, 'scenes': [{'nodes': []}],
            'nodes': [], 'meshes': [], 'bufferViews': [], 'accessors': [], 'buffers': [],
            'materials': [{'name': name, 'pbrMetallicRoughness': {'baseColorFactor': color, 'roughnessFactor': .8,
                                                                'metallicFactor': 0}}
                          for name, color in [('Ocular detail', [.73, .59, .43, 1]),
                                              ('Cerebral fibre structure', [.73, .65, .51, 1])]]}
    binary, catalog, models = bytearray(), [], []
    groups = defaultdict(lambda: {'members': [], 'internal': [], 'replaceReferences': []})
    with archive_path.open('rb') as f:
        archive_sha = file_digest(f, 'sha256').hexdigest()
    with ZipFile(archive_path) as archive:
        members = {PurePosixPath(name).name: name for name in archive.namelist() if name.endswith('.obj')}
        for item in STRUCTURES:
            data = archive.read(members[item.source])
            text = data.decode('utf-8-sig')
            header = dict(line[2:].split(' : ', 1) for line in text.splitlines()[:12]
                          if line.startswith('# ') and ' : ' in line)
            if header['Concept ID'] != item.fma or header['File ID'] + '.obj' != item.source:
                raise ValueError(f'Changed source identity for {item.id}')
            positions, normals, faces = read_mesh(text)
            evidence = {}
            if item.keep_only_right_components:
                positions, normals, faces, evidence = remove_detached_opposite_eye(positions, normals, faces)
            bounds = add_mesh(gltf, binary, item, positions, normals, faces)
            subgroup = '脑内白质纤维结构' if item.group == 'brain' else '眼部'
            english = header['English name']
            aliases = [item.name, english, item.fma, *item.aliases]
            description = 'BodyParts3D 独立解剖表面，保留源坐标及三角面。'
            if 'CORONA' in item.id:
                description += '显示由睫状突形成的睫状冠。'
            if 'ZONULE' in item.id:
                description += '与同侧晶状体原位相邻。'
            row = {'id': item.id, 'nameZh': item.name, 'nameEn': english, 'region': REGION,
                   'side': item.side, 'subgroup': subgroup, 'aliases': aliases, 'description': description}
            catalog.append(row)
            source = {'fmaId': item.fma, 'nameEn': english, 'representationId': header['Representation ID'],
                      'archive': 'IS-A', 'sourceFile': item.source, 'sourceSha256': sha256(data).hexdigest(),
                      'triangleCount': len(faces) // 3, **evidence}
            models.append({**row, 'asset': ASSET, 'nodeId': item.id, 'registration': 'same-template',
                           'vertexCount': len(positions) // 3, 'triangleCount': len(faces) // 3, 'bounds': bounds,
                           'sourceParts': [source]})
            groups[item.group]['members'].append(item.id)
            groups[item.group]['internal'].append(item.id)

    glb = pack_glb(gltf, binary)
    asset = {'path': ASSET, 'region': REGION, 'frame': FRAME, 'sha256': sha256(glb).hexdigest(),
             'byteLength': len(glb), 'modelCount': len(models), 'sourceUrl': SOURCE_URL,
             'sourceVersion': 'BodyParts3D 4.0 IS-A', 'sourceArchiveSha256': archive_sha,
             'registrationStatus': 'registered', 'license': 'CC BY 4.0', 'licenseUrl': LICENSE_URL,
             'attribution': ATTRIBUTION}
    patch = {'frame': FRAME, 'coordinates': COORDINATES, 'asset': asset, 'models': models,
             'catalogRows': catalog, 'overviewGroupUpdates': groups}
    output.mkdir(parents=True, exist_ok=True)
    (output / ASSET).write_bytes(glb)
    (output / 'organ-eye-brain-interior-patch.json').write_text(json.dumps(patch, ensure_ascii=False, indent=2) + '\n',
                                                               encoding='utf-8')
    print(f'{len(models)} eye and cerebral interior models staged in {ASSET}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--isa', type=Path, required=True, help='Official BodyParts3D 4.0 IS-A OBJ ZIP')
    parser.add_argument('--output', type=Path, required=True, help='Staging directory for the GLB and JSON patch')
    args = parser.parse_args()
    build(args.isa, args.output)
