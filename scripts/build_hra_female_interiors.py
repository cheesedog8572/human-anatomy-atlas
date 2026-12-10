"""Separate native HRA fallopian-tube lumen surfaces and the verified cervical canal."""
import argparse
from array import array
from collections import Counter
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from build_hra_organ_interiors import MeshFile
from build_skeleton import add_accessor, pack_glb

BASE = Path(__file__).resolve().parents[1] / 'public/anatomy/female-reference'
ORIGINAL = 'A-hra-female-organ-interiors-v01.glb'
OUTPUT = 'A-hra-female-organ-interiors-v02.glb'
ORIGINAL_SHA256 = '03874839937fc3a648fe712bfd63d2675a58ee411fa78df3c16061184dfb41d0'
TUBAL_PARTS = {
    'L': [('ISTHMUS', '峡部', 'HRA-RP-031', 902), ('AMPULLA', '壶腹', 'HRA-RP-032', 5220)],
    'R': [('ISTHMUS', '峡部', 'HRA-RP-035', 800), ('AMPULLA', '壶腹', 'HRA-RP-036', 5280)],
}


def geometry(file, node_id):
    mesh, matrix = file.nodes[node_id]
    if not np.array_equal(matrix, np.eye(4)):
        raise ValueError(f'{node_id} is outside its verified native frame')
    primitive, = file.header['meshes'][mesh]['primitives']
    attributes = primitive['attributes']
    return (file.accessor(attributes['POSITION'], 3), file.accessor(primitive['indices'], 1).reshape(-1, 3),
            file.accessor(attributes['NORMAL'], 3), primitive)


def face_keys(vertices, triangles):
    return [face.tobytes() for face in np.ascontiguousarray(vertices[triangles], dtype='<f4')]


def selected_geometry(points, faces, normals):
    vertices, compact = np.unique(faces, return_inverse=True)
    return points[vertices], compact.reshape(-1, 3), normals[vertices]


def index_hash(indices):
    return sha256(np.asarray(indices, dtype='<u4').tobytes()).hexdigest()


def add_mesh(document, binary, row, points, faces, normals, material):
    node_id = row['id']
    if not len(points) or np.ptp(points, axis=0).min() <= 0 or not np.isfinite(points).all():
        raise ValueError(f'{node_id} has invalid vertex positions')
    if len(points) != len(normals) or not np.isfinite(normals).all():
        raise ValueError(f'{node_id} has invalid normals')
    if not faces.size or not 0 <= faces.min() <= faces.max() < len(points):
        raise ValueError(f'{node_id} has invalid triangle indices')

    position = add_accessor(document, binary, array('f', points.ravel()), 5126, 'VEC3', 34962, bounds=True)
    normal = add_accessor(document, binary, array('f', normals.ravel()), 5126, 'VEC3', 34962)
    index_type, component = ('H', 5123) if len(points) < 65536 else ('I', 5125)
    index = add_accessor(document, binary, array(index_type, faces.ravel()), component, 'SCALAR', 34963)
    document['scenes'][0]['nodes'].append(len(document['nodes']))
    document['nodes'].append({'name': node_id, 'mesh': len(document['meshes']),
                              'extras': {'anatomyId': node_id, 'layer': 'female'}})
    document['meshes'].append({'name': node_id, 'primitives': [{
        'attributes': {'POSITION': position, 'NORMAL': normal}, 'indices': index, 'material': material,
    }]})
    return {**row, 'asset': OUTPUT, 'nodeId': node_id, 'vertexCount': len(points), 'triangleCount': len(faces),
            'bounds': {'min': points.min(0).tolist(), 'max': points.max(0).tolist()}}


def source_evidence(row, native_sha):
    return {'anchorId': row['id'], 'sourceAsset': 'hra-female-native.glb', 'sourceNode': row['nodeId'],
            'sourceSha256': native_sha, 'sourceTriangleCount': row['triangleCount'], 'archive': 'HRA'}


def tube_rows(side, raw, native, rows, native_sha):
    original_id = f'HRA-UTERINE-TUBE-LINING-{side}'
    points, faces, normals, primitive = geometry(raw, original_id)
    sign = 1 if side == 'L' else -1
    if not np.all(sign * points[:, 0] > 0):
        raise ValueError(f'{original_id} crosses the reference midline')

    original = face_keys(points, faces)
    partitioned = Counter()
    for segment, segment_zh, anchor_id, expected_faces in TUBAL_PARTS[side]:
        anchor = rows[anchor_id]
        raw_points, raw_faces, _, _ = geometry(native, anchor['nodeId'])
        source = Counter(face_keys(raw_points, raw_faces))
        match = np.flatnonzero([key in source for key in original])
        chosen_keys = Counter(original[i] for i in match)
        if len(match) != expected_faces or chosen_keys - source:
            raise ValueError(f'The inner surface no longer matches {anchor_id}')
        partitioned.update(chosen_keys)

        node_id = f'HRA-UTERINE-TUBE-{segment}-LINING-{side}'
        name_zh = f'输卵管{segment_zh}内腔面'
        name_en = f'{"Left" if side == "L" else "Right"} uterine tube {segment.lower()} luminal surface'
        evidence = source_evidence(anchor, native_sha)
        prior = rows.get(node_id, rows.get(original_id, {}))
        verification = prior.get('componentVerification', {}).get(anchor_id, {})
        row = {**prior, 'id': node_id, 'taskIds': [node_id], 'nameZh': name_zh, 'nameEn': name_en,
               'region': anchor['region'], 'side': anchor['side'], 'subgroup': anchor['subgroup'],
               'aliases': [node_id, name_zh, anchor['side'] + name_zh, segment_zh + '管腔', name_en],
               'description': f'从 HRA 女性标本输卵管{segment_zh}的完整网格中辨识出的内腔侧表面。保留其原始三角面与坐标。',
               'sourceKey': 'HRA-VHFemale-tubal-surface', 'representation': 'native-surface-reference',
               'registration': 'native-reference-only', 'anchorEvidence': [evidence], 'color': 14922146,
               'componentVerification': {anchor_id: {**verification, 'innerFaces': len(match),
                                                    'sourcePositionTrianglesPreserved': True}},
               'sourceParts': [{**evidence, 'triangleCount': len(match), 'originalSource': anchor['sourceParts'][0],
                                'sourceFaceMatch': 'Exact ordered vertex coordinates in original HRA regional anchor',
                                'combinedSourceId': original_id, 'combinedSourceSha256': ORIGINAL_SHA256,
                                'combinedSourceFaceIndicesSha256': index_hash(match)}]}
        yield row, selected_geometry(points, faces[match], normals), primitive['material']
    if partitioned != Counter(original):
        raise ValueError(f'Separated surfaces are not an exact partition for {original_id}')


def section(triangles, axis, level):
    start = triangles
    end = triangles[:, [1, 2, 0]]
    crosses = (start[:, :, axis] < level) != (end[:, :, axis] < level)
    intersected = crosses.sum(axis=1) == 2
    a, b = start[intersected][crosses[intersected]], end[intersected][crosses[intersected]]
    t = (level - a[:, axis]) / (b[:, axis] - a[:, axis])
    points = a + t[:, None] * (b - a)
    axes = [coordinate for coordinate in range(3) if coordinate != axis]
    return points[:, axes].reshape(-1, 2, 2)


def section_containment(outer, inner, axis):
    levels = np.linspace(inner[:, :, axis].min(), inner[:, :, axis].max(), 23)[1:-1]
    fractions = []
    for level in levels:
        outline = section(outer, axis, level)
        query = section(inner, axis, level).reshape(-1, 2)
        if not len(outline) or not len(query):
            raise ValueError('A reviewed cervical cross-section is absent')
        a, b = outline[None, :, 0], outline[None, :, 1]
        x, y = query[:, None, 0], query[:, None, 1]
        crosses = (a[:, :, 1] > y) != (b[:, :, 1] > y)
        delta = b[:, :, 1] - a[:, :, 1]
        crossing_x = a[:, :, 0] + np.divide((y - a[:, :, 1]) * (b[:, :, 0] - a[:, :, 0]), delta,
                                             out=np.zeros_like(crosses, dtype=float), where=delta != 0)
        fractions.append(float((((crossing_x > x) & crosses).sum(axis=1) % 2).mean()))
    return {'sections': len(fractions), 'minimumInnerBoundaryFraction': min(fractions)}


def winding_signal(triangles):
    translated = triangles - triangles.mean(axis=(0, 1))
    return float(np.einsum('ij,ij->i', translated[:, 0], np.cross(translated[:, 1], translated[:, 2])).sum())


def cervical_row(native, rows, native_sha):
    anchor = rows['HRA-RP-041']
    points, faces, normals, _ = geometry(native, anchor['nodeId'])
    welded, inverse = np.unique(points.round(9), axis=0, return_inverse=True)
    indexed = inverse[faces]
    edges = indexed[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    graph = coo_matrix((np.ones(len(edges)), (edges[:, 0], edges[:, 1])), shape=(len(welded), len(welded)))
    count, labels = connected_components(graph, directed=False)
    face_labels = labels[indexed[:, 0]]
    parts = sorted((np.flatnonzero(face_labels == i) for i in range(count)), key=len)
    if [len(p) for p in parts] != [648, 2860]:
        raise ValueError('The verified cervical region component geometry changed')
    inner_idx, outer_idx = parts
    inner, outer = [points[faces[indices]].astype(float) for indices in parts]
    checks = {label: section_containment(outer, inner, axis) for label, axis in [('Y', 1), ('Z', 2)]}
    if winding_signal(inner) >= 0 or winding_signal(outer) <= 0 or any(
        record['minimumInnerBoundaryFraction'] != 1 for record in checks.values()
    ):
        raise ValueError('Cervical surface orientation or cross-section containment changed')

    evidence = source_evidence(anchor, native_sha)
    description = ('从 HRA 女性标本的宫颈区域源网格中分离内向、嵌套的原始曲面。'
                   '显示宫颈管贴近管腔一侧的表面，保留原坐标与三角面。')
    return {
        'id': 'HRA-RP-043', 'taskIds': ['RP-043'], 'nameZh': '宫颈管内腔面', 'nameEn': 'Cervical canal luminal surface',
        'region': anchor['region'], 'side': anchor['side'], 'subgroup': anchor['subgroup'],
        'aliases': ['RP-043', '宫颈管', '子宫颈管', '宫颈管腔', 'Cervical canal'],
        'description': description, 'sourceKey': 'HRA-VHFemale-tubal-surface',
        'representation': 'native-surface-reference', 'registration': 'native-reference-only', 'color': 14922146,
        'anchorEvidence': [evidence],
        'sourceParts': [{**evidence, 'triangleCount': len(inner_idx), 'originalSource': anchor['sourceParts'][0],
                         'sourceFaceIndicesSha256': index_hash(inner_idx)}],
        'componentVerification': {'HRA-RP-041': {
            'innerFaces': len(inner_idx), 'outerFaces': len(outer_idx), 'innerOrientation': 'inward',
            'outerOrientation': 'outward', 'testedAxes': checks, 'sourcePositionTrianglesPreserved': True,
        }},
    }, selected_geometry(points, faces[inner_idx], normals), 1


def build(manifest_path, original_path, native_path, output):
    manifest = json.loads(manifest_path.read_bytes())
    rows = {row['id']: row for row in manifest['models']}
    original, native = MeshFile(original_path), MeshFile(native_path)
    if sha256(original.data).hexdigest() != ORIGINAL_SHA256:
        raise ValueError('The original four-node HRA interior payload changed')
    native_asset = next(asset for asset in manifest['assets'] if asset['path'] == 'hra-female-native.glb')
    native_sha = sha256(native.data).hexdigest()
    if native_sha != native_asset['sha256']:
        raise ValueError('Native HRA reference payload does not match the manifest')

    prior_asset = next(asset for asset in manifest['assets'] if asset['path'] in (OUTPUT, ORIGINAL))
    document = {key: deepcopy(original.header[key]) for key in ('asset', 'materials', 'scene')}
    document.update({key: [] for key in ('meshes', 'nodes', 'accessors', 'buffers', 'bufferViews')})
    document['scenes'] = [{'nodes': []}]
    binary = bytearray()
    models, replacements, group_for_id = [], {}, {}
    for side in ('L', 'R'):
        ovarian_id = f'HRA-OVARY-FOLLICLES-{side}'
        points, faces, normals, primitive = geometry(original, ovarian_id)
        models.append(add_mesh(document, binary, rows[ovarian_id], points, faces, normals, primitive['material']))
        replacements[f'HRA-UTERINE-TUBE-LINING-{side}'] = new_ids = []
        for row, parts, material in tube_rows(side, original, native, rows, native_sha):
            models.append(add_mesh(document, binary, row, *parts, material))
            new_ids.append(row['id'])
            group_for_id[row['id']] = 'left-uterine-tube' if side == 'L' else 'right-uterine-tube'
    row, parts, material = cervical_row(native, rows, native_sha)
    models.append(add_mesh(document, binary, row, *parts, material))
    group_for_id[row['id']] = 'uterus'

    data = pack_glb(document, binary)
    asset = {**prior_asset, 'path': OUTPUT, 'batchId': Path(OUTPUT).stem, 'byteLength': len(data),
             'sha256': sha256(data).hexdigest(), 'modelCount': len(models),
             'alignmentEvidence': 'HRA native frame. Tubal surfaces match exactly by oriented source triangles. '
                                  'The cervical canal is a nested inward component verified in 42 original coordinate sections.'}
    patch = {'frame': manifest['frame'], 'replaceAssetPath': prior_asset['path'], 'asset': asset, 'models': models,
             'replaceModelIds': replacements, 'groupForId': group_for_id,
             'replaceGroupReferences': [{'group': 'uterus', 'taskId': 'RP-043',
                                         'previousModelId': 'B-RP-043', 'modelId': 'HRA-RP-043'}]}
    output.mkdir(parents=True, exist_ok=True)
    (output / OUTPUT).write_bytes(data)
    (output / 'patch.json').write_text(json.dumps(patch, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f'{len(models)} native-reference models staged in {OUTPUT}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, default=BASE / 'manifest.json')
    parser.add_argument('--original', type=Path, default=BASE / ORIGINAL, help='Original two-side combined lining and follicle GLB.')
    parser.add_argument('--native', type=Path, default=BASE / 'hra-female-native.glb')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    build(args.manifest, args.original, args.native, args.output)
