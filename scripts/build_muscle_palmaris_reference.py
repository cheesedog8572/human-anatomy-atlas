"""Tessellate the open left palmaris brevis finite-element reference using Zinc."""

import argparse
from array import array
from hashlib import sha256
import json
from pathlib import Path

from cmlibs.zinc.context import Context
from cmlibs.zinc.result import RESULT_OK
import numpy as np

from build_muscles import add_geometry, glb_bytes, model_document


SOURCE = 'https://models.physiomeproject.org/workspace/968/rawfile/185bc97e4ffcb44e8a73ee97296d81cb494f0ca3/'
LICENSE = 'https://models.physiomeproject.org/e/9e5/generated.neon/license_citation'
ATTRIBUTION = 'Vickie Shim, Palmaris brevis, Physiome Model Repository, CC BY 3.0'
NAME = 'physiome-left-palmaris-brevis.glb'
HASHES = {
    'left_palmaris_brevis_transformed.exnode': 'bfbc2804a1d433c98aebf7501127ac8ba6ee5d92f31de170a79a9cea06306321',
    'left_palmaris_brevis_transformed.exelem': 'c7cb128114133f050b78225f1e35c71d0befc95dd42a6a5fe726137a5b9540bb',
}


def evaluate(coordinates, cache, element, xi):
    cache.setMeshLocation(element, xi)
    result, point = coordinates.evaluateReal(cache, 3)
    if result != RESULT_OK or not all(np.isfinite(point)):
        raise ValueError('Invalid native finite-element coordinates')
    return point


def tessellate(field_module):
    coordinates = field_module.findFieldByName('coordinates')
    cache = field_module.createFieldcache()
    exterior_mesh = field_module.findMeshByDimension(2)
    bins, triangles, points = {}, [], []
    iterator = exterior_mesh.createElementiterator()
    element = iterator.next()
    edges = 12
    samples = np.linspace(0, 1, edges + 1)
    exterior_count = 0
    while element.isValid():
        if element.getNumberOfParents() == 1:
            exterior_count += 1
            lookup = []
            parent = element.getParentElement(1)
            inner = evaluate(coordinates, cache, parent, [.5] * 3)
            for u in samples:
                for v in samples:
                    position = evaluate(coordinates, cache, element, [u, v])
                    key = tuple(np.round(position, decimals=5))
                    if key not in bins:
                        bins[key] = len(points)
                        points.append(position)
                    lookup.append(bins[key])
            lookup = np.asarray(lookup).reshape(edges + 1, edges + 1)
            for i in range(edges):
                for j in range(edges):
                    corners = (lookup[i, j], lookup[i + 1, j], lookup[i + 1, j + 1], lookup[i, j + 1])
                    for a, b, c in ((corners[0], corners[1], corners[2]), (corners[0], corners[2], corners[3])):
                        if len({a, b, c}) == 3:
                            triangles.append((a, b, c, inner))
        element = iterator.next()
    # Weld again at the final GLB precision. Adjacent patches can sample the
    # same seam with round-off differences in the original millimetre values.
    output_points = (np.asarray(points) * .001).astype(np.float32)
    output_points, welded = np.unique(output_points, axis=0, return_inverse=True)
    points = output_points.astype(np.float64) * 1000
    faces = welded[np.asarray([entry[:3] for entry in triangles])]
    inner = np.asarray([entry[3] for entry in triangles])
    positions = points[faces]
    directions = np.cross(positions[:, 1] - positions[:, 0], positions[:, 2] - positions[:, 0])
    nonzero = np.linalg.norm(directions, axis=1) > 1e-10
    faces, inner, positions, directions = (entry[nonzero] for entry in (faces, inner, positions, directions))
    flip = np.sum(directions * (positions.mean(axis=1) - inner), axis=1) < 0
    faces[flip] = faces[flip][:, [0, 2, 1]]
    directions[flip] *= -1
    used, faces = np.unique(faces, return_inverse=True)
    faces = faces.reshape(-1, 3)
    output_points = output_points[used]
    normals = np.zeros_like(output_points)
    for corner in range(3):
        np.add.at(normals, faces[:, corner], directions)
    length = np.linalg.norm(normals, axis=1)
    if not np.all(length > 0):
        raise ValueError('Missing vertex normals')
    normals /= length[:, None]
    boundary = np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    _, counts = np.unique(boundary, axis=0, return_counts=True)
    if not np.all(counts == 2) or exterior_count != 20:
        raise ValueError('Unexpected topology after sampling the original finite-element surface')
    return array('f', output_points.ravel()), array('f', normals.ravel()), faces.ravel().tolist(), exterior_count


def export(directory, output):
    context = Context('palmaris-brevis')
    region = context.getDefaultRegion()
    module = region.getFieldmodule()
    parts = []
    for file, digest in HASHES.items():
        path = directory / file
        if sha256(path.read_bytes()).hexdigest() != digest or region.readFile(str(path)) != RESULT_OK:
            raise ValueError(f'Mismatched or invalid source {file}')
        parts.append({'sourceFile': file, 'sourceSha256': digest, 'sourceUrl': SOURCE + file})
    if module.defineAllFaces() != RESULT_OK or module.findMeshByDimension(3).getSize() != 12:
        raise ValueError('Unexpected volume mesh from source')
    positions, normals, faces, exterior = tessellate(module)
    mesh = model_document('PMR finite-element surface tessellation', ATTRIBUTION)
    binary = bytearray()
    item = {'id': 'MU-267', 'nameZh': '掌短肌', 'nameEn': 'Left palmaris brevis',
            'region': '肩带与上肢', 'subgroup': '手内在肌', 'side': '左'}
    model = add_geometry(mesh, binary, item, NAME, positions, normals, faces, parts)
    model.update(registration='native-reference-only',
                 description='来源为 Physiome Model Repository 发布的左掌短肌。保留有限元曲面形状，坐标仍待与主图谱核对。')
    mesh['nodes'][-1]['extras']['referenceOnly'] = True
    blob = glb_bytes(mesh, binary)
    output.mkdir(parents=True, exist_ok=True)
    (output / NAME).write_bytes(blob)
    result = {'frame': 'PMR-968-native-geometry', 'registration': 'native-reference-only',
              'source': {'work': 'Palmaris brevis', 'owner': 'Vickie Shim',
                         'sourceUrl': 'https://models.physiomeproject.org/e/9e5/generated.neon/view',
                         'license': 'CC BY 3.0', 'licenseUrl': LICENSE, 'attribution': ATTRIBUTION,
                         'retrieved': '2026-12-10', 'basis': 'tricubic Hermite, 12 native volume elements',
                         'nativeExteriorPatchCount': exterior,
                         'changes': 'Sampled the exterior Hermite faces at 12 subdivisions per direction and converted reference millimetres to GLB metres.'},
              'muscleIds': [item['id']], 'referenceBoneIds': [],
              'models': [model], 'assets': [{'path': NAME, 'byteLength': len(blob), 'modelCount': 1,
                                            'sha256': sha256(blob).hexdigest()}],
              'limitations': '原来源只提供左侧。该形态可独立浏览，目前尚未与主人体图谱手部采集姿势对位。'}
    (output / 'manifest.json').write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f'Converted the left palmaris brevis from {exterior} exterior finite-element patches.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, default=Path('reference/anatomy/muscle-pmr-palmaris-brevis'), nargs='?')
    parser.add_argument('--output', type=Path, default=Path('public/anatomy/muscles/native-references/palmaris-brevis'))
    args = parser.parse_args()
    export(args.input, args.output)

