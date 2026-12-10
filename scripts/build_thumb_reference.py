"""Extract the outer right-thumb skin patch from the official BodyParts3D ZIP."""

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path, PurePosixPath
import struct
from zipfile import ZipFile

import numpy as np


SKIN_FILE = 'FJ2810.obj'
PROXIMAL_FILE = 'FJ3327.obj'
DISTAL_FILE = 'FJ3198.obj'
NODE_ID = 'A_REF_SKIN_THUMB_R_V1'
ASSET_NAME = 'right-thumb-skin-reference.glb'
STEM = 'right-thumb-skin-reference'
SOURCE_ARC = 'https://dbarchive.biosciencedbc.jp/data/bodyparts3d/LATEST/partof_BP3D_4.0_obj_99.zip'
LICENSE_URL = 'https://dbarchive.biosciencedbc.jp/en/bodyparts3d/lic.html'
ATTRIBUTION = 'BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International'
AXIAL_LIMITS_MM = (-8.0, 52.0)
RADIUS_MM = 18.0


def read_obj(archive, member):
    positions, normals, triangles = [], [], []
    with archive.open(member) as file:
        for line in file:
            if line.startswith(b'v '):
                positions.append([float(value) for value in line.split()[1:4]])
            elif line.startswith(b'vn '):
                normals.append([float(value) for value in line.split()[1:4]])
            elif line.startswith(b'f '):
                corners = [corner.split(b'/') for corner in line.split()[1:]]
                if len(corners) != 3 or any(corner[0] != corner[2] for corner in corners):
                    raise ValueError(f'{member} must have triangular faces and matched position/normal indices')
                triangles.append([int(corner[0]) - 1 for corner in corners])
    return np.array(positions), np.array(normals), np.array(triangles)


def to_glb_axes(vectors):
    return vectors[..., [0, 2, 1]] * [1, 1, -1]


def components(faces):
    neighbors = defaultdict(set)
    for a, b, c in faces:
        neighbors[a].update((b, c))
        neighbors[b].update((a, c))
        neighbors[c].update((a, b))
    unseen = set(neighbors)
    while unseen:
        queue = [unseen.pop()]
        group = queue.copy()
        while queue:
            for vertex in sorted(neighbors[queue.pop()]):
                if vertex in unseen:
                    unseen.remove(vertex)
                    queue.append(vertex)
                    group.append(vertex)
        yield np.array(sorted(group))


def crop_skin(positions, normals, faces, origin, axis):
    offset = positions - origin
    axial = offset @ axis
    radial = offset - axial[:, None] * axis
    radius = np.linalg.norm(radial, axis=1)
    inside = (axial >= AXIAL_LIMITS_MM[0]) & (axial <= AXIAL_LIMITS_MM[1]) & (radius <= RADIUS_MM)
    crop_faces = faces[inside[faces].all(axis=1)]

    radial_numerators = np.sum(normals * radial, axis=1)
    candidate_layers = []
    outer = []
    for vertices in components(crop_faces):
        median_dot = float(np.median(radial_numerators[vertices] / radius[vertices]))
        layer = {'vertexCount': len(vertices), 'medianRadialNormalDot': round(median_dot, 6)}
        candidate_layers.append(layer)
        if median_dot > 0.5:
            outer.append(vertices)
    if len(outer) != 1:
        raise ValueError(f'Expected a single outward skin layer, got {candidate_layers}')

    vertices = outer[0]
    outer_faces = crop_faces[np.isin(crop_faces, vertices).all(axis=1)]
    return positions[vertices], normals[vertices], np.searchsorted(vertices, outer_faces), candidate_layers


def inspect_patch(positions, normals, faces, origin, axis):
    edge_counts = Counter(tuple(sorted((a, b))) for face in faces for a, b in zip(face, np.roll(face, -1)))
    boundary_edges = [(a, b) for (a, b), count in edge_counts.items() if count == 1]
    if not boundary_edges or any(count > 2 for count in edge_counts.values()):
        raise ValueError('Expected a cropped manifold skin surface with an open proximal border')
    axial = (positions - origin) @ axis
    tip = positions[np.argmax(axial)]
    distal_border = float(max(axial[vertex] for edge in boundary_edges for vertex in edge))
    face_normals = np.cross(positions[faces[:, 1]] - positions[faces[:, 0]], positions[faces[:, 2]] - positions[faces[:, 0]])
    if (np.linalg.norm(face_normals, axis=1) < 1e-9).any():
        raise ValueError('The patch contains degenerate triangles')
    normal_agreement = float(np.mean(np.sum(face_normals * normals[faces].mean(axis=1), axis=1) > 0))
    if normal_agreement < 0.98:
        raise ValueError('Source triangle winding and vertex normals disagree')
    return tip, float(axial.max()), distal_border, len(boundary_edges), normal_agreement


def write_glb(path, positions, normals, faces):
    positions = positions.astype('<f4')
    normals = normals.astype('<f4')
    faces = faces.astype('<u2')
    buffers = [positions.tobytes(), normals.tobytes(), faces.tobytes()]
    gltf = {
        'asset': {'version': '2.0', 'generator': 'BodyParts3D outer skin crop', 'copyright': ATTRIBUTION},
        'scene': 0,
        'scenes': [{'nodes': [0]}],
        'nodes': [{'name': NODE_ID, 'mesh': 0, 'extras': {'sourceFmaId': 'FMA7163', 'referenceOnly': True}}],
        'meshes': [{'name': NODE_ID, 'primitives': [{'attributes': {'POSITION': 0, 'NORMAL': 1}, 'indices': 2, 'material': 0}]}],
        'materials': [{'name': 'Outer skin reference', 'pbrMetallicRoughness': {'baseColorFactor': [0.60, 0.36, 0.27, 1], 'metallicFactor': 0, 'roughnessFactor': 0.76}}],
        'accessors': [
            {'bufferView': 0, 'componentType': 5126, 'count': len(positions), 'type': 'VEC3', 'min': positions.min(axis=0).tolist(), 'max': positions.max(axis=0).tolist()},
            {'bufferView': 1, 'componentType': 5126, 'count': len(normals), 'type': 'VEC3'},
            {'bufferView': 2, 'componentType': 5123, 'count': faces.size, 'type': 'SCALAR'},
        ],
        'buffers': [{'byteLength': sum(len(buffer) for buffer in buffers)}],
        'bufferViews': [
            {'buffer': 0, 'byteOffset': 0, 'byteLength': len(buffers[0]), 'target': 34962},
            {'buffer': 0, 'byteOffset': len(buffers[0]), 'byteLength': len(buffers[1]), 'target': 34962},
            {'buffer': 0, 'byteOffset': len(buffers[0]) + len(buffers[1]), 'byteLength': len(buffers[2]), 'target': 34963},
        ],
    }
    descriptor = json.dumps(gltf, ensure_ascii=False, separators=(',', ':')).encode('utf-8')
    descriptor += b' ' * (-len(descriptor) % 4)
    binary = b''.join(buffers)
    binary += b'\0' * (-len(binary) % 4)
    content = struct.pack('<4sII', b'glTF', 2, 28 + len(descriptor) + len(binary))
    content += struct.pack('<I4s', len(descriptor), b'JSON') + descriptor
    content += struct.pack('<I4s', len(binary), b'BIN\0') + binary
    path.write_bytes(content)
    return hashlib.sha256(content).hexdigest()


def rounded(values):
    return np.round(values, 7).tolist()


def build(archive_path, output_path):
    with ZipFile(archive_path) as archive:
        files = {PurePosixPath(name).name: name for name in archive.namelist()}
        positions, normals, faces = read_obj(archive, files[SKIN_FILE])
        proximal = read_obj(archive, files[PROXIMAL_FILE])[0]
        distal = read_obj(archive, files[DISTAL_FILE])[0]

    origin = proximal.mean(axis=0)
    distal_center = distal.mean(axis=0)
    axis = distal_center - origin
    axis /= np.linalg.norm(axis)
    positions, normals, faces, layers = crop_skin(positions, normals, faces, origin, axis)
    tip, tip_t, distal_border, edge_count, normal_agreement = inspect_patch(positions, normals, faces, origin, axis)
    bones_max_t = float(((distal - origin) @ axis).max())
    if distal_border >= 8.0 or tip_t <= bones_max_t:
        raise ValueError('Distal coverage check failed')

    output_path.mkdir(parents=True, exist_ok=True)
    glb_positions = to_glb_axes(positions) * 0.001
    glb_normals = to_glb_axes(normals / np.linalg.norm(normals, axis=1)[:, None])
    digest = write_glb(output_path / ASSET_NAME, glb_positions, glb_normals, faces)
    manifest = {
        'asset': ASSET_NAME,
        'assetSha256': digest,
        'referenceId': NODE_ID,
        'structureName': '右手拇指局部外皮参考',
        'side': 'right',
        'referenceOnly': True,
        'boundaries': {'cropBoundary': 'open proximal edge', 'nailBoundary': 'not segmented or verified'},
        'source': {
            'dataset': 'BodyParts3D 4.0 PART-OF, 99% polygon reduction',
            'archiveUrl': SOURCE_ARC,
            'skin': {'fmaId': 'FMA7163', 'name': 'skin', 'file': files[SKIN_FILE]},
            'orientationReferences': [{'fmaId': 'FMA24450', 'file': files[PROXIMAL_FILE]}, {'fmaId': 'FMA24459', 'file': files[DISTAL_FILE]}],
            'license': 'CC BY 4.0',
            'licenseUrl': LICENSE_URL,
            'attribution': ATTRIBUTION,
        },
        'coordinates': {
            'units': 'metres',
            'origin': 'BodyParts3D reference origin',
            'positiveX': 'subject left',
            'positiveY': 'superior',
            'positiveZ': 'anterior',
            'fromSourceMillimetres': '(x, y, z) → (x, z, -y) × 0.001',
            'sourceToGlbColumnVectorMatrixRows': [[0.001, 0, 0, 0], [0, 0, 0.001, 0], [0, -0.001, 0, 0], [0, 0, 0, 1]],
            'min': rounded(glb_positions.min(axis=0)),
            'max': rounded(glb_positions.max(axis=0)),
        },
        'roi': {
            'description': 'Whole original triangles within a bone-axis cylinder, using only the original outward skin component.',
            'proximalVertexMeanSourceMm': rounded(origin),
            'distalVertexMeanSourceMm': rounded(distal_center),
            'proximalVertexMeanGlbM': rounded(to_glb_axes(origin) * 0.001),
            'distalVertexMeanGlbM': rounded(to_glb_axes(distal_center) * 0.001),
            'axisFromProximalToDistalGlb': rounded(to_glb_axes(axis)),
            'axialIntervalMm': AXIAL_LIMITS_MM,
            'radialLimitMm': RADIUS_MM,
            'extentsAlongGlbAxesMm': rounded(np.ptp(glb_positions, axis=0) * 1000),
            'distalMostOuterVertexGlbM': rounded(to_glb_axes(tip) * 0.001),
            'landmarkMethod': 'Geometric vertex means and maximum projection; not named anatomical fiducials.',
        },
        'validation': {
            'vertexCount': len(positions),
            'triangleCount': len(faces),
            'boundaryEdgeCount': edge_count,
            'sourceComponentNormalChecks': layers,
            'sourceWindingNormalAgreement': round(normal_agreement, 6),
            'distalmostBoundaryAxialMm': round(distal_border, 5),
            'distalCoverageBeyondDistalPhalanxAlongAxisMm': round(tip_t - bones_max_t, 5),
        },
    }
    (output_path / f'{STEM}.manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f'{ASSET_NAME}: {len(positions)} vertices, {len(faces)} triangles, SHA-256 {digest}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='The official PART-OF BodyParts3D 4.0 ZIP archive')
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parents[1] / 'public/anatomy/c-reference')
    args = parser.parse_args()
    build(args.archive, args.output)
