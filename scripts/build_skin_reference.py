"""Export the primary outward full-body skin mesh from BodyParts3D 4.0."""

import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import struct
from zipfile import ZipFile

import numpy as np
from scipy.spatial import cKDTree

from build_thumb_reference import ATTRIBUTION, LICENSE_URL, SKIN_FILE, SOURCE_ARC, components, read_obj, to_glb_axes


NODE = 'A_REF_SKIN_BODY_V1'
STEM = 'full-body-outer-skin-reference'


def export_glb(path, vertices, normals, triangles):
    vertices = vertices.astype('<f4')
    normals = normals.astype('<f4')
    triangles = triangles.astype('<u2')
    payload = [vertices.tobytes(), normals.tobytes(), triangles.tobytes()]
    views = []
    offset = 0
    for section, target in zip(payload, [34962, 34962, 34963]):
        views.append({'buffer': 0, 'byteOffset': offset, 'byteLength': len(section), 'target': target})
        offset += len(section)

    document = {
        'asset': {'version': '2.0', 'generator': 'BodyParts3D skin reference export', 'copyright': ATTRIBUTION},
        'scene': 0,
        'scenes': [{'nodes': [0]}],
        'nodes': [{'name': NODE, 'mesh': 0, 'extras': {'sourceFmaId': 'FMA7163', 'referenceOnly': True}}],
        'meshes': [{'name': NODE, 'primitives': [{'attributes': {'POSITION': 0, 'NORMAL': 1}, 'indices': 2, 'material': 0}]}],
        'materials': [{'name': 'Outer skin reference', 'pbrMetallicRoughness': {'baseColorFactor': [0.60, 0.36, 0.27, 1], 'metallicFactor': 0, 'roughnessFactor': 0.76}}],
        'accessors': [
            {'bufferView': 0, 'componentType': 5126, 'count': len(vertices), 'type': 'VEC3', 'min': vertices.min(axis=0).tolist(), 'max': vertices.max(axis=0).tolist()},
            {'bufferView': 1, 'componentType': 5126, 'count': len(normals), 'type': 'VEC3'},
            {'bufferView': 2, 'componentType': 5123, 'count': triangles.size, 'type': 'SCALAR'},
        ],
        'bufferViews': views,
        'buffers': [{'byteLength': offset}],
    }
    descriptor = json.dumps(document, ensure_ascii=False, separators=(',', ':')).encode('utf-8')
    descriptor += b' ' * (-len(descriptor) % 4)
    binary = b''.join(payload)
    binary += b'\0' * (-len(binary) % 4)
    glb = struct.pack('<4sII', b'glTF', 2, 28 + len(descriptor) + len(binary))
    glb += struct.pack('<I4s', len(descriptor), b'JSON') + descriptor
    glb += struct.pack('<I4s', len(binary), b'BIN\0') + binary
    path.write_bytes(glb)
    return hashlib.sha256(glb).hexdigest()


def build(archive_path, output):
    with ZipFile(archive_path) as archive:
        member = next(name for name in archive.namelist() if name.rsplit('/', 1)[-1] == SKIN_FILE)
        vertices, normals, triangles = read_obj(archive, member)

    shells = sorted(components(triangles), key=len, reverse=True)
    outer_ids, inner_ids, *fragments = shells
    outer, inner = vertices[outer_ids], vertices[inner_ids]
    lower_inset = inner.min(0) - outer.min(0)
    upper_inset = outer.max(0) - inner.max(0)
    if not ((lower_inset > 0).all() and (upper_inset > 0).all()):
        raise ValueError('The second shell is not inset on every axis')
    if not (np.array_equal(outer.min(0), vertices.min(0)) and np.array_equal(outer.max(0), vertices.max(0))):
        raise ValueError('Dominant component does not retain all source bounds')

    _, nearest_ids = cKDTree(outer).query(inner)
    displacement = outer[nearest_ids] - inner
    outer_dot = np.sum(displacement * normals[outer_ids[nearest_ids]], axis=1)
    inner_dot = np.sum(displacement * normals[inner_ids], axis=1)
    if not (np.mean(outer_dot > 0) > 0.99 and np.mean(inner_dot < 0) > 0.99):
        raise ValueError('Sampled shell normals did not confirm nesting')

    outer_triangles = np.searchsorted(outer_ids, triangles[np.isin(triangles[:, 0], outer_ids)])
    inner_count = int(np.isin(triangles[:, 0], inner_ids).sum())
    edges = Counter(tuple(sorted((a, b))) for face in outer_triangles for a, b in zip(face, np.roll(face, -1)))
    face_normals = np.cross(outer[outer_triangles[:, 1]] - outer[outer_triangles[:, 0]], outer[outer_triangles[:, 2]] - outer[outer_triangles[:, 0]])
    lengths = np.linalg.norm(normals[outer_ids], axis=1)
    if len(outer) > 65535 or (lengths == 0).any() or not (np.sum(face_normals * normals[outer_ids][outer_triangles].mean(axis=1), axis=1) > 0).all():
        raise ValueError('The glTF index range or mesh normals are invalid')

    output.mkdir(parents=True, exist_ok=True)
    glb_positions = to_glb_axes(outer) * 0.001
    glb_normals = to_glb_axes(normals[outer_ids] / lengths[:, None])
    asset = f'{STEM}.glb'
    checksum = export_glb(output / asset, glb_positions, glb_normals, outer_triangles)
    manifest = {
        'asset': asset,
        'assetSha256': checksum,
        'referenceId': NODE,
        'structureName': '全身外皮参考',
        'referenceOnly': True,
        'source': {'dataset': 'BodyParts3D 4.0 PART-OF, 99% polygon reduction', 'fmaId': 'FMA7163', 'file': member, 'archiveUrl': SOURCE_ARC, 'license': 'CC BY 4.0', 'licenseUrl': LICENSE_URL, 'attribution': ATTRIBUTION},
        'coordinates': {
            'origin': 'BodyParts3D reference origin', 'units': 'metres', 'positiveX': 'subject left', 'positiveY': 'superior', 'positiveZ': 'anterior',
            'fromSourceMillimetres': '(x, y, z) → (x, z, -y) × 0.001',
            'sourceToGlbColumnVectorMatrixRows': [[0.001, 0, 0, 0], [0, 0, 0.001, 0], [0, -0.001, 0, 0], [0, 0, 0, 1]],
            'min': glb_positions.min(0).tolist(), 'max': glb_positions.max(0).tolist(),
        },
        'geometry': {
            'selection': 'Dominant outward shell with the absolute extent of the source. Original triangles and positions retained, existing openings preserved.',
            'vertexCount': len(outer), 'triangleCount': len(outer_triangles), 'boundaryEdgeCount': sum(n == 1 for n in edges.values()),
            'sourceVertexCount': len(vertices), 'sourceTriangleCount': len(triangles), 'sourceComponentCount': len(shells),
            'excludedInwardShell': {'vertexCount': len(inner), 'triangleCount': inner_count},
            'excludedSmallComponents': {'componentCount': len(fragments), 'vertexCount': sum(len(fragment) for fragment in fragments), 'triangleCount': len(triangles) - len(outer_triangles) - inner_count},
            'skinSubdivisionStatus': 'One reference mesh. No regional or nail plate boundaries assigned.',
        },
        'verification': {
            'preservesSourceBounds': True,
            'inwardShellMinInsetsMm': lower_inset.tolist(), 'inwardShellMaxInsetsMm': upper_inset.tolist(),
            'nearestOuterNormalsPointOutwardFraction': float(np.mean(outer_dot > 0)),
            'nearestInnerNormalsPointInwardFraction': float(np.mean(inner_dot < 0)),
            'medianProjectedShellOffsetMm': float(np.median(outer_dot)),
        },
    }
    (output / f'{STEM}.manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f'{asset}: {len(outer)} vertices, {len(outer_triangles)} triangles, SHA-256 {checksum}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='Official PART-OF BodyParts3D 4.0 ZIP archive')
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parents[1] / 'public/anatomy/skin-reference')
    options = parser.parse_args()
    build(options.archive, options.output)
