"""Derive selectable reference regions from the atlas's real outer skin shell."""

from array import array
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from build_muscles import add_geometry, glb_bytes, model_document


ROOT = Path(__file__).resolve().parents[1]
ANATOMY = ROOT / 'public' / 'anatomy'
REFERENCE_PATH = ANATOMY / 'skin-reference' / 'full-body-outer-skin-reference.glb'
SKELETON_PATH = ANATOMY / 'skeleton' / 'full-skeleton.glb'
THUMB_PATH = ANATOMY / 'c-reference' / 'right-thumb-skin-reference.glb'
OUTPUT = ANATOMY / 'skin'
REGIONAL_ASSETS = {
    '头颈': 'head-neck.glb',
    '背部': 'back.glb',
    '胸腹与盆底': 'thorax-abdomen-pelvis.glb',
    '肩带与上肢': 'upper-limbs.glb',
    '盆带与下肢': 'lower-limbs.glb',
}
LANDMARKS = {
    'frontal': 'FMA52734', 'occipital': 'FMA52735', 'mandible': 'FMA52748',
    'atlas': 'FMA12519', 'c7': 'FMA12525', 'sternum': 'FMA7485',
    'tenthRibLeft': 'FMA8472', 'tenthRibRight': 'FMA8445',
    'iliacLeft': 'FMA16587', 'iliacRight': 'FMA16586', 'sacrum': 'FMA16202',
    'clavicleLeft': 'FMA13323', 'clavicleRight': 'FMA13322',
    'humerusLeft': 'FMA23131', 'humerusRight': 'FMA23130',
    'radiusLeft': 'FMA23465', 'radiusRight': 'FMA23464',
    'ulnaLeft': 'FMA23468', 'ulnaRight': 'FMA23467',
    'femurLeft': 'FMA24475', 'femurRight': 'FMA24474',
    'tibiaLeft': 'FMA24478', 'tibiaRight': 'FMA24477',
    'talusLeft': 'FMA24483', 'talusRight': 'FMA24482',
}


class MeshGlb:
    def __init__(self, path):
        self.data = path.read_bytes()
        magic, version, length, json_size, json_type = struct.unpack_from('<4s4I', self.data)
        if (magic, version, length, json_type) != (b'glTF', 2, len(self.data), 0x4E4F534A):
            raise ValueError(f'Invalid glTF header in {path}')
        self.document = json.loads(self.data[20:20 + json_size])
        bin_size, bin_type = struct.unpack_from('<2I', self.data, 20 + json_size)
        if bin_type != 0x004E4942 or 28 + json_size + bin_size != length:
            raise ValueError(f'Invalid glTF binary buffer in {path}')
        self.binary = memoryview(self.data)[28 + json_size:]
        self.nodes = {node['name']: node for node in self.document['nodes'] if 'mesh' in node}

    def read_accessor(self, index):
        accessor = self.document['accessors'][index]
        view = self.document['bufferViews'][accessor['bufferView']]
        if 'sparse' in accessor or 'byteStride' in view or view['buffer'] != 0:
            raise ValueError('Expected a packed local accessor')
        dtype = {5123: '<u2', 5125: '<u4', 5126: '<f4'}[accessor['componentType']]
        width = {'SCALAR': 1, 'VEC3': 3}[accessor['type']]
        offset = view.get('byteOffset', 0) + accessor.get('byteOffset', 0)
        return np.frombuffer(self.binary, dtype=dtype, count=accessor['count'] * width,
                             offset=offset).reshape(-1, width)

    def read_primitive(self, name):
        node = self.nodes[name]
        if set(node) & {'translation', 'rotation', 'scale', 'matrix'}:
            raise ValueError(f'{name} should already be in the atlas frame')
        primitive, = self.document['meshes'][node['mesh']]['primitives']
        if primitive.get('mode', 4) != 4:
            raise ValueError(f'{name} is not a triangle mesh')
        return primitive

    def read_mesh(self, name):
        primitive = self.read_primitive(name)
        attributes = primitive['attributes']
        return (self.read_accessor(attributes['POSITION']), self.read_accessor(attributes['NORMAL']),
                self.read_accessor(primitive['indices']).reshape(-1, 3))

    def source_bounds_mm(self, name):
        primitive = self.read_primitive(name)
        positions = self.read_accessor(primitive['attributes']['POSITION']).astype(np.float64) * 1000
        return np.stack((positions.min(axis=0), positions.max(axis=0)))


def classify(points, landmarks):
    x, y, z = points.T
    lateral = abs(x)
    labels = np.full(len(points), 25, dtype=np.int16)
    posterior = z < np.interp(y, [800., 930., 1050., 1200., 1340.], [51., 54., 60., 72., 66.])
    labels[posterior] = 26

    xiphoid_y = landmarks['sternum'][0, 1]
    rib_margin_y = np.mean([landmarks['tenthRib' + side][0, 1] for side in ('Left', 'Right')])
    chest_lower = np.interp(lateral, [0., 25., 130., 175.],
                            [xiphoid_y, xiphoid_y - 4., rib_margin_y + 30., rib_margin_y + 18.])
    labels[(~posterior) & (y >= chest_lower)] = 24

    clavicle_y = np.mean([landmarks['clavicle' + side][1, 1] for side in ('Left', 'Right')])
    c7_y = landmarks['c7'][:, 1].mean()
    occipital_y = landmarks['occipital'][0, 1]
    atlas_y = landmarks['atlas'][:, 1].mean()
    mandible_y = landmarks['mandible'][0, 1]
    neck_lower = np.interp(z, [35., 100., 172.], [c7_y, c7_y - 20., clavicle_y - 27.])
    head_lower = np.interp(z, [45., 92., 165.], [(occipital_y + atlas_y) / 2, 1455., mandible_y + 1.])
    head = y >= head_lower
    labels[(y >= neck_lower) & ~head] = 23
    frontal_y = landmarks['frontal'][:, 1].mean()
    face_limit = np.interp(lateral, [0., 40., 61., 79.], [122., 113., 70., 50.])
    hairline = frontal_y + np.interp(lateral, [0., 45., 80.], [8., 5., -51.])
    labels[head] = 21
    labels[head & (y < hairline) & (z > face_limit)] = 22

    # The vertical contour samples lie in the gap between the hanging forearm and torso.
    # Above the axilla the coronal dividing line is a reference surface convention.
    arm_limit = np.interp(y, [620., 680., 780., 835., 900., 940., 1000., 1035.,
                             1100., 1150., 1240., 1300., 1340., 1370., 1385.],
                          [195., 192., 194., 192., 177., 167., 157., 159.,
                           154., 149., 151., 143., 128., 115., 105.])
    shoulder_blend = np.clip((y - 1100.) / 55., 0., 1.)
    arm_limit += shoulder_blend * (.55 * np.maximum(0., z - 100.) + .18 * np.maximum(0., 20. - z))
    upper_extremity = (lateral > arm_limit) & (y > 620.) & (y < (clavicle_y + c7_y) / 2 + 13.)

    perineum_ceiling = 801. - .4 * np.maximum(lateral - 20., 0.)
    perineum = ((lateral < 49.) & (y >= 689.) & (y < perineum_ceiling) & (z > -9.) &
                ~upper_extremity)
    labels[perineum] = 27

    for side, hemisphere, offset in (('Left', x >= 0., 0), ('Right', x < 0., 7)):
        def value(bone, bound):
            return landmarks[bone + side][bound, 1]

        elbow_y = (value('humerus', 0) + value('ulna', 1)) / 2
        wrist_y = (value('radius', 0) + value('ulna', 0)) / 2
        arm = upper_extremity & hemisphere
        labels[arm & (y >= elbow_y)] = 28 + offset
        labels[arm & (y < elbow_y) & (y >= wrist_y)] = 29 + offset
        labels[arm & (y < wrist_y)] = 30 + offset

        pelvic_crest = value('iliac', 1)
        femoral_head_y = value('femur', 1)
        gluteal_fold_y = landmarks['sacrum'][0, 1] - 8. - .11 * abs(lateral - 85.)
        inguinal_y = np.interp(lateral, [0., 45., 100., 145., 180.],
                              [femoral_head_y - 64., femoral_head_y - 64., femoral_head_y - 1.,
                               femoral_head_y + 36., femoral_head_y + 46.])
        hip_domain = hemisphere & ~upper_extremity & ~perineum
        labels[hip_domain & posterior & (y < pelvic_crest - 10.) & (y >= gluteal_fold_y)] = 31 + offset
        leg = hip_domain & (((~posterior) & (y < inguinal_y)) | (posterior & (y < gluteal_fold_y)))
        knee_y = (value('femur', 0) + value('tibia', 1)) / 2
        ankle_y = (value('tibia', 0) + value('talus', 1)) / 2 + 18.
        labels[leg & (y >= knee_y)] = 32 + offset
        labels[leg & (y < knee_y) & (y >= ankle_y)] = 33 + offset
        labels[leg & (y < ankle_y)] = 34 + offset

    return labels


def edge_topology(faces):
    edge_rows = np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1).astype(np.uint64)
    edge_keys = (edge_rows[:, 0] << 32) | edge_rows[:, 1]
    order = np.argsort(edge_keys, kind='stable')
    _, starts, counts = np.unique(edge_keys[order], return_index=True, return_counts=True)
    if np.any(counts > 2):
        raise ValueError('Unexpected nonmanifold source edge')
    paired = starts[counts == 2]
    return order[paired] // 3, order[paired + 1] // 3, order[starts[counts == 1]] // 3


def face_components(labels, edge_left, edge_right):
    same_label = labels[edge_left] == labels[edge_right]
    graph = coo_matrix((np.ones(np.count_nonzero(same_label), dtype=bool),
                        (edge_left[same_label], edge_right[same_label])),
                       shape=(len(labels), len(labels)))
    return connected_components(graph, directed=False)


def remove_mesh_islands(labels, edge_left, edge_right):
    revised = labels.copy()
    for _ in range(4):
        _, components = face_components(revised, edge_left, edge_right)
        sizes = np.bincount(components)
        different_label = revised[edge_left] != revised[edge_right]
        first = edge_left[different_label]
        second = edge_right[different_label]
        contacts = np.concatenate((np.stack((components[first], revised[second]), axis=1),
                                   np.stack((components[second], revised[first]), axis=1)))
        replacements = np.zeros(len(sizes), dtype=np.int16)
        for component in np.flatnonzero(sizes <= 150):
            neighbors = contacts[contacts[:, 0] == component, 1]
            # A larger small island is reassigned only when every adjacent face
            # agrees. This keeps the groin crease and the axillary join connected.
            if len(neighbors) and (sizes[component] <= 28 or np.all(neighbors == neighbors[0])):
                replacements[component] = np.bincount(neighbors).argmax()
        apply_mask = replacements[components] > 0
        if not np.any(apply_mask):
            break
        revised[apply_mask] = replacements[components[apply_mask]]
    return revised


def compare_thumb(labels, positions, faces):
    thumb_positions, _, thumb_faces = MeshGlb(THUMB_PATH).read_mesh('A_REF_SKIN_THUMB_R_V1')
    hand_triangles = {triangle.tobytes() for triangle in positions[faces[labels == 37]]}
    if not all(triangle.tobytes() in hand_triangles for triangle in thumb_positions[thumb_faces]):
        raise ValueError('Right-thumb reference contains triangles outside IN-037')
    return len(thumb_faces)


def write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


def export():
    catalog = json.loads((ROOT / 'src' / 'skin-catalog.json').read_text(encoding='utf-8'))
    if [row['id'] for row in catalog] != [f'IN-{code:03d}' for code in range(21, 42)]:
        raise ValueError('Skin catalog must contain the 21 workbook rows in order')
    reference = MeshGlb(REFERENCE_PATH)
    parent = json.loads(REFERENCE_PATH.with_suffix('.manifest.json').read_text(encoding='utf-8'))
    reference_hash = sha256(reference.data).hexdigest()
    if reference_hash != parent['assetSha256']:
        raise ValueError('Reference GLB conflicts with its source manifest')
    skeleton = MeshGlb(SKELETON_PATH)
    landmarks = {key: skeleton.source_bounds_mm(fma) for key, fma in LANDMARKS.items()}
    positions, normals, faces = reference.read_mesh(parent['referenceId'])
    triangles_mm = positions[faces].astype(np.float64) * 1000
    candidates = classify(triangles_mm.mean(axis=1), landmarks)
    edge_left, edge_right, open_faces = edge_topology(faces)
    labels = remove_mesh_islands(candidates, edge_left, edge_right)
    if set(labels) != set(range(21, 42)):
        raise ValueError('Expected all 21 skin labels on the original faces')
    if len(open_faces) != parent['geometry']['boundaryEdgeCount']:
        raise ValueError('Source open edge count differs from reference manifest')
    _, components = face_components(labels, edge_left, edge_right)
    areas = np.linalg.norm(np.cross(triangles_mm[:, 1] - triangles_mm[:, 0],
                                    triangles_mm[:, 2] - triangles_mm[:, 0]), axis=1) / 2
    seam = labels[edge_left] != labels[edge_right]
    seams = Counter(tuple(pair) for pair in np.sort(np.stack((labels[edge_left[seam]],
                                                            labels[edge_right[seam]]), axis=1), axis=1))
    open_count = Counter(labels[open_faces])
    interface_count = Counter(labels[edge_left[seam]]) + Counter(labels[edge_right[seam]])
    thumb_count = compare_thumb(labels, positions, faces)
    assets, models, face_assignments = [], [], []
    OUTPUT.mkdir(parents=True, exist_ok=True)
    for region, filename in REGIONAL_ASSETS.items():
        document = model_document('Atlas BodyParts3D regional skin builder', parent['source']['attribution'])
        document['materials'][0] = {'name': 'Outer skin', 'pbrMetallicRoughness': {
            'baseColorFactor': [.62, .42, .32, 1], 'roughnessFactor': .82, 'metallicFactor': 0,
        }}
        binary = bytearray()
        for row in (row for row in catalog if row['region'] == region):
            code = int(row['id'][3:])
            original_indices = np.flatnonzero(labels == code)
            face_assignments.append(original_indices)
            selection = faces[original_indices]
            vertex_indices, local_faces = np.unique(selection, return_inverse=True)
            local_faces = local_faces.reshape(-1, 3)
            if not np.array_equal(positions[vertex_indices][local_faces], positions[selection]):
                raise ValueError(f'{row["id"]} changed source triangle positions')
            if row['side'] in ('左', '右'):
                side_sign = 1 if row['side'] == '左' else -1
                if (np.min(triangles_mm[original_indices, :, 0].mean(axis=1) * side_sign) < 0 or
                        np.min(positions[vertex_indices, 0] * side_sign) < -.010):
                    raise ValueError(f'{row["id"]} crosses the opposite anatomical side beyond its shared boundary')
            actual_boundary = len(edge_topology(local_faces)[2])
            if actual_boundary != open_count[code] + interface_count[code]:
                raise ValueError(f'{row["id"]} introduces a boundary without a matching neighbor')
            part = {'fmaId': parent['source']['fmaId'], 'nameEn': 'Skin',
                    'archive': 'PART-OF', 'sourceFile': Path(parent['source']['file']).name,
                    'sourceNodeId': parent['referenceId'], 'sourceTriangleCount': len(faces),
                    'triangleCount': len(original_indices), 'method': 'regional face subset',
                    'sourceIndexedFaceSha256': sha256(original_indices.astype('<u4').tobytes()).hexdigest()}
            model = add_geometry(document, binary, row, filename, array('f', positions[vertex_indices].ravel()),
                                 array('f', normals[vertex_indices].ravel()), local_faces.ravel().tolist(), [part])
            document['nodes'][-1]['extras'] = {'anatomyId': row['id'], 'layer': 'skin'}
            _, component_indices = np.unique(components[original_indices], return_inverse=True)
            component_areas = np.bincount(component_indices, weights=areas[original_indices])
            model['topology'] = {'edgeConnectedComponentCount': len(component_areas),
                                 'largestComponentAreaFraction': round(component_areas.max() / component_areas.sum(), 6),
                                 'sourceOpenEdgeCount': open_count[code], 'sharedBoundaryEdgeCount': interface_count[code]}
            models.append(model)
        glb = glb_bytes(document, binary)
        (OUTPUT / filename).write_bytes(glb)
        assets.append({'path': filename, 'region': region, 'sha256': sha256(glb).hexdigest(),
                       'byteLength': len(glb), 'modelCount': len(document['nodes'])})

    if not np.array_equal(np.sort(np.concatenate(face_assignments)), np.arange(len(faces))):
        raise ValueError('Every original face must appear exactly once')
    manifest = {
        'dataset': parent['source']['dataset'], 'referencePopulation': 'adult male reference model',
        'attribution': parent['source']['attribution'], 'license': parent['source']['license'],
        'licenseUrl': parent['source']['licenseUrl'], 'sourceUrl': parent['source']['archiveUrl'],
        'frame': 'BP3D4-GLB-v1', 'coordinates': parent['coordinates'],
        'coverage': {'planned': len(catalog), 'available': len(models), 'missing': len(catalog) - len(models)},
        'assets': assets, 'models': sorted(models, key=lambda model: model['id']),
        'parentSurface': {'path': '../skin-reference/' + REFERENCE_PATH.name, 'nodeId': parent['referenceId'],
                          'sha256': reference_hash, 'sourceFile': parent['source']['file']},
        'partition': {
            'status': 'atlas regional reference boundaries',
            'method': 'Classify original face centroids in atlas space using same-frame skeletal bounds and exterior contours. Reassign islands of up to 28 triangles by adjacent-label majority, or up to 150 when all neighbors have the same label.',
            'limitations': '表面区界为此成年男性参考个体的近似定位，依据骨性标志和外形设置。发际、面颈、腋窝、胸腹、腹股沟、臀沟及会阴过渡随个体与所用定义而异。会阴区按外表皮肤连续面分区。两侧按三角面中心分区，中线附近的原始网格顶点可轻微越过中线。源网格既有开边保留，分片为共享边界的开放表面。',
            'landmarks': {name: {'fmaId': LANDMARKS[name], 'boundsMm': bounds.round(3).tolist()}
                          for name, bounds in landmarks.items()},
            'skeletonSha256': sha256(skeleton.data).hexdigest(),
            'sourceVertexCount': len(positions), 'sourceTriangleCount': len(faces),
            'assignedExactlyOnce': True, 'sourceOpenEdgeCount': len(open_faces),
            'introducedUnmatchedEdgeCount': 0, 'generatedTriangleCount': 0,
            'sharedBoundaryEdgeCount': int(np.count_nonzero(seam)),
            'smallIslandReassignedTriangleCount': int(np.count_nonzero(labels != candidates)),
            'rightThumbReferenceTriangleCountInRightHand': thumb_count,
            'sharedBoundaries': [{'itemIds': [f'IN-{first:03d}', f'IN-{second:03d}'], 'edgeCount': count}
                                 for (first, second), count in sorted(seams.items())],
        },
    }
    write_json(OUTPUT / 'manifest.json', manifest)
    print(f'Exported {len(models)} skin regions across {len(assets)} GLBs, retaining all {len(faces):,} faces.',
          f'{np.count_nonzero(seam):,} shared edges and {len(open_faces):,} inherited open edges.')


if __name__ == '__main__':
    export()
