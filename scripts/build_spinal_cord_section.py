"""Build the C4/C5 axial atlas detail from pinned public MRI mask slices."""

from array import array
from hashlib import sha256
import json

import mapbox_earcut
import nibabel as nib
import numpy as np
from shapely import LineString, Point, Polygon, box, orient_polygons, unary_union
from skimage.measure import find_contours

from build_muscles import add_geometry, glb_bytes, model_document
from build_skin_regions import ANATOMY, ROOT, MeshGlb


SOURCE_DIR = ROOT / 'reference' / 'anatomy' / 'spinal-cord'
OUTPUT_DIR = ANATOMY / 'spinal-cord'
ASSET = 'cervical-cross-section.glb'
REVISION = 'a0738046538232df8e09eba8d98899eada9c11d5'
DATASET_URL = 'https://github.com/spine-generic/data-multi-subject'
PAPER_URL = 'https://doi.org/10.1038/s41597-021-00941-8'
LICENSE_URL = DATASET_URL + '/blob/' + REVISION + '/LICENSE'
LABEL_DOC = 'https://spinalcordtoolbox.com/7.2/user_section/command-line/sct_label_vertebrae.html'
ANATOMY_URL = 'https://histology.oit.duke.edu/MBS/SysSci/SS-CNS/SS-CNS.html'
ATTRIBUTION = 'Spine Generic Public Database (Multi-Subject), Cohen-Adad et al., CC BY 4.0'
SOURCE_KEY = 'spine-generic-cervical-section'
ANCHOR_CORD = ANATOMY / 'organs' / 'A-hra-male-spinal-cord-reference.glb'
ANCHOR_DISC = ANATOMY / 'joints' / 'back.glb'
STEM = 'sub-sherbrooke01_T2star_'
INPUTS = {
    'label-GM_seg': '8de7ddf54c54f1eeb8ebdcd604cc1aee11638fbf42058644a0ca38b7ce9a6d5b',
    'label-SC_seg': '8d764c51960f1e2369cd24f21df651b9d64c45ada5cf1361610776e223752911',
    'label-discs_desc-warp_dlabel': '083debb07c59e4ab89be1b2844a4b7f1e3a728259d47196fb6c259f641b9c0eb',
}
HALF_THICKNESS_MM = .8


def read_mask(name):
    filename = STEM + name + '.nii.gz'
    path = SOURCE_DIR / filename
    if sha256(path.read_bytes()).hexdigest() != INPUTS[name]:
        raise ValueError(f'Unexpected mask contents: {path}')
    return nib.as_closest_canonical(nib.load(path))


def mask_polygon(mask, spacing, mid):
    contours = find_contours(mask.astype(float), .5, fully_connected='high')
    polygons = [Polygon((contour - mid) * spacing * [-1., 1.]) for contour in contours]
    if any(not polygon.is_valid for polygon in polygons):
        raise ValueError('Source mask has a non-simple boundary')
    polygon = max(polygons, key=lambda part: part.area)
    return polygon, len(polygons) - 1


def anchor_at_height(y_mm):
    cord = MeshGlb(ANCHOR_CORD)
    p, _, f = cord.read_mesh('NE-113')
    triangles = p[f].astype(float) * 1000
    cross_points = []
    for first, second in ((0, 1), (1, 2), (2, 0)):
        a, b = triangles[:, first], triangles[:, second]
        crosses = (a[:, 1] <= y_mm) != (b[:, 1] <= y_mm)
        a, b = a[crosses], b[crosses]
        at_plane = a + (b - a) * ((y_mm - a[:, 1]) / (b[:, 1] - a[:, 1]))[:, None]
        cross_points.append(at_plane[:, [0, 2]])
    section = np.vstack(cross_points)
    return (section.min(axis=0), section.max(axis=0)), sha256(cord.data).hexdigest()


def section_geometry(polygon, y, center, scale, offset=HALF_THICKNESS_MM):
    polygon = orient_polygons(polygon.simplify(0, preserve_topology=True))
    rings = [np.asarray(ring.coords[:-1], dtype=float) for ring in [polygon.exterior, *polygon.interiors]]
    flat = np.vstack(rings)
    triangle_indices = mapbox_earcut.triangulate_float64(flat, np.cumsum([len(r) for r in rings], dtype=np.uint32))
    if not len(triangle_indices):
        raise ValueError('Empty section triangulation')
    sections = flat * scale + center
    positions, normals, triangles = array('f'), array('f'), []
    for face_y, normal_y in ((y - offset, -1), (y + offset, 1)):
        start = len(positions) // 3
        for x, z in sections:
            positions.extend((x * .001, face_y * .001, z * .001))
            normals.extend((0., normal_y, 0.))
        for a, b, c in triangle_indices.reshape(-1, 3):
            ab, ac = flat[b] - flat[a], flat[c] - flat[a]
            ccw = (ab[0] * ac[1] - ab[1] * ac[0]) > 0
            indices = (a, b, c) if ccw == (normal_y < 0) else (a, c, b)
            triangles.extend(start + int(i) for i in indices)
    for ring in rings:
        points = ring * scale + center
        for a, b in zip(points, np.roll(points, -1, axis=0)):
            dx, dz = b - a
            length = np.hypot(dx, dz)
            if length < 1e-9:
                raise ValueError('Zero length section outline edge')
            normal = (dz / length, 0., -dx / length)
            start = len(positions) // 3
            for (x, z), height in ((a, y - offset), (a, y + offset), (b, y - offset), (b, y + offset)):
                positions.extend((x * .001, height * .001, z * .001))
                normals.extend(normal)
            triangles.extend((start, start + 1, start + 2, start + 2, start + 1, start + 3))
    return positions, normals, triangles


def input_record(key):
    filename = STEM + key + '.nii.gz'
    relative = f'derivatives/labels/sub-sherbrooke01/anat/{filename}'
    return {'nameEn': key, 'sourceFile': filename, 'sourceSha256': INPUTS[key],
            'archive': 'Spine Generic Public Database (Multi-Subject)',
            'sourceUrl': DATASET_URL + '/blob/' + REVISION + '/' + relative,
            'revision': REVISION, 'slice': 5, 'discLabel': 5}


def verify_geometry(positions, normals, faces):
    points = np.asarray(positions).reshape(-1, 3)
    directions = np.asarray(normals).reshape(-1, 3)
    faces = np.asarray(faces).reshape(-1, 3)
    a, b, c = np.transpose(points[faces], (1, 0, 2))
    areas = np.cross(b - a, c - a)
    if np.any(np.sum(areas * directions[faces].mean(axis=1), axis=1) <= 0):
        raise ValueError('Section has a degenerate or inverted triangle')
    _, welded = np.unique(points, axis=0, return_inverse=True)
    edges = np.sort(welded[faces][:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    if np.any(counts != 2):
        raise ValueError('Section has an unmatched mesh edge')


def export():
    gm, sc, discs = (read_mask(key) for key in INPUTS)
    if nib.aff2axcodes(gm.affine) != ('R', 'A', 'S') or not np.allclose(gm.affine, sc.affine):
        raise ValueError('Gray and cord masks need the same RAS-oriented voxel grid')
    disc_coords = np.argwhere(np.asarray(discs.dataobj) == 5)
    if len(disc_coords) != 1:
        raise ValueError('Expected one C4/C5 disc label')
    disc_world = nib.affines.apply_affine(discs.affine, disc_coords[0])
    disc_voxel = nib.affines.apply_affine(np.linalg.inv(gm.affine), disc_world)
    index = int(round(disc_voxel[2]))
    if index != 5:
        raise ValueError('Unexpected C4/C5 MRI slice')
    gm_mask, sc_mask = (np.asarray(item.dataobj[:, :, index]) > 0 for item in (gm, sc))
    if np.any(gm_mask & ~sc_mask):
        raise ValueError('Gray voxels fall outside the measured cord')
    nz = np.argwhere(sc_mask)
    mid = (nz.min(axis=0) + nz.max(axis=0)) / 2
    spacing = np.array(gm.header.get_zooms()[:2])
    gray, gray_other = mask_polygon(gm_mask, spacing, mid)
    cord, cord_other = mask_polygon(sc_mask, spacing, mid)
    white = cord.difference(gray)
    if not cord.covers(gray) or abs(white.area + gray.area - cord.area) > 1e-8:
        raise ValueError('White and gray masks do not partition the cord')
    bridge = gray.intersection(LineString([(0, -20), (0, 20)]))
    if bridge.is_empty or bridge.geom_type != 'LineString':
        raise ValueError('Expected one continuous central gray commissure')
    canal_z = bridge.centroid.y
    canal = Point(0, canal_z).buffer(.22, quad_segs=12)
    if not gray.covers(canal):
        raise ValueError('Central canal landmark does not lie within measured gray matter')

    disc = MeshGlb(ANCHOR_DISC)
    disc_bounds = disc.source_bounds_mm('JT-003')
    y = float(disc_bounds[:, 1].mean())
    (anchor_min, anchor_max), cord_hash = anchor_at_height(y)
    center = (anchor_min + anchor_max) / 2
    native_width, native_depth = np.subtract(cord.bounds[2:], cord.bounds[:2])
    scale = float(min((anchor_max - anchor_min) / [native_width, native_depth]))
    base_description = '第 4–5 颈椎椎间盘水平的横断展示。源于 Spine Generic 单名受试者的 MRI 分割，经等比缩放与图谱脊髓对位。'
    models = [
        ('NE-SPINAL-GRAY', '脊髓灰质', 'Spinal cord gray matter', '不分侧', ['灰质'],
         gray, 0xa06570, 'mri-segmentation-derived', base_description + '灰质轮廓来自手工分割。'),
        ('NE-SPINAL-WHITE', '脊髓白质', 'Spinal cord white matter', '不分侧', ['白质'],
         white, 0xe4d5ba, 'mri-segmentation-derived', base_description + '白质范围由脊髓整体分割减去灰质分割得到。'),
    ]
    horn_parts = []
    for anterior, chinese, en in ((True, '前角', 'anterior horn'), (False, '后角', 'posterior horn')):
        for left, side, side_en in ((True, '左', 'Left'), (False, '右', 'Right')):
            x_bounds = (.62, 30) if left else (-30, -.62)
            z_bounds = (canal_z + .23, 30) if anterior else (-30, canal_z - .23)
            horn = gray.intersection(box(x_bounds[0], z_bounds[0], x_bounds[1], z_bounds[1]))
            if horn.geom_type != 'Polygon' or horn.area < 1:
                raise ValueError(f'Expected one contiguous {side_en} {en}')
            horn_parts.append(horn)
            code = 'ANTERIOR' if anterior else 'POSTERIOR'
            id = f'NE-SPINAL-{code}-HORN-{"L" if left else "R"}'
            alt = '腹角' if anterior else '背角'
            models.append((id, chinese, f'{side_en} {en} of spinal gray matter', side,
                           [side + chinese, alt, side + alt], horn, 0xbe7079 if anterior else 0x8070a5,
                           'atlas-derived-region', '由 MRI 灰质轮廓划出的' + side + chinese + '参考区。角与中间带的分界在图谱中近似标示。'))
    horns = unary_union(horn_parts)
    if abs(sum(part.area for part in horn_parts) - horns.area) > 1e-8:
        raise ValueError('Named horn polygons overlap')
    intermediate = gray.difference(horns)
    if abs(intermediate.area + horns.area - gray.area) > 1e-8 or intermediate.geom_type != 'Polygon':
        raise ValueError('Named horns and central region must partition the measured gray matter')
    models.append(('NE-SPINAL-GRAY-INTERMEDIATE', '灰质中间区（分区参考）', 'Intermediate gray matter region (atlas subdivision)', '不分侧',
                   ['中间灰质', '灰质中间区', '灰质联合'], intermediate, 0xa06570, 'atlas-derived-region',
                   '灰质轮廓减去四个前后角分区后留下的连续区域，包含灰质联合。分界为图谱近似标示。'))
    models.append(('NE-SPINAL-CENTRAL-CANAL', '中央管', 'Central canal of spinal cord', '正中',
                   ['脊髓中央管', 'central canal'], canal, 0x537f9c, 'atlas-location-reference',
                   '灰质联合中央的小型定位标记。此 MRI 分割没有单独解析中央管，标记宽度供显示使用，不能用来测量管径。'))

    output_models = []
    doc = model_document('Spine Generic cervical cross-section builder', ATTRIBUTION)
    doc['materials'] = []
    binary = bytearray()
    mask_sources = [input_record(key) for key in INPUTS]
    for id, zh, en, side, aliases, polygon, color, representation, description in models:
        marker = id == 'NE-SPINAL-CENTRAL-CANAL'
        positions, normals, faces = section_geometry(polygon, y, center, scale,
                                                     HALF_THICKNESS_MM + (.09 if marker else 0))
        verify_geometry(positions, normals, faces)
        item = {'id': id, 'nameZh': zh, 'nameEn': en, 'side': side,
                'region': '背部', 'subgroup': '中枢神经系统'}
        record = add_geometry(doc, binary, item, ASSET, positions, normals, faces, mask_sources)
        material_id = len(doc['materials'])
        rgb = [(color >> shift & 255) / 255 for shift in (16, 8, 0)]
        doc['materials'].append({'name': en, 'pbrMetallicRoughness': {
            'baseColorFactor': rgb + [1], 'metallicFactor': 0, 'roughnessFactor': .78}})
        doc['meshes'][-1]['primitives'][0]['material'] = material_id
        doc['nodes'][-1]['extras'] = {'anatomyId': id, 'layer': 'organ',
                                     'representation': representation}
        record.update({'aliases': [id, zh, en, *aliases], 'description': description, 'color': color,
                       'representation': representation, 'registration': 'disc-level-display-registration',
                       'sourceKey': SOURCE_KEY, 'crossSection': 'cervical-c4-c5',
                       'geometryProvenance': {
                           'mri-segmentation-derived': 'contour of labeled MRI voxels',
                           'atlas-derived-region': 'subdivision of labeled gray matter',
                           'atlas-location-reference': 'illustrative central point in gray commissure',
                       }[representation]})
        output_models.append(record)

    output = glb_bytes(doc, binary)
    source = {'name': 'Spine Generic Public Database (Multi-Subject)', 'license': 'CC BY 4.0',
              'sourceUrl': DATASET_URL, 'licenseUrl': LICENSE_URL, 'paperUrl': PAPER_URL,
              'attribution': ATTRIBUTION, 'sourceCommit': REVISION}
    manifest = {
        'frame': 'BP3D4-GLB-v1',
        'coverage': {'planned': len(models), 'available': len(models), 'missing': 0},
        'assets': [{'path': ASSET, 'region': '背部', 'sha256': sha256(output).hexdigest(),
                    'byteLength': len(output), 'modelCount': len(models), 'sourceKey': SOURCE_KEY,
                    'representation': 'mri-segmentation-derived', 'license': 'CC BY 4.0'}],
        'models': output_models, 'supplementarySources': {SOURCE_KEY: source},
        'section': {
            'level': 'C4/C5 intervertebral disc', 'levelLabelDocumentation': LABEL_DOC,
            'anatomyReference': ANATOMY_URL, 'donor': 'sub-sherbrooke01', 'sourceSliceRAS': index,
            'sourceSliceBasis': 'Nearest source axial slice to the C4/C5 disc label in the same acquisition',
            'nativeVoxelSpacingMm': [round(float(v), 4) for v in gm.header.get_zooms()[:3]],
            'sourceDiscLabelVoxelRAS': disc_voxel.round(4).tolist(),
            'cordMaskVoxels': int(sc_mask.sum()), 'grayMaskVoxels': int(gm_mask.sum()),
            'outlineIslandsExcluded': {'gray': gray_other, 'cord': cord_other},
            'nativeAreasMm2': {'cord': cord.area, 'gray': gray.area, 'white': white.area},
            'atlasSectionHeightMm': y, 'atlasTransverseCenterMm': center.tolist(),
            'anchorId': 'NE-113', 'anchorSha256': cord_hash,
            'discAnchorId': 'JT-003', 'discAnchorSha256': sha256(disc.data).hexdigest(),
            'uniformScale': scale, 'displaySlabThicknessMm': 2 * HALF_THICKNESS_MM,
            'registrationNote': 'Scale native in-plane contours uniformly and align their midpoint to the HRA cord at the atlas C4/C5 disc height. Native axial slice normal is reoriented to atlas +Y. This is a same-level educational placement across donors.',
            'camera': {'direction': [0, -1, 0], 'up': [0, 0, 1],
                       'orientation': 'inferior view, anterior at top, subject right at screen left'},
            'defaultVisibleIds': [item[0] for item in models if item[0] != 'NE-SPINAL-GRAY'],
            'aggregateGrayId': 'NE-SPINAL-GRAY',
            'partitionedGrayIds': [item['id'] for item in output_models if item['representation'] == 'atlas-derived-region'],
            'limitations': '单名受试者的颈段切面。沿厚度方向只展示切面轮廓，脊髓其余节段的内部结构没有从该切面推算。前角、后角是测得灰质内的分区，中央管是独立的定位标记。颈段此处不设胸段形态的侧角。',
        },
    }
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUTPUT_DIR / ASSET).write_bytes(output)
    (OUTPUT_DIR / 'manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n',
                                              encoding='utf-8')
    print(f'Built {len(models)} structures from {gm_mask.sum()} gray and {sc_mask.sum()}'
          f' total MRI mask pixels at atlas y={y:.3f} mm.')


if __name__ == '__main__':
    export()

