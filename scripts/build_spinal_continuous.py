"""Build the continuous PAM50 axial fields and the three reference meshes."""

import argparse
from array import array
import gzip
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import nibabel as nib
import numpy as np
from scipy.ndimage import gaussian_filter
from skimage.measure import find_contours, marching_cubes

from build_muscles import add_geometry, glb_bytes, model_document


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'public' / 'anatomy' / 'spinal-continuous'
SOURCE = 'https://osf.io/download/zchkp/'
SOURCE_SHA256 = '8347c7a240a54e7c44ecd9cc43ef7c3c650784757bf9ed8c8bb2f8587dfc8846'
LICENSE_URL = 'https://api.osf.io/v2/nodes/6zbyf/'
PAPER = 'https://doi.org/10.1016/j.neuroimage.2017.10.041'
MANUAL = 'https://spinalcordtoolbox.com/7.3/overview/concepts/pam50.html'
ATTRIBUTION = 'PAM50, De Leener et al.; copyright (c) 2014 École Polytechnique, Université de Montréal, MIT'
FRAME = 'PAM50-STRAIGHTENED-CORD-DISPLAY-v1'
INPUTS = ('cord', 'gm', 'wm', 'spinal_levels', 'spinal_midpoint')
TRACTS = (
    {'id': 'lateral-corticospinal-l', 'nameZh': '左皮质脊髓侧束', 'atlasIds': [4]},
    {'id': 'lateral-corticospinal-r', 'nameZh': '右皮质脊髓侧束', 'atlasIds': [5]},
    {'id': 'dorsal-columns', 'nameZh': '后索', 'atlasIds': [0, 1, 2, 3], 'combinedAtlasId': 53},
)
SPACING = .5
SMOOTH_SIGMA_VOX = (.45, .45, .6)
THRESHOLD = .5
NAMES = [f'{letter}{index}' for letter, count in (('C', 8), ('T', 12), ('L', 5), ('S', 5))
         for index in range(1, count + 1)]


def read_inputs(archive_path):
    inputs, provenance = {}, []
    with ZipFile(archive_path) as archive:
        for name in INPUTS:
            filename = f'PAM50_{name}.nii.gz'
            member, = (entry for entry in archive.namelist() if entry.endswith('/template/' + filename))
            data = archive.read(member)
            image = nib.Nifti1Image.from_bytes(gzip.decompress(data))
            inputs[name] = nib.as_closest_canonical(image)
            provenance.append({'path': member, 'sha256': sha256(data).hexdigest()})
    ref = inputs['cord']
    if nib.aff2axcodes(ref.affine) != ('R', 'A', 'S') or any(
            not np.allclose(item.affine, ref.affine) or item.shape != ref.shape for item in inputs.values()):
        raise ValueError('Inputs do not share a native RAS grid')
    if not np.allclose(ref.affine[:3, :3], np.eye(3) * SPACING):
        raise ValueError('Unexpected PAM50 grid spacing or obliquity')
    return inputs, provenance


def determine_volume(inputs):
    cord = np.asarray(inputs['cord'].dataobj) > THRESHOLD
    levels = np.asarray(inputs['spinal_levels'].dataobj)
    labeled = np.argwhere((levels > 0) & cord)
    lower, upper = labeled.min(axis=0), labeled.max(axis=0)
    middle = np.array(inputs['cord'].shape) // 2
    margin = 3
    x_low = int(lower[0] - margin)
    x_high = int(upper[0] + margin)
    a_low = int(lower[1] - margin)
    a_high = int(upper[1] + margin)
    z_low, z_high = int(lower[2]), int(upper[2])
    crop = (slice(x_low, x_high + 1), slice(a_low, a_high + 1), slice(z_low, z_high + 1))
    # Flip RAS X so display X increases towards the subject's left.
    fields = {name: np.asarray(inputs[name].dataobj[crop])[::-1].copy() for name in INPUTS}
    cord = fields['cord'] > THRESHOLD
    gm = (fields['gm'] > THRESHOLD) & cord
    wm = (fields['wm'] > THRESHOLD) & cord
    valid = np.any(gm, axis=(0, 1)) & np.any(wm, axis=(0, 1))
    known = np.flatnonzero(valid)
    if not len(known) or not np.array_equal(known, np.arange(known[0], cord.shape[2])):
        raise ValueError('Expected one contiguous paired tissue interval')
    if np.any((fields['gm'] > THRESHOLD) & ~cord):
        raise ValueError('The source gray mask exceeds the source cord')
    grid = {'lateralOriginMm': float((middle[0] - x_high) * SPACING),
            'anteriorOriginMm': float((a_low - middle[1]) * SPACING),
            'superiorOriginMm': 0.,
            'lateralCount': cord.shape[0], 'anteriorCount': cord.shape[1], 'sliceCount': cord.shape[2],
            'spacingMm': [SPACING, SPACING, SPACING],
            'lateralPositive': 'subject-left', 'anteriorPositive': 'anterior',
            'slicePositive': 'superior', 'sourceRasStartIndex': z_low, 'sourceRasEndIndex': z_high}
    return fields, cord, gm, wm, valid, grid, crop


def preserve_threshold(original, smoothed):
    # Fix the sign at every original voxel while allowing the interface
    # between samples to interpolate continuously.
    gap = 1. / 255.
    return np.where(original > THRESHOLD, np.maximum(smoothed, THRESHOLD + gap),
                    np.minimum(smoothed, THRESHOLD - gap))


def prepare_axial_fields(fields, cord, gm, valid):
    smooth_cord = preserve_threshold(cord, gaussian_filter(cord.astype(np.float32), SMOOTH_SIGMA_VOX,
                                                          mode='constant'))
    gray_prob = np.where(cord, np.clip(fields['gm'], 0., 1.), 0.).astype(np.float32)
    first = int(np.flatnonzero(valid)[0])
    smooth_gray = np.zeros_like(gray_prob)
    # Do not interpolate probability across the unsupported inferior boundary.
    smooth_gray[:, :, first:] = preserve_threshold(gm[:, :, first:],
                                                    gaussian_filter(gray_prob[:, :, first:], SMOOTH_SIGMA_VOX,
                                                                    mode='nearest'))
    return smooth_cord, smooth_gray


def tissue_field_bytes(cord, gray):
    data = np.rint(np.stack((cord, gray), axis=-1) * 255).astype(np.uint8)
    return np.transpose(data, (2, 1, 0, 3)).copy().tobytes()


def make_metadata(fields, valid):
    levels = fields['spinal_levels']
    mids = fields['spinal_midpoint']
    labels = []
    for index in range(levels.shape[2]):
        present = levels[:, :, index].ravel().astype(np.int16)
        primary = int(np.bincount(present[present > 0]).argmax())
        labels.append(primary)
    if labels != sorted(labels, reverse=True) or set(labels) != set(range(1, 31)):
        raise ValueError('PAM50 segment sequence is not continuous')
    slices = [{'sliceIndex': index, 'positionMm': index * SPACING,
               'segment': NAMES[code - 1], 'hasInterior': bool(valid[index])}
              for index, code in enumerate(labels)]
    segments = []
    for code, label in enumerate(NAMES, start=1):
        indices = np.flatnonzero(np.array(labels) == code)
        location = np.argwhere(mids == code)
        if len(location) != 1:
            raise ValueError(f'Missing or duplicate PAM50 segment midpoint for {label}')
        mid = int(location[0, 2])
        segments.append({'id': label, 'fromSlice': int(indices[0]), 'toSlice': int(indices[-1]),
                         'midpointSlice': mid, 'fromMm': float(indices[0] * SPACING),
                         'toMm': float(indices[-1] * SPACING), 'midpointMm': mid * SPACING,
                         'interiorSliceCount': int(np.count_nonzero(valid[indices]))})
    return slices, segments


def axial_contours(cord, gm, grid, slices):
    origin = np.array([grid['lateralOriginMm'], grid['anteriorOriginMm']])
    for row in slices:
        index = row['sliceIndex']
        yield {
            **row,
            'cord': [(path * SPACING + origin).round(3).tolist()
                     for path in find_contours(cord[:, :, index], THRESHOLD)],
            'gray': [(path * SPACING + origin).round(3).tolist()
                     for path in find_contours(gm[:, :, index], THRESHOLD)] if row['hasInterior'] else [],
        }


def reference_mesh(field, grid):
    volume = np.pad(field, 1, constant_values=0.)
    vertices, faces, normals, _ = marching_cubes(volume, .5, spacing=(SPACING,) * 3,
                                                allow_degenerate=False, method='lewiner')
    origin = np.array([grid['lateralOriginMm'], grid['anteriorOriginMm'], grid['superiorOriginMm']])
    vertices += origin - SPACING
    vertices = np.asarray(vertices[:, [0, 2, 1]] * .001, dtype=np.float32)
    normals = np.asarray(normals[:, [0, 2, 1]], dtype=np.float32)
    a, b, c = np.transpose(vertices[faces], (1, 0, 2))
    area_normals = np.cross(b - a, c - a)
    dot = np.einsum('ij,ij->i', area_normals, normals[faces].mean(axis=1))
    if np.count_nonzero(dot < 0) > len(faces) // 2:
        faces = faces[:, [0, 2, 1]]
    if min(faces.ravel()) < 0 or max(faces.ravel()) >= len(vertices):
        raise ValueError('Invalid marching-cubes indexes')
    edges = np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    _, counts = np.unique(edges, axis=0, return_counts=True)
    if np.any(counts != 2):
        raise ValueError(f'Unexpected marching-cubes open or non-manifold edge count {np.count_nonzero(counts != 2)}')
    return array('f', vertices.ravel()), array('f', normals.ravel()), faces.ravel().tolist()


def emit_meshes(cord, gray, valid, grid, sources, output):
    filename = 'spinal-continuous.glb'
    doc = model_document('PAM50 continuous axial and 3D reference', ATTRIBUTION)
    doc['materials'] = []
    binary = bytearray()
    support = valid[None, None, :]
    by_tissue = [
        ('SPINAL-CORD-OUTLINE', '脊髓外形', 'Spinal cord outline', cord, [.65, .72, .77, 1.]),
        ('SPINAL-CORD-GRAY', '脊髓灰质', 'Spinal cord gray matter', np.minimum(cord, gray), [.66, .28, .31, 1.]),
        ('SPINAL-CORD-WHITE', '脊髓白质', 'Spinal cord white matter',
         np.where(support, np.minimum(cord, 1 - gray), 0.), [.82, .70, .55, 1.]),
    ]
    rows = []
    for identifier, zh, en, field, color in by_tissue:
        positions, normals, triangles = reference_mesh(field, grid)
        item = {'id': identifier, 'nameZh': zh, 'nameEn': en, 'region': '背部',
                'subgroup': '脊髓连续分层', 'side': '不分侧'}
        record = add_geometry(doc, binary, item, filename, positions, normals, triangles, sources)
        doc['materials'].append({'name': en, 'pbrMetallicRoughness': {
            'baseColorFactor': color, 'metallicFactor': 0., 'roughnessFactor': .83}})
        doc['meshes'][-1]['primitives'][0]['material'] = len(doc['materials']) - 1
        doc['nodes'][-1]['extras'] = {'anatomyId': identifier, 'layer': 'spinal-continuous',
                                     'frame': FRAME}
        rows.append(record)
    blob = glb_bytes(doc, binary)
    (output / filename).write_bytes(blob)
    return resource(filename, blob), rows


def resource(filename, data):
    return {'path': filename, 'sha256': sha256(data).hexdigest(), 'byteLength': len(data)}


def emit_tract_fields(archive_path, affine, crop, valid, output):
    provenance = []
    fields = []
    with ZipFile(archive_path) as archive:
        for tract in TRACTS:
            parts = []
            for atlas_id in tract['atlasIds']:
                filename = f'PAM50_atlas_{atlas_id:02d}.nii.gz'
                member, = (entry for entry in archive.namelist() if entry.endswith('/atlas/' + filename))
                blob = archive.read(member)
                image = nib.as_closest_canonical(nib.Nifti1Image.from_bytes(gzip.decompress(blob)))
                if not np.allclose(affine, image.affine):
                    raise ValueError(f'{filename} does not share the PAM50 RAS grid')
                parts.append(np.asarray(image.dataobj[crop], dtype=np.float32)[::-1])
                provenance.append({'path': member, 'sha256': sha256(blob).hexdigest(), 'atlasId': atlas_id})
            probability = np.clip(sum(parts), 0., 1.)
            probability[:, :, ~valid] = 0.
            if not np.any(probability):
                raise ValueError(f"PAM50 tract {tract['id']} has no display data")
            fields.append(probability)
    mid = (fields[0].shape[0] - 1) / 2
    x = np.arange(fields[0].shape[0])[:, None, None] - mid
    if np.sum(x * fields[0]) <= 0 or np.sum(x * fields[1]) >= 0:
        raise ValueError('Left and right tract probability centers disagree with display orientation')
    samples = np.rint(np.stack(fields, axis=-1) * 255).astype(np.uint8)
    packed = np.transpose(samples, (2, 1, 0, 3)).copy().tobytes()
    filename = 'tract-fields.bin'
    (output / filename).write_bytes(packed)
    return {**resource(filename, packed), 'encoding': 'three interleaved unsigned bytes per voxel in base-grid order',
            'channels': list(TRACTS), 'probabilityScale': 255, 'sourceFiles': provenance,
            'lookupOffset': '((sliceIndex * anteriorCount + anteriorIndex) * lateralCount + lateralIndex) * 3 + channel',
            'limitations': 'PAM50 概率图谱中的体素占比，作为独立显示层。后索沿用图谱合并标签，包含两侧薄束和楔束。边界取决于显示阈值。'}


def export(archive_path, output):
    with archive_path.open('rb') as archive:
        source_hash = sha256()
        for chunk in iter(lambda: archive.read(1024 * 1024), b''):
            source_hash.update(chunk)
    if source_hash.hexdigest() != SOURCE_SHA256:
        raise ValueError('Input is not the pinned PAM50-r20250730 OSF archive')
    inputs, sources = read_inputs(archive_path)
    fields, cord_mask, gm_mask, wm_mask, valid, grid, crop = determine_volume(inputs)
    cord, gray = prepare_axial_fields(fields, cord_mask, gm_mask, valid)
    slices, segments = make_metadata(fields, valid)
    packed = tissue_field_bytes(cord, gray)
    output.mkdir(parents=True, exist_ok=True)
    (output / 'axial-fields.bin').write_bytes(packed)
    # Precomputed paths can be used without a binary decoder. Subslice
    # positions should interpolate the scalar field, not path vertices.
    contours = {'frame': FRAME, 'units': 'mm', 'coordinateOrder': ['lateral', 'anterior'],
                'sections': list(axial_contours(cord, gray, grid, slices))}
    path_bytes = json.dumps(contours, ensure_ascii=False, separators=(',', ':')).encode()
    (output / 'sections.json').write_bytes(path_bytes)
    mesh_asset, models = emit_meshes(cord, gray, valid, grid, sources, output)
    tract_asset = emit_tract_fields(archive_path, inputs['cord'].affine, crop, valid, output)
    first_pair = int(np.flatnonzero(valid)[0])
    compare = (cord_mask & ~gm_mask)[:, :, valid]
    native_wm = wm_mask[:, :, valid]
    wm_dice = 2 * np.count_nonzero(compare & native_wm) / (np.count_nonzero(compare) + np.count_nonzero(native_wm))
    manifest = {
        'frame': FRAME, 'registration': 'independent straightened template',
        'source': {'data': 'PAM50-r20250730', 'archiveUrl': SOURCE,
                   'archiveSha256': SOURCE_SHA256,
                   'license': 'MIT', 'licenseUrl': LICENSE_URL, 'attribution': ATTRIBUTION,
                   'paperUrl': PAPER, 'documentationUrl': MANUAL, 'files': sources},
        'grid': grid, 'sections': slices, 'segments': segments,
        'interiorCoverage': {'fromSlice': first_pair, 'toSlice': len(slices) - 1,
                             'fromMm': first_pair * SPACING, 'toMm': (len(slices) - 1) * SPACING,
                             'pairedSliceCount': int(np.count_nonzero(valid)),
                             'outlineOnlySliceCount': int(np.count_nonzero(~valid)),
                             'whiteMatterSourceAgreementDice': float(wm_dice)},
        'fieldsAsset': {**resource('axial-fields.bin', packed),
                        'encoding': 'two interleaved unsigned bytes per voxel, C order slice/anterior/lateral/channel',
                        'channels': ['cord occupancy field', 'gray probability field'], 'thresholdByte': 128,
                        'lookupOffset': '((sliceIndex * anteriorCount + anteriorIndex) * lateralCount + lateralIndex) * 2 + channel',
                        'interpolation': 'linear between slices with matching coverage; no interpolation of gray across unsupported boundary'},
        'contoursAsset': resource('sections.json', path_bytes),
        'tractsAsset': tract_asset,
        'meshAsset': mesh_asset, 'models': models,
        'display': {'meshCoordinates': ['lateral metres', 'superior metres', 'anterior metres'],
                    'axialViewDirection': [0, -1, 0], 'axialViewUp': [0, 0, 1],
                    'axialScreenLeft': 'subject-right', 'axialScreenTop': 'anterior',
                    'positionDisplay': 'millimetres from the caudal end of the PAM50 labeled cord'},
        'method': {'smoothing': 'Gaussian standard deviations 0.45/0.45/0.60 native voxels with threshold class preserved at all source voxels.',
                   'isoThreshold': THRESHOLD,
                   'whiteMatter': 'Within available tissue range, white matter is the cord field minus gray matter; audited against released PAM50 white matter field.',
                   'topology': 'Lewiner marching cubes. Each closed output mesh must have two triangle faces per edge.',
                   'limitations': '人群概率图谱，灰白质为已有图谱配准后延伸获得。脊髓被拉直，独立坐标仅用于图谱查看。尾端缺少灰白质资料的切面仅显示脊髓外形。节段由图谱估算，与椎骨位置不同。边界平滑用于显示，原始体素分类未改变。'},
    }
    (output / 'manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf8')
    print(f'{len(slices)} labeled cord sections, {np.count_nonzero(valid)} with paired gray and white matter.')
    print(f"Coverage from {slices[first_pair]['segment']} at {first_pair * SPACING:g} mm to C1; WM agreement Dice {wm_dice:.6f}.")
    print('Meshes:', ', '.join(f"{row['id']} {row['triangleCount']:,} triangles" for row in models))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='Official PAM50-r20250730.zip')
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    export(args.archive, args.output)

