"""Extract two sample sections from the official r20250730 PAM50 archive."""
from hashlib import sha256
import json
from pathlib import Path
import sys
from zipfile import ZipFile

sys.path.insert(0, str(Path.cwd() / 'scripts'))
import build_spinal_cord_section as section
import nibabel as nib
import numpy as np
from shapely import Polygon
from skimage.measure import find_contours

BASE = Path('D:/CodexData/temp/atlas-pam50-audit')
RELEASE = BASE / 'PAM50-r20250730-osf.zip'
OUTPUT = Path('D:/CodexData/temp/atlas-spinal-pam50-sections')
SOURCE = 'https://osf.io/download/zchkp/'
LICENSE = 'https://api.osf.io/v2/nodes/6zbyf/'
PAPER = 'https://doi.org/10.1016/j.neuroimage.2017.10.041'
GITHUB = 'https://github.com/spinalcordtoolbox/PAM50/tree/609a18235d9143dad0d6bf5bb35e2bff9e55196f'
ATTRIBUTION = 'PAM50, De Leener et al.; copyright (c) 2014 École Polytechnique, Université de Montréal, MIT'
DETAILS = {'T6': (14, 'thoracic-t6-cross-section.glb', '胸髓 T6 节段'),
           'L3': (23, 'lumbar-l3-cross-section.glb', '腰髓 L3 节段')}
NAMES = {'gm': 'gray matter', 'wm': 'white matter', 'cord': 'whole cord',
         'spinal_midpoint': 'estimated spinal segment midpoint', 'spinal_levels': 'estimated spinal segment labels'}


def threshold_polygon(values, origin, spacing):
    contours = find_contours(values, .5, fully_connected='high')
    if len(contours) != 1:
        raise ValueError('Expected one continuous outer or gray matter contour')
    contour, = contours
    shape = Polygon((contour - origin) * spacing * [-1, 1])
    if not shape.is_valid:
        raise ValueError('Invalid template contour')
    return shape


def make_view(name, details, imgs, input_records, center, y):
    label, filename, region_name = details
    mids = np.argwhere(np.asarray(imgs['spinal_midpoint'].dataobj) == label)
    if len(mids) != 1:
        raise ValueError(f'Expected one PAM50 midpoint for {name}')
    mid = mids[0]
    h = int(mid[2])
    if imgs['spinal_levels'].dataobj[tuple(mid)] != label:
        raise ValueError(f'Level label conflicts with segment midpoint for {name}')
    fields = {key: np.asarray(imgs[key].dataobj[:, :, h]) for key in ['gm', 'wm', 'cord']}
    expected_wm = (fields['cord'] > .5) & ~(fields['gm'] > .5)
    if not np.array_equal(fields['wm'] > .5, expected_wm):
        raise ValueError('Gray and white template maps differ in hard-label assignment')
    spacing = np.array(imgs['cord'].header.get_zooms()[:2])
    cord = threshold_polygon(fields['cord'], mid[:2], spacing)
    gray = threshold_polygon(fields['gm'], mid[:2], spacing)
    white = cord.difference(gray)
    if not cord.covers(gray) or white.geom_type != 'Polygon':
        raise ValueError('Gray outline does not partition cord with white matter')
    doc = section.model_document('PAM50 probabilistic spinal cross-sections', ATTRIBUTION)
    doc['materials'] = []
    binary = bytearray()
    models = []
    for code, chinese, english, shape, color in [
        ('GRAY', '灰质', 'gray matter', gray, 0x9a616b), ('WHITE', '白质', 'white matter', white, 0xdac7a5)
    ]:
        identifier = f'NE-SPINAL-{name}-{code}'
        positions, normals, triangles = section.section_geometry(shape, y, center, scale=1.)
        section.verify_geometry(positions, normals, triangles)
        item = {'id': identifier, 'nameZh': '脊髓' + chinese + '（' + region_name + '）',
                'nameEn': f'Spinal cord {english} ({name} spinal segment)', 'side': '不分侧',
                'region': '背部', 'subgroup': '中枢神经系统'}
        row = section.add_geometry(doc, binary, item, filename, positions, normals, triangles, input_records)
        palette = [((color >> offset) & 255) / 255 for offset in (16, 8, 0)]
        doc['materials'].append({'name': english, 'pbrMetallicRoughness': {
            'baseColorFactor': palette + [1.], 'metallicFactor': 0., 'roughnessFactor': .78}})
        doc['meshes'][-1]['primitives'][0]['material'] = len(doc['materials']) - 1
        doc['nodes'][-1]['extras'] = {'anatomyId': identifier, 'layer': 'organ',
                                     'representation': 'probabilistic-template-section'}
        lining = '灰质取 0.5 等值轮廓。' if code == 'GRAY' else '白质为脊髓整体轮廓减去灰质，体素分类与源白质概率图 0.5 阈值一致。'
        row.update({'aliases': [identifier, name, region_name, '脊髓' + chinese],
                    'description': region_name + '的 PAM50 人群概率图谱切面。' + lining +
                    '图谱组织概率由既有灰白质图谱配准并延伸形成。仅用于切面参考，显示位置不表示对应椎骨或体模原位。',
                    'representation': 'probabilistic-template-section', 'registration': 'section-display-only',
                    'sourceKey': 'pam50-spinal-section', 'color': color, 'crossSection': name.lower(),
                    'geometryProvenance': 'PAM50 interpolated 0.5 gray probability contour' if code == 'GRAY'
                    else 'PAM50 binary cord contour with 0.5 gray probability contour removed',
                    'sectionOnly': True})
        models.append(row)
    result = section.glb_bytes(doc, binary)
    (OUTPUT / filename).write_bytes(result)
    asset = {'path': filename, 'region': '背部', 'sha256': sha256(result).hexdigest(),
             'byteLength': len(result), 'modelCount': len(models), 'sourceKey': 'pam50-spinal-section',
             'representation': 'probabilistic-template-section', 'license': 'MIT'}
    view = {'id': name.lower(), 'level': name, 'levelType': 'estimated spinal segment', 'levelLabel': region_name,
            'sourceSliceRAS': h, 'sourceMidpointVoxelRAS': mid.tolist(), 'donor': 'PAM50 population template',
            'displayAnchorMm': [float(center[0]), y, float(center[1])], 'displayScale': 1,
            'displaySlabThicknessMm': 2*section.HALF_THICKNESS_MM,
            'nativeAreasMm2': {'cord': cord.area, 'gray': gray.area, 'white': white.area},
            'sourceVoxelClassAgreementFraction': 1,
            'camera': {'direction': [0, -1, 0], 'up': [0, 0, 1]},
            'defaultVisibleIds': [row['id'] for row in models]}
    return asset, models, view


def export():
    OUTPUT.mkdir(exist_ok=True)
    with ZipFile(RELEASE) as archive:
        inputs = []
        volumes = {}
        for key, description in NAMES.items():
            filename = f'PAM50_{key}.nii.gz'
            member, = (name for name in archive.namelist() if name.endswith(f'/template/{filename}'))
            raw = archive.read(member)
            source_path = BASE / filename
            if source_path.read_bytes() != raw:
                raise ValueError(f'Official OSF release and pinned GitHub manifest differ for {filename}')
            inputs.append({'nameEn': description, 'archive': 'PAM50-r20250730.zip', 'sourceFile': member,
                           'sourceSha256': sha256(raw).hexdigest(), 'sourceUrl': SOURCE})
            volumes[key] = nib.as_closest_canonical(nib.load(source_path))
    ref = volumes['cord']
    if nib.aff2axcodes(ref.affine) != ('R','A','S') or any(
            not np.allclose(vol.affine, ref.affine) or vol.shape != ref.shape for vol in volumes.values()):
        raise ValueError('PAM50 inputs must share their RAS grid')
    cervical = json.loads((section.OUTPUT_DIR / 'manifest.json').read_text(encoding='utf8'))['section']
    center = np.array(cervical['atlasTransverseCenterMm'])
    display_y = cervical['atlasSectionHeightMm']
    assets, models, sections = [], [], []
    for name, details in DETAILS.items():
        asset, rows, view = make_view(name, details, volumes, inputs, center, display_y)
        assets.append(asset)
        models.extend(rows)
        sections.append(view)
    source = {'name': 'PAM50 spinal cord template and probabilistic tissue maps', 'license': 'MIT',
              'sourceUrl': SOURCE, 'licenseUrl': LICENSE, 'paperUrl': PAPER,
              'attribution': ATTRIBUTION, 'sourceCommit': GITHUB.rsplit('/',1)[-1],
              'method': 'Population MRI-based template combined with registered and extended probabilistic gray/white matter maps.'}
    manifest = {'frame': 'SPINAL-AXIAL-DISPLAY-v1',
                'coverage': {'planned': len(models), 'available': len(models), 'missing': 0},
                'assets': assets, 'models': models, 'sections': sections,
                'supplementarySources': {'pam50-spinal-section': source},
                'sourceReleaseSha256': sha256(RELEASE.read_bytes()).hexdigest(),
                'sourceVoxelSpacingMm': [.5, .5, .5],
                'sourceLimitations': 'T6/L3 are estimated spinal cord segments, not vertebral levels. The tissue maps are registered and extended probabilistic atlas maps, not measured individual segments. The numeric presentation origin is shared with the cervical view strictly to simplify visual comparison. These files must only be rendered inside their active axial section view.',
                }
    (OUTPUT/'manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2)+'\n',encoding='utf8')
    print(f'Validated {len(models)} independent tissue meshes, {len(sections)} section views.')


if __name__ == '__main__':
    export()

