from array import array
import base64
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys
from urllib.parse import quote

ROOT = Path(__file__).resolve().parent
CASE = ROOT / 'C1-112'
WORKSPACE = Path('D:/CodexData/workspace-chatgpt/比赛2')
sys.path[:0] = [str(ROOT / 'deps'), str(WORKSPACE / 'scripts')]
sys.dont_write_bytecode = True
import h5py
import nibabel as nib
import numpy as np
from scipy.io import loadmat
from scipy.ndimage import label, map_coordinates, uniform_filter
from build_skeleton import add_accessor, pack_glb

MODEL_ID = 'DI-SPARC-MRI-GASTRIC-LUMEN'
ASSET = 'A-sparc-postprandial-gastric-lumen-v01.glb'
FRAME = 'SPARC-C1-112-GASTRIC-LUMEN-DISPLAY-v1'
KEY = 'sparc-human-gastric-mri-258-v1'
DOI = 'https://doi.org/10.26275/23JE-UTE3'
REPOSITORY = 'https://discover.pennsieve.io/datasets/258'
LICENSE = 'CC BY 4.0'
LICENSE_URL = 'https://creativecommons.org/licenses/by/4.0/'
ATTRIBUTION = ('Lu, K.-H., Mosier, K., Liu, Z., Wo, J., Gupta, A., Jarrett, M., Putzke, T., '
    'Jaffey, D., Cao, J., Wang, X., Rajwa, B., & Powley, T. L. (2023). 4D upper gastrointestinal '
    'magnetic resonance imaging in healthy human subjects and gastroparetic patients (Version 1) '
    '[Data set]. SPARC Portal. https://doi.org/10.26275/23JE-UTE3. CC BY 4.0.')


def pinned_file_metadata():
    data = json.loads((CASE / 'supplementary-inputs.json').read_text(encoding='utf-8'))
    mask = next(row for row in json.loads((CASE / 'directory.json').read_text(encoding='utf-8'))
        if row['name'] == 'img_mc_seg.mat')
    mask['url'] = 'https://sparc-prod-aod-discover-publish50-use1.s3.amazonaws.com/258/' + mask['path'] + '?versionId=' + quote(mask['s3Version'])
    mask['sha256Hex'] = base64.b64decode(mask['sha256']).hex()
    return {row['name']: row for row in [*data, mask]}


def mesh_sources():
    inputs = pinned_file_metadata()
    for name in ('img_mc_surface.mat', 'img_mc_seg.mat'):
        assert sha256((CASE / name).read_bytes()).hexdigest() == inputs[name]['sha256Hex']
    raw_header = (CASE / 'T1w_1.nii.header').read_bytes()
    assert sha256(raw_header).hexdigest() == inputs['T1w_1.nii.gz']['headerBytesSHA256']
    header = nib.Nifti1Header.from_fileobj(BytesIO(raw_header))
    assert header.get_xyzt_units()[0] == 'mm' and int(header['sform_code']) > 0
    with h5py.File(CASE / 'img_mc_seg.mat', 'r') as data:
        mask = data['img_mc_seg'][0].transpose(2, 1, 0).astype(bool)
    assert mask.shape == header.get_data_shape()[:3]
    occupied = np.where(mask)
    mask_min = np.array([indexes.min() for indexes in occupied]); mask_max = np.array([indexes.max() for indexes in occupied])
    margin = np.minimum(mask_min, np.array(mask.shape) - 1 - mask_max)
    assert np.all(margin >= 5), 'The MRI mask is truncated at the edge of the acquisition.'
    surface = loadmat(CASE / 'img_mc_surface.mat', simplify_cells=True)['img_mc_surface'][0]
    vertices = np.asarray(surface['vertices'], dtype=np.float64)
    authored = np.asarray(surface['faces'], dtype=np.int64) - 1
    assert np.isfinite(vertices).all() and authored.min() == 0 and authored.max() < len(vertices)
    voxel = vertices[:, [1, 0, 2]] - [1, 1, 11]
    # MATLAB's isosurface uses one-based column, row and slice coordinates with ten Z padding slices on each side.
    # Verify the chosen axis permutation and padding directly against the published, same-frame binary mask.
    padded = np.pad(mask.astype(np.float32), ((0, 0), (0, 0), (10, 10)))
    smooth = uniform_filter(padded, size=9, mode='constant')
    maximum_error = float(np.max(np.abs(map_coordinates(smooth, (voxel + [0, 0, 10]).T, order=1) - 21/255)))
    assert maximum_error < 1e-5, f'Published mesh does not match its source mask: {maximum_error}'
    to_atlas_directions = np.array([[-1, 0, 0], [0, 0, 1], [0, 1, 0]])
    affine = header.get_sform()
    oriented_mm = nib.affines.apply_affine(affine, voxel) @ to_atlas_directions.T
    origin_mm = (oriented_mm.min(axis=0) + oriented_mm.max(axis=0)) / 2
    positions = (oriented_mm - origin_mm) * 0.001
    world_faces = authored.copy()
    volume6 = float(np.einsum('ij,ij->i', positions[world_faces[:, 0]],
        np.cross(positions[world_faces[:, 1]], positions[world_faces[:, 2]])).sum())
    if volume6 < 0:
        world_faces = world_faces[:, [0, 2, 1]]
    normals = np.zeros_like(positions)
    tri = positions[world_faces]
    face_normals = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])
    assert (np.linalg.norm(face_normals, axis=1) > 0).all()
    for i in range(3):
        np.add.at(normals, world_faces[:, i], face_normals)
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    edges = np.concatenate([world_faces[:, [0, 1]], world_faces[:, [1, 2]], world_faces[:, [2, 0]]])
    _, edge_counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    assert (edge_counts == 2).all(), 'Published triangulation is not a closed manifold.'
    evidence = {
        'subject': 'sub-C1-112', 'experiment': 'perf-C1-112-fed', 'sequence': 'T1w_1', 'frameIndexMATLAB': 1,
        'maskShape': list(mask.shape), 'maskVoxelCount': int(mask.sum()), 'maskMarginMinPerAxis': margin.tolist(),
        'maskComponents6Connected': int(label(mask)[1]), 'voxelSpacingMm': list(map(float,header.get_zooms()[:3])),
        'niftiSformVoxelToRasMm': affine.tolist(), 'matlabVerticesToNiftiIJK': '(x,y,z) -> (y-1,x-1,z-11)',
        'rasToAtlasDirectionRows': to_atlas_directions.tolist(), 'displayOriginAtlasDirectionMm': origin_mm.tolist(),
        'axisNames': {'x':'subject left','y':'superior','z':'anterior'},
        'originalTriangles': len(authored), 'originalVertices': len(vertices), 'reversedWindingGlobal': volume6 < 0,
        'surfaceVerification': {'method':'All source vertices sampled on their same-frame mask, with the authors’ 9-voxel box smoothing and 21/255 isolevel.', 'maximumAbsoluteResidual':maximum_error},
        'triangulatedLumenVolumeMl':abs(volume6) / 6 * 1e6,
        'maskVolumeMl':float(mask.sum() * abs(np.linalg.det(affine[:3,:3])) / 1000),
        'boundsSizeMm':np.ptp(oriented_mm,axis=0).tolist(),
        'limitation':'Postprandial lumen envelope after source smoothing and reduction. Gastric rugae and layers are not resolved. A single donor and acquisition frame; no whole-body registration.',
        'inputs':inputs,
    }
    return inputs, positions, normals, world_faces, evidence


def export_mesh():
    inputs, positions, normals, faces, evidence = mesh_sources()
    document = {
        'asset': {'version':'2.0','copyright':ATTRIBUTION, 'extras':{'sourceUrl':DOI,'licenseUrl':LICENSE_URL}},
        'scene':0,'scenes':[{'nodes':[0]}],'nodes':[{'name':MODEL_ID,'mesh':0,'extras':{'anatomyId':MODEL_ID}}],
        'meshes':[],'materials':[{'name':'MRI gastric lumen','doubleSided':True,'pbrMetallicRoughness': {
            'baseColorFactor':[0.50,0.22,0.21,1],'metallicFactor':0,'roughnessFactor':0.82}}],
        'accessors':[],'bufferViews':[],
    }
    binary = bytearray()
    pa = add_accessor(document,binary,array('f',positions.ravel()),5126,'VEC3',34962,bounds=True)
    na = add_accessor(document,binary,array('f',normals.ravel()),5126,'VEC3',34962)
    ia = add_accessor(document,binary,array('H',faces.ravel()),5123,'SCALAR',34963)
    document['meshes'] = [{'name':MODEL_ID,'primitives':[{'attributes':{'POSITION':pa,'NORMAL':na},'indices':ia,'material':0}]}]
    glb = pack_glb(document,binary)
    (ROOT / ASSET).write_bytes(glb)
    source_mesh = inputs['img_mc_surface.mat']
    source = {'name':'SPARC 真人餐后胃部 4D MRI', 'license':LICENSE,'licenseUrl':LICENSE_URL,'attribution':ATTRIBUTION,
        'sourceUrl':DOI,'sourceArchiveUrl':REPOSITORY,'sourceFile':source_mesh['name'],'sourceSha256':source_mesh['sha256Hex']}
    asset = {'path':ASSET,'batchId':Path(ASSET).stem,'modelCount':1,'frame':FRAME,'byteLength':len(glb),'sha256':sha256(glb).hexdigest(),
        'registrationStatus':'section-display-only','referenceRevision':'Pennsieve 258 v1','sourceUrl':DOI,
        'sourceVersion':'Pennsieve 258 v1; sub-C1-112; first postprandial T1w_1 frame','sourceFrame':'MATLAB 1-based padded isosurface coordinates, independently verified against NIfTI sform',
        'license':LICENSE,'licenseUrl':LICENSE_URL,'attribution':ATTRIBUTION,
        'alignmentEvidence':'All source isosurface vertices validated against the published mask and physical metre scale derived from the matched NIfTI header. Recentered and oriented for display only.',
        'transformPath':'reference/anatomy/sparc-postprandial-gastric-lumen.json'}
    catalog = {'id':MODEL_ID, 'nameZh':'餐后胃腔（MRI）', 'nameEn':'Postprandial gastric lumen (MRI)',
        'side':'不分侧','region':'胸腹与盆底','subgroup':'胃腔',
        'aliases':[MODEL_ID,'真实胃腔','胃腔表面','餐后胃腔','胃腔内面','胃内腔','SPARC','Gastric lumen']}
    model = {**catalog,'nodeId':MODEL_ID,'asset':ASSET,'registration':'section-display-only','sectionOnly':True,
        'representation':'native-lumen-mri-reference','detailStatus':'真人餐后 MRI · 独立标本',
        'description':'依据 SPARC 真人餐后增强胃部 MRI 的第一幅发布腔面重建。保留原始等值面三角形，按对应 NIfTI 头的实际体素尺寸显示。原作者采用 9 体素盒式平滑并在低等值面重建，得到的胃腔包络大于同帧二值掩膜。适合观察宏观轮廓，无法分辨黏膜皱襞或胃壁层，不适合定量测容。标本局部坐标，仅供独立浏览。',
        'sourceKey':KEY, 'color':0xb97471,'triangleCount':len(faces),'vertexCount':len(positions),
        'bounds':{key:document['accessors'][pa][key] for key in ('min','max')},
        'sourceParts':[{'archive':'SPARC','sourceFile':source_mesh['name'],'sourceNode':'img_mc_surface{1}',
          'sourceUrl':source_mesh['url'],'sourceSha256':source_mesh['sha256Hex'],'triangleCount':len(faces)}]}
    patch = {'frame':FRAME,'asset':asset,'models':[model],'catalogRows':[catalog],'overlayCompatible':False,
       'overviewGroupUpdates':{'stomach':{'members':[MODEL_ID],'internal':[MODEL_ID],'replaceReferences':[]}},
       'sources':{KEY:source},'evidence':evidence}
    (ROOT / 'sparc-postprandial-gastric-lumen.json').write_text(json.dumps(patch,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(f'{ASSET}: {len(positions)} original vertices, {len(faces)} original faces, {evidence["boundsSizeMm"]} mm, mask margin {evidence["maskMarginMinPerAxis"]}.')


if __name__ == '__main__':
    export_mesh()

