from array import array
from hashlib import sha256
import json
from pathlib import Path

from build_gastric_mri import (ROOT, CASE, FRAME, DOI, REPOSITORY, LICENSE, LICENSE_URL, ATTRIBUTION,
    add_accessor, pack_glb, mesh_sources, h5py, np, nib)
from skimage import __version__ as skimage_version
from skimage.measure import marching_cubes

MODEL_ID = 'DI-SPARC-MRI-GASTRIC-LUMEN-MASK'
ASSET = 'A-sparc-postprandial-gastric-lumen-mask-v01.glb'
KEY = 'sparc-human-gastric-mri-258-v1-mask'
REFERENCE = 'sparc-postprandial-gastric-lumen-mask.json'


def main():
    inputs, _, _, _, source_evidence = mesh_sources()
    with h5py.File(CASE / 'img_mc_seg.mat', 'r') as data:
        mask = data['img_mc_seg'][0].transpose(2, 1, 0).astype(bool)
    voxel, faces, _, _ = marching_cubes(mask, level=0.5, allow_degenerate=False, method='lewiner')
    affine = np.array(source_evidence['niftiSformVoxelToRasMm'])
    axes = np.array(source_evidence['rasToAtlasDirectionRows'])
    oriented_mm = nib.affines.apply_affine(affine, voxel) @ axes.T
    # Retain the same origin as the author's smoothed surface for comparison between the two meshes.
    positions = (oriented_mm - source_evidence['displayOriginAtlasDirectionMm']) * 0.001
    triangles = positions[faces]
    volume_signed = float(np.einsum('ij,ij->i',triangles[:,0],np.cross(triangles[:,1],triangles[:,2])).sum()/6)
    if volume_signed < 0:
        faces = faces[:,[0,2,1]]
        triangles = positions[faces]
    edges = np.concatenate([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]])
    _, edge_counts = np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
    assert (edge_counts == 2).all(), 'The mesh is not closed and manifold.'
    volume_ml = abs(volume_signed) * 1e6
    mask_volume_ml = source_evidence['maskVolumeMl']
    volume_difference = abs(volume_ml - mask_volume_ml)/mask_volume_ml
    assert volume_difference < 0.02, 'Marching-cubes volume differs too greatly from original binary mask.'
    normals = np.zeros_like(positions)
    face_normals = np.cross(triangles[:,1]-triangles[:,0],triangles[:,2]-triangles[:,0])
    assert (np.linalg.norm(face_normals,axis=1) > 0).all()
    for corner in range(3):
        np.add.at(normals,faces[:,corner],face_normals)
    norms = np.linalg.norm(normals,axis=1)
    assert (norms > 0).all()
    normals /= norms[:,None]
    document = {'asset':{'version':'2.0','copyright':ATTRIBUTION,'extras':{'sourceUrl':DOI,'licenseUrl':LICENSE_URL}},
        'scene':0,'scenes':[{'nodes':[0]}],'nodes':[{'name':MODEL_ID,'mesh':0,'extras':{'anatomyId':MODEL_ID}}],
        'meshes':[],'materials':[{'name':'MRI gastric lumen','doubleSided':True,'pbrMetallicRoughness':{
            'baseColorFactor':[0.50,0.22,0.21,1],'metallicFactor':0,'roughnessFactor':0.82}}],
        'accessors':[],'bufferViews':[]}
    binary = bytearray()
    pa = add_accessor(document,binary,array('f',positions.ravel()),5126,'VEC3',34962,bounds=True)
    na = add_accessor(document,binary,array('f',normals.ravel()),5126,'VEC3',34962)
    assert len(positions) < 65536
    ia = add_accessor(document,binary,array('H',faces.ravel()),5123,'SCALAR',34963)
    document['meshes'] = [{'name':MODEL_ID,'primitives':[{'attributes':{'POSITION':pa,'NORMAL':na},'indices':ia,'material':0}]}]
    glb = pack_glb(document,binary)
    (ROOT/ASSET).write_bytes(glb)
    mask_input = inputs['img_mc_seg.mat']
    source = {'name':'SPARC 真人餐后胃部 4D MRI','license':LICENSE,'licenseUrl':LICENSE_URL,'attribution':ATTRIBUTION,
        'sourceUrl':DOI,'sourceArchiveUrl':REPOSITORY,'sourceFile':mask_input['name'],'sourceSha256':mask_input['sha256Hex']}
    asset = {'path':ASSET,'batchId':Path(ASSET).stem,'modelCount':1,'frame':FRAME,'byteLength':len(glb),'sha256':sha256(glb).hexdigest(),
        'registrationStatus':'section-display-only','referenceRevision':'Pennsieve 258 v1','sourceUrl':DOI,
        'sourceVersion':'Pennsieve 258 v1; sub-C1-112; first postprandial T1w_1 frame','sourceFrame':'Original gastric lumen mask in NIfTI IJK, physical scale from matched NIfTI sform',
        'license':LICENSE,'licenseUrl':LICENSE_URL,'attribution':ATTRIBUTION,
        'alignmentEvidence':'0.5 isosurface of the original binary mask with no extra smoothing, decimation or inflation. Scale from the matching NIfTI header; translated origin for local display.',
        'transformPath':f'reference/anatomy/{REFERENCE}'}
    catalog = {'id':MODEL_ID,'nameZh':'餐后胃腔（MRI）','nameEn':'Postprandial gastric lumen (MRI mask)',
        'side':'不分侧','region':'胸腹与盆底','subgroup':'胃腔',
        'aliases':[MODEL_ID,'真实胃腔','胃腔表面','餐后胃腔','胃腔内面','胃内腔','SPARC','Gastric lumen']}
    model = {**catalog,'nodeId':MODEL_ID,'asset':ASSET,'registration':'section-display-only','sectionOnly':True,
        'representation':'native-lumen-mri-reference','detailStatus':'真人餐后 MRI · 独立标本',
        'description':'取 SPARC 真人餐后胃部增强 MRI 首帧的原始胃腔二值分割，按对应影像体素尺度重建。未额外平滑或减面。可观察胃腔宏观轮廓，约 1.9 毫米的体素间距无法分辨黏膜皱襞或胃壁层。用独立标本坐标展示。',
        'sourceKey':KEY,'color':0xb97471,'triangleCount':len(faces),'vertexCount':len(positions),
        'bounds':{key:document['accessors'][pa][key] for key in ('min','max')},
        'sourceParts':[{'archive':'SPARC','sourceFile':mask_input['name'],'sourceNode':'img_mc_seg(:,:,:,1)',
          'sourceUrl':mask_input['url'],'sourceSha256':mask_input['sha256Hex'],'triangleCount':len(faces)}]}
    evidence = {key:value for key,value in source_evidence.items()
        if key not in {'matlabVerticesToNiftiIJK','originalTriangles','originalVertices','reversedWindingGlobal',
          'surfaceVerification','triangulatedLumenVolumeMl','boundsSizeMm','limitation'}}
    evidence.update({'sourceCohort':'Healthy','geometryMethod':'Lewiner marching cubes, original binary mask at level 0.5',
        'skimageVersion':skimage_version,'extraSmoothing':False,'decimation':False,'boundaryEdges':int(np.sum(edge_counts==1)),
        'nonManifoldEdges':int(np.sum(edge_counts>2)),'triangulatedLumenVolumeMl':volume_ml,
        'relativeVolumeDifference':volume_difference,'boundsSizeMm':np.ptp(oriented_mm,axis=0).tolist(),
        'sourceSmoothComparison':{'volumeMl':source_evidence['triangulatedLumenVolumeMl'],'modelUsedForDisplay':False,
            'sameOriginAsDerivedMaskGlb':True},
        'limitation':'One postprandial lumen mask, about 1.9 mm voxel spacing. Fine rugae and histological layers are not resolved. No registration to BodyParts3D.'})
    patch = {'frame':FRAME,'asset':asset,'models':[model],'catalogRows':[catalog],'overlayCompatible':False,
        'overviewGroupUpdates':{'stomach':{'members':[MODEL_ID],'internal':[MODEL_ID],'replaceReferences':[]}},
        'sources':{KEY:source},'evidence':evidence}
    (ROOT/REFERENCE).write_text(json.dumps(patch,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(f'{ASSET}: {len(positions)} vertices, {len(faces)} faces, {len(glb):,} bytes; '
        f'mesh {volume_ml:.3f} mL vs mask {mask_volume_ml:.3f} mL ({volume_difference:.3%}); '
        f'{evidence["boundsSizeMm"]} mm; {asset["sha256"]}')


if __name__ == '__main__':
    main()
