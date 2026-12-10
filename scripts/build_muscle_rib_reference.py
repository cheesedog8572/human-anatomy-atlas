"""Extract the verified Z-Anatomy 11th interspace for independent inspection."""

import argparse
from array import array
from hashlib import sha256
import json
from pathlib import Path

from build_muscles import add_geometry, glb_bytes, model_document
from build_skin_regions import MeshGlb


MUSCLES = ('MU-159', 'MU-160')
RIBS = ('Z_REF_RIB_L11', 'Z_REF_RIB_L12', 'Z_REF_RIB_R11', 'Z_REF_RIB_R12')
FILE = 'z-anatomy-external-intercostal-11.glb'
ATTRIBUTION = 'Z-Anatomy, CC BY-SA 4.0; based on BodyParts3D © The Database Center for Life Science'


def build(input_dir, output):
    prior = json.loads((input_dir / 'manifest.json').read_text(encoding='utf-8'))
    native = prior['native']
    mesh = MeshGlb(input_dir / native['file'])
    if sha256(mesh.data).hexdigest() != native['sha256']:
        raise ValueError('Native reference does not match the reviewed geometry')
    source_rows = {row['id']: row for row in native['models'] + native['matchingZNativeRibs']}
    document = model_document('Z-Anatomy eleventh interspace reference', ATTRIBUTION)
    document['materials'].append({'name': 'Rib', 'pbrMetallicRoughness': {
        'baseColorFactor': [.80, .69, .56, 1], 'metallicFactor': 0, 'roughnessFactor': .78,
    }})
    binary, models = bytearray(), []
    for identifier in MUSCLES + RIBS:
        row = source_rows[identifier]
        positions, normals, faces = mesh.read_mesh(identifier)
        if len(faces) != row['triangleCount'] or len(positions) != row['vertexCount']:
            raise ValueError(f'Unexpected shape of native reference {identifier}')
        model = add_geometry(document, binary, row, FILE, array('f', positions.ravel()), array('f', normals.ravel()),
                             faces.ravel().tolist(), row['sourceParts'])
        role = 'muscle' if identifier in MUSCLES else 'bone'
        document['nodes'][-1]['extras'] = {'anatomyId': identifier, 'layer': role, 'referenceOnly': True}
        document['meshes'][-1]['primitives'][0]['material'] = 0 if role == 'muscle' else 1
        model.update(role=role, registration='native-reference-only')
        models.append(model)
    blob = glb_bytes(document, binary)
    result = {'frame': native['frame'], 'registration': 'native-reference-only',
              'source': prior['source'],
              'sourceNativeAsset': {'file': native['file'], 'sha256': native['sha256']},
              'assets': [{'path': FILE, 'sha256': sha256(blob).hexdigest(), 'byteLength': len(blob),
                          'modelCount': len(models)}],
              'models': models, 'muscleIds': list(MUSCLES), 'referenceBoneIds': list(RIBS),
              'description': 'Z-Anatomy 左右第 11 肋间隙肋间外肌及同源第 11、12 肋骨，使用原参考模型坐标。独立浏览。',
              'limitations': '第 12 肋在不同图谱间存在较大形状和位置差异，此资产尚未与主人体图谱可靠对位。'}
    output.mkdir(parents=True, exist_ok=True)
    (output / FILE).write_bytes(blob)
    (output / 'manifest.json').write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='Directory containing the verified Z-Anatomy native intercostal export')
    parser.add_argument('--output', type=Path, default=Path('public/anatomy/muscles/native-references'))
    args = parser.parse_args()
    build(args.input, args.output)
