"""Rebuild the supplemental BodyParts3D 3.0 muscle reference packs."""

import argparse
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory

from build_muscle_bp3d3 import export_pack, load


def build(archive, catalog, reference, output):
    recovery = load(reference)
    with TemporaryDirectory(prefix='bp3d-muscle-recovery-', dir=output.parent) as temp:
        stage = Path(temp)
        copyfile(output / 'manifest.json', stage / 'manifest.json')
        for pack in recovery['packs']:
            evidence = {'sourceArchiveSha256': recovery['sourceArchiveSha256'],
                        'registration': pack['registration'], 'items': pack['items']}
            export_pack(archive, catalog, evidence, stage, pack['id'], pack['region'])
        for pack in recovery['packs']:
            name = f'bodyparts3d-3.0-{pack["id"]}.glb'
            (stage / name).replace(output / name)
        (stage / 'manifest.json').replace(output / 'manifest.json')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='Official BodyParts3D_3.0_obj_99.zip')
    parser.add_argument('--catalog', type=Path, default=Path('src/muscle-catalog.json'))
    parser.add_argument('--reference', type=Path, default=Path('reference/anatomy/muscle-bp3d3-recovery.json'))
    parser.add_argument('--output', type=Path, default=Path('public/anatomy/muscles'))
    args = parser.parse_args()
    build(args.archive, args.catalog, args.reference, args.output)
