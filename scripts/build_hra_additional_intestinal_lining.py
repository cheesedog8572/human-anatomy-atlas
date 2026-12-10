"""Extract and cross-check the original HRA colon/duodenum luminal surface components."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys


LARGE = 'ORG-LARGE-INTESTINE'
DUODENUM = 'ORG-DUODENUM'
EVIDENCE_PATH = 'reference/anatomy/hra-extra-intestinal-lining.json'
SEGMENTS = {
    LARGE: ('SBU_M_Intestine_Large.glb', 'additional-colon-lining', [
        ('ascending_colon', 'ORG-HRA-ASCENDING-COLON-LUMEN', '升结肠内腔面', 'Ascending colon luminal surface'),
        ('hepatic_flexure_of_colon', 'ORG-HEPATIC-FLEXURE-LUMEN', '结肠肝曲内腔面', 'Hepatic flexure luminal surface'),
        ('transverse_colon', 'ORG-HRA-TRANSVERSE-COLON-LUMEN', '横结肠内腔面', 'Transverse colon luminal surface'),
        ('splenic_flexure_of_colon', 'ORG-SPLENIC-FLEXURE-LUMEN', '结肠脾曲内腔面', 'Splenic flexure luminal surface'),
        ('rectum', 'ORG-HRA-RECTUM-LUMEN', '直肠内腔面', 'Rectal luminal surface'),
    ]),
    DUODENUM: ('VH_M_Small_Intestine.glb', 'duodenum-lining', [
        ('duodenum_superior', 'ORG-DUODENUM-SUPERIOR-LUMEN', '十二指肠上部内腔面', 'Superior duodenum luminal surface'),
        ('duodenum_descending', 'ORG-DUODENUM-DESCENDING-LUMEN', '十二指肠降部内腔面', 'Descending duodenum luminal surface'),
        ('duodenum_horizonal', 'ORG-DUODENUM-HORIZONTAL-LUMEN', '十二指肠水平部内腔面', 'Horizontal duodenum luminal surface'),
        ('duodenum_ascending', 'ORG-DUODENUM-ASCENDING-LUMEN', '十二指肠升部内腔面', 'Ascending duodenum luminal surface'),
    ]),
}


def closed_rings(np, section):
    if not len(section):
        return False
    _, counts = np.unique(section.reshape(-1, 2).round(8), axis=0, return_counts=True)
    return bool(np.all(counts == 2))


def enclosed_fraction(np, exterior, interior):
    a, b = exterior[None, :, 0], exterior[None, :, 1]
    queries = interior.reshape(-1, 2)
    x, y = queries[:, None, 0], queries[:, None, 1]
    crosses = (a[:, :, 1] > y) != (b[:, :, 1] > y)
    dy = b[:, :, 1] - a[:, :, 1]
    crossing_x = a[:, :, 0] + np.divide((y - a[:, :, 1]) * (b[:, :, 0] - a[:, :, 0]), dy,
                                       out=np.zeros_like(crosses, dtype=float), where=dy != 0)
    return float((((crossing_x > x) & crosses).sum(axis=1) % 2).mean())


def verify_closed_sections(hra, source, node):
    np = hra.np
    [(points, indices)] = source.geometry(node)
    inside_points, inside_indices, winding = hra.verified_lining(points, indices, {})
    inside = inside_points[inside_indices.reshape(-1, 3)]
    original = points[indices.reshape(-1, 3)]
    inner_triangles = {tuple(triangle.ravel()) for triangle in inside}
    outside = np.array([triangle for triangle in original if tuple(triangle.ravel()) not in inner_triangles])
    if len(outside) + len(inside) != len(original) or len(outside) != winding['outerFaces']:
        raise ValueError(f'Cannot partition exact source triangles: {node}')
    tested = {}
    for axis, axis_name in enumerate('xyz'):
        low, high = float(inside[:, :, axis].min()), float(inside[:, :, axis].max())
        fractions = []
        for level in np.linspace(low, high, 83)[1:-1]:
            outer_ring = hra.section(outside, axis, level)
            inner_ring = hra.section(inside, axis, level)
            if closed_rings(np, outer_ring) and closed_rings(np, inner_ring):
                fractions.append(enclosed_fraction(np, outer_ring, inner_ring))
        tested[axis_name] = {
            'sampledSections': 81,
            'closedSectionPairs': len(fractions),
            'minimumInnerBoundaryFraction': min(fractions) if fractions else None,
            'meanInnerBoundaryFraction': float(np.mean(fractions)) if fractions else None,
        }
    strong = [row for row in tested.values() if row['closedSectionPairs'] >= 20
              and row['minimumInnerBoundaryFraction'] >= .93 and row['meanInnerBoundaryFraction'] >= .99]
    if not strong or sum(row['closedSectionPairs'] for row in strong) < 35:
        raise ValueError(f'Insufficient evidence from closed cross sections: {node}: {tested}')
    return {**winding, 'testedAxes': tested, 'exteriorOrientation': 'positive', 'luminalOrientation': 'negative'}


def write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


def build(project, cache, output):
    sys.path.insert(0, str(project / 'scripts'))
    import build_hra_organ_interiors as hra

    manifest = json.loads((project / 'public/anatomy/organs/manifest.json').read_text(encoding='utf-8'))
    prior = project / 'reference/anatomy/hra-organ-interiors-registration.json'
    previous_registration = json.loads(prior.read_text(encoding='utf-8'))
    models_by_id = {row['id'] for row in manifest['models']}
    output.mkdir(parents=True, exist_ok=True)
    patch = {'assets': [], 'models': [], 'sources': {}, 'groups': {}, 'catalogRows': [], 'priorSchematicIds': {
        'ORG-HRA-ASCENDING-COLON-LUMEN': 'ORG-ASCENDING-COLON-LUMEN',
        'ORG-HRA-TRANSVERSE-COLON-LUMEN': 'ORG-TRANSVERSE-COLON-LUMEN',
        'ORG-HRA-RECTUM-LUMEN': 'ORG-RECTUM-LUMEN',
    }}
    evidence = {
        'frame': manifest['frame'],
        'registration': 'Same source-specific translation as the corresponding published HRA supplement.',
        'registrationRecord': 'reference/anatomy/hra-organ-interiors-registration.json',
        'validation': 'Two disjoint welded components of opposite orientation. A positive scanline test checks enclosure only where both original surfaces give closed cross-section contours. The source triangles are preserved.',
        'limitations': 'The HRA tissue model is a segmented Visible Human reference. Segment limits are the original model limits. No additional microanatomy, surface continuity at segment boundaries, or individual alignment to BodyParts3D is asserted.',
        'organs': {},
    }
    for overview, (filename, batch, entries) in SEGMENTS.items():
        reg = previous_registration['organs'][overview]
        if reg['sourceFile'] != filename or reg['sourceVersion'] != 'v1.2':
            raise ValueError(f'Registration source mismatch for {overview}')
        _, source = hra.source_file(cache, 'v1.2', filename)
        source_hash = sha256(source.data).hexdigest()
        previous_sources = manifest['supplementarySources'].values()
        if not any(row.get('sourceFile') == filename and row.get('sourceSha256') == source_hash for row in previous_sources):
            raise ValueError(f'Source file changed after the original HRA batch: {filename}')
        if any(model_id in models_by_id for _, model_id, _, _ in entries):
            raise ValueError(f'A proposed identifier is already in the project: {overview}')
        specimens, checks = [], {}
        for source_name, model_id, zh, en in entries:
            node = f'VH_M_{source_name}'
            checks[model_id] = verify_closed_sections(hra, source, node)
            row = hra.luminal_surface(overview, zh, en, node, dict.fromkeys('xyz', 0.0), model_id=model_id)
            row['aliases'] = [zh.removesuffix('内腔面') + '管腔']
            specimens.append(row)
        transform = {overview: (hra.np.asarray(reg['sourceToFrame']), hra.METHOD)}
        asset, models, key, credit = hra.write_batch(output, cache, manifest, filename, batch, specimens, transform)
        asset['transformPath'] = EVIDENCE_PATH
        asset['alignmentEvidence'] = 'Same HRA frame and organ translation as the existing HRA organ detail models. The review confirms interior geometry, not individual whole-body alignment.'
        credit['registrationEvidence'] = EVIDENCE_PATH
        patch['assets'].append(asset)
        patch['sources'][key] = credit
        patch['groups'][overview] = [model['id'] for model in models]
        for model in models:
            model_id = model['id']
            check = checks[model_id]
            if model['componentVerification']['sourceFaceIndicesSha256'] != check['sourceFaceIndicesSha256']:
                raise ValueError(f'Surface changed between checks and export: {model_id}')
            model['componentVerification'] = check
            model['description'] = '保留 HRA 男性标本源网格中朝向管腔的三角面。以闭合截面核对其位于外壁内，沿用同一器官的平移对位。分段边界取自源模型。'
            patch['models'].append(model)
            patch['catalogRows'].append({k:model[k] for k in ('id', 'nameZh', 'nameEn', 'side', 'region', 'subgroup', 'aliases')})
        evidence['organs'][overview] = {**reg, 'sourceSha256': source_hash, 'sections': checks}
    write_json(output / 'organ-patch.json', patch)
    write_json(output / Path(EVIDENCE_PATH).name, evidence)
    print(f'Wrote {len(patch["models"])} meshes across {len(patch["groups"])} organs to {output}')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('project', type=Path)
    cli.add_argument('cache', type=Path)
    cli.add_argument('output', type=Path)
    args = cli.parse_args()
    build(args.project.resolve(), args.cache, args.output)
