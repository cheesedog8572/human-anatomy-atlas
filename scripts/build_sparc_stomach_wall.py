"""Rebuild the four selectable SPARC human gastric wall scaffold layers.

Requires scaffoldmaker==0.14.0, cmlibs.zinc==4.2.1, and numpy.
Use the settings and VTK from Pennsieve 136 version 8.
"""
import argparse
from array import array
from collections import defaultdict
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np
from cmlibs.zinc.context import Context
from scaffoldmaker.scaffolds import Scaffolds_decodeJSON

SHA_SETTINGS = "cced44c3fb0e0e4592983b7e939653fd5c25e24cc492487762eb8edc9046d03c"
SHA_VTK = "7055a32bc3c54fde07743e7c4482f186928eb6f1588b182c6b52817245c41ebd"
DOI = "https://doi.org/10.26275/l0x1-orrq"
REPOSITORY = "https://discover.pennsieve.io/datasets/136"
SETTINGS_URL = "https://sparc-prod-aod-discover-publish50-use1.s3.amazonaws.com/136/files/primary/OrganScaffold-settings.json?versionId=AK7C7rXZn.dsXA1GkSa07Uu2ST7D9_fE"
VTK_URL = "https://sparc-prod-aod-discover-publish50-use1.s3.amazonaws.com/136/files/derivative/stomachHuman_root.vtk?versionId=Qj_zwBay2fivurtJVFJ5IzDOBnQUuEzs"
ATTRIBUTION = "Lin, M., Christie, R., & Hunter, P. (2024). Generic human stomach scaffold (Version 8) [Data set]. SPARC Portal. https://doi.org/10.26275/L0X1-ORRQ. CC BY 4.0."
FRAME = "SPARC-human-stomach-v8-display"
LAYER_DEFINITIONS = [
    ("SPARC-STOMACH-MUCOSA", "胃黏膜", "mucosa of stomach", "UBERON:0001199", [0.82, 0.31, 0.32]),
    ("SPARC-STOMACH-SUBMUCOSA", "胃黏膜下层", "submucosa of stomach", "UBERON:0001200", [0.95, 0.73, 0.49]),
    ("SPARC-STOMACH-CIRCULAR", "胃壁环行肌层", "circular muscle layer of stomach", "ILX:0774731", [0.65, 0.22, 0.41]),
    ("SPARC-STOMACH-LONGITUDINAL", "胃壁纵行肌层", "longitudinal muscle layer of stomach", "ILX:0772619", [0.43, 0.27, 0.52]),
]
CORNERS = np.array([[0,0,0], [1,0,0], [1,1,0], [0,1,0], [0,0,1], [1,0,1], [1,1,1], [0,1,1]])
QUAD_FACES = [[0,3,2,1], [4,5,6,7], [0,1,5,4], [1,2,6,5], [2,3,7,6], [3,0,4,7]]
N_SEGMENTS = 4
ASSET = "A-sparc-human-stomach-wall-v01.glb"


def read_vtk(path):
    lines = path.read_text(encoding="ascii").splitlines()
    point_count = int(lines[4].split()[1])
    points = np.array([np.fromstring(line, sep=" ") for line in lines[5:5 + point_count]])
    start = 5 + point_count
    cell_count = int(lines[start].split()[1])
    cells = np.array([list(map(int, line.split()[1:])) for line in lines[start + 1:start + 1 + cell_count]])
    types = {int(code) for line in lines[start + 2 + cell_count:] for code in line.split()}
    if cells.shape != (1008, 8) or points.shape != (1300, 3) or types != {12}:
        raise ValueError("Expected the canonical SPARC 1300-point / 1008-hexahedron VTK")
    return points, cells


def point_at(coordinates, cache, element, xi):
    if cache.setMeshLocation(element, [float(x) for x in xi]) != 1:
        raise ValueError("Cannot set Zinc evaluation location")
    code, value = coordinates.evaluateReal(cache, 3)
    if code != 1:
        raise ValueError("Cannot evaluate scaffold coordinates")
    return np.array(value)


def match_published_cells(mesh, cache, coordinates, points, cells):
    elements = {}
    difference = 0.0
    iterator = mesh.createElementiterator()
    for cell in cells:
        element = iterator.next()
        if not element.isValid():
            raise ValueError("Regenerated mesh has fewer elements than published mesh")
        corners = np.array([point_at(coordinates, cache, element, xi) for xi in CORNERS])
        difference = max(difference, float(np.abs(corners - points[cell]).max()))
        elements[element.getIdentifier()] = (element, cell)
    if difference > 1e-9 or iterator.next().isValid():
        raise ValueError(f"Canonical settings do not reproduce published cell corner positions: {difference}")
    return elements, difference


def membership_ids(annotation, mesh):
    iterator = annotation.getMeshGroup(mesh).createElementiterator()
    first = iterator.next()
    ids = set()
    while first.isValid():
        ids.add(first.getIdentifier())
        first = iterator.next()
    return ids


def shell_for(ids, elements, coordinates, cache, pivot, scale):
    # Selecting the canonical dorsal group creates a long open section. Element faces form its cut rims.
    candidates = defaultdict(list)
    for identifier in sorted(ids):
        element, cell = elements[identifier]
        for face in QUAD_FACES:
            key = tuple(sorted({int(cell[index]) for index in face}))
            if len(key) >= 3:
                candidates[key].append((element, CORNERS[face]))
    positions, normals, indexes = array("f"), array("f"), array("I")
    boundary_faces = 0
    for matches in candidates.values():
        if len(matches) == 2:
            continue
        if len(matches) != 1:
            raise ValueError("Unexpected non-manifold hexahedron face")
        element, corners = matches[0]
        boundary_faces += 1
        a, b, d = corners[[0, 1, 3]]
        grid = np.array([
            point_at(coordinates, cache, element, a + (b - a) * (u / N_SEGMENTS) + (d - a) * (v / N_SEGMENTS))
            for v in range(N_SEGMENTS + 1) for u in range(N_SEGMENTS + 1)
        ])
        midpoint = point_at(coordinates, cache, element, [0.5, 0.5, 0.5])
        vertices = (grid - pivot) * scale
        for v in range(N_SEGMENTS):
            for u in range(N_SEGMENTS):
                start = v * (N_SEGMENTS + 1) + u
                step = N_SEGMENTS + 1
                for tri in [(start, start + 1, start + step + 1), (start, start + step + 1, start + step)]:
                    n = np.cross(grid[tri[1]] - grid[tri[0]], grid[tri[2]] - grid[tri[0]])
                    length = np.linalg.norm(n)
                    if length < 1e-12:
                        continue
                    if float(np.dot(n, grid[list(tri)].mean(axis=0) - midpoint)) < 0:
                        tri = (tri[0], tri[2], tri[1])
                        n = -n
                    offset = len(positions) // 3
                    positions.extend(vertices[list(tri)].ravel())
                    normals.extend(n / length)
                    normals.extend(n / length)
                    normals.extend(n / length)
                    indexes.extend(range(offset, offset + 3))
    return positions, normals, indexes, boundary_faces


def build(settings, vtk, output, project):
    if version("scaffoldmaker") != "0.14.0":
        raise ValueError("Use the publishing team's original ScaffoldMaker release 0.14.0")
    settings_bytes, vtk_bytes = settings.read_bytes(), vtk.read_bytes()
    settings_sha, vtk_sha = sha256(settings_bytes).hexdigest(), sha256(vtk_bytes).hexdigest()
    if settings_sha != SHA_SETTINGS or vtk_sha != SHA_VTK:
        raise ValueError("Published settings or coordinates differ from the pinned SPARC version")
    sys.path.insert(0, str(project / "scripts"))
    from build_skeleton import add_accessor, pack_glb

    canonical = json.loads(settings_bytes, object_hook=Scaffolds_decodeJSON)["scaffold_settings"]["scaffoldPackage"]
    context = Context("SPARC Stomach 136 v8")
    region = context.getDefaultRegion()
    canonical.generate(region)
    fm = region.getFieldmodule()
    mesh = fm.findMeshByDimension(3)
    coordinates = fm.findFieldByName("coordinates")
    cache = fm.createFieldcache()
    points, cells = read_vtk(vtk)
    elements, difference = match_published_cells(mesh, cache, coordinates, points, cells)
    annotations = {a.getName(): a for a in canonical.getAnnotationGroups() if a.getDimension() == 3}
    stomach = membership_ids(annotations["stomach"], mesh)
    dorsal = membership_ids(annotations["dorsal stomach"], mesh)
    cut_stomach = stomach & dorsal
    domain = points[np.concatenate([elements[identifier][1] for identifier in sorted(stomach)])]
    pivot = (domain.min(axis=0) + domain.max(axis=0)) / 2
    # Uniform visual scale, so the viewer can render metres without interpreting scaffold units as physical quantities.
    scale = 0.18 / float(np.ptp(domain, axis=0).max())
    output.mkdir(parents=True, exist_ok=True)
    binary = bytearray()
    gltf = {
        "asset": {"version": "2.0", "copyright": ATTRIBUTION, "generator": "SPARC gastric wall section extractor"},
        "scene": 0, "scenes": [{"nodes": []}], "nodes": [], "meshes": [], "materials": [],
        "accessors": [], "bufferViews": [],
    }
    models, catalog, layers_by_id = [], [], {}
    assigned = set()
    for node, name, label, source_term, color in LAYER_DEFINITIONS:
        annotation = annotations[label]
        if annotation.getId() != source_term:
            raise ValueError(f"Unexpected ontology ID for {label}: {annotation.getId()}")
        layer = membership_ids(annotation, mesh)
        chosen = layer & cut_stomach
        if not chosen or chosen & assigned:
            raise ValueError(f"Unexpected wall membership for {label}")
        assigned |= chosen
        p, n, indices, face_count = shell_for(chosen, elements, coordinates, cache, pivot, scale)
        material = len(gltf["materials"])
        gltf["materials"].append({
            "name": label, "doubleSided": True,
            "pbrMetallicRoughness": {"baseColorFactor": [*color, 1], "metallicFactor": 0, "roughnessFactor": 0.9},
        })
        pa = add_accessor(gltf, binary, p, 5126, "VEC3", 34962, bounds=True)
        na = add_accessor(gltf, binary, n, 5126, "VEC3", 34962)
        ia = add_accessor(gltf, binary, indices, 5125, "SCALAR", 34963)
        gltf["scenes"][0]["nodes"].append(len(gltf["nodes"]))
        gltf["nodes"].append({"name": node, "mesh": len(gltf["meshes"])})
        gltf["meshes"].append({"name": node, "primitives": [{
            "attributes": {"POSITION": pa, "NORMAL": na}, "indices": ia, "material": material,
        }]})
        aliases = [node, name, source_term, "胃壁", "胃壁分层", "SPARC", "标准形态参考"]
        row = {"id": node, "nameZh": name, "nameEn": label, "side": "不分侧", "region": "胸腹与盆底", "subgroup": "胃壁分层", "aliases": aliases}
        catalog.append(row)
        tri_count = len(indices) // 3
        models.append({
            **row, "nodeId": node, "asset": ASSET, "representation": "anatomy-scaffold-reference",
            "registration": "native-reference-only", "detailStatus": "SPARC 标准形态参考",
            "description": (
                "来自 SPARC 通用人胃支架的具名有限元组。沿原数据的背侧分组保留半壁，以显示各层交界。"
                "模型按统一比例用于浏览，组织厚度采用标准支架参数。不适用于个体定位或厚度测量。"
            ),
            "sourceKey": "sparc-human-stomach-wall-v8", "sourceTerm": source_term,
            "color": int("".join(f"{int(value*255):02x}" for value in color), 16),
            "triangleCount": tri_count, "vertexCount": len(p) // 3,
            "bounds": {k: gltf["accessors"][pa][k] for k in ("min", "max")},
            "sourceParts": [{
                "archive": "SPARC", "sourceFile": settings.name, "sourceNode": label, "sourceUrl": SETTINGS_URL,
                "sourceTerm": source_term, "sourceSha256": settings_sha, "triangleCount": tri_count,
            }],
        })
        layers_by_id[node] = {
            "annotation": label, "term": source_term, "originalVolumeElements": len(layer),
            "retainedStomachDorsalElements": len(chosen), "retainedElementIds": sorted(chosen),
            "boundaryFaceCount": face_count, "triangles": tri_count,
        }
    if assigned != cut_stomach:
        raise ValueError("Four source layers must cover the entire dorsal stomach portion without overlap")
    glb = pack_glb(gltf, binary)
    (output / ASSET).write_bytes(glb)
    asset = {
        "path": ASSET, "batchId": Path(ASSET).stem, "modelCount": len(models), "frame": FRAME,
        "byteLength": len(glb), "sha256": sha256(glb).hexdigest(),
        "registrationStatus": "native-reference-only", "referenceRevision": "Pennsieve 136 v8",
        "sourceUrl": DOI, "sourceVersion": "Generic human stomach scaffold, v8",
        "sourceFrame": "SPARC generic human gastric scaffold, relative model coordinates",
        "license": "CC BY 4.0", "licenseUrl": "https://creativecommons.org/licenses/by/4.0/", "attribution": ATTRIBUTION,
        "alignmentEvidence": "Published scaffold settings reproduce all 1008 source VTK cells within 1e-9 source units. Display-only position and scale; no alignment to a donor template.",
    }
    patches = {
        "frame": FRAME, "asset": asset, "models": models, "catalogRows": catalog, "overlayCompatible": False,
        "overviewGroupUpdates": {"stomach": {"members": [item["id"] for item in models], "internal": [item["id"] for item in models], "replaceReferences": []}},
        "sources": {"sparc-human-stomach-wall-v8": {
            "name": "SPARC Generic human stomach scaffold (v8)", "license": asset["license"],
            "licenseUrl": asset["licenseUrl"], "attribution": ATTRIBUTION, "sourceUrl": DOI,
            "sourceArchiveUrl": REPOSITORY, "sourceFile": settings.name, "sourceSha256": settings_sha,
        }},
        "evidence": {
            "canonicalSettings": {"url": SETTINGS_URL, "sha256": settings_sha},
            "publishedZincVtk": {"url": VTK_URL, "sha256": vtk_sha, "matchedCellCount": len(cells), "maximumCornerErrorSourceUnits": difference},
            "versions": {"scaffoldmaker": version("scaffoldmaker"), "zinc": context.getVersion()[1]},
            "selection": "Intersection of the named wall group, the published stomach group and the published dorsal stomach group. Esophagus and duodenum excluded.",
            "geometry": "Tessellated exposed faces of the selected Zinc hexahedra at four samples per edge, including the cut rim. No thickness expansion.",
            "sectionOriginSourceUnits": pivot.tolist(), "displayScaleMetresPerSourceUnit": scale,
            "displayScalePolicy": "Uniform normalized display. Preserves relative scaffold geometry; not registered to BodyParts3D and not a physical-size estimate.",
            "layers": layers_by_id,
        },
    }
    (output / "sparc-human-stomach-wall-patch.json").write_text(json.dumps(patches, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"Verified {len(elements)} source VTK elements with maximum corner error {difference:.3g}; exported {len(models)} wall layers: {ASSET}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("settings", type=Path)
    parser.add_argument("vtk", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--project", type=Path, default=Path.cwd())
    args = parser.parse_args()
    build(args.settings, args.vtk, args.output, args.project)

