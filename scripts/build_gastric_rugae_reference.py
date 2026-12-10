"""Build a selectable gastric rugae reference on the published SPARC v8 stomach.

Use the same input files and Python packages as build_sparc_stomach_wall.py.
The relief is modeled from anatomical descriptions and human specimen images.
"""
import argparse
from array import array
from collections import Counter
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np
from cmlibs.zinc.context import Context
from scaffoldmaker.scaffolds import Scaffolds_decodeJSON

from build_skeleton import add_accessor, pack_glb
from build_sparc_stomach_wall import (
    ATTRIBUTION, DOI, REPOSITORY, SETTINGS_URL, SHA_SETTINGS, SHA_VTK, VTK_URL,
    match_published_cells, membership_ids, point_at, read_vtk,
)

ASSET = "A-sparc-gastric-rugae-reference-v01.glb"
SOURCE = "sparc-gastric-rugae-reference-v1"
FRAME = "SPARC-human-stomach-v8-DISPLAY-v1"
FOLDS = "DI-STOMACH-RUGAE"
LINING = "DI-STOMACH-RUGAE-MUCOSAL-SURFACE"
ANATOMY = "https://openstax.org/books/anatomy-and-physiology-2e/pages/23-4-the-stomach"
SPECIMEN = "https://doi.org/10.1111/joa.13872"
ENDOSCOPY = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12499638/"
SAMPLES_PER_EDGE = 20
RELIEF_METRES = 0.0025
FOLD_SELECTION_METRES = 0.00043


def smoothstep(start, end, value):
    t = np.clip((value - start) / (end - start), 0.0, 1.0)
    return t * t * (3 - 2 * t)


def relief(material, greater_side):
    # In this published material field, -x follows the gastric body and (y,z) wraps around it.
    longitudinal = -material[:, 0]
    arc = np.arctan2(np.abs(material[:, 2]), greater_side * material[:, 1]) / np.pi
    wavy_arc = arc + 0.012 * np.sin(26 * longitudinal + 5 * arc) + 0.007 * np.sin(46 * longitudinal - 9 * arc)
    profiles = np.zeros(len(arc))
    ridges = [
        # Position on the arc, width, prominence, start, end and phase. Values are illustrative.
        (0.065, 0.023, 0.90, 0.075, 0.545, 0.1),
        (0.145, 0.027, 1.00, 0.034, 0.582, 1.2),
        (0.249, 0.029, 0.94, 0.056, 0.563, 1.9),
        (0.370, 0.027, 0.81, 0.087, 0.567, 2.8),
        (0.480, 0.026, 0.70, 0.113, 0.520, 3.3),
        (0.582, 0.023, 0.59, 0.055, 0.491, 4.1),
        (0.685, 0.020, 0.45, 0.149, 0.505, 5.8),
    ]
    for index, (center, width, prominence, start, end, phase) in enumerate(ridges):
        line = center + 0.018 * np.sin(15 * longitudinal + phase)
        line += 0.009 * np.sin(36 * longitudinal + 1.3 * phase)
        varied_width = width * (0.86 + 0.17 * np.cos(23 * longitudinal - phase))
        taper = smoothstep(start, start + 0.055, longitudinal)
        taper *= 1 - smoothstep(end - 0.065, end, longitudinal)
        ridge = prominence * taper * (0.86 + 0.12 * np.sin(25 * longitudinal + phase))
        ridge *= np.exp(-0.5 * ((wavy_arc - line) / varied_width) ** 2)
        if index in (1, 3, 4):
            split_at = 0.16 + index * 0.036
            split = smoothstep(split_at, split_at + 0.16, longitudinal)
            branch_line = line + (0.044 if index == 3 else -0.042) * split
            branch = prominence * 0.65 * split * taper
            branch *= np.exp(-0.5 * ((wavy_arc - branch_line) / (0.68 * varied_width)) ** 2)
            ridge = 1 - (1 - ridge) * (1 - branch)
        profiles = 1 - (1 - profiles) * (1 - ridge)

    cut_rim = smoothstep(0.008, 0.046, arc) * (1 - smoothstep(0.72, 0.86, arc))
    return RELIEF_METRES * profiles * cut_rim


def face_normals(vertices, faces):
    triangles = vertices[faces]
    return np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])


def vertex_normals(vertices, faces):
    normals = np.zeros_like(vertices)
    area_normals = face_normals(vertices, faces)
    for corner in range(3):
        np.add.at(normals, faces[:, corner], area_normals)
    lengths = np.linalg.norm(normals, axis=1)
    if np.any(lengths <= 1e-13):
        raise ValueError("Gastric surface has a vertex without a stable normal")
    return normals / lengths[:, None]


def collect_surface(source, wall_ids, body_ids, coordinates, material, cache, pivot, scale):
    positions, material_points, faces, body_faces = [], [], [], []
    by_position = {}
    steps = SAMPLES_PER_EDGE + 1
    samples = np.linspace(0.0, 1.0, steps)
    for identifier in sorted(wall_ids):
        element, _ = source[identifier]
        grid = []
        for v in samples:
            for u in samples:
                xi = [u, v, 0.0]
                position = point_at(coordinates, cache, element, xi)
                key = tuple(np.round(position, 9))
                if key not in by_position:
                    by_position[key] = len(positions)
                    positions.append((position - pivot) * scale)
                    material_points.append(point_at(material, cache, element, xi))
                grid.append(by_position[key])

        center = point_at(coordinates, cache, element, [0.5, 0.5, 0.0])
        within_wall = point_at(coordinates, cache, element, [0.5, 0.5, 0.15])
        du = point_at(coordinates, cache, element, [0.51, 0.5, 0.0]) - center
        dv = point_at(coordinates, cache, element, [0.5, 0.51, 0.0]) - center
        reverse = np.dot(np.cross(du, dv), center - within_wall) < 0
        for v in range(SAMPLES_PER_EDGE):
            for u in range(SAMPLES_PER_EDGE):
                a = v * steps + u
                cell = [grid[a], grid[a + 1], grid[a + steps + 1], grid[a + steps]]
                for tri in ((cell[0], cell[1], cell[2]), (cell[0], cell[2], cell[3])):
                    if len(set(tri)) == 3:
                        faces.append(tri[::-1] if reverse else tri)
                        body_faces.append(identifier in body_ids)
    return np.array(positions), np.array(material_points), np.array(faces), np.array(body_faces)


def split_fold_surface(positions, normals, faces, height):
    """Partition the continuous mesh along an interpolated relief contour."""
    all_positions, all_normals = positions.tolist(), normals.tolist()
    high = height >= FOLD_SELECTION_METRES
    transitions = {}
    lining, folds = [], []
    for face in faces:
        count = high[face].sum()
        if count == 0:
            lining.append(face)
            continue
        if count == 3:
            folds.append(face)
            continue
        polygons = {False: [], True: []}
        for a, b in zip(face, np.roll(face, -1)):
            polygons[bool(high[a])].append(a)
            if high[a] == high[b]:
                continue
            edge = tuple(sorted((a, b)))
            if edge not in transitions:
                t = (FOLD_SELECTION_METRES - height[a]) / (height[b] - height[a])
                transitions[edge] = len(all_positions)
                all_positions.append((positions[a] + t * (positions[b] - positions[a])).tolist())
                normal = normals[a] + t * (normals[b] - normals[a])
                all_normals.append((normal / np.linalg.norm(normal)).tolist())
            for polygon in polygons.values():
                polygon.append(transitions[edge])
        for polygon, triangles in ((polygons[False], lining), (polygons[True], folds)):
            triangles.extend((polygon[0], polygon[i], polygon[i + 1]) for i in range(1, len(polygon) - 1))
    return np.array(all_positions), np.array(all_normals), np.array(folds), np.array(lining)


def make_model(gltf, binary, part, positions, normals, faces, source_node):
    identifier, name, english, color, aliases, description = part
    used, indices = np.unique(faces, return_inverse=True)
    pa = add_accessor(gltf, binary, array("f", positions[used].ravel()), 5126, "VEC3", 34962, bounds=True)
    na = add_accessor(gltf, binary, array("f", normals[used].ravel()), 5126, "VEC3", 34962)
    ia = add_accessor(gltf, binary, array("I", indices.ravel()), 5125, "SCALAR", 34963)
    material = len(gltf["materials"])
    gltf["materials"].append({
        "name": english, "doubleSided": True,
        "pbrMetallicRoughness": {"baseColorFactor": [*color, 1], "metallicFactor": 0, "roughnessFactor": 0.92},
    })
    gltf["scenes"][0]["nodes"].append(len(gltf["nodes"]))
    gltf["nodes"].append({"name": identifier, "mesh": len(gltf["meshes"])})
    gltf["meshes"].append({"name": identifier, "primitives": [{
        "attributes": {"POSITION": pa, "NORMAL": na}, "indices": ia, "material": material,
    }]})
    row = {
        "id": identifier, "nameZh": name, "nameEn": english, "side": "不分侧",
        "region": "胸腹与盆底", "subgroup": "胃皱襞", "aliases": aliases,
    }
    return row, {
        **row, "nodeId": identifier, "asset": ASSET, "representation": "anatomy-schematic",
        "registration": "section-display-only", "sectionOnly": True,
        "detailStatus": "解剖建模参考", "description": description, "sourceKey": SOURCE,
        "triangleCount": len(faces), "vertexCount": len(used),
        "color": int("".join(f"{round(value * 255):02x}" for value in color), 16),
        "bounds": {axis: gltf["accessors"][pa][axis] for axis in ("min", "max")},
        "construction": {"anchorIds": ["SPARC-STOMACH-MUCOSA"], "referenceUrl": ANATOMY},
        "sourceParts": [{
            "archive": "SPARC", "sourceFile": "OrganScaffold-settings.json", "sourceNode": source_node,
            "sourceUrl": SETTINGS_URL, "sourceSha256": SHA_SETTINGS, "triangleCount": len(faces),
        }],
    }


def build(settings, vtk, output):
    if version("scaffoldmaker") != "0.14.0":
        raise ValueError("Expected ScaffoldMaker 0.14.0")
    settings_bytes = settings.read_bytes()
    if sha256(settings_bytes).hexdigest() != SHA_SETTINGS or sha256(vtk.read_bytes()).hexdigest() != SHA_VTK:
        raise ValueError("Expected the pinned Pennsieve 136 v8 settings and VTK")
    canonical = json.loads(settings_bytes, object_hook=Scaffolds_decodeJSON)["scaffold_settings"]["scaffoldPackage"]
    context = Context("SPARC gastric rugae reference")
    region = context.getDefaultRegion()
    canonical.generate(region)
    fm = region.getFieldmodule()
    mesh, cache = fm.findMeshByDimension(3), fm.createFieldcache()
    coordinates = fm.findFieldByName("coordinates")
    material = fm.findFieldByName("stomach coordinates")
    points, cells = read_vtk(vtk)
    elements, error = match_published_cells(mesh, cache, coordinates, points, cells)
    annotations = {group.getName(): group for group in canonical.getAnnotationGroups()}
    stomach, dorsal, mucosa, body = (
        membership_ids(annotations[name], mesh)
        for name in ("stomach", "dorsal stomach", "mucosa of stomach", "body of stomach")
    )
    wall = stomach & dorsal & mucosa
    marker_name = "body-antrum junction along the greater curvature on luminal surface"
    element, xi = annotations[marker_name].getMarkerLocation()
    greater_side = np.sign(point_at(material, cache, element, xi)[1])
    if greater_side == 0:
        raise ValueError("Cannot identify the greater-curvature side of the stomach material field")

    domain = points[np.concatenate([elements[identifier][1] for identifier in sorted(stomach)])]
    pivot = (domain.min(axis=0) + domain.max(axis=0)) / 2
    scale = 0.18 / float(np.ptp(domain, axis=0).max())
    base, uvw, faces, body_faces = collect_surface(elements, wall, body, coordinates, material, cache, pivot, scale)
    boundary_edges = Counter(
        tuple(sorted(edge))
        for a, b, c in faces
        for edge in ((a, b), (b, c), (c, a))
    )
    if max(boundary_edges.values()) != 2:
        raise ValueError("Wall surface has an overlapping or nonmanifold seam")
    height = relief(uvw, greater_side)
    height[np.unique(faces[~body_faces])] = 0.0
    height[[vertex for edge, count in boundary_edges.items() if count == 1 for vertex in edge]] = 0.0
    positions = base + height[:, None] * vertex_normals(base, faces)
    if np.any(np.einsum("ij,ij->i", face_normals(base, faces), face_normals(positions, faces)) <= 0):
        raise ValueError("Modeled folds inverted a mucosal triangle")
    normals = vertex_normals(positions, faces)
    positions, normals, folds, lining = split_fold_surface(positions, normals, faces, height)
    if not (len(folds) and len(lining)):
        raise ValueError("Folds and adjacent mucosa must both have separately selectable faces")
    gltf = {
        "asset": {"version": "2.0", "copyright": ATTRIBUTION, "generator": "Gastric rugae reference, derived from SPARC v8"},
        "scene": 0, "scenes": [{"nodes": []}], "nodes": [], "meshes": [], "materials": [],
        "accessors": [], "bufferViews": [],
    }
    binary = bytearray()
    parts = [
        (FOLDS, "胃皱襞", "Gastric rugae", [0.70, 0.28, 0.31],
         ["胃襞", "胃黏膜皱襞", "胃体皱襞", "胃黏膜褶皱", "rugae"],
         "胃低充盈时，黏膜和黏膜下层向胃腔隆起形成皱襞。本视图在 SPARC 通用人胃支架的背侧胃黏膜上建模，"
         "表现胃体偏大弯侧的连续纵行褶皱、分叉与渐隐。皱襞的数量、轮廓和高度用于形态展示，未测量自单个标本。"),
        (LINING, "胃皱襞周围黏膜", "Mucosa surrounding the modeled gastric rugae", [0.65, 0.25, 0.29],
         ["胃皱襞旁黏膜", "背侧胃内表面", "胃黏膜背景", "胃皱襞黏膜"],
         "这是从剖开侧看到的背侧胃腔内表面。它和胃皱襞组成一张连续曲面，两者可分别点选。"
         "此视图展示低充盈情况下的形态，与独立餐后 MRI 视图分别浏览。"),
    ]
    rows, models = [], []
    for part, triangles, source_node in zip(parts, (folds, lining), ("luminal surface of body of stomach", "luminal surface of stomach")):
        row, model = make_model(gltf, binary, part, positions, normals, triangles, source_node)
        rows.append(row)
        models.append(model)

    output.mkdir(parents=True, exist_ok=True)
    glb = pack_glb(gltf, binary)
    (output / ASSET).write_bytes(glb)
    evidence = {
        "sourceVtkUrl": VTK_URL, "sourceVtkSha256": SHA_VTK, "matchedCells": len(cells),
        "maximumCornerError": error, "anatomyReferences": [ANATOMY, SPECIMEN, ENDOSCOPY],
        "wallElements": len(wall), "bodyElements": sorted(wall & body), "vertices": len(positions),
        "triangles": len(folds) + len(lining), "foldTriangles": len(folds), "greaterCurvatureMarker": marker_name,
        "modelReliefMetres": float(height.max()), "displayScaleMetresPerSourceUnit": scale,
        "displayScalePolicy": "Normalized for display; relief and specimen measurements are not equivalent.",
    }
    patch = {
        "asset": {
            "path": ASSET, "batchId": Path(ASSET).stem, "modelCount": len(models), "frame": FRAME,
            "byteLength": len(glb), "sha256": sha256(glb).hexdigest(), "registrationStatus": "section-display-only",
            "referenceRevision": "Pennsieve 136 v8 / gastric relief v1", "sourceUrl": DOI,
            "sourceVersion": "Generic human stomach scaffold v8 with modeled gastric rugae",
            "sourceFrame": "SPARC generic human gastric scaffold, relative model coordinates",
            "license": "CC BY 4.0", "licenseUrl": "https://creativecommons.org/licenses/by/4.0/",
            "attribution": ATTRIBUTION,
            "alignmentEvidence": "Uses the same normalized scaffold coordinates as the SPARC gastric wall section. No anatomical registration to BodyParts3D or an MRI donor.",
            "transformPath": "reference/anatomy/gastric-rugae-reference.json",
        },
        "models": models, "catalogRows": rows, "sources": {
            SOURCE: {
                "name": "SPARC human stomach v8 with anatomically modeled gastric rugae", "license": "CC BY 4.0",
                "licenseUrl": "https://creativecommons.org/licenses/by/4.0/", "attribution": ATTRIBUTION,
                "sourceUrl": DOI, "sourceArchiveUrl": REPOSITORY, "sourceFile": settings.name,
                "sourceSha256": SHA_SETTINGS, "anatomyReferences": evidence["anatomyReferences"],
            },
        },
        "evidence": evidence,
    }
    (output / "gastric-rugae-reference-patch.json").write_text(json.dumps(patch, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"Built {len(folds)} fold triangles and {len(lining)} lining triangles on {len(wall)} dorsal mucosa faces")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("settings", type=Path)
    parser.add_argument("vtk", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.settings, args.vtk, args.output)
