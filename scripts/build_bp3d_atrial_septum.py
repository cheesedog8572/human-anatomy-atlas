"""Build a BodyParts3D-constrained anatomical reference of the atrial septal core."""
import argparse
from array import array
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import sys
import warnings

import numpy as np
from scipy.spatial import cKDTree

FRAME = "BP3D4-GLB-v1"
ASSET = "A-bp3d-atrial-septal-core-reference-v01.glb"
SOURCE_KEY = "a-bp3d-atrial-septal-core-reference"
ATTRIBUTION = "BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International; anatomical reference geometry authored from cavity-surface constraints and published morphometry."
SOURCE_URL = "https://dbarchive.biosciencedbc.jp/en/bodyparts3d/download.html"
LICENSE_URL = "https://creativecommons.org/licenses/by/4.0/"
MORPHOMETRY = "https://pubmed.ncbi.nlm.nih.gov/39620259/"
ANATOMY = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12308486/"
ANCHORS = ("CV-032", "CV-033", "CV-037", "CV-100", "CV-101")
FLOOR = "ORG-HEART-FO-FLOOR"
LIMBUS = "ORG-HEART-FO-RIM"
BUTTRESS = "ORG-HEART-FO-BUTTRESS"
PARENT = "CV-030"
FLOOR_RADII = np.array([17.21, 12.74]) / 2
RIM_WIDTH = 2.0
FLOOR_DEPTH = 0.71
SAMPLES = 64


def load_anchors(project, MeshFile):
    public = project / "public/anatomy"
    records = {}
    assets = {}
    positions = {}
    for folder in ("organs", "arteries"):
        manifest = json.loads((public / folder / "manifest.json").read_bytes())
        for model in manifest["models"]:
            identifier = model["id"]
            if identifier not in ANCHORS:
                continue
            file = public / folder / model["asset"]
            if file not in assets:
                assets[file] = MeshFile(file)
            pieces = list(assets[file].geometry(model["nodeId"]))
            vertices = []
            triangles = []
            offset = 0
            for points, indices in pieces:
                vertices.append(points * 1000)
                triangles.append(indices.reshape(-1, 3).astype(np.int64) + offset)
                offset += len(points)
            positions[identifier] = (np.concatenate(vertices), np.concatenate(triangles))
            records[identifier] = {"asset": model["asset"], "nodeId": model["nodeId"],
                                   "sha256": sha256(assets[file].data).hexdigest()}
    if set(positions) != set(ANCHORS):
        raise ValueError("Expected existing source-positioned BodyParts3D atrial cavities, tricuspid and caval controls")
    return positions, records


def unit(x):
    return x / np.linalg.norm(x)


def ray_projection(points, surface):
    vertices, indices = surface
    tris = vertices[indices]
    origin = tris[:, 0]
    edges = tris[:, 1:] - origin[:, None]
    area = edges[:, 0, 0] * edges[:, 1, 1] - edges[:, 0, 1] * edges[:, 1, 0]
    valid = np.abs(area) > 1e-8
    origin, edges, area = origin[valid], edges[valid], area[valid]
    result = []
    for start in range(0, len(points), 128):
        relative = points[start:start + 128, None, :] - origin[None, :, :2]
        a = (relative[:, :, 0] * edges[:, 1, 1] - relative[:, :, 1] * edges[:, 1, 0]) / area
        b = (edges[:, 0, 0] * relative[:, :, 1] - edges[:, 0, 1] * relative[:, :, 0]) / area
        hit = origin[:, 2] + a * edges[:, 0, 2] + b * edges[:, 1, 2]
        hit[(a < -1e-8) | (b < -1e-8) | (a + b > 1.00000001)] = np.nan
        result.append(hit)
    return np.concatenate(result)


class AtrialGap:
    def __init__(self, la, ra):
        normal = unit(la[0].mean(0) - ra[0].mean(0))
        posterior = unit(np.cross([0, 1, 0], normal))
        superior = np.cross(normal, posterior)
        self.basis = np.stack([posterior, superior, normal], axis=1)
        distance, left_neighbor = cKDTree(la[0]).query(ra[0])
        local = (la[0][left_neighbor] + ra[0]) * 0.5
        self.origin = np.median(local[distance < 8], axis=0)
        self.left = ((la[0] - self.origin) @ self.basis, la[1])
        self.right = ((ra[0] - self.origin) @ self.basis, ra[1])

    def limits(self, uv):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            right = np.nanmax(ray_projection(uv, self.right), axis=1)
            left = np.nanmin(ray_projection(uv, self.left), axis=1)
        return right, left

    def to_world(self, uv, depth):
        return self.origin + np.c_[uv, depth] @ self.basis.T


def choose_centre(gap, directions, ivc, tricuspid):
    # Choose the most inferior, posterior candidate able to hold the literature-sized footprint.
    # Require the full footprint to remain between both surfaces, grazing neither cavity.
    sample = np.r_[np.zeros((1, 2)), directions * (FLOOR_RADII + RIM_WIDTH), directions * FLOOR_RADII * 0.72]
    candidates = np.array([(posterior, inferior) for inferior in range(-7, 0) for posterior in range(1, 6)])
    rays = (candidates[:, None, :] + sample).reshape(-1, 2)
    right, left = (values.reshape(len(candidates), -1) for values in gap.limits(rays))
    widths = left - right
    feasible = np.all((widths >= 2.8) & (widths <= 14.), axis=1)
    centres = gap.to_world(candidates, (right[:, 0] + left[:, 0]) / 2)
    ivc_distance = cKDTree(ivc).query(centres)[0]
    tv_distance = cKDTree(tricuspid).query(centres)[0]
    score = np.where(feasible & (tv_distance > 12), ivc_distance, np.inf)
    if not np.isfinite(score).any():
        raise ValueError("No atlas-compatible local septal footprint of the reference size")
    selected = int(score.argmin())
    return candidates[selected], centres[selected], float(ivc_distance[selected]), float(tv_distance[selected])


def split_surfaces(radii, directions, location, gap, kind):
    bounds_lower = []
    bounds_upper = []
    all_vertices = []
    for r in radii:
        if kind == "floor":
            uv = location + directions * FLOOR_RADII * r if r else location[None]
        else:
            uv = location + directions * (FLOOR_RADII + RIM_WIDTH * r)
        right, left = gap.limits(uv)
        midpoint = (right + left) / 2
        if kind == "floor":
            thickness = FLOOR_DEPTH
            depth = 0.48 * (1 - r**2)**2
        else:
            # Annular prominence fades towards both rims and is higher in the anterosuperior quadrant.
            prominence = np.sin(np.pi * r)**2
            thickness = FLOOR_DEPTH + prominence * (0.9 + 0.35 * (-directions[:, 0] + directions[:, 1]))
            depth = -prominence * (0.47 + 0.12 * (-directions[:, 0] + directions[:, 1]))
        low = midpoint + depth - thickness / 2
        high = midpoint + depth + thickness / 2
        if not np.all((low >= right + 0.1) & (high <= left - 0.1)):
            raise ValueError("Generated fossa mesh would touch the source atrial cavity")
        bounds_lower.extend(low - right)
        bounds_upper.extend(left - high)
        all_vertices.append((gap.to_world(uv, low), gap.to_world(uv, high)))
    return all_vertices, {"minimumClearanceFromRightCavityMm": float(min(bounds_lower)),
                          "minimumClearanceFromLeftCavityMm": float(min(bounds_upper))}


def indexed_shell(rings, kind, closed_circle=True):
    point_count = len(rings[-1][0])
    el_count = point_count if closed_circle else point_count - 1
    vertices = []
    faces = []
    for front_back in (0, 1):
        grids = []
        for front, back in rings:
            part = (front, back)[front_back]
            grids.append(np.arange(len(vertices), len(vertices) + len(part)))
            vertices.extend(part)
        for a, b in zip(grids[:-1], grids[1:]):
            for i in range(el_count):
                j = (i + 1) % point_count
                candidates = [(a[0], b[i], b[j])] if len(a) == 1 else [
                    (a[i], b[i], b[j]), (a[i], b[j], a[j]),
                ]
                faces.extend(face if front_back else face[0:1] + face[1:][::-1] for face in candidates)
        if front_back == 0:
            front_rings = grids
        else:
            back_rings = grids
    for a, b, inside in [(front_rings[-1], back_rings[-1], False), *(
        [(front_rings[0], back_rings[0], True)] if kind == "limbus" else [])]:
        for i in range(el_count):
            j = (i + 1) % point_count
            faces.extend((face if inside else face[0:1] + face[1:][::-1])
                         for face in [(a[i], b[i], b[j]), (a[i], b[j], a[j])])
    if not closed_circle:
        for endpoint, terminal in ((0, False), (-1, True)):
            for k in range(len(front_rings) - 1):
                a, b = front_rings[k][endpoint], front_rings[k + 1][endpoint]
                c, d = back_rings[k + 1][endpoint], back_rings[k][endpoint]
                faces.extend((face[0:1] + face[1:][::-1] if terminal else face)
                             for face in [(a, b, c), (a, c, d)])
    vertices = np.array(vertices)
    faces = np.array(faces)
    edges = Counter(tuple(sorted((int(a), int(b)))) for face in faces for a, b in zip(face, np.roll(face, -1)))
    if set(edges.values()) != {2}:
        raise ValueError("Expected closed manifold per selectable fossa shell")
    cross = np.cross(vertices[faces[:, 1]] - vertices[faces[:, 0]], vertices[faces[:, 2]] - vertices[faces[:, 0]])
    if not np.all(np.linalg.norm(cross, axis=1) > 1e-8):
        raise ValueError("Degenerate generated triangle")
    normals = np.zeros_like(vertices)
    for column in faces.T:
        np.add.at(normals, column, cross)
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    return vertices * 0.001, normals, faces


def build(output, project):
    sys.path.insert(0, str(project / "scripts"))
    from build_hra_organ_interiors import MeshFile
    from build_skeleton import add_accessor, pack_glb
    anchor, sources = load_anchors(project, MeshFile)
    gap = AtrialGap(anchor["CV-032"], anchor["CV-033"])
    theta = np.arange(SAMPLES) * 2 * np.pi / SAMPLES
    directions = np.c_[np.cos(theta), np.sin(theta)]
    loc, centre, ivc_distance, tv_distance = choose_centre(gap, directions[::2], anchor["CV-101"][0], anchor["CV-037"][0])
    if not (centre[1] > anchor["CV-101"][0][:, 1].max() and centre[1] < anchor["CV-100"][0][:, 1].min()):
        raise ValueError("Reference lies beyond the inferior/superior caval landmark span")
    floor_raw, floor_stats = split_surfaces(np.linspace(0, 1, 9), directions, loc, gap, "floor")
    limbus_raw, limbus_stats = split_surfaces(np.linspace(0, 1, 7), directions, loc, gap, "limbus")
    floor = indexed_shell(floor_raw, "floor")
    start, stop = 34, 48  # Posterior +u, superior +v. Third quadrant is anteroinferior.
    sector = np.arange(start, stop + 1)
    complement = np.r_[np.arange(stop, SAMPLES), np.arange(0, start + 1)]
    buttress = indexed_shell([(f[sector], b[sector]) for f, b in limbus_raw], "limbus", closed_circle=False)
    fold = indexed_shell([(f[complement], b[complement]) for f, b in limbus_raw], "limbus", closed_circle=False)
    data = [(PARENT, "房间隔（真性隔参考）", "Interatrial septal core, anatomical reference", [floor, buttress], 0xB07363),
            (FLOOR, "卵圆窝底", "Floor of the fossa ovalis", [floor], 0xDFA48F),
            (BUTTRESS, "卵圆窝前下方肌性支柱", "Anteroinferior muscular buttress of the fossa ovalis", [buttress], 0xA45C66),
            (LIMBUS, "卵圆窝缘（右房折缘）", "Right atrial folds forming the remainder of the fossa ovalis rim", [fold], 0x946F80)]
    binary = bytearray()
    gltf = {"asset": {"version": "2.0", "generator": "Atrial septal anatomy reference extractor", "copyright": ATTRIBUTION},
            "scene": 0, "scenes": [{"nodes": []}], "nodes": [], "meshes": [], "accessors": [], "bufferViews": [], "materials": []}
    descriptions = {
        PARENT: "模型依据左右心房腔的几何和解剖共识建立。可分别查看构成真性房间隔的卵圆窝底和前下方肌性支柱，也可观察邻近的右房折缘。结构边界为建模估计。",
        FLOOR: "按人心脏尸体解剖研究的均值建立卵圆窝底，在同一 BodyParts3D 底稿的左右心房腔之间定位。此处模拟右房侧凹陷的窝底。",
        BUTTRESS: "沿卵圆窝前下边建立的独立肌性支柱参考，与窝底共同表示真性隔区域。扇区界限依据模型局部解剖方向估计。",
        LIMBUS: "卵圆窝周围的其余缘由心房壁内折形成。可点选并观察它和卵圆窝底、前下方肌性支柱的相对位置。",
    }
    entries = []
    catalog = []
    for identifier, name, english, components, color in data:
        corners, ns, triangles = array("f"), array("f"), array("I")
        for p, n, i in components:
            offset = len(corners) // 3
            corners.extend(p.ravel())
            ns.extend(n.ravel())
            triangles.extend((i.ravel() + offset).astype(np.uint32))
        pos = add_accessor(gltf, binary, corners, 5126, "VEC3", 34962, bounds=True)
        normal = add_accessor(gltf, binary, ns, 5126, "VEC3", 34962)
        index = add_accessor(gltf, binary, triangles, 5125, "SCALAR", 34963)
        gltf["materials"].append({"name": name, "pbrMetallicRoughness": {
            "baseColorFactor": [(color >> shift & 255) / 255 for shift in (16, 8, 0)] + [1], "roughnessFactor": 0.82}})
        gltf["scenes"][0]["nodes"].append(len(gltf["nodes"]))
        gltf["nodes"].append({"name": identifier, "mesh": len(gltf["meshes"])})
        gltf["meshes"].append({"name": identifier, "primitives": [{
            "attributes": {"POSITION": pos, "NORMAL": normal}, "indices": index, "material": len(gltf["materials"]) - 1}]})
        row = {"id": identifier, "nameZh": name, "nameEn": english, "side": "不分侧",
               "region": "胸腹与盆底", "subgroup": "心脏", "aliases": [identifier, "房间隔", "卵圆窝", name]}
        catalog.append(row)
        entries.append({
            **row, "asset": ASSET, "nodeId": identifier, "registration": "anchor-relative-schematic",
            "representation": "anatomy-schematic", "detailStatus": "双心房腔约束 · 解剖建模参考", "sourceKey": SOURCE_KEY,
            "description": descriptions[identifier],
            "bounds": {k: gltf["accessors"][pos][k] for k in ("min", "max")}, "color": color,
            "triangleCount": len(triangles) // 3, "vertexCount": len(corners) // 3,
            "construction": {"anchorIds": list(ANCHORS), "referenceUrl": MORPHOMETRY, "otherReferenceUrl": ANATOMY},
        })
    output.mkdir(parents=True, exist_ok=True)
    glb = pack_glb(gltf, binary)
    (output / ASSET).write_bytes(glb)
    patch = {
        "frame": FRAME, "asset": {
            "path": ASSET, "batchId": Path(ASSET).stem, "frame": FRAME, "modelCount": len(entries),
            "byteLength": len(glb), "sha256": sha256(glb).hexdigest(), "registrationStatus": "registered",
            "referenceRevision": "BP3D4-GLB-v1 shared atlas", "license": "CC BY 4.0", "licenseUrl": LICENSE_URL,
            "sourceUrl": SOURCE_URL, "sourceVersion": "BodyParts3D 4.0 atlas cavity constraints and independent morphometry",
            "sourceFrame": "BP3D4-GLB-v1 metres", "sourceToFrame": np.eye(4).ravel().tolist(),
            "alignmentEvidence": "Constructed in the atlas frame from opposed left/right atrial cavity surfaces and published fossa dimensions.",
            "attribution": ATTRIBUTION,
        },
        "models": entries, "catalogRows": catalog, "overviewGroupUpdates": {"heart": {
            "members": [PARENT, FLOOR, BUTTRESS, LIMBUS], "internal": [PARENT, FLOOR, BUTTRESS, LIMBUS],
            "replaceReferences": [PARENT],
            "insideSet": {"id": "atrial-septum", "label": "房间隔", "caption": "从右心房侧观察 · 解剖建模参考",
                          "memberIds": [PARENT, FLOOR, BUTTRESS, LIMBUS], "defaultIds": [FLOOR, BUTTRESS, LIMBUS],
                          "composites": {PARENT: [FLOOR, BUTTRESS]}},
        }},
        "sources": {SOURCE_KEY: {"name": "BodyParts3D 双心房腔与卵圆窝形态学", "sourceUrl": SOURCE_URL,
                                 "license": "CC BY 4.0", "licenseUrl": LICENSE_URL, "attribution": ATTRIBUTION}},
        "evidence": {
            "anchors": sources, "humanMorphometry": MORPHOMETRY, "reviewedAnatomicalLimits": ANATOMY,
            "scope": "Independent educational model of the true septal region (fossa ovalis floor and anteroinferior buttress) and a separately labelled right-atrial fold reference. The source atlas does not independently delimit these tissue boundaries.",
            "buttressModelSectorDegrees": [start * 360 / SAMPLES, stop * 360 / SAMPLES],
            "buttressModelSectorAxes": "Positive u posterior, positive v superior; polar angle measured from +u towards +v.",
            "floorMeanAxesMm": (FLOOR_RADII * 2).tolist(), "floorMeanThicknessMm": FLOOR_DEPTH,
            "visualRimWidthMm": RIM_WIDTH, "rimShape": "Modelled raised rim; dimensions are visualization parameters, not the specimen thickness.",
            "centreMm": centre.tolist(), "centreToNearestInferiorCavalMeshMm": ivc_distance,
            "centreToNearestTricuspidLeafletMeshMm": tv_distance,
            "comparisonLimits": "Neither nearest displayed surface distance is the same measurement as a dedicated ostium or annular landmark. No individual fossa location is resolved in the source.",
            "localBasisColumns": gap.basis.tolist(), "rightAtrialFacingNormal": (-gap.basis[:, 2]).tolist(),
            "floorVertexClearance": floor_stats, "limbusVertexClearance": limbus_stats,
        },
    }
    (output / "bp3d-atrial-septal-core-patch.json").write_text(json.dumps(patch, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(entries)} meshes. Reference centre {centre}, clearances {floor_stats} {limbus_stats}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--project", type=Path, default=Path.cwd())
    args = parser.parse_args()
    build(args.output, args.project)

