"""Extract named internal structures from the pinned HRA Visible Human Male release."""

import argparse
from array import array
from hashlib import sha256
import json
from pathlib import Path
import struct
from urllib.request import urlretrieve

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from build_skeleton import add_accessor, pack_glb


PROJECT = Path(__file__).resolve().parents[1]
ORGAN_DIR = PROJECT / "public/anatomy/organs"
REVISION = "f1a3a63f110e27ff0736047d52d04dba5d3087f9"
REPOSITORY = "hubmapconsortium/ccf-3d-reference-object-library"
LIBRARY = "https://humanatlas.io/3d-reference-library"
LICENSE = "CC BY 4.0"
ATTRIBUTION = "Human Reference Atlas, HuBMAP CCF 3D Reference Object Library, based on the Visible Human Male (NLM)."
METHOD = "organ-centroid-reference"
EVIDENCE = "reference/anatomy/hra-organ-interiors-registration.json"
COLORS = {
    "cortex": 0xA54639, "medulla": 0xCA6A52, "column": 0x984332,
    "papilla": 0xEA9771, "calyx": 0xE9AB5C, "pelvis": 0xF3BB66,
    "duct": 0xDDBB5B, "accessory": 0xAAB85F, "valve": 0xDF8E77,
    "opening": 0xF0B77C, "trigone": 0xCB7867, "urethra": 0xE0A179,
    "bronchus": 0xC5B4A0,
}
COMPONENTS = {5121: "u1", 5123: "<u2", 5125: "<u4", 5126: "<f4"}


class MeshFile:
    def __init__(self, path):
        self.data = path.read_bytes()
        if self.data[:4] != b"glTF":
            raise ValueError(f"Expected a binary glTF file: {path}")
        length, tag = struct.unpack_from("<I4s", self.data, 12)
        if tag != b"JSON":
            raise ValueError(f"Missing JSON chunk: {path}")
        self.header = json.loads(self.data[20:20 + length])
        self.offset = 28 + length
        self.nodes = {}
        scene = self.header["scenes"][self.header.get("scene", 0)]
        for index in scene["nodes"]:
            self.collect(index, np.eye(4))

    def collect(self, index, parent):
        node = self.header["nodes"][index]
        matrix = np.eye(4)
        if "matrix" in node:
            matrix = np.asarray(node["matrix"]).reshape((4, 4), order="F")
        else:
            if "rotation" in node and node["rotation"] != [0, 0, 0, 1]:
                from scipy.spatial.transform import Rotation
                matrix[:3, :3] = Rotation.from_quat(node["rotation"]).as_matrix()
            matrix[:3, :3] *= node.get("scale", [1, 1, 1])
            matrix[:3, 3] = node.get("translation", [0, 0, 0])
        matrix = parent @ matrix
        if "mesh" in node:
            self.nodes[node["name"]] = (node["mesh"], matrix)
        for child in node.get("children", []):
            self.collect(child, matrix)

    def accessor(self, index, width):
        desc = self.header["accessors"][index]
        view = self.header["bufferViews"][desc["bufferView"]]
        dtype = np.dtype(COMPONENTS[desc["componentType"]])
        offset = self.offset + view.get("byteOffset", 0) + desc.get("byteOffset", 0)
        return np.ndarray((desc["count"], width), dtype, self.data, offset,
                          (view.get("byteStride", width * dtype.itemsize), dtype.itemsize))

    def geometry(self, name):
        mesh, matrix = self.nodes[name]
        for primitive in self.header["meshes"][mesh]["primitives"]:
            if primitive.get("mode", 4) != 4:
                raise ValueError(f"Expected triangle geometry: {name}")
            attrs = primitive["attributes"]
            positions = self.accessor(attrs["POSITION"], 3) @ matrix[:3, :3].T + matrix[:3, 3]
            if "indices" in primitive:
                indices = self.accessor(primitive["indices"], 1).ravel()
            else:
                indices = np.arange(len(positions))
            yield positions, indices

    def points(self, names):
        return np.concatenate([points for name in names for points, _ in self.geometry(name)])


def center(points):
    return (points.min(axis=0) + points.max(axis=0)) / 2


def section(triangles, axis, level):
    start = triangles
    end = triangles[:, [1, 2, 0]]
    crosses = (start[:, :, axis] < level) != (end[:, :, axis] < level)
    intersected = crosses.sum(axis=1) == 2
    a, b = start[intersected][crosses[intersected]], end[intersected][crosses[intersected]]
    t = (level - a[:, axis]) / (b[:, axis] - a[:, axis])
    points = a + t[:, None] * (b - a)
    axes = [coordinate for coordinate in range(3) if coordinate != axis]
    return points[:, axes].reshape(-1, 2, 2)


def section_containment(outer, inner, axis):
    levels = np.linspace(inner[:, :, axis].min(), inner[:, :, axis].max(), 23)[1:-1]
    fractions = []
    for level in levels:
        outline = section(outer, axis, level)
        query = section(inner, axis, level).reshape(-1, 2)
        if not len(outline) or not len(query):
            raise ValueError("A reviewed containment section is absent")
        a, b = outline[None, :, 0], outline[None, :, 1]
        x, y = query[:, None, 0], query[:, None, 1]
        crosses = (a[:, :, 1] > y) != (b[:, :, 1] > y)
        delta = b[:, :, 1] - a[:, :, 1]
        crossing_x = a[:, :, 0] + np.divide((y - a[:, :, 1]) * (b[:, :, 0] - a[:, :, 0]), delta,
                                             out=np.zeros_like(crosses, dtype=float), where=delta != 0)
        fractions.append(float((((crossing_x > x) & crosses).sum(axis=1) % 2).mean()))
    return {"sections": len(fractions), "minimumInnerBoundaryFraction": min(fractions)}


def winding_signal(triangles):
    translated = triangles - triangles.mean(axis=(0, 1))
    return float(np.einsum("ij,ij->i", translated[:, 0], np.cross(translated[:, 1], translated[:, 2])).sum())


def verified_lining(points, indices, axis_thresholds):
    faces = indices.reshape(-1, 3)
    welded, inverse = np.unique(points.round(7), axis=0, return_inverse=True)
    indexed = inverse[faces]
    edges = indexed[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    graph = coo_matrix((np.ones(len(edges)), (edges[:, 0], edges[:, 1])), shape=(len(welded), len(welded)))
    count, labels = connected_components(graph, directed=False)
    if count != 2:
        raise ValueError("A reviewed HRA lining must have a distinct inner and outer surface")
    face_labels = labels[indexed[:, 0]]
    components = [np.flatnonzero(face_labels == component) for component in range(count)]
    components.sort(key=lambda ids: winding_signal(points[faces[ids]]))
    inner_ids, outer_ids = components
    inner, outer = points[faces[inner_ids]], points[faces[outer_ids]]
    if winding_signal(inner) >= 0 or winding_signal(outer) <= 0:
        raise ValueError("The reviewed HRA shell and lumen do not have opposite windings")
    checks = {axis: section_containment(outer, inner, "xyz".index(axis)) for axis in axis_thresholds}
    if any(check["minimumInnerBoundaryFraction"] < axis_thresholds[axis] for axis, check in checks.items()):
        raise ValueError("The HRA candidate lining failed the section containment threshold")
    used, compact = np.unique(faces[inner_ids], return_inverse=True)
    return points[used], compact.ravel(), {
        "innerFaces": len(inner_ids), "outerFaces": len(outer_ids), "testedAxes": checks,
        "totalSourceTriangles": len(faces),
        "sourceFaceIndicesSha256": sha256(inner_ids.astype("<u4").tobytes()).hexdigest(),
    }


def source_file(cache, version, name):
    url = f"https://raw.githubusercontent.com/{REPOSITORY}/{REVISION}/VH_Male/{version}/{name}"
    path = cache / name
    if not path.exists():
        urlretrieve(url, path)
    return url, MeshFile(path)


def native_anatomy(overview_id, name, en, kind, node_names, *, model_id, side="不分侧", aliases=()):
    return {
        "overviewId": overview_id, "id": model_id, "nameZh": name, "nameEn": en,
        "side": side, "nodes": node_names, "color": COLORS[kind], "aliases": list(aliases),
    }


def luminal_surface(overview, name, en, node, axes, *, model_id, side="不分侧"):
    row = native_anatomy(overview, name, en, "opening", [node], model_id=model_id, side=side)
    row["lumenAxes"] = axes
    return row


def write_batch(output, cache, manifest, filename, reference, rows, transforms, version="v1.2"):
    url, source = source_file(cache, version, filename)
    source_hash = sha256(source.data).hexdigest()
    frame = manifest["frame"]
    batch_id = f"A-hra-interior-{reference}-v01"
    asset_path = f"{batch_id}.glb"
    source_key = f"hra-vhmale-interior-{reference}"
    binary = bytearray()
    document = {
        "asset": {"version": "2.0", "generator": "HRA organ interior extractor", "copyright": ATTRIBUTION},
        "scene": 0, "scenes": [{"nodes": list(range(len(rows)))}],
        "nodes": [], "meshes": [], "accessors": [], "bufferViews": [],
        "materials": [{"name": "Open luminal surface", "doubleSided": True}],
    }
    groups = {row["overviewId"]: row for row in manifest["overviewGroups"]}
    overview_models = {row["id"]: row for row in manifest["models"]}
    models = []
    for row in rows:
        model_id, overview = row["id"], row["overviewId"]
        if not row["nodes"]:
            raise ValueError(f"No matched structure for {model_id}")
        matrix, method = transforms[overview]
        face_sets = []
        source_parts = []
        point_sets = []
        offset = 0
        verification = None
        for source_node in row["nodes"]:
            triangle_count = 0
            for vertices, indices in source.geometry(source_node):
                if row.get("lumenAxes"):
                    if verification is not None:
                        raise ValueError(f"Multiple primitives in lining candidate {source_node}")
                    vertices, indices, verification = verified_lining(vertices, indices, row["lumenAxes"])
                positions = (vertices @ matrix[:3, :3].T + matrix[:3, 3]).astype("<f4")
                point_sets.append(positions)
                face_sets.append(indices.reshape(-1, 3).astype(np.uint32) + offset)
                offset += len(positions)
                triangle_count += len(indices) // 3
            source_parts.append({
                "archive": "HRA", "sourceFile": filename, "sourceNode": source_node,
                "sourceSha256": source_hash, "triangleCount": triangle_count,
            })
        points = np.concatenate(point_sets)
        if not np.isfinite(points).all() or min(np.ptp(points, axis=0)) <= 0:
            raise ValueError(f"Degenerate anatomical mesh: {model_id}")
        faces = np.concatenate(face_sets)
        normals = np.zeros_like(points)
        a, b, c = points[faces].transpose(1, 0, 2)
        face_normals = np.cross(b - a, c - a)
        for column in faces.T:
            np.add.at(normals, column, face_normals)
        lengths = np.linalg.norm(normals, axis=1)
        normals /= np.where(lengths > 0, lengths, 1)[:, None]
        position_accessor = add_accessor(document, binary, array("f", points.ravel()), 5126, "VEC3", 34962, bounds=True)
        normal_accessor = add_accessor(document, binary, array("f", normals.ravel()), 5126, "VEC3", 34962)
        index_accessor = add_accessor(document, binary, array("I", faces.ravel()), 5125, "SCALAR", 34963)
        primitive = {"attributes": {"POSITION": position_accessor, "NORMAL": normal_accessor}, "indices": index_accessor}
        if verification:
            primitive["material"] = 0
        document["nodes"].append({"name": model_id, "mesh": len(document["meshes"])})
        document["meshes"].append({"name": model_id, "primitives": [primitive]})
        anchor = overview_models.get(overview)
        models.append({
            "id": model_id, "nameZh": row["nameZh"], "nameEn": row["nameEn"],
            "side": row["side"], "region": groups[overview]["region"],
            "subgroup": anchor["subgroup"] if anchor else groups[overview]["label"],
            "aliases": [model_id, row["nameZh"], *row["aliases"]],
            "asset": asset_path, "nodeId": model_id, "color": row["color"], "sourceKey": source_key,
            "representation": "atlas-location-reference", "registration": method,
            "detailStatus": "HRA 原始解剖几何 · 对位参考" if method == METHOD else "HRA 原始解剖几何 · 肺内配准参考",
            "description": (
                "保留 HRA 对 Visible Human 男性标本建立的原始网格和分区。仅将源器官平移对齐参考器官中心。"
                "组内相对位置来自同一标本，适合独立查看。不同标本之间的位置与比例存在差异。"
                if method == METHOD else
                "来自与当前支气管树相同的 HRA 源文件，沿用该侧肺的配准变换。"
                "支气管分段根据源几何在同侧肺段中的实际走行判定。"
            ),
            "vertexCount": len(points), "triangleCount": sum(part["triangleCount"] for part in source_parts),
            "bounds": {"min": points.min(axis=0).tolist(), "max": points.max(axis=0).tolist()},
            "sourceParts": source_parts,
        })
        if verification:
            models[-1]["description"] = (
                "从 HRA 男性标本的管壁网格中提取独立、朝向管腔的源曲面，经截面包络检测。"
                "保留原始三角面和相对形态。该标本与全身图谱不同，模型用于独立器官内部参考。"
            )
            models[-1]["detailStatus"] = "HRA 源内腔面 · 对位参考"
            models[-1]["componentVerification"] = verification
    data = pack_glb(document, binary)
    (output / asset_path).write_bytes(data)
    methods = {method for _, method in transforms.values()}
    assert len(methods) == 1
    source = {
        "name": f"Human Reference Atlas · {filename}", "license": LICENSE,
        "licenseUrl": "https://creativecommons.org/licenses/by/4.0/",
        "attribution": ATTRIBUTION, "sourceUrl": url, "sourceFile": filename,
        "sourceSha256": source_hash, "registrationEvidence": EVIDENCE,
        "registrationMethod": methods.pop(),
    }
    asset = {
        "path": asset_path, "sha256": sha256(data).hexdigest(), "byteLength": len(data),
        "modelCount": len(models), "frame": frame, "batchId": batch_id,
        "registrationStatus": "registered", "referenceRevision": str(manifest.get("contractVersion", frame)),
        "sourceUrl": url, "sourceVersion": version, "sourceFrame": "HRA Visible Human Male GLB, metres",
        "license": LICENSE, "attribution": ATTRIBUTION, "transformPath": EVIDENCE,
        "alignmentEvidence": "See the per-organ transform, target, method, and measured surface residual in the referenced record.",
    }
    return asset, models, source_key, source


def build(cache, output):
    manifest = json.loads((ORGAN_DIR / "manifest.json").read_text(encoding="utf-8"))
    review = json.loads((ORGAN_DIR.parent / "delivery-review/manifest.json").read_text(encoding="utf-8"))
    targets = {row["id"]: row for row in [*manifest["models"], *review["models"]]}
    patch = {"assets": [], "models": [], "sources": {}, "groups": {}, "evidence": {}}

    def register(overview, filename, names, target=None, version="v1.2"):
        target = target or overview
        _, source = source_file(cache, version, filename)
        source_points = source.points(names)
        row = targets[target]
        source_folder = ORGAN_DIR.parent / "delivery-review" if target.startswith("B-") else ORGAN_DIR
        target_points = MeshFile(source_folder / row["asset"]).points([row["nodeId"]])
        matrix = np.eye(4)
        matrix[:3, 3] = center(target_points) - center(source_points)
        aligned = source_points + matrix[:3, 3]
        distances = np.concatenate([cKDTree(target_points).query(aligned)[0],
                                    cKDTree(aligned).query(target_points)[0]])
        patch["evidence"][overview] = {
            "sourceFile": filename, "sourceVersion": version, "sourceAnchorNodes": names,
            "targetId": target, "sourceToFrame": matrix.tolist(),
            "nearestVertexMedianMm": float(np.median(distances) * 1000),
            "nearestVertexP95Mm": float(np.quantile(distances, .95) * 1000),
            "claim": "Organ-centered reference only. Nearest-vertex distances describe the mismatched surfaces and are not registration accuracy.",
        }
        return matrix, METHOD

    def add(filename, batch, specifications, transforms, version="v1.2"):
        asset, models, key, source = write_batch(output, cache, manifest, filename, batch, specifications, transforms, version)
        patch["assets"].append(asset)
        patch["models"].extend(models)
        patch["sources"][key] = source
        for row in specifications:
            patch["groups"].setdefault(row["overviewId"], []).append(row["id"])

    for side, tag, zh, cortex_id, medulla_id, minor_id, major_id, pelvis_id in (
        ("LEFT", "L", "左", "UR-001", "UR-002", "UR-005", "UR-006", "UR-007"),
        ("RIGHT", "R", "右", "UR-003", "UR-004", "UR-008", "UR-009", "UR-010"),
    ):
        overview = f"ORG-{side}-KIDNEY"
        filename = f"VH_M_Kidney_{tag}.glb"
        ureter_file = f"VH_M_Ureter_{tag}.glb"
        other_source = source_file(cache, "v1.2", ureter_file)[1]
        kidney = source_file(cache, "v1.2", filename)[1]
        transform = {overview: register(overview, filename, [f"VH_M_kidney_capsule_{tag}"])}
        pyramids = sorted(node for node in kidney.nodes if "renal_pyramid" in node)
        papillae = sorted(node for node in kidney.nodes if "renal_papilla" in node)
        minor = sorted(node for node in other_source.nodes if "minor_calyx" in node)
        major = sorted(node for node in other_source.nodes if "major_calyx" in node)

        def item(name, en, kind, nodes, model_id, aliases=()):
            return native_anatomy(overview, name, en, kind, nodes, model_id=model_id, side=zh, aliases=aliases)

        def individuals(nodes, name, en, kind, prefix):
            return [item(f"{name} {letter.upper()}", f"{en} {letter.upper()}", kind, [node],
                         f"UR-{tag}-{prefix}-{letter.upper()}")
                    for node in nodes for letter in [node.rsplit("_", 1)[-1]]]

        add(filename, f"kidney-{tag.lower()}", [
            item("肾皮质", f"{side.title()} renal cortex", "cortex", [f"VH_M_outer_cortex_of_kidney_{tag}", f"VH_M_renal_column_{tag}"], cortex_id),
            item("肾髓质（肾锥体总览）", f"{side.title()} renal medulla and pyramids", "medulla", pyramids, medulla_id, ["肾锥体"]),
            item("肾柱", "Renal columns", "column", [f"VH_M_renal_column_{tag}"], f"UR-{tag}-COLUMNS"),
            *individuals(pyramids, "肾锥体", "Renal pyramid", "medulla", "PYRAMID"),
            *individuals(papillae, "肾乳头", "Renal papilla", "papilla", "PAPILLA"),
        ], transform)
        add(ureter_file, f"collecting-system-{tag.lower()}", [
            item("肾盂", "Renal pelvis", "pelvis", [f"VH_M_renal_pelvis_{tag}"], pelvis_id, ["肾盂腔"]),
            item("肾大盏（总览）", "Major renal calyces", "calyx", major, major_id, ["肾大盏腔"]),
            item("肾小盏（总览）", "Minor renal calyces", "calyx", minor, minor_id, ["肾小盏腔"]),
            *individuals(major, "肾大盏", "Major renal calyx", "calyx", "MAJOR-CALYX"),
            *individuals(minor, "肾小盏", "Minor renal calyx", "calyx", "MINOR-CALYX"),
        ], transform)
        ureter = f"ORG-{side}-URETER"
        patch["evidence"][ureter] = {
            "sharedTransformWith": overview,
            "claim": "Ureter lining shares the kidney and renal pelvis source frame. The distal junction with the separately centered bladder is not registered.",
        }
        add(ureter_file, f"ureter-lining-{tag.lower()}", [
            luminal_surface(ureter, "输尿管内腔面", "Ureter luminal surface", f"VH_M_ureter_{tag}",
                            {"y": 1.0}, model_id=f"UR-URETER-LUMEN-{tag}", side=zh),
        ], {ureter: transform[overview]})

    duodenum = "ORG-DUODENUM"
    pancreas = "ORG-PANCREAS"
    pancreatic_details = "VH_M_Ducts_of_Pancreas.glb"
    duodenal_source = "VH_M_Small_Intestine.glb"
    duodenal_transform = register(duodenum, duodenal_source, [
        f"VH_M_duodenum_{segment}" for segment in ("ascending", "descending", "horizonal", "superior")
    ])
    patch["evidence"][pancreas] = {
        "sharedTransformWith": duodenum, "sourceFile": pancreatic_details, "sourceVersion": "v1.1",
        "claim": "One translation preserves native pancreas-to-duodenum duct relations. No fit to the separate BodyParts3D pancreas shape is claimed.",
    }
    add(pancreatic_details, "pancreatic-ducts", [
        native_anatomy(pancreas, "主胰管", "Main pancreatic duct", "duct",
                       ["VH_M_ventral_pancreatic_duct"], model_id="DI-095", aliases=["Wirsung 管"]),
        native_anatomy(pancreas, "副胰管", "Accessory pancreatic duct", "accessory",
                       ["VH_M_dorsal_pancreatic_duct"], model_id="DI-PANCREATIC-ACCESSORY-DUCT", aliases=["Santorini 管"]),
        native_anatomy(duodenum, "肝胰壶腹", "Hepatopancreatic ampulla", "duct",
                       ["VH_M_hepatopancreatic_ampulla"], model_id="DI-HEPATOPANCREATIC-AMPULLA", aliases=["Vater 壶腹"]),
    ], {duodenum: duodenal_transform, pancreas: duodenal_transform}, "v1.1")
    add(duodenal_source, "duodenal-openings", [
        native_anatomy(duodenum, "肝胰壶腹括约肌", "Sphincter of the hepatopancreatic ampulla", "valve",
                       ["VH_M_sphincter_of_hepatopancreatic_ampulla"], model_id="DI-AMPULLA-SPHINCTER", aliases=["Oddi 括约肌"]),
        native_anatomy(duodenum, "十二指肠小乳头", "Minor duodenal papilla", "opening",
                       ["VH_M_papilla_of_santorini"], model_id="DI-DUODENUM-MINOR-PAPILLA"),
    ], {duodenum: duodenal_transform})

    bladder, urethra = "ORG-URINARY-BLADDER", "ORG-URETHRA"
    bladder_file = "VH_M_Urinary_Bladder.glb"
    bladder_transform = register(bladder, bladder_file, [
        "VH_M_fundus_of_urinary_bladder_dome", "VH_M_fundus_of_urinary_bladder_base1",
    ])
    add(bladder_file, "bladder-trigone", [
        native_anatomy(bladder, "膀胱三角", "Trigone of urinary bladder", "trigone",
                       ["VH_M_trigone_of_urinary_bladder"], model_id="UR-017", aliases=["膀胱三角区"]),
        native_anatomy(bladder, "膀胱颈平滑肌", "Smooth muscle of bladder neck", "trigone",
                       ["VH_M_urinary_bladder_neck_smooth_muscle"], model_id="UR-BLADDER-NECK"),
        *[native_anatomy(bladder, "输尿管口", "Ureteral orifice", "opening", [f"VH_M_ureteral_orifice_{tag}"],
                         model_id=f"UR-URETERAL-ORIFICE-{tag}", side=side) for tag, side in (("L", "左"), ("R", "右"))],
    ], {bladder: bladder_transform})
    add(bladder_file, "bladder-dome-lining", [
        luminal_surface(bladder, "膀胱顶部内腔面", "Luminal surface of bladder dome",
                        "VH_M_fundus_of_urinary_bladder_dome", {"x": .99}, model_id="UR-BLADDER-DOME-LUMEN"),
    ], {bladder: bladder_transform})
    patch["evidence"][urethra] = {
        "sharedTransformWith": bladder, "sourceFile": "VH_M_Urethra.glb", "sourceVersion": "v1.2",
        "claim": "Prostatic and remaining male urethra are source-specific geometry. The original atlas does not segment the other male portions or a female urethra.",
    }
    add("VH_M_Urethra.glb", "male-urethra", [
        native_anatomy(urethra, "尿道前列腺部", "Prostatic urethra", "urethra",
                       ["VH_M_prostatic_urethra"], model_id="UR-019"),
        native_anatomy(urethra, "男性前列腺以下尿道（整体）", "Male urethra distal to the prostatic urethra", "urethra",
                       ["VH_M_other_urethra"], model_id="UR-MALE-DISTAL-URETHRA", aliases=["尿道膜部", "尿道海绵体部"]),
        luminal_surface(urethra, "男性前列腺以下尿道内腔面", "Luminal surface of male distal urethra",
                        "VH_M_other_urethra", {"y": 1.0, "z": 1.0}, model_id="UR-MALE-DISTAL-LUMEN"),
    ], {urethra: bladder_transform})

    small_intestine = "ORG-SMALL-INTESTINE"
    small_transform = register(small_intestine, duodenal_source, ["VH_M_jejunum", "VH_M_ileum"])
    add(duodenal_source, "jejunum-lining", [
        luminal_surface(small_intestine, "空肠内腔面", "Jejunum luminal surface", "VH_M_jejunum",
                        {"y": .98, "z": .99}, model_id="ORG-JEJUNUM-LUMEN"),
    ], {small_intestine: small_transform})
    large_intestine, large_source = "ORG-LARGE-INTESTINE", "SBU_M_Intestine_Large.glb"
    large_transform = register(large_intestine, large_source, [
        f"VH_M_{part}" for part in ("caecum", "ascending_colon", "transverse_colon", "descending_colon", "sigmoid_colon", "rectum")
    ])
    add(large_source, "colon-lining", [
        luminal_surface(large_intestine, "降结肠内腔面", "Descending colon luminal surface",
                        "VH_M_descending_colon", {"y": 1.0, "z": 1.0}, model_id="ORG-DESCENDING-COLON-LUMEN"),
        luminal_surface(large_intestine, "乙状结肠内腔面", "Sigmoid colon luminal surface",
                        "VH_M_sigmoid_colon", {"x": 1.0}, model_id="ORG-SIGMOID-COLON-LUMEN"),
        native_anatomy(large_intestine, "回盲瓣", "Ileocecal valve", "valve",
                       ["VH_M_ileocecal_valve"], model_id="DI-ILEOCECAL-VALVE"),
    ], {large_intestine: large_transform})

    lung_overview = "ORG-LUNG-R"
    lung_registration = json.loads((PROJECT / "reference/anatomy/organ-hra-lung-airways-registration.json").read_text(encoding="utf-8"))
    lung_transform = np.asarray(lung_registration["sourceToFrameTransforms"]["right"])
    lung_source = source_file(cache, "v1.2", lung_registration["sourceFile"])[1]
    if sha256(lung_source.data).hexdigest() != lung_registration["sourceSha256"]:
        raise ValueError("The HRA lung file does not match the existing registration")
    apical_node = "VH_M_right_apical_bronchus"
    anterior_basal_node = "VH_M_right_anterior_basal_bronchus"
    apical = lung_source.points([apical_node])
    basal = lung_source.points([anterior_basal_node])
    if apical[:, 1].min() <= basal[:, 1].max():
        raise ValueError("Source geometry does not separate the apical and basal branches")
    patch["evidence"][lung_overview] = {
        "sourceFile": lung_registration["sourceFile"],
        "sourceToFrame": lung_transform.tolist(),
        "registrationEvidence": "reference/anatomy/organ-hra-lung-airways-registration.json",
        "apicalSourceNode": apical_node,
        "apicalSuperiorInferiorExtentMm": (1000 * np.array([apical[:, 1].min(), apical[:, 1].max()])).tolist(),
        "anteriorBasalSourceNode": anterior_basal_node,
        "anteriorBasalSuperiorInferiorExtentMm": (1000 * np.array([basal[:, 1].min(), basal[:, 1].max()])).tolist(),
        "claim": "The two right-side source graph names and their superior/inferior locations agree. Conflicting alternate metadata labels are not used.",
    }
    add(lung_registration["sourceFile"], "right-segmental-bronchi", [
        native_anatomy(lung_overview, "尖段支气管（B1）", "Right apical segmental bronchus", "bronchus",
                       [apical_node], model_id="LUNG-R-B01", side="右"),
        native_anatomy(lung_overview, "前底段支气管（B8）", "Right anterior basal segmental bronchus", "bronchus",
                       [anterior_basal_node], model_id="LUNG-R-B08", side="右"),
    ], {lung_overview: (lung_transform, "lung-side-affine-reference")})

    (output / "organ-patch.json").write_text(json.dumps(patch, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    build(args.cache, args.output)
