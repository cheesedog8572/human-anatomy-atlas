"""Stage unchanged BodyParts3D 4.0 source meshes for heart and lung interiors.

Usage: python build_bp3d_cardiopulmonary.py ARCHIVE ELEMENTS OUTPUT --project REPOSITORY
ARCHIVE is partof_BP3D_4.0_obj_99.zip and ELEMENTS is partof_element_parts.txt.
"""
import argparse
from array import array
from collections import defaultdict
import csv
from functools import cache
from hashlib import sha256
from itertools import combinations, islice
import json
from pathlib import Path, PurePosixPath
import sys
from zipfile import ZipFile

FRAME = "BP3D4-GLB-v1"
REGION = "胸腹与盆底"
ARCHIVE_URL = "https://dbarchive.biosciencedbc.jp/data/bodyparts3d/LATEST/partof_BP3D_4.0_obj_99.zip"
ELEMENTS_URL = "https://dbarchive.biosciencedbc.jp/data/bodyparts3d/LATEST/partof_element_parts.txt"
LICENSE_URL = "https://dbarchive.biosciencedbc.jp/en/bodyparts3d/lic.html"
ATTRIBUTION = "BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International"
ARCHIVE_HASH = "1fba9424c85fafa28ccebf939fd4a6b36cce216f51ae5936f790b0419cccee11"
ELEMENTS_HASH = "3f5f6df1028eb122b30de77c711597b6bb8e5541658e5985859fd228adbf88ea"
TRANSFORM = [0.001, 0, 0, 0, 0, 0, 0.001, 0, 0, -0.001, 0, 0, 0, 0, 0, 1]
TREE_DATA = [
    ("LUNG-R-PA", "右", 67994, "肺动脉肺内段", 54, "artery", "CV-095"),
    ("LUNG-L-PA", "左", 67995, "肺动脉肺内段", 37, "artery", "CV-094"),
    ("LUNG-R-PV-SUP", "右", 68002, "上肺静脉肺内段", 26, "vein", "CV-126"),
    ("LUNG-R-PV-INF", "右", 68003, "下肺静脉肺内段", 23, "vein", "CV-128"),
    ("LUNG-L-PV-SUP", "左", 68004, "上肺静脉肺内段", 24, "vein", "CV-125"),
    ("LUNG-L-PV-INF", "左", 68005, "下肺静脉肺内段", 12, "vein", "CV-127"),
]
# Segment labels match exact PART-OF concepts which are subsets of their parent's OBJ set.
# The HRA bronchus codes are not reused for vessels.
SEGMENTS = {
    "LUNG-R-PA": [
        (8617, "尖段动脉"), (8619, "后段动脉"), (8620, "前段动脉"), (68194, "中叶外侧段动脉"),
        (68193, "中叶内侧段动脉"), (8627, "背段动脉"), (8630, "前底段动脉"),
        (8631, "外侧底段动脉"), (8632, "后底段动脉"),
    ],
    "LUNG-L-PA": [
        (8634, "尖段动脉"), (8635, "后段动脉"), (13279, "前段动脉"), (8642, "背段动脉"),
        (8644, "内侧底段动脉"), (8645, "前底段动脉"), (8646, "外侧底段动脉"), (8647, "后底段动脉"),
    ],
    "LUNG-R-PV-SUP": [
        (8661, "尖段静脉"), (8662, "前段静脉"), (8663, "后段静脉"),
        (8664, "中叶外侧段静脉"), (8665, "中叶内侧段静脉"),
    ],
    "LUNG-R-PV-INF": [
        (8670, "背段静脉"), (9422, "内侧底段静脉"), (8673, "前底段静脉"),
        (9425, "外侧底段静脉"), (9428, "后底段静脉"),
    ],
    "LUNG-L-PV-SUP": [
        (9437, "尖段静脉"), (9438, "后段静脉"), (8667, "前段静脉"),
        (8668, "上舌段静脉"), (8669, "下舌段静脉"),
    ],
    "LUNG-L-PV-INF": [
        (8678, "前底段静脉"), (9450, "外侧底段静脉"), (9451, "后底段静脉"),
    ],
}
HEART_DATA = [
    ("CV-032", "左", 9465, "心房腔", "FJ2425", "chamber"),
    ("CV-033", "右", 11359, "心房腔", "FJ2424", "chamber"),
    ("CV-034", "左", 9466, "心室腔", "FJ2422", "chamber"),
    ("CV-035", "右", 9291, "心室腔", "FJ2423", "chamber"),
    ("ORG-HEART-RV-PAPILLARY-ANT", "右", 7260, "心室前乳头肌", "FJ2419", "papillary"),
    ("ORG-HEART-RV-PAPILLARY-POST", "右", 7261, "心室后乳头肌", "FJ2430", "papillary"),
    ("ORG-HEART-RV-PAPILLARY-SEPT", "右", 7262, "心室隔乳头肌", "FJ2437", "papillary"),
]


def hash_file(path):
    with path.open("rb") as file:
        return sha256_stream(file)


def sha256_stream(file):
    digest = sha256()
    for block in iter(lambda: file.read(1024 * 1024), b""):
        digest.update(block)
    return digest.hexdigest()


def read_elements(path):
    concepts = defaultdict(dict)
    with path.open(encoding="utf-8-sig", newline="") as file:
        reader = csv.DictReader(file, delimiter="\t")
        for row in reader:
            identifier = row["concept id"].strip()
            filename = row["element file id"].strip()
            name = row["name"].strip()
            if identifier and filename:
                concepts[identifier][filename] = name
    return concepts


def translate_source_name(label, side):
    if label.lower().startswith(("left ", "right ")) or side == "不分侧":
        return label
    return ("Right " if side == "右" else "Left ") + label


def specifications(concepts, linked_arteries):
    heart = []
    for node, side, fma, name, filename, kind in HEART_DATA:
        fma_id = f"FMA{fma}"
        source = concepts[fma_id]
        if set(source) != {filename}:
            raise ValueError(f"Unexpected PART-OF mapping for {fma_id}: {source}")
        heart.append({
            "id": node, "overviewId": "ORG-HEART", "side": side, "nameZh": name, "fma": fma_id, "kind": kind,
            "description": (
                "BodyParts3D 4.0 独立标注的心腔空间表面，保留原有顶点、三角面和人体底稿位置。"
                "可观察腔体范围及与心壁、瓣叶的相对位置。"
                if kind == "chamber"
                else "BodyParts3D 4.0 对同一人体底稿中这一支右心室乳头肌的独立原始网格。"
            ),
        })
    lung = []
    tree_checks = {}
    for node, side, id_number, name, expected_count, group, linked_id in TREE_DATA:
        fma = f"FMA{id_number}"
        branch_parts = set(concepts[fma])
        if len(branch_parts) != expected_count:
            raise ValueError(f"{fma}: expected {expected_count} source parts, found {len(branch_parts)}")
        overview = "ORG-LUNG-R" if side == "右" else "ORG-LUNG-L"
        common = {"overviewId": overview, "side": side, "kind": group}
        lung.append({
            **common, "id": node, "nameZh": name, "fma": fma, "meshLevel": "intrapulmonary-tree",
            "description": (
                "由 BodyParts3D 4.0 共用人体底稿中归于本侧肺内部分的原始血管表面组成。"
                f"包括 {expected_count} 个图谱源部件，保留原位置、横截面和分支端点。"
                "源图谱在小分支处截断。肺外血管可在血管图层查看。"
            ),
        })
        seen = {}
        for segment, segment_name in SEGMENTS[node]:
            sfma = f"FMA{segment}"
            parts = set(concepts[sfma])
            if not parts or not parts <= branch_parts:
                raise ValueError(f"{sfma} is outside its assigned parent {fma}")
            segment_id = f"LUNG-{'R' if side == '右' else 'L'}-{'PA' if group == 'artery' else 'PV'}-{segment}"
            seen[segment_id] = parts
            lung.append({
                **common, "id": segment_id, "nameZh": segment_name, "fma": sfma, "parentId": node,
                "meshLevel": "named-segmental-vessel",
                "description": (
                    "BodyParts3D 4.0 给出此段的名称和部件关系。保留原模板表面和分支。"
                    "总树可用于查看在同侧肺内的相对位置。"
                ),
            })
        overlaps = {
            f"{a}+{b}": sorted(pa & pb)
            for (a, pa), (b, pb) in combinations(seen.items(), 2)
            if pa & pb
        }
        named_parts = set().union(*seen.values())
        linked = linked_arteries[linked_id]
        source_overlap = sorted(branch_parts & {Path(part["sourceFile"]).stem for part in linked["sourceParts"]})
        tree_checks[node] = {
            "fmaId": fma, "sourcePartCount": expected_count, "segmentSelectionCount": len(seen),
            "sourceElementsCoveredByNamedSegments": len(named_parts),
            "unnamedSourceElementsRetainedInTree": sorted(branch_parts - named_parts),
            "segmentSourcePartOverlaps": overlaps,
            "vascularLayerTaskId": linked_id, "vascularLayerTaskLabel": linked["nameEn"],
            "sourceOverlapWithVascularLayer": source_overlap,
        }
    return heart, lung, tree_checks


def build_batch(name, rows, concepts, load_obj, add_accessor, pack_glb, output):
    binary = bytearray()
    document = {
        "asset": {
            "version": "2.0", "generator": "BodyParts3D cardiopulmonary region extractor",
            "copyright": ATTRIBUTION, "extras": {"sourceUrl": ARCHIVE_URL, "licenseUrl": LICENSE_URL},
        },
        "scene": 0, "scenes": [{"nodes": []}], "nodes": [], "meshes": [],
        "accessors": [], "bufferViews": [],
    }
    models = []
    batch = f"A-bp3d-{name}-v01"
    path = f"{batch}.glb"
    for row in rows:
        positions = array("f")
        normals = array("f")
        faces = array("I")
        source_parts = []
        fma = row["fma"]
        sources = concepts[fma]
        label, = set(sources.values())
        node = row["id"]
        for filename in sorted(sources):
            points, directions, triangles, proven = load_obj(filename)
            vertex_offset = len(positions) // 3
            positions.extend(points)
            normals.extend(directions)
            faces.extend(index + vertex_offset for index in triangles)
            source_parts.append(proven)
        position_accessor = add_accessor(document, binary, positions, 5126, "VEC3", 34962, bounds=True)
        normal_accessor = add_accessor(document, binary, normals, 5126, "VEC3", 34962)
        index_accessor = add_accessor(document, binary, faces, 5125, "SCALAR", 34963)
        document["scenes"][0]["nodes"].append(len(document["nodes"]))
        document["nodes"].append({"name": node, "mesh": len(document["meshes"])})
        document["meshes"].append({
            "name": node,
            "primitives": [{
                "attributes": {"POSITION": position_accessor, "NORMAL": normal_accessor}, "indices": index_accessor,
            }],
        })
        bounds = {key: document["accessors"][position_accessor][key] for key in ("min", "max")}
        if row["kind"] in {"artery", "vein"}:
            centre = (bounds["min"][0] + bounds["max"][0]) / 2
            if (centre > 0) != (row["side"] == "左"):
                raise ValueError(f"{node} is centred on the wrong side of the template: {centre}")
        source_name = translate_source_name(label, row["side"])
        kind = {"chamber": "cardiac-cavity-surface", "papillary": "papillary-muscle", "artery": "arterial-surface", "vein": "venous-surface"}[row["kind"]]
        model = {
            "id": node, "nodeId": node, "asset": path,
            "nameZh": row["nameZh"], "nameEn": source_name, "side": row["side"], "region": REGION,
            "subgroup": {"ORG-HEART": "心脏", "ORG-LUNG-R": "右肺", "ORG-LUNG-L": "左肺"}[row["overviewId"]],
            "registration": "same-template", "anatomySourceId": fma, "geometryRole": kind,
            "description": row["description"], "sourceParts": source_parts,
            "aliases": [node, fma, row["side"] + row["nameZh"], source_name],
            "vertexCount": len(positions) // 3, "triangleCount": len(faces) // 3, "bounds": bounds,
        }
        if row["kind"] == "chamber":
            model["representation"] = "atlas-location-reference"
        if "meshLevel" in row:
            model["meshLevel"] = row["meshLevel"]
            model["color"] = 0x6268A2 if row["kind"] == "artery" else 0xBB5551
        if "parentId" in row:
            model["parentId"] = row["parentId"]
        models.append(model)
    data = pack_glb(document, binary)
    (output / path).write_bytes(data)
    asset = {
        "path": path, "sha256": sha256(data).hexdigest(), "byteLength": len(data),
        "frame": FRAME, "modelCount": len(models), "batchId": batch, "registrationStatus": "registered",
        "sourceUrl": ARCHIVE_URL, "sourceVersion": "BodyParts3D 4.0 PART-OF, 99% polygon reduction",
        "sourceFrame": "BodyParts3D 4.0 native millimetres (published axes)", "sourceToFrame": TRANSFORM,
        "referenceRevision": "Existing BodyParts3D shared atlas frame BP3D4-GLB-v1",
        "alignmentEvidence": "Verified the source selectors, PART-OF membership, archive OBJ bytes and native frame. Original indexed triangles retained.",
        "attribution": ATTRIBUTION, "license": "CC BY 4.0",
    }
    return asset, models


def write_patch(output, name, asset, models, rows, scope_note, evidence):
    updates = defaultdict(lambda: {"members": [], "internal": [], "replaceReferences": []})
    group_ids = {"ORG-HEART": "heart", "ORG-LUNG-L": "left-lung", "ORG-LUNG-R": "right-lung"}
    catalog = []
    for row, model in zip(rows, models, strict=True):
        catalog.append({
            key: model[key] for key in ("id", "nameZh", "nameEn", "side", "region", "subgroup", "aliases")
        })
        group = updates[group_ids[row["overviewId"]]]
        group["members"].append(row["id"])
        group["internal"].append(row["id"])
        if row["kind"] == "chamber":
            group["replaceReferences"].append(row["id"])
    patch = {
        "frame": FRAME, "asset": asset, "models": models, "catalogRows": catalog,
        "overviewGroupUpdates": updates, "scopeNote": scope_note, "evidence": evidence,
    }
    (output / f"bp3d-{name}-patch.json").write_text(
        json.dumps(patch, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("element_parts", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--project", type=Path, default=Path.cwd(), help="Repository containing scripts/build_skeleton.py")
    args = parser.parse_args()
    sys.path.insert(0, str(args.project / "scripts"))
    from build_skeleton import add_accessor, pack_glb, read_mesh

    if hash_file(args.archive) != ARCHIVE_HASH or hash_file(args.element_parts) != ELEMENTS_HASH:
        raise ValueError("Source archive or PART-OF mapping differs from the pinned release")
    concepts = read_elements(args.element_parts)
    linked = {
        m["id"]: m for m in json.loads(
            (args.project / "public/anatomy/arteries/manifest.json").read_text(encoding="utf-8")
        )["models"]
    }
    heart, lung, checks = specifications(concepts, linked)
    args.output.mkdir(parents=True, exist_ok=True)
    with ZipFile(args.archive) as archive:
        index = {
            PurePosixPath(member.filename).stem: member
            for member in archive.infolist() if member.filename.endswith(".obj")
        }

        @cache
        def load_obj(filename):
            member = index[filename]
            with archive.open(member) as obj:
                lines = (line.decode("utf-8-sig").strip() for line in islice(obj, 15))
                headers = dict(line[2:].split(" : ", 1) for line in lines if line.startswith("# ") and " : " in line)
            positions, normals, faces, source = read_mesh(archive, (member, headers), "PART-OF")
            with archive.open(member) as obj:
                digest = sha256_stream(obj)
            return positions, normals, faces, {
                **source, "fmaId": source["sourceConceptId"], "sourceSha256": digest,
                "vertexCount": len(positions) // 3, "triangleCount": len(faces) // 3,
                "sourceUrl": ARCHIVE_URL,
            }

        for row in heart:
            filename, = concepts[row["fma"]]
            if load_obj(filename)[3]["fmaId"] != row["fma"]:
                raise ValueError(f"Heart reference has incorrect OBJ concept header: {filename}")
        heart_asset, heart_models = build_batch("heart-cavities-papillary", heart, concepts, load_obj, add_accessor, pack_glb, args.output)
        lung_asset, lung_models = build_batch("pulmonary-vascular", lung, concepts, load_obj, add_accessor, pack_glb, args.output)

    evidence = {
        "sourceArchive": ARCHIVE_URL, "sourceArchiveSha256": ARCHIVE_HASH,
        "sourceElements": ELEMENTS_URL, "sourceElementsSha256": ELEMENTS_HASH,
        "coordinateTransform": TRANSFORM,
    }
    write_patch(
        args.output, "heart-cavities-papillary", heart_asset, heart_models, heart,
        "Four independent native chamber cavity surfaces and three right ventricular papillary muscles. "
        "Atrial/ventricular walls and valves use other indexed source pieces. CV-041, septa, rings and chordae still require scope verification.",
        {**evidence, "chamberScopes": {
            "sourcePolicy": "Each cavity has its own exact FMA concept and OBJ header; not a substitute of the whole ventricle or atrium.",
            "excludedWholeHeartWallObjFiles": ["FJ2428.obj", "FJ2438.obj", "FJ2439.obj"],
        }},
    )
    write_patch(
        args.output, "pulmonary-vascular", lung_asset, lung_models, lung,
        "Two intrapulmonary arterial trees and four intrapulmonary venous drainage trees preserve every object "
        "in their source PART-OF concepts. Named segmental items are nested subsets of their trees. "
        "BodyParts3D lung vessels and HRA lung surface/airway models originate from different reference templates.",
        {**evidence, "lungTrees": checks},
    )
    print(f"Staged {len(heart_models)} heart and {len(lung_models)} lung selections at {args.output}")


if __name__ == "__main__":
    main()

