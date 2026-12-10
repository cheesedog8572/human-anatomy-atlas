"""Build the independent HRA ventricular septum and associated valve reference."""
import argparse
from array import array
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

FRAME = "HRA-VHMale-v1.2-Heart-native"
SOURCE_REVISION = "f1a3a63f110e27ff0736047d52d04dba5d3087f9"
SOURCE_SHA = "b1237e7e765178e9357fd2ea7ccf19d55d0bf9ca55e187886635febe28244c70"
SOURCE_URL = f"https://raw.githubusercontent.com/hubmapconsortium/ccf-3d-reference-object-library/{SOURCE_REVISION}/VH_Male/v1.2/VH_M_Heart.glb"
ARCHIVE_URL = "https://3d.nih.gov/entries/21000?version=1"
SOURCE_KEY = "hra-vhmale-heart-native"
ATTRIBUTION = "Human Reference Atlas, HuBMAP CCF 3D Reference Object Library, based on the Visible Human Male (NLM)."
ASSET = "A-hra-native-heart-septum-valves-v01.glb"
ITEMS = [
    ("SEPTUM", "CV-031", "室间隔", "interventricular_septum", "UBERON:0002094", 0xAF625B),
    ("VO-MITRAL", "CV-036", "二尖瓣", "mitral_valve", "UBERON:0002135", 0xDAB591),
    ("VO-TRICUSPID", "CV-037", "三尖瓣", "tricuspid_valve", "UBERON:0002134", 0xC8A7AA),
    ("VO-AORTIC", "CV-038", "主动脉瓣", "aortic_valve", "UBERON:0002137", 0xD3AE83),
    ("VO-PULMONARY", "CV-039", "肺动脉瓣", "pulmonary_valve", "UBERON:0002146", 0xBBAFA4),
]
ANCHORS = [
    ("CV-032", "left_cardiac_atrium"), ("CV-033", "right_cardiac_atrium"),
    ("CV-034", "heart_left_ventricle"), ("CV-035", "heart_right_ventricle"),
    *((row[1], row[3]) for row in ITEMS[1:]),
]


def test_alignment(project, source, extract):
    asset_root = project / "public/anatomy/organs"
    catalog = {row["id"]: row for row in json.loads((asset_root / "manifest.json").read_bytes())["models"]}
    source_centres = []
    target_centres = []
    files = {}
    for identifier, selector in ANCHORS:
        row = catalog[identifier]
        asset = row["asset"]
        if asset not in files:
            files[asset] = extract(asset_root / asset)
        target_centres.append(files[asset].points([row["nodeId"]]).mean(0))
        source_centres.append(source.points(["VH_M_" + selector]).mean(0))
    x, y = np.array(source_centres), np.array(target_centres)

    def fit(train):
        a, b = x[train], y[train]
        ca, cb = a - a.mean(0), b - b.mean(0)
        u, s, v = np.linalg.svd(ca.T @ cb)
        parity = np.diag([1, 1, np.linalg.det(u @ v)])
        scale = float((s * parity.diagonal()).sum() / np.square(ca).sum())
        matrix = u @ parity @ v * scale
        distances = np.linalg.norm(x @ matrix + b.mean(0) - a.mean(0) @ matrix - y, axis=1) * 1000
        return scale, distances

    scales = {}
    results = {}
    for label, indices in (("chambers", list(range(4))), ("valves", list(range(4, 8))), ("combined", list(range(8)))):
        scales[label], distances = fit(indices)
        results[label] = dict(zip([item[0] for item in ANCHORS], distances.tolist(), strict=True))
    held = {item[0]: float(fit([index for index in range(8) if index != i])[1][i]) for i, item in enumerate(ANCHORS)}
    return {
        "method": "Similarity fit using vertex centroids of matched chamber/valve landmarks. The HRA chamber surfaces and the BP3D chamber cavities represent related anatomy with different surface scopes.",
        "applied": False, "fittedScales": scales, "fitResidualsMm": results, "combinedLeaveOneOutResidualsMm": held,
        "decision": "Preserve HRA native geometry. Held-out cross-source landmark differences exceed several centimetres.",
    }


def build(source_path, output, project):
    sys.path.insert(0, str(project / "scripts"))
    from build_hra_organ_interiors import MeshFile
    from build_skeleton import add_accessor, pack_glb

    input_mesh = MeshFile(source_path)
    if sha256(input_mesh.data).hexdigest() != SOURCE_SHA:
        raise ValueError("Source GLB differs from the pinned official Heart-male v1.2 geometry")
    node_metadata = {n["name"]: n.get("extras", {}) for n in input_mesh.header["nodes"] if "mesh" in n}
    output.mkdir(parents=True, exist_ok=True)
    binary = bytearray()
    gltf = {
        "asset": {"version": "2.0", "copyright": ATTRIBUTION, "generator": "HRA native septum/valve exporter"},
        "scene": 0, "scenes": [{"nodes": []}], "nodes": [], "meshes": [],
        "accessors": [], "bufferViews": [], "materials": [],
    }
    models = []
    catalog = []
    geometry = {}
    for suffix, task, name, selector, source_id, color in ITEMS:
        identifier = f"HRA-HEART-{suffix}"
        source_node = "VH_M_" + selector
        metadata = node_metadata[source_node]
        if metadata["ontologyid"] != source_id:
            raise ValueError(f"Unexpected ontology ID for {source_node}")
        mesh, world = input_mesh.nodes[source_node]
        if np.linalg.det(world[:3, :3]) <= 0:
            raise ValueError(f"Improper source transform for {source_node}")
        pos = array("f")
        norms = array("f")
        indices = array("I")
        for primitive, (vertices, faces) in zip(input_mesh.header["meshes"][mesh]["primitives"],
                                                input_mesh.geometry(source_node), strict=True):
            normals = input_mesh.accessor(primitive["attributes"]["NORMAL"], 3) @ np.linalg.inv(world[:3, :3])
            lengths = np.linalg.norm(normals, axis=1)
            if not np.all(np.isfinite(vertices)) or not np.all(lengths > 0):
                raise ValueError(f"Invalid vertex data for {source_node}")
            offset = len(pos) // 3
            pos.extend(vertices.ravel())
            norms.extend((normals / lengths[:, None]).ravel())
            indices.extend(int(i) + offset for i in faces)
        pa = add_accessor(gltf, binary, pos, 5126, "VEC3", 34962, bounds=True)
        na = add_accessor(gltf, binary, norms, 5126, "VEC3", 34962)
        ia = add_accessor(gltf, binary, indices, 5125, "SCALAR", 34963)
        material = len(gltf["materials"])
        gltf["materials"].append({"name": metadata["label"], "doubleSided": suffix != "SEPTUM",
                                  "pbrMetallicRoughness": {"baseColorFactor": [
                                      (color >> 16) / 255, (color >> 8 & 255) / 255, (color & 255) / 255, 1],
                                      "metallicFactor": 0, "roughnessFactor": 0.9}})
        gltf["scenes"][0]["nodes"].append(len(gltf["nodes"]))
        gltf["nodes"].append({"name": identifier, "mesh": len(gltf["meshes"])})
        gltf["meshes"].append({"name": identifier, "primitives": [{
            "attributes": {"POSITION": pa, "NORMAL": na}, "indices": ia, "material": material,
        }]})
        row = {
            "id": identifier, "nameZh": name, "nameEn": metadata["label"], "region": "胸腹与盆底",
            "subgroup": "室间隔与心瓣", "side": "不分侧", "aliases": [identifier, name, source_id, "HRA 心内原位参考"],
        }
        if suffix == "SEPTUM":
            row["aliases"].append(task)
        catalog.append(row)
        models.append({
            **row, "taskIds": [task], "asset": ASSET, "nodeId": identifier, "sourceKey": SOURCE_KEY, "color": color,
            "representation": "atlas-location-reference", "registration": "native-reference-only", "detailStatus": "HRA 原位参考",
            "description": (
                "可独立查看 HRA 男性体模中的室间隔原始网格，以及同一来源四组瓣膜的相对位置。"
                "本视图保留原位坐标，供独立观察。"
                if suffix == "SEPTUM" else
                "HRA 男性体模的原始瓣膜网格，与室间隔来自同一个参考体模。此处用于观察它们的相对位置。"
            ),
            "vertexCount": len(pos) // 3, "triangleCount": len(indices) // 3,
            "bounds": {key: gltf["accessors"][pa][key] for key in ("min", "max")},
            "sourceParts": [{"archive": "HRA", "sourceFile": "VH_M_Heart.glb", "sourceNode": source_node,
                             "sourceOntologyId": source_id, "sourceUrl": SOURCE_URL, "sourceSha256": SOURCE_SHA,
                             "triangleCount": len(indices) // 3}],
        })
        geometry[identifier] = {"sourceNode": source_node, "sourceOntologyId": source_id,
                                "worldMatrix": world.tolist(), "vertices": len(pos) // 3, "triangles": len(indices) // 3}
    glb = pack_glb(gltf, binary)
    (output / ASSET).write_bytes(glb)
    provenance = {"license": "CC BY 4.0", "licenseUrl": "https://creativecommons.org/licenses/by/4.0/",
                  "attribution": ATTRIBUTION, "sourceUrl": SOURCE_URL}
    info = {
        "path": ASSET, "batchId": Path(ASSET).stem, "frame": FRAME, "modelCount": len(models), "byteLength": len(glb),
        "sha256": sha256(glb).hexdigest(), "registrationStatus": "native-reference-only", "referenceRevision": SOURCE_REVISION,
        "sourceVersion": "HRA Visible Human Male v1.2", "sourceFrame": "HRA native glTF world, metres",
        "alignmentEvidence": "Original GLB world transforms only. Compared to BP3D landmarks; no cross-template transform used.",
        **provenance,
    }
    ids = [m["id"] for m in models]
    patch = {
        "frame": FRAME, "overlayCompatible": False, "asset": info, "models": models, "catalogRows": catalog,
        "overviewGroupUpdates": {"heart": {"members": ids, "internal": ids, "replaceReferences": [],
            "insideSet": {"id": "hra-septum", "label": "室间隔与心瓣", "caption": "HRA 心内结构 · 同源原位参考",
                          "memberIds": ids, "defaultIds": ids, "composites": {}}}},
        "preferredExactReferenceAliasIds": {"CV-031": "HRA-HEART-SEPTUM"},
        "sources": {SOURCE_KEY: {"name": "Human Reference Atlas · Heart Male v1.2", **provenance,
                                "sourceArchiveUrl": ARCHIVE_URL, "sourceFile": "VH_M_Heart.glb", "sourceSha256": SOURCE_SHA}},
        "evidence": {
            "sourceArchiveSha256": SOURCE_SHA, "sourceRevision": SOURCE_REVISION, "sourceGeometry": geometry,
            "crossTemplateFit": test_alignment(project, input_mesh, MeshFile),
            "unresolved": {"CV-030": "No independently identified atrial septum in this source; existing schematic should retain its status."},
        },
    }
    (output / "hra-native-heart-septum-valves-patch.json").write_text(json.dumps(patch, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"Staged {len(models)} native HRA cardiac structures, {len(glb):,} bytes.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--project", type=Path, default=Path.cwd())
    args = parser.parse_args()
    build(args.source, args.output, args.project)

