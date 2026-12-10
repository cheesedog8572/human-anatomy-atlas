"""Build independent Visible Human Male liver territories from official HRA v1.2 GLB.

Run from the atlas project:
python build_hra_native_liver_segments.py VH_M_Liver.glb OUT --project .
"""
import argparse
from array import array
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree

FRAME = "HRA-VHMale-v1.2-Liver-native"
ASSET = "A-hra-native-liver-segments-v01.glb"
SOURCE_REVISION = "f1a3a63f110e27ff0736047d52d04dba5d3087f9"
SOURCE_HASH = "e94f18646d1b8f72cc45b92bdd67bbb4eb71d5bf954888bc8b8f8b52b3940b6a"
SOURCE_URL = f"https://raw.githubusercontent.com/hubmapconsortium/ccf-3d-reference-object-library/{SOURCE_REVISION}/VH_Male/v1.2/VH_M_Liver.glb"
ATTRIBUTION = "Human Reference Atlas, HuBMAP CCF 3D Reference Object Library, based on the Visible Human Male (NLM)."
LICENSE = "CC BY 4.0"
LICENSE_URL = "https://creativecommons.org/licenses/by/4.0/"
DEFINITIONS = [
    ("I", "DI-073", "caudate_lobe_of_liver", "Caudate lobe of liver", 0xB58957),
    ("II", "DI-074", "left_posterolateral_segment", "Left posterolateral segment of liver", 0xC26667),
    ("III", "DI-075", "left_anterolateral_segment", "Left anterolateral segment of liver", 0xD78D55),
    ("IVA", "DI-076", "left_superiomedial_segment", "Left superomedial segment of liver", 0x8176AC),
    ("IVB", "DI-077", "left_inferomedial_segment", "Left inferomedial segment of liver", 0xAE82A4),
    ("V", "DI-078", "right_anteroinferior_segment", "Right anteroinferior segment of liver", 0xBA775C),
    ("VI", "DI-079", "right_posteroinferior_segment", "Right posteroinferior segment of liver", 0x64958B),
    ("VII", "DI-080", "right_posterosuperior_segment", "Right posterosuperior segment of liver", 0x4E7192),
    ("VIII", "DI-081", "right_anterosuperior_segment", "Right anterosuperior segment of liver", 0xC9A16A),
]
FIT_GROUPS = [
    ("DI-073", ("I",)), ("DI-074", ("II",)), ("DI-075", ("III",)),
    ("ORG-LIVER-SEG-IV", ("IVA", "IVB")), ("DI-078", ("V",)), ("DI-079", ("VI",)),
]
SOURCE_KEY = "hra-vhmale-native-liver-segments"


def test_registration(project, extract, source_points):
    """Quantify but do not apply a candidate liver similarity across donors."""
    organ_dir = project / "public/anatomy/organs"
    catalog = {row["id"]: row for row in json.loads((organ_dir / "manifest.json").read_bytes())["models"]}
    sample = []
    for task, groups in FIT_GROUPS:
        existing = catalog[task]
        asset = extract(organ_dir / existing["asset"])
        target = asset.points([existing["nodeId"]])
        source = np.concatenate([source_points[seg] for seg in groups])
        sample.append((task, source, target))
    x = np.stack([source.mean(axis=0) for _, source, _ in sample])
    y = np.stack([target.mean(axis=0) for _, _, target in sample])

    def fit(source, target):
        a, b = source - source.mean(0), target - target.mean(0)
        u, s, v = np.linalg.svd(a.T @ b)
        reflect = np.eye(3)
        reflect[2, 2] = np.linalg.det(u @ v)
        matrix = (u @ reflect @ v) * ((s * reflect.diagonal()).sum() / np.square(a).sum())
        translation = target.mean(0) - source.mean(0) @ matrix
        return matrix, translation

    transform, offset = fit(x, y)
    errors = []
    for index, (task, source, target) in enumerate(sample):
        hold = np.arange(len(sample)) != index
        held_matrix, held_offset = fit(x[hold], y[hold])
        fitted = source @ transform + offset
        distances = np.concatenate([cKDTree(target).query(fitted)[0], cKDTree(fitted).query(target)[0]]) * 1000
        errors.append({
            "taskId": task,
            "fitCentroidResidualMm": float(np.linalg.norm(x[index] @ transform + offset - y[index]) * 1000),
            "heldOutCentroidResidualMm": float(np.linalg.norm(x[index] @ held_matrix + held_offset - y[index]) * 1000),
            "pooledBidirectionalNearestPointMedianMm": float(np.median(distances)),
            "pooledBidirectionalNearestPointP95Mm": float(np.percentile(distances, 95)),
        })
    return {"applied": False, "method": "proper rotation, uniform scale and translation fitted to six corresponding territory vertex centroids", "measurements": errors}


def build(source_path, output, project):
    sys.path.insert(0, str(project / "scripts"))
    from build_hra_organ_interiors import MeshFile
    from build_skeleton import add_accessor, pack_glb

    source = MeshFile(source_path)
    source_hash = sha256(source.data).hexdigest()
    if source_hash != SOURCE_HASH:
        raise ValueError(f"Expected pinned official HRA source, received {source_hash}")
    node_headers = {node.get("name"): node for node in source.header["nodes"] if "mesh" in node}
    binary = bytearray()
    gltf = {
        "asset": {"version": "2.0", "generator": "HRA native liver territory extractor", "copyright": ATTRIBUTION},
        "scene": 0, "scenes": [{"nodes": []}], "nodes": [], "meshes": [],
        "accessors": [], "bufferViews": [], "materials": [],
    }
    models = []
    catalogs = []
    source_points = {}
    evidence_layers = {}
    for segment, task_id, source_name, label, color in DEFINITIONS:
        identifier = f"HRA-LIVER-{segment}"
        name = f"肝{segment.replace('IVA', 'Ⅳa').replace('IVB', 'Ⅳb')}段"
        source_node = "VH_M_" + source_name
        source_part, world = source.nodes[source_node]
        policy = node_headers[source_node].get("extras", {})
        positions = []
        normals = []
        triangles = []
        start = 0
        if np.linalg.det(world[:3, :3]) <= 0:
            raise ValueError(f"{source_node}: unsupported improper transform")
        segments = source.header["meshes"][source_part]["primitives"]
        for mesh, (coordinates, indices) in zip(segments, source.geometry(source_node), strict=True):
            directions = source.accessor(mesh["attributes"]["NORMAL"], 3) @ np.linalg.inv(world[:3, :3])
            norms = np.linalg.norm(directions, axis=1)
            if np.any(norms == 0) or not np.all(np.isfinite(coordinates)):
                raise ValueError(f"{source_node}: invalid source vertex data")
            positions.append(coordinates)
            normals.append(directions / norms[:, None])
            triangles.append(indices.astype(np.uint32) + start)
            start += len(coordinates)
        points = np.concatenate(positions)
        source_points[segment] = points
        indices = np.concatenate(triangles)
        accessor = add_accessor(gltf, binary, array("f", points.ravel()), 5126, "VEC3", 34962, bounds=True)
        normal = add_accessor(gltf, binary, array("f", np.concatenate(normals).ravel()), 5126, "VEC3", 34962)
        index = add_accessor(gltf, binary, array("I", indices), 5125, "SCALAR", 34963)
        mat = len(gltf["materials"])
        rgb = [(color >> shift & 255) / 255 for shift in (16, 8, 0)]
        gltf["materials"].append({"name": label, "pbrMetallicRoughness": {
            "baseColorFactor": [*rgb, 1], "metallicFactor": 0, "roughnessFactor": 0.9,
        }})
        gltf["scenes"][0]["nodes"].append(len(gltf["nodes"]))
        gltf["nodes"].append({"name": identifier, "mesh": len(gltf["meshes"])})
        gltf["meshes"].append({"name": identifier, "primitives": [{
            "attributes": {"POSITION": accessor, "NORMAL": normal}, "indices": index, "material": mat,
        }]})
        aliases = [identifier, task_id, f"肝{segment}段"]
        if segment in {"IVA", "IVB"}:
            aliases.extend(["肝Ⅳ段整体", "ORG-LIVER-SEG-IV"])
        catalog = {
            "id": identifier, "nameZh": name, "nameEn": f"{label} (Couinaud {segment})",
            "aliases": [*aliases, "肝段", "HRA 原位参考"],
            "side": "不分侧", "subgroup": "肝段", "region": "胸腹与盆底",
        }
        bounds = {key: gltf["accessors"][accessor][key] for key in ("min", "max")}
        reference = {
            "archive": "HRA", "sourceFile": "VH_M_Liver.glb", "sourceNode": source_node,
            "sourceLabel": policy.get("label", "-"), "sourceUrl": SOURCE_URL, "sourceSha256": source_hash,
            "triangleCount": len(indices) // 3,
        }
        if policy.get("ontologyid", "-") != "-":
            reference["sourceOntologyId"] = policy["ontologyid"]
        catalogs.append(catalog)
        models.append({
            **catalog, "taskIds": [task_id], "asset": ASSET, "nodeId": identifier, "sourceKey": SOURCE_KEY,
            "registration": "native-reference-only", "representation": "atlas-location-reference",
            "detailStatus": "HRA 原位参考", "color": color,
            "description": (
                "保留同一 HRA 男性参考体模中的源肝段几何和相对位置。"
                "在独立场景内查看九个肝段区块，可单独选择。"
                "该体模与主图为不同来源，肝段和主图血管的逐支空间对应尚未建立。"
            ),
            "vertexCount": len(points), "triangleCount": len(indices) // 3, "bounds": bounds,
            "sourceParts": [reference],
        })
        evidence_layers[identifier] = {
            "taskId": task_id, "segmentCode": segment, "sourceNode": source_node,
            "sourceWorldMatrixRows": world.tolist(), "vertices": len(points), "triangles": len(indices) // 3,
        }

    registration = test_registration(project, MeshFile, source_points)
    output.mkdir(exist_ok=True, parents=True)
    glb = pack_glb(gltf, binary)
    (output / ASSET).write_bytes(glb)
    asset = {
        "path": ASSET, "batchId": Path(ASSET).stem, "byteLength": len(glb), "sha256": sha256(glb).hexdigest(),
        "modelCount": len(models), "frame": FRAME, "registrationStatus": "native-reference-only",
        "referenceRevision": SOURCE_REVISION, "sourceUrl": SOURCE_URL, "sourceVersion": "HRA Visible Human Male v1.2",
        "sourceFrame": "HRA Visible Human Male native glTF local world, metres", "sourceArchiveSha256": source_hash,
        "license": LICENSE, "licenseUrl": LICENSE_URL, "attribution": ATTRIBUTION,
        "alignmentEvidence": "Baked the official GLB node world transforms. No fit to the BodyParts3D scene was applied.",
    }
    ids = [item["id"] for item in models]
    patch = {
        "frame": FRAME, "asset": asset, "models": models, "catalogRows": catalogs, "overlayCompatible": False,
        "overviewGroupUpdates": {"liver": {
            "members": ids, "internal": [], "replaceReferences": [],
            "outsideSet": {"caption": "HRA 男性体模 · 同源九段外形参考", "memberIds": ids},
        }},
        "preferredExactReferenceAliasIds": {"DI-076": "HRA-LIVER-IVA", "DI-077": "HRA-LIVER-IVB",
                                            "DI-080": "HRA-LIVER-VII", "DI-081": "HRA-LIVER-VIII"},
        "sources": {SOURCE_KEY: {
            "name": "Human Reference Atlas · Visible Human Male Liver v1.2",
            "license": LICENSE, "licenseUrl": LICENSE_URL, "sourceUrl": SOURCE_URL, "sourceFile": "VH_M_Liver.glb",
            "sourceSha256": source_hash, "sourceArchiveUrl": "https://3d.nih.gov/entries/21007",
            "attribution": ATTRIBUTION,
        }},
        "evidence": {
            "sourceRevision": SOURCE_REVISION, "sourceGeometryPolicy": "Preserved original source positions after official node world matrices and preserved source triangle connectivity.",
            "segments": evidence_layers, "comparisonToMainAtlas": registration,
            "nomenclature": "Couinaud/Bismuth territories, including IVa and IVb; mapped by official source node names.",
            "nomenclatureReference": "https://pmc.ncbi.nlm.nih.gov/articles/PMC6448666/",
        },
    }
    (output / "hra-native-liver-segments-patch.json").write_text(json.dumps(patch, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"Staged {len(models)} source liver territories, {len(glb):,} bytes, at {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--project", type=Path, default=Path.cwd())
    args = parser.parse_args()
    build(args.source, args.output, args.project)

