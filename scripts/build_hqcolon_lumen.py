"""Build two selectable, same-case colon lumen GLB references from HQColon."""
import argparse
from array import array
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np
from skimage.measure import marching_cubes

from fetch_hqcolon_cases import METADATA_SHA256, METADATA_URL
from inspect_hqcolon_cases import compare, load_case

CASE = "colon_094"
ASSET = "A-hqcolon-ctc-colon094-lumen-v01.glb"
SOURCE_KEY = "hqcolon-ctc-colon094"
FRAME = "HQCOLON-CTC-COLON094-DISPLAY-v1"
REPRESENTATION = "ct-colonography-lumen-reference"
DOI = "https://doi.org/10.17605/OSF.IO/8TKPM"
PAPER = "https://doi.org/10.1038/s41597-025-06518-z"
SOURCE = "https://osf.io/8tkpm/"
LICENSE_URL = "https://creativecommons.org/licenses/by/4.0/"
ATTRIBUTION = (
    "Finocchiaro, M., Stern, R., & Ganz, M. HQColon Dataset: High-Resolution Human Colon "
    "Segmentation Dataset. OSF. https://doi.org/10.17605/OSF.IO/8TKPM. CC BY 4.0. "
    "Source CT colonography: ACRIN 6664, The Cancer Imaging Archive, "
    "https://doi.org/10.7937/K9/TCIA.2015.NWTESAY1. CC BY 3.0."
)
LPS_TO_DISPLAY_AXES = np.array([[1, 0, 0], [0, 0, 1], [0, -1, 0]])
SURFACE_STEP = 3
DETAIL_MARK = "HQColon 真人 CT 结肠镜 · 独立病例参考"
REGION = "胸腹与盆底"
BASE_DESCRIPTION = (
    "HQColon 病例 094 的俯卧充气扩张 CT 结肠镜。表面由发布的腔体分割提取，保留该病例的原始比例。"
    "显示的是腔内空间边界。肠壁各层、结肠分段、回盲瓣与阑尾开口均未单独分割。"
    "体位、充气程度及个体差异均影响形态，未与全身参考体模配准。"
)
MODELS = {
    "fill": {
        "id": "DI-CTC-COLON-094-FILL", "nameZh": "全结肠腔面（气体与液体）",
        "nameEn": "CT colonography-derived whole colon lumen (gas and fluid)",
        "aliases": ["HQColon", "colon_094", "CT结肠镜", "结肠内腔", "全结肠腔面", "液体", "气液"],
        "description": BASE_DESCRIPTION + " 本模型合并同次扫描的腔内气体与液体分割。",
    },
    "gas": {
        "id": "DI-CTC-COLON-094-GAS", "nameZh": "结肠气体腔面",
        "nameEn": "CT colonography-derived gas-filled colon lumen",
        "aliases": ["HQColon", "colon_094", "CT结肠镜", "结肠内腔", "仅气体", "气体腔面"],
        "description": BASE_DESCRIPTION + " 本模型仅显示同次扫描的气体占据部分。",
    },
}


def signed_volume(vertices, faces):
    a, b, c = vertices[faces].transpose((1, 0, 2))
    return float(np.einsum("ij,ij->", a, np.cross(b, c)) / 6)


def surface(mask, offset_zyx, source_direction, source_spacing_xyz, source_origin, display_transform):
    step = SURFACE_STEP
    # Make the sampled grid reach an exterior voxel at both ends of all axes.
    padding = tuple((step, step + (-(length - 1)) % step) for length in mask.shape)
    padded = np.pad(mask, padding)

    def extract(stride):
        vertices_zyx, faces, _, _ = marching_cubes(padded, 0.5, allow_degenerate=False, step_size=stride)
        xyz = (vertices_zyx[:, ::-1] + offset_zyx[::-1] - step) * source_spacing_xyz
        lps = xyz @ source_direction.T + source_origin
        vertices_m = lps @ display_transform[:3, :3].T + display_transform[:3, 3]
        return vertices_m, faces

    full_vertices, full_faces = extract(1)
    volume_before = abs(signed_volume(full_vertices, full_faces))
    full_triangle_count = len(full_faces)
    del full_vertices, full_faces
    vertices_m, faces = extract(step)
    volume_after = signed_volume(vertices_m, faces)
    if volume_after < 0:
        faces = faces[:, [0, 2, 1]]
        volume_after = -volume_after
    assert abs(volume_after / volume_before - 1) < 0.002

    a, b, c = vertices_m[faces].transpose((1, 0, 2))
    face_normals = np.cross(b - a, c - a)
    assert np.all(np.linalg.norm(face_normals, axis=1) > 1e-16)
    normals = np.zeros_like(vertices_m, dtype=np.float64)
    for axis in range(3):
        np.add.at(normals, faces[:, axis], face_normals)
    lengths = np.linalg.norm(normals, axis=1)
    assert np.all(lengths > 1e-16)
    normals /= lengths[:, None]

    edges = np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape((-1, 2)), axis=1)
    _, incidence = np.unique(edges, axis=0, return_counts=True)
    assert (incidence == 2).all(), "The output is not a closed edge-manifold surface"
    mesh_stats = {
        "fullResolutionIsosurfaceTriangles": full_triangle_count,
        "displaySamplingStrideVoxels": step,
        "outputTriangles": len(faces),
        "outputVertices": len(vertices_m),
        "fullResolutionSurfaceVolumeMillilitres": volume_before * 1e6,
        "displaySurfaceVolumeMillilitres": volume_after * 1e6,
        "boundaryEdgeCount": int(np.count_nonzero(incidence == 1)),
        "nonManifoldEdgeCount": int(np.count_nonzero(incidence > 2)),
    }
    return np.asarray(vertices_m, dtype=np.float32), normals, faces, mesh_stats


def build(project, source, output):
    sys.path.insert(0, str(project / "scripts"))
    from build_skeleton import add_accessor, pack_glb

    members = json.loads((source / "members.json").read_bytes())[CASE]
    cropped, offset_zyx, spatial = load_case(CASE, source, members)
    stats = compare(cropped)
    assert stats["fill"]["largestComponentFraction"] == stats["gas"]["largestComponentFraction"] == 1.0
    assert stats["gasOnlyVoxels"] == 0
    assert 0.08 < stats["fillOnlyFraction"] < 0.10

    metadata = (source / "meta-data.json").read_bytes()
    assert sha256(metadata).hexdigest() == METADATA_SHA256
    mapping = [json.loads(line) for line in metadata.splitlines() if line.strip()]
    case = next(item for item in mapping if item["nnunet_label_file"] == CASE + ".mha")
    assert case["Position"] == "prone"

    lps_origin = np.array(spatial["fill"]["originLpsMmXYZ"])
    lps_direction = np.array(spatial["fill"]["directionLps"])
    spacing = np.array(spatial["fill"]["spacingMmXYZ"])
    box_center_zyx = offset_zyx + (np.array(cropped["fill"].shape) - 1) / 2
    center_lps = lps_direction @ (box_center_zyx[::-1] * spacing) + lps_origin
    transform = np.eye(4)
    transform[:3, :3] = LPS_TO_DISPLAY_AXES * 0.001
    transform[:3, 3] = -transform[:3, :3] @ center_lps

    gltf = {
        "asset": {"version": "2.0", "generator": "HQColon mask isosurface builder"},
        "scene": 0, "scenes": [{"nodes": [0, 1]}], "nodes": [], "meshes": [],
        "accessors": [], "bufferViews": [],
        "materials": [
            {"name": "Colon lumen boundary", "doubleSided": True, "pbrMetallicRoughness": {
                "baseColorFactor": [0.72, 0.41, 0.35, 1], "metallicFactor": 0, "roughnessFactor": 0.85,
            }},
        ],
    }
    output.mkdir(parents=True, exist_ok=True)
    binary = bytearray()
    models = []
    catalogue = []
    mesh_stats = {}
    sets = []
    for key, spec in MODELS.items():
        vertices, normals, faces, geometry = surface(cropped[key], offset_zyx, lps_direction, spacing, lps_origin, transform)
        mesh_stats[key] = {**geometry, "sourceMaskVolumeMillilitres": stats[key]["voxelCount"] * float(np.prod(spacing)) / 1000}
        pos = add_accessor(gltf, binary, array("f", vertices.ravel()), 5126, "VEC3", 34962, bounds=True)
        nrm = add_accessor(gltf, binary, array("f", normals.ravel()), 5126, "VEC3", 34962)
        idx = add_accessor(gltf, binary, array("I", faces.ravel()), 5125, "SCALAR", 34963)
        model_id = spec["id"]
        gltf["nodes"].append({"name": model_id, "mesh": len(gltf["meshes"]), "extras": {"anatomyId": model_id}})
        gltf["meshes"].append({"name": model_id, "primitives": [{
            "attributes": {"POSITION": pos, "NORMAL": nrm}, "indices": idx, "material": 0,
        }]})
        record = {**spec, "region": REGION, "side": "不分侧", "subgroup": "胃肠道"}
        catalogue.append(record)
        part = {
            "archive": "HQColon", "sourceFile": members[key]["path"], "sourceUrl": members[key]["url"],
            "sourceSha256": spatial[key]["sha256"], "triangleCount": len(faces),
        }
        models.append({
            **record, "nodeId": model_id, "asset": ASSET, "sourceKey": SOURCE_KEY,
            "sourceParts": [part], "triangleCount": len(faces), "vertexCount": len(vertices),
            "bounds": {"min": vertices.min(axis=0).tolist(), "max": vertices.max(axis=0).tolist()},
            "color": 0xab756c if key == "fill" else 0x9a7d72,
            "registration": "section-display-only", "representation": REPRESENTATION,
            "sectionOnly": True, "detailStatus": DETAIL_MARK,
        })
        label = "CT 腔面 · 气液" if key == "fill" else "CT 腔面 · 仅气体"
        caption = label + " · HQColon 094 · 俯卧充气病例参考"
        sets.append({
            "id": "ctc-094-" + key, "label": label, "caption": caption,
            "memberIds": [model_id], "defaultIds": [model_id], "composites": {},
        })

    glb = pack_glb(gltf, binary)
    (output / ASSET).write_bytes(glb)
    evidence_path = "reference/anatomy/hqcolon-ctc-colon094.json"
    patch = {
        "frame": FRAME, "overlayCompatible": False,
        "asset": {
            "path": ASSET, "byteLength": len(glb), "sha256": sha256(glb).hexdigest(),
            "modelCount": len(models), "region": REGION, "batchId": Path(ASSET).stem,
            "frame": FRAME, "registrationStatus": "section-display-only", "representation": REPRESENTATION,
            "sourceKey": SOURCE_KEY, "sourceVersion": "HQColon OSF v1, colon_094, two label masks",
            "referenceRevision": "OSF 8tkpm, mask ZIP assets d4sc3 and y3ad2 version 1",
            "sourceFrame": "MetaImage CT physical patient LPS coordinates, millimetres",
            "sourceUrl": DOI, "sourceToFrame": transform.ravel().tolist(), "transformPath": evidence_path,
            "license": "CC BY 4.0", "licenseUrl": LICENSE_URL, "attribution": ATTRIBUTION,
            "alignmentEvidence": (
                "Both source masks are from the same prone insufflated CT scan and have identical volume dimensions, "
                "voxel spacing, origin, and direction. Rotated to atlas viewing axes and centered together. "
                "No BodyParts3D registration."
            ),
        },
        "models": models, "catalogRows": catalogue,
        "overviewGroupUpdates": {
            "large-intestine": {
                "members": [m["id"] for m in models], "internal": [m["id"] for m in models],
                "appendInsideSets": sets,
            },
        },
        "sources": {
            SOURCE_KEY: {
                "name": "HQColon 真人 CT 结肠镜 · 病例 094", "license": "CC BY 4.0", "licenseUrl": LICENSE_URL,
                "attribution": ATTRIBUTION, "sourceUrl": DOI, "sourceArchiveUrl": SOURCE, "paperUrl": PAPER,
                "registrationNote": "同一俯卧 CT 结肠镜病例的两份腔体分割，按原始比例对照显示。未与全身参考体模配准。",
                "registrationEvidence": evidence_path, "sourceFiles": {key: spatial[key]["sha256"] for key in MODELS},
            },
        },
        "evidence": {
            "case": case,
            "caseSelection": "Selected case 094 from four checked cases for contiguous full/gas masks and clear gas/liquid difference.",
            "datasetMetadata": {"url": METADATA_URL, "sha256": METADATA_SHA256, "format": "JSON Lines"},
            "masks": {key: {**members[key], "metaImage": spatial[key]} for key in MODELS},
            "sameImageGeometry": True,
            "indexSpace": "MHA array stored x-fastest and read as ZYX; original image coordinates are LPS millimetres.",
            "cropStartZYX": offset_zyx.tolist(), "cropShapeZYX": list(cropped["fill"].shape),
            "displayCenterLpsMm": center_lps.tolist(), "LpsMillimetresToDisplayMetres": transform.tolist(),
            "maskStatistics": stats, "meshStatistics": mesh_stats,
            "geometry": (
                "Closed 0.5 isosurface of the published binary masks sampled every third original voxel and transformed "
                "using original spacing, origin and direction. Each display mesh was checked for closed two-face edge "
                "incidence and preserved full-resolution 0.5 isosurface volume within 0.2 percent."
            ),
            "versions": {name: version(name) for name in ("numpy", "scipy", "scikit-image")},
            "limit": "Lumen space boundary from a single insufflated, prone individual. No tissue layers or regional/valve annotations.",
        },
    }
    output_path = output / "hqcolon-ctc-colon094-patch.json"
    output_path.write_text(json.dumps(patch, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"asset": str(output / ASSET), "patch": str(output_path), "counts": mesh_stats, "stats": stats}, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("project", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.project, args.source, args.output)
