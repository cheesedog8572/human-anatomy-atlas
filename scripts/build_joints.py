"""Build the independently selectable joint meshes from audited source mappings."""

import argparse
from array import array
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run
from sys import byteorder
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from build_muscles import read_mesh as read_full_resolution_obj
from build_skeleton import (
    ARCHIVES, ARCHIVE_URL, ATTRIBUTION, COORDINATES, DOWNLOAD_URL, LICENSE_URL,
    add_accessor, index_archive, pack_glb, read_mesh,
)


REGIONS = {
    "头颈": "head-neck",
    "背部": "back",
    "胸腹与盆底": "thorax-abdomen-pelvis",
    "肩带与上肢": "upper-limbs",
    "盆带与下肢": "lower-limbs",
}
Z_SOURCE_URL = "https://github.com/Z-Anatomy/Unity-app_Z-Anatomy/blob/PC-Version/Resources/Models/FBX/Joints100.fbx"
Z_LICENSE_URL = "https://creativecommons.org/licenses/by-sa/4.0/"
Z_LICENSE_SOURCE = "https://github.com/Z-Anatomy/Models-of-human-anatomy/blob/master/License.txt"
Z_ATTRIBUTION = ("Z-Anatomy – The libre 3D atlas of anatomy (CC BY-SA 4.0); "
                 "includes material from BodyParts3D – The Database Center for Life Science (CC BY-SA 2.1 Japan)")
Z_GEOMETRY_URL = "https://github.com/Z-Anatomy/Unity-app_Z-Anatomy/blob/PC-Version/Resources/Models/FBX/"
BP43_SOURCE_URL = "https://github.com/olivercase/body_parts_3d_api"
BP43_LICENSE_URL = "https://creativecommons.org/licenses/by-sa/2.1/jp/deed.en"
BP43_ATTRIBUTION = "BodyParts3D, © The Database Center for Life Science (CC BY-SA 2.1 Japan)"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def document(copyright_text, source_url, license_url):
    return {
        "asset": {"version": "2.0", "copyright": copyright_text,
                  "extras": {"sourceUrl": source_url, "licenseUrl": license_url}},
        "scene": 0, "scenes": [{"nodes": []}], "nodes": [],
        "meshes": [], "buffers": [], "bufferViews": [], "accessors": [],
        "materials": [{"name": "Joint connective tissue", "pbrMetallicRoughness": {
            "baseColorFactor": [0.65, 0.74, 0.62, 1.0], "roughnessFactor": 0.83,
            "metallicFactor": 0.0,
        }}],
    }


def add_joint(gltf, binary, item_id, positions, normals, triangles):
    if len(positions) != len(normals) or not triangles or len(triangles) % 3:
        raise ValueError(f"{item_id}: incomplete triangle geometry")
    if not 0 <= min(triangles) <= max(triangles) < len(positions) // 3:
        raise ValueError(f"{item_id}: invalid triangle indices")
    position_id = add_accessor(gltf, binary, positions, 5126, "VEC3", 34962, bounds=True)
    normal_id = add_accessor(gltf, binary, normals, 5126, "VEC3", 34962)
    index_type, component_type = ("H", 5123) if max(triangles) < 65536 else ("I", 5125)
    index_id = add_accessor(gltf, binary, array(index_type, triangles), component_type, "SCALAR", 34963)
    gltf["meshes"].append({"name": item_id, "primitives": [{
        "attributes": {"POSITION": position_id, "NORMAL": normal_id},
        "indices": index_id, "material": 0,
    }]})
    gltf["scenes"][0]["nodes"].append(len(gltf["nodes"]))
    gltf["nodes"].append({"name": item_id, "mesh": len(gltf["meshes"]) - 1,
                          "extras": {"anatomyId": item_id, "layer": "joint"}})


def archive_meshes(item_id, parts, archives, indexes):
    positions, normals = array("f"), array("f")
    triangles, sources = [], []
    for part in parts:
        archive_name = part["archive"]
        record = indexes[archive_name][0][part["sourceFile"]]
        vertices, directions, faces, source = read_mesh(archives[archive_name], record, archive_name)
        if source["sourceConceptId"] != part["sourceConceptId"]:
            raise ValueError(f"{item_id}: archive concept differs from the audited mapping")
        offset = len(positions) // 3
        positions.extend(vertices)
        normals.extend(directions)
        triangles.extend(index + offset for index in faces)
        sources.append(source)
    return positions, normals, triangles, sources


def z_meshes(item_id, parts, output):
    positions, normals = array("f"), array("f")
    triangles, sources = [], []
    for index, part in enumerate(parts):
        vertex_count = part["triangleCount"] * 3
        raw = array("f")
        raw.frombytes((output / f"{item_id}-{index}.bin").read_bytes())
        if byteorder != "little":
            raw.byteswap()
        face_values = vertex_count * 3
        if len(raw) != face_values * 2:
            raise ValueError(f"{item_id}: FBX extraction length differs from audited triangle count")
        offset = len(positions) // 3
        positions.extend(raw[:face_values])
        normals.extend(raw[face_values:])
        triangles.extend(range(offset, offset + vertex_count))
        sources.append({**part, "sourceUrl": Z_GEOMETRY_URL + part["sourceFile"],
                        "license": "CC BY-SA 4.0", "licenseUrl": Z_LICENSE_URL})
    return positions, normals, triangles, sources


def bp43_mesh(item_id, parts, input_directory):
    part, = parts
    raw = (input_directory / part["sourceFile"]).read_bytes()
    if sha256(raw).hexdigest() != part["sha256"]:
        raise ValueError(f"{item_id}: BodyParts3D 4.3 OBJ hash differs from the reviewed geometry")
    contents = raw.decode("utf-8-sig")
    header = dict(line[2:].split(" : ", 1) for line in contents.splitlines()[:12]
                  if line.startswith("# ") and " : " in line)
    if not all(header[field] == part[key] for field, key in (
            ("Concept ID", "sourceConceptId"), ("Representation ID", "representationId"), ("English name", "nameEn"))):
        raise ValueError(f"{item_id}: BodyParts3D 4.3 OBJ identity differs from its mapping")
    positions, normals, triangles = read_full_resolution_obj(contents)
    if len(triangles) != part["triangleCount"] * 3:
        raise ValueError(f"{item_id}: BodyParts3D 4.3 triangle count changed")
    sources = [{**part, "license": "CC BY-SA 2.1 Japan", "licenseUrl": BP43_LICENSE_URL}]
    return array("f", positions), array("f", normals), triangles, sources


def source_name(row):
    parts = row.get("sourceParts") or [{}]
    return parts[0].get("source", "bodyparts3d")


def build(catalog_path, map_path, partof_path, isa_path, output, z_inputs, bp43_input):
    catalog = read_json(catalog_path)
    mapping = read_json(map_path)
    expected_ids = [f"JT-{number:03}" for number in range(1, 145)]
    if [row["id"] for row in catalog] != expected_ids or [row["id"] for row in mapping] != expected_ids:
        raise ValueError("Expected every JT-001–JT-144 catalog and mapping record in workbook order")
    uses_bp43 = any(source_name(row) == "bodyparts3d-4.3" for row in mapping)
    if uses_bp43 and bp43_input is None:
        raise ValueError("Provide --bp43-dir with the six reviewed BodyParts3D 4.3 OBJ files")

    output.mkdir(parents=True, exist_ok=True)
    assets, models, missing = [], [], []
    with TemporaryDirectory(prefix="atlas-joints-") as temporary, \
            ZipFile(partof_path) as partof, ZipFile(isa_path) as isa:
        staging = Path(temporary)
        required = {part["sourceFile"] for row in mapping if source_name(row) == "z-anatomy"
                    for part in row["sourceParts"]}
        inputs = {path.name: path for path in z_inputs}
        for name in sorted(required):
            if name not in inputs:
                raise ValueError(f"Provide --z-fbx pointing at the reviewed {name}")
            run(["node", str(Path(__file__).with_name("extract_joint_meshes.mjs")),
                 str(inputs[name]), str(map_path), str(staging)], check=True)
        archives = {"IS-A": isa, "PART-OF": partof}
        indexes = {name: index_archive(archive) for name, archive in archives.items()}
        for region, filename_base in REGIONS.items():
            native_filename = filename_base + ".glb"
            z_filename = "z-anatomy-" + native_filename
            groups = {
                "bodyparts3d": (native_filename, document(ATTRIBUTION, DOWNLOAD_URL, LICENSE_URL),
                                bytearray(), ATTRIBUTION, "CC BY 4.0"),
                "z-anatomy": (z_filename, document(Z_ATTRIBUTION, Z_SOURCE_URL, Z_LICENSE_URL),
                              bytearray(), Z_ATTRIBUTION, "CC BY-SA 4.0"),
                "bodyparts3d-4.3": ("bodyparts3d-4.3-" + native_filename,
                                    document(BP43_ATTRIBUTION, BP43_SOURCE_URL, BP43_LICENSE_URL), bytearray(),
                                    BP43_ATTRIBUTION, "CC BY-SA 2.1 Japan"),
            }
            for row, source_row in zip(catalog, mapping):
                if row["region"] != region:
                    continue
                item = {name: row[name] for name in ("id", "nameZh", "nameEn", "region", "subgroup", "side")}
                item_id = item["id"]
                parts = source_row.get("sourceParts", [])
                if not parts:
                    missing.append({**item, "reason": source_row["reason"]})
                    continue
                dataset = source_name(source_row)
                filename, gltf, binary, _, _ = groups[dataset]
                if dataset == "z-anatomy":
                    positions, normals, triangles, sources = z_meshes(item_id, parts, staging)
                    if "registration" in source_row:
                        item["registration"] = source_row["registration"]
                elif dataset == "bodyparts3d-4.3":
                    positions, normals, triangles, sources = bp43_mesh(item_id, parts, bp43_input)
                    item["registration"] = source_row["registration"]
                else:
                    positions, normals, triangles, sources = archive_meshes(item_id, parts, archives, indexes)
                for field in ("description", "detailStatus", "representation", "geometryScope", "verifiedSubstructures"):
                    if field in source_row:
                        item[field] = source_row[field]
                add_joint(gltf, binary, item_id, positions, normals, triangles)
                models.append({**item, "nodeId": item_id, "asset": filename, "sourceParts": sources,
                               "vertexCount": len(positions) // 3, "triangleCount": len(triangles) // 3})
            for filename, gltf, binary, attribution, license_name in groups.values():
                if not gltf["nodes"]:
                    continue
                gltf["scenes"][0]["name"] = region
                data = pack_glb(gltf, binary)
                (output / filename).write_bytes(data)
                assets.append({"path": filename, "region": region, "sha256": sha256(data).hexdigest(),
                               "modelCount": len(gltf["nodes"]), "byteLength": len(data),
                               "attribution": attribution, "license": license_name})

    if len(models) + len(missing) != len(catalog):
        raise ValueError("Catalog contains an unhandled joint region")
    manifest = {
        "contractVersion": "1.0", "owner": "A", "frame": "BP3D4-GLB-v1",
        "dataset": "BodyParts3D 4.0, 99% polygon-reduction distributions",
        "attribution": ATTRIBUTION, "license": "CC BY 4.0", "licenseUrl": LICENSE_URL,
        "sourceUrl": DOWNLOAD_URL,
        "sourceArchives": {key: {"url": ARCHIVE_URL + filename} for key, filename in ARCHIVES.items()},
        "coordinates": COORDINATES,
        "changes": "Selected source meshes and converted to glTF. Preserved native BodyParts3D 4.0 and 4.3 positions. "
                   "Registered reviewed Z-Anatomy geometry to the reference skeleton using local similarities "
                   "and continuous attachment-based corrections for the long spinal ligaments.",
        "coverage": {"planned": len(catalog), "available": len(models), "missing": len(missing)},
        "partialModelCount": sum(row.get("geometryScope") == "partial" for row in models),
        "assets": assets, "models": sorted(models, key=lambda row: row["id"]),
        "missing": sorted(missing, key=lambda row: row["id"]),
    }
    if required:
        manifest["additionalSources"] = [{"dataset": "Z-Anatomy", "attribution": Z_ATTRIBUTION,
                                          "license": "CC BY-SA 4.0", "licenseUrl": Z_LICENSE_URL,
                                          "licenseSourceUrl": Z_LICENSE_SOURCE,
                                          "sourceUrls": [Z_GEOMETRY_URL + name for name in sorted(required)]}]
    if uses_bp43:
        manifest.setdefault("additionalSources", []).append({"dataset": "BodyParts3D 4.3",
            "attribution": BP43_ATTRIBUTION, "license": "CC BY-SA 2.1 Japan", "licenseUrl": BP43_LICENSE_URL,
            "sourceUrls": [BP43_SOURCE_URL]})
    (output / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"{len(models)} verified joints across {len(assets)} assets; {len(missing)} pending")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", type=Path, default=Path("src/joint-catalog.json"))
    parser.add_argument("--source-map", type=Path, default=Path("reference/anatomy/joint-source-map.json"))
    parser.add_argument("--partof", type=Path, required=True, help="Official BodyParts3D PART-OF ZIP.")
    parser.add_argument("--isa", type=Path, required=True, help="Official BodyParts3D IS-A ZIP.")
    parser.add_argument("--z-fbx", type=Path, action="append", default=[],
                        help="Official Z-Anatomy FBX checked by source-map SHA-256. Repeat for multiple files.")
    parser.add_argument("--bp43-dir", type=Path,
                        help="Reviewed BodyParts3D 4.3 OBJ directory with short FJ-number filenames.")
    parser.add_argument("--output", type=Path, default=Path("public/anatomy/joints"))
    args = parser.parse_args()
    build(args.catalog, args.source_map, args.partof, args.isa, args.output, args.z_fbx, args.bp43_dir)


if __name__ == "__main__":
    main()
