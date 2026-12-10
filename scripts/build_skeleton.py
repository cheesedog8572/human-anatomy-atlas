"""Build the selectable skeleton from the official BodyParts3D 4.0 archives."""

import argparse
from array import array
from contextlib import ExitStack
from itertools import islice
import json
from math import hypot
from pathlib import Path, PurePosixPath
import struct
import sys
from zipfile import ZipFile


DOWNLOAD_URL = "https://dbarchive.biosciencedbc.jp/en/bodyparts3d/download.html"
LICENSE_URL = "https://dbarchive.biosciencedbc.jp/en/bodyparts3d/lic.html"
ARCHIVE_URL = "https://dbarchive.biosciencedbc.jp/data/bodyparts3d/LATEST/"
ATTRIBUTION = (
    "BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International"
)
ARCHIVES = {
    "PART-OF": "partof_BP3D_4.0_obj_99.zip",
    "IS-A": "isa_BP3D_4.0_obj_99.zip",
}
STERNUM_FILES = ("FJ3290.obj", "FJ3178.obj", "FJ3153.obj")
COORDINATES = {
    "units": "metres",
    "origin": "BodyParts3D reference origin",
    "positiveX": "subject left",
    "positiveY": "superior",
    "positiveZ": "anterior",
    "fromSourceMillimetres": "(x, y, z) → (x, z, -y) × 0.001",
}
CHANGES = (
    "Selected adult skeleton meshes and converted OBJ to GLB. Retained source positions "
    "and topology, converted millimetres to metres, and joined the existing sternum "
    "components into one selectable node."
)
MISSING_SOURCES = {
    "尾骨": "https://digitalcommons.du.edu/visiblehuman/",
    "锤骨": "https://doi.org/10.1038/sdata.2018.297",
    "砧骨": "https://doi.org/10.1038/sdata.2018.297",
    "镫骨": "https://doi.org/10.1038/sdata.2018.297",
}


def index_archive(archive):
    by_filename = {}
    by_fma_id = {}
    for member in archive.infolist():
        if member.is_dir():
            continue
        with archive.open(member) as obj:
            lines = (line.decode("utf-8-sig").strip() for line in islice(obj, 15))
            headers = dict(line[2:].split(" : ", 1) for line in lines if line.startswith("# ") and " : " in line)
        if "Concept ID" not in headers:
            continue
        filename = PurePosixPath(member.filename).name
        record = (member, headers)
        by_filename[filename] = record
        by_fma_id.setdefault(headers["Concept ID"], []).append(record)
    return by_filename, by_fma_id


def read_mesh(archive, record, archive_name):
    member, headers = record
    positions = array("f")
    normals = array("f")
    triangles = []
    with archive.open(member) as obj:
        for line in obj:
            if line.startswith(b"v "):
                x, y, z = map(float, line.split()[1:])
                positions.extend((x * 0.001, z * 0.001, -y * 0.001))
            elif line.startswith(b"vn "):
                x, y, z = map(float, line.split()[1:])
                length = hypot(x, y, z)
                if not length:
                    raise ValueError(f"{member.filename} has a zero-length normal")
                normals.extend((x / length, z / length, -y / length))
            elif line.startswith(b"f "):
                corners = line.split()[1:]
                if len(corners) != 3:
                    raise ValueError(f"{member.filename} has a non-triangular face")
                for corner in corners:
                    vertex, _, normal = corner.split(b"/")
                    if vertex != normal:
                        raise ValueError(f"{member.filename} uses separate normal indices")
                    triangles.append(int(vertex) - 1)
    vertex_count = len(positions) // 3
    if not vertex_count or len(positions) != len(normals) or not triangles:
        raise ValueError(f"{member.filename} is missing required geometry")
    if not 0 <= min(triangles) <= max(triangles) < vertex_count:
        raise ValueError(f"{member.filename} has invalid face indices")
    source = {
        "archive": archive_name,
        "sourceFile": PurePosixPath(member.filename).name,
        "representationId": headers["Representation ID"],
        "sourceConceptId": headers["Concept ID"],
        "nameEn": headers["English name"],
    }
    return positions, normals, triangles, source


def select_parts(fma_id, archives, indexes):
    if fma_id == "FMA7485":
        by_filename, _ = indexes["PART-OF"]
        return [("PART-OF", by_filename[filename]) for filename in STERNUM_FILES], []
    for archive_name, (_, by_fma_id) in indexes.items():
        entries = by_fma_id.get(fma_id, [])
        if len(entries) > 1:
            geometry = set()
            for member, _ in entries:
                content = archives[archive_name].read(member)
                geometry.add(tuple(line for line in content.splitlines() if line.startswith((b"v ", b"vn ", b"f "))))
            if len(geometry) != 1:
                raise ValueError(f"{archive_name} has different meshes for {fma_id}")
        if entries:
            entries = sorted(entries, key=lambda entry: entry[0].filename)
            aliases = [PurePosixPath(member.filename).name for member, _ in entries[1:]]
            return [(archive_name, entries[0])], aliases
    raise ValueError(f"Could not locate the verified source mesh for {fma_id}")


def add_accessor(gltf, binary, values, component_type, value_type, target, bounds=False):
    while len(binary) % 4:
        binary.append(0)
    packed_values = values
    if sys.byteorder != "little":
        packed_values = values[:]
        packed_values.byteswap()
    data = packed_values.tobytes()
    gltf["bufferViews"].append({
        "buffer": 0,
        "byteOffset": len(binary),
        "byteLength": len(data),
        "target": target,
    })
    binary.extend(data)
    components = 3 if value_type == "VEC3" else 1
    accessor = {
        "bufferView": len(gltf["bufferViews"]) - 1,
        "componentType": component_type,
        "type": value_type,
        "count": len(values) // components,
    }
    if bounds:
        # Positions are already stored at the precision used by the GLB buffer.
        axes = [values[axis::3] for axis in range(3)]
        accessor["min"] = [min(axis) for axis in axes]
        accessor["max"] = [max(axis) for axis in axes]
    gltf["accessors"].append(accessor)
    return len(gltf["accessors"]) - 1


def export_bone(row, gltf, binary, archives, indexes):
    fma_id = row["sourceId"]
    positions = array("f")
    normals = array("f")
    triangles = []
    sources = []
    parts, aliases = select_parts(fma_id, archives, indexes)
    for archive_name, record in parts:
        vertices, directions, faces, source = read_mesh(archives[archive_name], record, archive_name)
        prior_vertices = len(positions) // 3
        positions.extend(vertices)
        normals.extend(directions)
        triangles.extend(index + prior_vertices for index in faces)
        sources.append(source)

    positions_id = add_accessor(gltf, binary, positions, 5126, "VEC3", 34962, bounds=True)
    normals_id = add_accessor(gltf, binary, normals, 5126, "VEC3", 34962)
    index_type, component_type = ("H", 5123) if max(triangles) < 65535 else ("I", 5125)
    indices_id = add_accessor(gltf, binary, array(index_type, triangles), component_type, "SCALAR", 34963)
    mesh = {
        "fmaId": fma_id,
        **{key: row[key] for key in ("name", "side", "group", "parent")},
        "nameEn": "Sternum" if len(sources) > 1 else sources[0]["nameEn"],
        "sourceStatus": "composite" if len(sources) > 1 else "individual",
        "sourceFiles": sources,
        "vertexCount": len(positions) // 3,
        "triangleCount": len(triangles) // 3,
    }
    if len(sources) == 1:
        mesh.update({key: sources[0][key] for key in ("sourceFile", "representationId")})
    if aliases:
        mesh["equivalentSourceFiles"] = aliases
    gltf["meshes"].append({
        "name": fma_id,
        "primitives": [{
            "attributes": {"POSITION": positions_id, "NORMAL": normals_id},
            "indices": indices_id,
            "material": 0,
        }],
    })
    gltf["nodes"].append({
        "name": fma_id,
        "mesh": len(gltf["meshes"]) - 1,
        "extras": {"anatomyId": fma_id},
    })
    return mesh


def pack_glb(gltf, binary):
    binary.extend(b"\0" * (-len(binary) % 4))
    gltf["buffers"] = [{"byteLength": len(binary)}]
    json_bytes = json.dumps(gltf, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    json_bytes += b" " * (-len(json_bytes) % 4)
    return b"".join((
        struct.pack("<4sII", b"glTF", 2, 28 + len(json_bytes) + len(binary)),
        struct.pack("<I4s", len(json_bytes), b"JSON"),
        json_bytes,
        struct.pack("<I4s", len(binary), b"BIN\0"),
        binary,
    ))


def build(inventory, partof_path, isa_path, output):
    rows = json.loads(inventory.read_text(encoding="utf-8"))
    gltf = {
        "asset": {
            "version": "2.0",
            "copyright": ATTRIBUTION,
            "extras": {"sourceUrl": DOWNLOAD_URL, "licenseUrl": LICENSE_URL},
        },
        "scene": 0,
        "nodes": [],
        "meshes": [],
        "materials": [{"name": "Bone", "pbrMetallicRoughness": {
            "baseColorFactor": [0.91, 0.86, 0.75, 1.0],
            "metallicFactor": 0.0,
            "roughnessFactor": 0.8,
        }}],
        "bufferViews": [],
        "accessors": [],
    }
    binary = bytearray()
    meshes = []
    missing = []
    with ExitStack() as stack:
        archives = {
            "PART-OF": stack.enter_context(ZipFile(partof_path)),
            "IS-A": stack.enter_context(ZipFile(isa_path)),
        }
        indexes = {name: index_archive(archive) for name, archive in archives.items()}
        for row in rows:
            if row.get("sourceId"):
                meshes.append(export_bone(row, gltf, binary, archives, indexes))
            else:
                missing.append({
                    **{key: row[key] for key in ("name", "side", "group", "parent")},
                    "sourceStatus": "missing",
                    "reason": "No independently selectable mesh verified in BodyParts3D 4.0.",
                    "candidateSourceUrl": MISSING_SOURCES[row["name"]],
                })

    if len(rows) != 206 or len(meshes) != 199 or len(missing) != 7:
        raise ValueError("Expected 199 meshes and seven missing entries from the 206-bone inventory")
    if len({mesh["fmaId"] for mesh in meshes}) != len(meshes):
        raise ValueError("The skeleton inventory contains duplicate FMA IDs")
    gltf["scenes"] = [{"name": "Adult reference skeleton", "nodes": list(range(len(meshes)))}]
    model = pack_glb(gltf, binary)
    manifest = {
        "asset": "full-skeleton.glb",
        "dataset": "BodyParts3D 4.0 (99% polygon-reduction distribution)",
        "referencePopulation": "adult male reference model",
        "attribution": ATTRIBUTION,
        "license": "CC BY 4.0",
        "licenseUrl": LICENSE_URL,
        "sourceUrl": DOWNLOAD_URL,
        "sourceArchiveUrls": {name: ARCHIVE_URL + filename for name, filename in ARCHIVES.items()},
        "referenceArticleUrl": "https://doi.org/10.1093/nar/gkn613",
        "modelingNotesUrl": "https://lifesciencedb.jp/bp3d/info_en/userGuide/releaseNotes/modelingNote-2.0.pdf",
        "changes": CHANGES,
        "coordinates": COORDINATES,
        "coverage": {
            "planned": len(rows),
            "available": len(meshes),
            "individual": sum(mesh["sourceStatus"] == "individual" for mesh in meshes),
            "composite": sum(mesh["sourceStatus"] == "composite" for mesh in meshes),
            "missing": len(missing),
        },
        "count": len(meshes),
        "vertexCount": sum(mesh["vertexCount"] for mesh in meshes),
        "triangleCount": sum(mesh["triangleCount"] for mesh in meshes),
        "assetBytes": len(model),
        "meshes": meshes,
        "missing": missing,
    }
    output.mkdir(parents=True, exist_ok=True)
    (output / manifest["asset"]).write_bytes(model)
    (output / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                                          encoding="utf-8")
    print(f"{len(meshes)} meshes; {len(missing)} missing; {manifest['triangleCount']} triangles; {len(model)} GLB bytes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, required=True, help="The audited 206-bone inventory JSON.")
    parser.add_argument("--partof", type=Path, required=True, help="Official BodyParts3D PART-OF ZIP.")
    parser.add_argument("--isa", type=Path, required=True, help="Official BodyParts3D IS-A ZIP.")
    parser.add_argument("--output", type=Path, default=Path("public/anatomy/skeleton"))
    args = parser.parse_args()
    build(args.inventory, args.partof, args.isa, args.output)


if __name__ == "__main__":
    main()
