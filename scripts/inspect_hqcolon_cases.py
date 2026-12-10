from hashlib import sha256
from pathlib import Path
import json
import sys
import numpy as np
from scipy import ndimage
from fetch_hqcolon_cases import decode_member


def read_mask(path, member):
    data = decode_member(path, member)
    marker = b"ElementDataFile = LOCAL\n"
    assert marker in data[:1024]
    cursor = data.index(marker) + len(marker)
    header = dict(line.split(" = ", 1) for line in data[:cursor].decode().splitlines())
    assert header["NDims"] == "3" and header["BinaryData"] == "True"
    assert header["ElementType"] == "MET_UCHAR" and header["CompressedData"] == "False"
    size_xyz = [int(s) for s in header["DimSize"].split()]
    metadata = {
        "sha256": sha256(data).hexdigest(),
        "sizeXYZ": size_xyz,
        "spacingMmXYZ": [float(s) for s in header["ElementSpacing"].split()],
        "originLpsMmXYZ": [float(s) for s in header["Offset"].split()],
        "directionLps": np.fromstring(header["TransformMatrix"], sep=" ").reshape(3, 3).T.tolist(),
        "anatomicalOrientation": header["AnatomicalOrientation"],
        "pixelType": header["ElementType"],
    }
    pixels = np.frombuffer(data, dtype=np.uint8, offset=cursor).reshape(size_xyz[::-1])
    assert pixels.max() == 1
    return pixels, metadata


def load_case(case, source, members):
    fill, fill_meta = read_mask(source / f"{case}-fill.deflate", members["fill"])
    gas, gas_meta = read_mask(source / f"{case}-gas.deflate", members["gas"])
    assert {k: v for k, v in fill_meta.items() if k != "sha256"} == {
        k: v for k, v in gas_meta.items() if k != "sha256"
    }
    union = np.logical_or(fill, gas)
    spans = []
    for axis in range(3):
        present = union.any(axis=tuple(i for i in range(3) if i != axis))
        occupied = np.flatnonzero(present)
        spans.append(slice(int(occupied[0]), int(occupied[-1]) + 1))
    offsets = np.array([span.start for span in spans])
    cropped = {k: v[tuple(spans)].astype(np.bool_) for k, v in {"fill": fill, "gas": gas}.items()}
    return cropped, offsets, {"fill": fill_meta, "gas": gas_meta}


def components(mask):
    labels, count = ndimage.label(mask, structure=np.ones((3, 3, 3), dtype=np.uint8))
    counts = np.bincount(labels.ravel())[1:]
    largest = np.sort(counts)[-5:][::-1]
    total = int(counts.sum())
    return {
        "voxelCount": total, "components26": count, "largestFiveVoxelCounts": largest.tolist(),
        "largestComponentFraction": float(largest[0] / total),
    }


def compare(cropped):
    both = int(np.count_nonzero(cropped["fill"] & cropped["gas"]))
    stats = {key: components(mask) for key, mask in cropped.items()}
    stats["sharedVoxels"] = both
    stats["fillOnlyVoxels"] = stats["fill"]["voxelCount"] - both
    stats["gasOnlyVoxels"] = stats["gas"]["voxelCount"] - both
    stats["fillOnlyFraction"] = stats["fillOnlyVoxels"] / stats["fill"]["voxelCount"]
    return stats


if __name__ == "__main__":
    source = Path(sys.argv[1])
    results = {}
    for case, members in json.loads((source / "members.json").read_bytes()).items():
        data, _, _ = load_case(case, source, members)
        results[case] = compare(data)
        print(case, results[case], flush=True)
    (source / "case-comparison.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
