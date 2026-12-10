"""Fetch checked members from the public HQColon ZIPs using HTTP byte ranges."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import re
import struct
from urllib.request import Request, urlopen
import zlib

ARCHIVES = {
    "fill": {"url": "https://osf.io/download/d4sc3/", "length": 214537517, "sha256": "99c0986b03291dbd0d4d973dc35bc5900e575fdb2f9ac9ea584381a5b12240bc"},
    "gas": {"url": "https://osf.io/download/y3ad2/", "length": 208576256, "sha256": "04bcb14aec9c4734756853f7c4b439b7de3c4a2ee30cedf482939a633cd4d840"},
}
METADATA_URL = "https://osf.io/download/8w6q7/"
METADATA_SHA256 = "158bd6b4551c07f60ba3d32c7702ef67165b03308a5e1b5fa9e943598dd77693"


def read_bytes(url, byte_range=None):
    headers = {"User-Agent": "HQColon anatomy atlas source fetch/1.0"}
    if byte_range:
        headers["Range"] = byte_range
    for attempt in range(3):
        try:
            with urlopen(Request(url, headers=headers), timeout=18) as response:
                if byte_range and response.status != 206:
                    raise ValueError(f"Expected partial response for {url}, got {response.status}")
                return response.read(), response.headers.get("Content-Range")
        except (OSError, ValueError):
            if attempt == 2:
                raise


def members(archive):
    tail, content_range = read_bytes(archive["url"], "bytes=-65536")
    start, end, total = map(int, re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", content_range).groups())
    assert total == archive["length"] and start == total - 65536 and end + 1 == total
    eocd = tail.rindex(b"PK\x05\x06")
    _, disk, central_disk, count_disk, count, size, offset, _ = struct.unpack_from("<4s4H2LH", tail, eocd)
    assert disk == central_disk == 0 and count_disk == count == 436
    assert offset >= start and offset + size == start + eocd
    cursor = offset - start
    rows = {}
    for _ in range(count):
        row = struct.unpack_from("<4s6H3L5H2L", tail, cursor)
        assert row[0] == b"PK\x01\x02"
        name_length, extra_length, comment_length = row[10:13]
        name = tail[cursor + 46:cursor + 46 + name_length].decode()
        if name.endswith(".mha"):
            assert row[4] == 8
            rows[Path(name).stem] = {
                "path": name, "crc32": f"{row[7]:08x}", "compressedBytes": row[8],
                "uncompressedBytes": row[9], "offset": row[-1],
            }
        cursor += 46 + name_length + extra_length + comment_length
    assert len(rows) == 435
    return rows


def fetch_case(directory, key, case, member):
    archive = ARCHIVES[key]
    start = member["offset"]
    end = start + 4096 + member["compressedBytes"] - 1
    local, received = read_bytes(archive["url"], f"bytes={start}-{end}")
    assert received == f"bytes {start}-{end}/{archive['length']}", received
    header = struct.unpack_from("<4s5H3L2H", local)
    assert header[0] == b"PK\x03\x04"
    name_length, extra_length = header[-2:]
    assert local[30:30 + name_length].decode() == member["path"]
    data_start = 30 + name_length + extra_length
    assert data_start <= 4096
    compressed = local[data_start:data_start + member["compressedBytes"]]
    assert len(compressed) == member["compressedBytes"]
    (directory / f"{case}-{key}.deflate").write_bytes(compressed)
    return {**member, **archive, "dataByteRange": [start + data_start, start + data_start + len(compressed) - 1]}


def decode_member(path, member):
    data = zlib.decompress(path.read_bytes(), -15)
    assert len(data) == member["uncompressedBytes"]
    assert f"{zlib.crc32(data):08x}" == member["crc32"]
    return data


if __name__ == "__main__":
    from hashlib import sha256
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("cases", nargs="+")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor() as pool:
        index = {key: pool.submit(members, archive) for key, archive in ARCHIVES.items()}
        meta = pool.submit(read_bytes, METADATA_URL)
        data = {(case, key): pool.submit(fetch_case, args.output, key, case, future.result()[case])
                for key, future in index.items() for case in args.cases}
        metadata = meta.result()[0]
        assert sha256(metadata).hexdigest() == METADATA_SHA256
        (args.output / "meta-data.json").write_bytes(metadata)
        result = {case: {key: data[case, key].result() for key in ARCHIVES} for case in args.cases}
    (args.output / "members.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    for case, sources in result.items():
        print(case, {key: (v["path"], v["compressedBytes"]) for key, v in sources.items()}, flush=True)
