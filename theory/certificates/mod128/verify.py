"""Verify the real row and column Gram congruences from XZ-compressed sign rows."""

import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path

DIRECTORY = Path(__file__).resolve().parent


def check_gram(lines, n, modulus, side):
    peak = 0
    pairs = 0
    for i, line in enumerate(lines):
        for j, other in enumerate(lines[:i]):
            dot = n - 2 * (line ^ other).bit_count()
            if dot % modulus:
                raise ValueError(f"{side} {j} and {i} have inner product {dot}")
            peak = max(peak, abs(dot))
        pairs += i
    if pairs != n * (n - 1) // 2:
        raise ValueError(f"incomplete {side} count")
    return pairs, peak


def verify(n, modulus, record):
    packed_file = DIRECTORY / record["file"]
    compressed = packed_file.read_bytes()
    if (len(compressed) != record["compressed_bytes"]
            or sha256(compressed).hexdigest() != record["sha256_xz"]):
        raise ValueError(f"compressed file checksum failed for order {n}")
    packed = lzma.decompress(compressed, format=lzma.FORMAT_XZ)
    width = (n + 7) // 8
    if len(packed) != n * width or sha256(packed).hexdigest() != record["sha256_packed_rows"]:
        raise ValueError(f"packed row length or checksum failed for order {n}")

    expansion = [bytes(1 if (value >> j) & 1 else 255 for j in range(8))
                 for value in range(256)]
    dense_digest = sha256()
    rows = []
    for i in range(n):
        row = packed[i * width:(i + 1) * width]
        bits = int.from_bytes(row, "little")
        if bits.bit_length() > n:
            raise ValueError(f"nonzero padding in row {i}")
        rows.append(bits)
        dense_digest.update(b"".join(expansion[value] for value in row)[:n])
    if dense_digest.hexdigest() != record["sha256_signed_int8"]:
        raise ValueError(f"signed row-major checksum failed for order {n}")

    # Extract the same bit from every row. Reversing that vertical string
    # assigns bit i of each new integer to row i of the original matrix.
    bit_tables = [bytes(48 + ((value >> j) & 1) for value in range(256))
                  for j in range(8)]
    columns = []
    for byte_index in range(width):
        vertical = packed[byte_index::width][::-1]
        for j in range(min(8, n - 8 * byte_index)):
            columns.append(int(vertical.translate(bit_tables[j]), 2))
    row_pairs, row_peak = check_gram(rows, n, modulus, "rows")
    col_pairs, col_peak = check_gram(columns, n, modulus, "columns")
    return {
        "order": n,
        "modulus": modulus,
        "row_pairs": row_pairs,
        "column_pairs": col_pairs,
        "total_pairs": row_pairs + col_pairs,
        "row_peak": row_peak,
        "column_peak": col_peak,
        "sha256_signed_int8": dense_digest.hexdigest(),
    }


def main():
    manifest = json.loads((DIRECTORY / "manifest.json").read_text(encoding="utf-8"))
    if manifest["format"] != "packed-sign-rows-v1" or manifest["modulus"] != 128:
        raise ValueError("unexpected certificate format or modulus")
    matrices = manifest["matrices"]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orders", type=int, nargs="*", help="orders to verify, default all")
    args = parser.parse_args()
    orders = args.orders or sorted(map(int, matrices))
    for n in orders:
        if str(n) not in matrices:
            parser.error(f"unregistered order {n}")
        print(json.dumps(verify(n, 128, matrices[str(n)])), flush=True)


if __name__ == "__main__":
    main()
