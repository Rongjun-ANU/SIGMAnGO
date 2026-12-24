"""Compact, size-checked binary entries in native product manifests."""

import base64
import zlib


def encode(data):
    return base64.b64encode(zlib.compress(data)).decode("ascii")


def decode(encoded, size, label):
    if not isinstance(encoded, str):
        raise ValueError(f"Invalid {label}")
    decoder = zlib.decompressobj()
    try:
        data = decoder.decompress(base64.b64decode(encoded, validate=True), size + 1)
    except (ValueError, zlib.error) as exc:
        raise ValueError(f"Invalid {label}") from exc
    if len(data) != size or not decoder.eof or decoder.unused_data:
        raise ValueError(f"Invalid {label}")
    return data
