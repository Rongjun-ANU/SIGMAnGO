"""Lossless continuum sample counts for resolved Hα equivalent widths."""

import numpy as np

from . import quality_bytes


FIELD = "CONT_HA_NPIX"
KEY = "continuum_counts"
_DTYPES = {"int32": np.dtype("<i4"), "int64": np.dtype("<i8")}


def _validate(count, continuum, metadata):
    if (continuum.ndim != 2 or count.shape != continuum.shape or count.size == 0
            or count.dtype.name not in _DTYPES or count.dtype.name != metadata.get("count_dtype")
            or np.any(count < 0) or int(count.max()) != metadata.get("max_count")):
        raise ValueError("Invalid continuum sample counts")
    # A sampled continuum can be zero or negative even though EW is undefined.
    if not np.array_equal(count > 0, np.isfinite(continuum)):
        raise ValueError("Continuum sample counts disagree with CONT_HA_MEAN")


def encode(count, continuum, metadata):
    """Store the full spatial map in row-major order, including zeros outside bins."""
    _validate(count, continuum, metadata)
    raw = count.astype(_DTYPES[count.dtype.name], copy=False).tobytes(order="C")
    return dict(shape=list(count.shape), data_zlib_b64=quality_bytes.encode(raw))


def restore(continuum, metadata):
    """Bound decompression by the FITS grid and recover the original integer width."""
    payload = metadata.get(KEY)
    dtype = metadata.get("count_dtype")
    if (not isinstance(payload, dict) or payload.get("shape") != list(continuum.shape)
            or not isinstance(dtype, str) or dtype not in _DTYPES):
        raise ValueError("Invalid continuum count metadata")
    storage = _DTYPES[dtype]
    raw = quality_bytes.decode(payload.get("data_zlib_b64"), continuum.size * storage.itemsize,
                               "continuum count data")
    count = np.frombuffer(raw, dtype=storage).reshape(continuum.shape).astype(dtype, copy=False)
    _validate(count, continuum, metadata)
    count.flags.writeable = False
    return count
