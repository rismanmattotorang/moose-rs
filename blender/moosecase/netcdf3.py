# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Classic NetCDF container (CDF-1, CDF-2 and CDF-5), read and written with numpy only.

moose-rs reads and writes Exodus II on this container (``crates/mrs-io``), so neither the
NetCDF C library nor HDF5 is needed. The layout is the one documented in the NetCDF user
guide ("classic format specification"). Files based on HDF5 (NetCDF-4) are refused with a
message that says so.
"""

from __future__ import annotations

import struct
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

_DIM, _VAR, _ATT = 0x0A, 0x0B, 0x0C
#: NetCDF type code -> numpy big-endian type
_TYPES = {
    1: np.dtype(">i1"),
    2: np.dtype("S1"),
    3: np.dtype(">i2"),
    4: np.dtype(">i4"),
    5: np.dtype(">f4"),
    6: np.dtype(">f8"),
    7: np.dtype(">u1"),
    8: np.dtype(">u2"),
    9: np.dtype(">u4"),
    10: np.dtype(">i8"),
    11: np.dtype(">u8"),
}
_MAX_HEADER_ITEMS = 1_000_000


class NetcdfError(ValueError):
    """The bytes are not a classic NetCDF file this module can read."""


@dataclass
class Variable:
    name: str
    dims: tuple[str, ...]
    data: np.ndarray
    atts: dict[str, object] = field(default_factory=dict)
    record: bool = False


@dataclass
class File:
    dims: dict[str, int] = field(default_factory=dict)
    atts: dict[str, object] = field(default_factory=dict)
    vars: dict[str, Variable] = field(default_factory=dict)
    record_dim: str | None = None
    n_records: int = 0


def _pad(n: int) -> int:
    return (4 - n % 4) % 4


class _Cursor:
    def __init__(self, b: bytes, wide: bool):
        self.b, self.at, self.wide = b, 0, wide

    def take(self, n: int) -> bytes:
        if n < 0 or self.at + n > len(self.b):
            raise NetcdfError("the header ends before its contents")
        out = self.b[self.at : self.at + n]
        self.at += n
        return out

    def i32(self) -> int:
        return struct.unpack(">i", self.take(4))[0]

    def count(self) -> int:
        """A count: 64 bits in CDF-5, 32 bits otherwise."""
        n = struct.unpack(">q", self.take(8))[0] if self.wide else self.i32()
        if n < 0:
            raise NetcdfError("negative count")
        return n

    def name(self) -> str:
        n = self.count()
        s = self.take(n)
        self.take(_pad(n))
        return s.decode("utf-8", "replace")

    def values(self, code: int, n: int):
        t = _TYPES.get(code)
        if t is None:
            raise NetcdfError(f"unknown type {code}")
        raw = self.take(n * t.itemsize)
        self.take(_pad(n * t.itemsize))
        if code == 2:
            return raw.rstrip(b"\0").decode("utf-8", "replace")
        return np.frombuffer(raw, dtype=t).astype(t.newbyteorder("="))

    def atts(self) -> dict[str, object]:
        tag, n = self.i32(), self.count()
        if tag not in (0, _ATT) or (tag == 0 and n != 0) or n > _MAX_HEADER_ITEMS:
            raise NetcdfError("bad attribute list")
        out = {}
        for _ in range(n):
            name = self.name()
            code = self.i32()
            out[name] = self.values(code, self.count())
        return out


def read(path: str | Path) -> File:
    """Reads a whole file into memory."""
    return loads(Path(path).read_bytes())


def loads(b: bytes) -> File:
    if b[:4] == b"\x89HDF":
        raise NetcdfError(
            "this is a NetCDF-4 (HDF5) file; only the classic container is read. "
            "Convert it with 'nccopy -k classic' or write it with moose-rs"
        )
    if b[:3] != b"CDF" or len(b) < 4 or b[3] not in (1, 2, 5):
        raise NetcdfError("not a classic NetCDF file (wrong magic number)")
    version = b[3]
    c = _Cursor(b, wide=version == 5)
    c.take(4)
    numrecs = c.count()
    streaming = numrecs == (0xFFFFFFFFFFFFFFFF if c.wide else 0xFFFFFFFF) or numrecs < 0
    f = File()
    tag, n = c.i32(), c.count()
    if tag not in (0, _DIM) or n > _MAX_HEADER_ITEMS:
        raise NetcdfError("bad dimension list")
    dim_names, dim_sizes = [], []
    for _ in range(n):
        name, size = c.name(), c.count()
        dim_names.append(name)
        dim_sizes.append(size)
        if size == 0:
            f.record_dim = name
    f.atts = c.atts()
    tag, n = c.i32(), c.count()
    if tag not in (0, _VAR) or n > _MAX_HEADER_ITEMS:
        raise NetcdfError("bad variable list")
    heads = []
    for _ in range(n):
        name = c.name()
        nd = c.count()
        if nd > 1024:
            raise NetcdfError("too many dimensions")
        ids = [c.count() for _ in range(nd)]
        if any(i >= len(dim_names) for i in ids):
            raise NetcdfError(f"variable '{name}' uses a dimension that does not exist")
        atts = c.atts()
        code = c.i32()
        if code not in _TYPES:
            raise NetcdfError(f"variable '{name}' has unknown type {code}")
        c.count()  # vsize: recomputed, because it is wrong for large variables
        begin = struct.unpack(">q", c.take(8))[0] if version != 1 else c.i32()
        heads.append((name, ids, atts, code, begin))
    rec_id = dim_names.index(f.record_dim) if f.record_dim is not None else -1

    def fixed_shape(ids):
        return [dim_sizes[i] for i in ids if i != rec_id]

    def slab(ids, code):
        n = int(np.prod(fixed_shape(ids), dtype=np.int64)) * _TYPES[code].itemsize
        return n

    rec_vars = [h for h in heads if h[1] and h[1][0] == rec_id]
    recsize = sum(slab(h[1], h[3]) + _pad(slab(h[1], h[3])) for h in rec_vars)
    if len(rec_vars) == 1:
        recsize = slab(rec_vars[0][1], rec_vars[0][3])
    if rec_vars and streaming:
        first = min(h[4] for h in rec_vars)
        numrecs = (len(b) - first) // recsize if recsize else 0
    f.n_records = numrecs if rec_vars else 0
    if f.record_dim is not None:
        dim_sizes[rec_id] = f.n_records
    f.dims = dict(zip(dim_names, dim_sizes))
    for name, ids, atts, code, begin in heads:
        t = _TYPES[code]
        shape = fixed_shape(ids)
        is_rec = bool(ids) and ids[0] == rec_id
        n = int(np.prod(shape, dtype=np.int64))
        if begin < 0:
            raise NetcdfError(f"variable '{name}' begins before the file")
        if is_rec:
            end = begin + (f.n_records - 1) * recsize + n * t.itemsize if f.n_records else begin
            if end > len(b):
                raise NetcdfError(f"variable '{name}' ends after the file")
            if f.n_records == 0:
                data = np.zeros([0] + shape, dtype=t)
            elif recsize % t.itemsize == 0 and begin % 1 == 0:
                data = np.ndarray(
                    (f.n_records, n),
                    dtype=t,
                    buffer=b,
                    offset=begin,
                    strides=(recsize, t.itemsize),
                ).reshape([f.n_records] + shape)
            else:
                rows = [
                    np.frombuffer(b, dtype=t, count=n, offset=begin + r * recsize)
                    for r in range(f.n_records)
                ]
                data = np.stack(rows).reshape([f.n_records] + shape)
        else:
            if begin + n * t.itemsize > len(b):
                raise NetcdfError(f"variable '{name}' ends after the file")
            data = np.frombuffer(b, dtype=t, count=n, offset=begin).reshape(shape)
        if code != 2:
            data = data.astype(t.newbyteorder("="))
        f.vars[name] = Variable(name, tuple(dim_names[i] for i in ids), data, atts, is_rec)
    return f


def strings(v: Variable) -> list[str]:
    """Rows of a character variable as strings, cut at the first zero byte."""
    a = v.data
    if a.ndim == 1:
        a = a.reshape(1, -1)
    out = []
    for row in a.reshape(a.shape[0], -1):
        raw = row.tobytes().split(b"\0", 1)[0]
        out.append(raw.decode("utf-8", "replace").rstrip())
    return out


# --------------------------------------------------------------------------------------------
# writing (CDF-2, no records are written: the files made here are meshes)


def _name(s: str) -> bytes:
    b = s.encode()
    return struct.pack(">i", len(b)) + b + b"\0" * _pad(len(b))


def _code(a: np.ndarray) -> int:
    k = a.dtype.kind
    if k == "S":
        return 2
    if k in "iu":
        return 4
    if k == "f":
        return 6
    raise NetcdfError(f"cannot write data of type {a.dtype}")


def _att_list(atts: dict[str, object]) -> bytes:
    if not atts:
        return struct.pack(">ii", 0, 0)
    out = struct.pack(">ii", _ATT, len(atts))
    for k, v in atts.items():
        out += _name(k)
        if isinstance(v, str):
            raw = v.encode()
            out += struct.pack(">ii", 2, len(raw)) + raw + b"\0" * _pad(len(raw))
        else:
            a = np.atleast_1d(np.asarray(v))
            code = _code(a)
            raw = a.astype(_TYPES[code]).tobytes()
            out += struct.pack(">ii", code, a.size) + raw + b"\0" * _pad(len(raw))
    return out


def dumps(f: File) -> bytes:
    """Serialises `f` as CDF-2. The record dimension, if any, is written with no records."""
    dim_ids = {n: i for i, n in enumerate(f.dims)}
    head = b"CDF\x02" + struct.pack(">i", 0)
    if f.dims:
        head += struct.pack(">ii", _DIM, len(f.dims))
        for n, size in f.dims.items():
            head += _name(n) + struct.pack(">i", 0 if n == f.record_dim else size)
    else:
        head += struct.pack(">ii", 0, 0)
    head += _att_list(f.atts)
    entries = []
    for v in f.vars.values():
        code = _code(v.data)
        is_rec = bool(v.dims) and v.dims[0] == f.record_dim
        want = tuple(f.dims[d] for d in v.dims[1 if is_rec else 0 :])
        if is_rec:
            # no record is written; vsize is the size of one record of the variable
            raw = b""
            vsize = int(np.prod(want, dtype=np.int64)) * _TYPES[code].itemsize
        else:
            if tuple(v.data.shape) != want:
                raise NetcdfError(f"variable '{v.name}' has shape {v.data.shape}, not {want}")
            raw = v.data.astype(_TYPES[code]).tobytes() if code != 2 else v.data.tobytes()
            vsize = len(raw)
        e = _name(v.name) + struct.pack(">i", len(v.dims))
        e += b"".join(struct.pack(">i", dim_ids[d]) for d in v.dims)
        e += _att_list(v.atts) + struct.pack(">i", code)
        vsize += _pad(vsize)
        if vsize >= 2**31:
            raise NetcdfError(f"variable '{v.name}' is larger than 2 GiB")
        entries.append((e, vsize, raw, is_rec))
    head += struct.pack(">ii", _VAR if entries else 0, len(entries))
    at = len(head) + sum(len(e) + 4 + 8 for e, _, _, _ in entries)
    begins = [0] * len(entries)
    body = []
    # the variables with records begin after all others
    for rec in (False, True):
        for k, (e, vsize, raw, is_rec) in enumerate(entries):
            if is_rec == rec:
                begins[k] = at
                if not rec:
                    body.append(raw + b"\0" * (vsize - len(raw)))
                    at += vsize
    for k, (e, vsize, _, _) in enumerate(entries):
        head += e + struct.pack(">i", vsize) + struct.pack(">q", begins[k])
    return head + b"".join(body)


def write(path: str | Path, f: File) -> None:
    Path(path).write_bytes(dumps(f))
