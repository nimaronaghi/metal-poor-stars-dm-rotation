"""Readers for Auriga public-release snapshots and Subfind group catalogues.

Two storage layouts are supported through a common interface:

* :class:`DirectorySource` - the public-release directory tree
  ``<root>/halo_<N>/snapdir_<SSS>/snapshot_<SSS>.<i>.hdf5`` and
  ``<root>/halo_<N>/groups_<SSS>/fof_subhalo_tab_<SSS>.<i>.hdf5``;
* :class:`ZipSource` - the same tree stored inside a (deflate-compressed) ZIP
  archive. Each member is inflated into memory one file at a time and opened
  with h5py's file-object driver, so a 250 GB archive never has to be unpacked.
"""

from __future__ import annotations

import io
import re
import zipfile
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

import h5py
import numpy as np

_SNAP_RE = re.compile(r"halo_(\d+)/snapdir_(\d{3})/snapshot_\d{3}\.(\d+)\.hdf5$")
_GROUP_RE = re.compile(r"halo_(\d+)/groups_(\d{3})/fof_subhalo_tab_\d{3}\.(\d+)\.hdf5$")


def _check_contiguous(indices: list[int], where: str) -> None:
    """Chunk files must be numbered 0, 1, ..., n - 1 (a gap means a missing file)."""
    if indices and sorted(indices) != list(range(len(indices))):
        raise OSError(f"{where}: chunk numbers {sorted(indices)} are not contiguous from 0")


class _Source:
    """Abstract interface: list chunk names and open them as h5py files."""

    def snapshot_chunks(self, halo: int, snap: int) -> list[str]:
        raise NotImplementedError

    def group_chunks(self, halo: int, snap: int) -> list[str]:
        raise NotImplementedError

    @contextmanager
    def open(self, name: str) -> Iterator[h5py.File]:
        raise NotImplementedError
        yield  # pragma: no cover

    def available(self) -> dict[int, list[int]]:
        """Mapping halo -> sorted list of snapshot numbers with particle data."""
        raise NotImplementedError


class DirectorySource(_Source):
    """Auriga data stored as an ordinary directory tree."""

    def __init__(self, root: str | Path):
        self.root = Path(root)

    def _chunks(self, sub: str, pattern: str) -> list[str]:
        files = sorted(Path(self.root, sub).glob(pattern), key=lambda p: int(p.name.split(".")[-2]))
        _check_contiguous([int(p.name.split(".")[-2]) for p in files], sub)
        return [str(p) for p in files]

    def snapshot_chunks(self, halo, snap):
        return self._chunks(f"halo_{halo}/snapdir_{snap:03d}", f"snapshot_{snap:03d}.*.hdf5")

    def group_chunks(self, halo, snap):
        return self._chunks(f"halo_{halo}/groups_{snap:03d}", f"fof_subhalo_tab_{snap:03d}.*.hdf5")

    @contextmanager
    def open(self, name):
        with h5py.File(name, "r") as f:
            yield f

    def available(self):
        out: dict[int, list[int]] = {}
        for p in self.root.glob("halo_*/snapdir_*"):
            out.setdefault(int(p.parent.name.split("_")[1]), []).append(int(p.name.split("_")[1]))
        return {k: sorted(v) for k, v in sorted(out.items())}


class ZipSource(_Source):
    """Auriga data stored inside a ZIP archive (members inflated on demand)."""

    def __init__(self, path: str | Path, prefix: str = "Auriga/"):
        self.path = Path(path)
        self.prefix = prefix
        self._zip = zipfile.ZipFile(self.path)
        self._snap: dict[tuple[int, int], list[tuple[int, str]]] = {}
        self._group: dict[tuple[int, int], list[tuple[int, str]]] = {}
        for info in self._zip.infolist():
            name = info.filename
            if not name.startswith(prefix):
                continue
            m = _SNAP_RE.search(name)
            if m:
                self._snap.setdefault((int(m[1]), int(m[2])), []).append((int(m[3]), name))
                continue
            m = _GROUP_RE.search(name)
            if m:
                self._group.setdefault((int(m[1]), int(m[2])), []).append((int(m[3]), name))

    def snapshot_chunks(self, halo, snap):
        found = sorted(self._snap.get((halo, snap), []))
        _check_contiguous([i for i, _ in found], f"halo {halo} snapdir {snap}")
        return [n for _, n in found]

    def group_chunks(self, halo, snap):
        found = sorted(self._group.get((halo, snap), []))
        _check_contiguous([i for i, _ in found], f"halo {halo} groups {snap}")
        return [n for _, n in found]

    @contextmanager
    def open(self, name):
        buf = io.BytesIO(self._zip.read(name))
        try:
            with h5py.File(buf, "r") as f:
                yield f
        finally:
            buf.close()

    def available(self):
        out: dict[int, list[int]] = {}
        for halo, snap in self._snap:
            out.setdefault(halo, []).append(snap)
        return {k: sorted(v) for k, v in sorted(out.items())}


def open_source(path: str | Path, zip_prefix: str = "Auriga/") -> _Source:
    """Return a :class:`ZipSource` for ``*.zip`` paths (members under ``zip_prefix``), else a
    :class:`DirectorySource`."""
    path = Path(path)
    if path.suffix.lower() == ".zip":
        return ZipSource(path, prefix=zip_prefix)
    return DirectorySource(path)


def read_header(src: _Source, halo: int, snap: int) -> dict:
    """Snapshot header attributes as plain Python values."""
    chunks = src.snapshot_chunks(halo, snap)
    if not chunks:
        raise FileNotFoundError(f"no snapshot files for halo {halo} snapshot {snap}")
    with src.open(chunks[0]) as f:
        hdr = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in f["Header"].attrs.items()}
    if int(hdr["NumFilesPerSnapshot"]) != len(chunks):
        raise OSError(f"halo {halo} snap {snap}: {len(chunks)} chunks, header expects {hdr['NumFilesPerSnapshot']}")
    return hdr


GROUP_FIELDS = ("GroupFirstSub", "GroupPos", "Group_M_Crit200", "Group_R_Crit200", "GroupNsubs", "GroupLenType")
SUBHALO_FIELDS = (
    "SubhaloPos",
    "SubhaloVel",
    "SubhaloMass",
    "SubhaloMassType",
    "SubhaloGrNr",
    "SubhaloHalfmassRadType",
    "SubhaloVmax",
    "SubhaloLenType",
)


def read_group_catalogue(src: _Source, halo: int, snap: int) -> dict[str, np.ndarray]:
    """Concatenate the FoF/Subfind fields needed for host and satellite selection.

    The number of chunks and the concatenated group and subhalo counts are checked against the
    catalogue header, so a partially copied catalogue cannot silently shift Subfind indices.
    """
    chunks = src.group_chunks(halo, snap)
    if not chunks:
        raise FileNotFoundError(f"no group catalogue for halo {halo} snapshot {snap}")
    parts: dict[str, list[np.ndarray]] = {k: [] for k in GROUP_FIELDS + SUBHALO_FIELDS}
    header = None
    for name in chunks:
        with src.open(name) as f:
            if header is None:
                header = {k: v for k, v in f["Header"].attrs.items()}
            for k in GROUP_FIELDS:
                if "Group" in f and k in f["Group"]:
                    parts[k].append(f["Group"][k][:])
            for k in SUBHALO_FIELDS:
                if "Subhalo" in f and k in f["Subhalo"]:
                    parts[k].append(f["Subhalo"][k][:])
    if int(header["NumFiles"]) != len(chunks):
        raise OSError(f"halo {halo} snap {snap}: {len(chunks)} group chunks, header expects {header['NumFiles']}")
    out = {k: np.concatenate(v) for k, v in parts.items() if v}
    for fields, total in ((GROUP_FIELDS, "Ngroups_Total"), (SUBHALO_FIELDS, "Nsubgroups_Total")):
        for key in fields:
            n = len(out.get(key, ()))
            if n != int(header[total]):
                raise OSError(f"halo {halo} snap {snap}: {n} entries in {key}, header says {header[total]}")
    return out
