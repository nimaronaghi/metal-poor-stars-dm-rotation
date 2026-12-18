"""Subfind membership of particles from the group ordering of Arepo snapshots.

Auriga snapshots are stored in Subfind order: for every particle type, the particles of FoF
group 0 come first, and inside a group the particles bound to each subhalo follow one another
in subhalo order, before the group's unbound "fuzz". The public release does not include the
``IDs`` block of the group files, so membership is recovered from this ordering: the particles
of type ``t`` bound to subhalo ``s`` of group ``g`` occupy the global index range

    [ sum_{g' < g} GroupLenType[g', t] + sum_{s' in g, s' < s} SubhaloLenType[s', t],
      ... + SubhaloLenType[s, t] ).
"""

from __future__ import annotations

import numpy as np


def subhalo_index_range(cat: dict[str, np.ndarray], subhalo: int, part_type: int) -> tuple[int, int]:
    """Global [start, stop) indices, in snapshot file order, of particles bound to ``subhalo``."""
    grp = int(cat["SubhaloGrNr"][subhalo])
    first = int(cat["GroupFirstSub"][grp])
    if first < 0 or subhalo < first:
        raise ValueError(f"subhalo {subhalo} is not ordered inside group {grp}")
    group_start = int(cat["GroupLenType"][:grp, part_type].sum())
    start = group_start + int(cat["SubhaloLenType"][first:subhalo, part_type].sum())
    stop = start + int(cat["SubhaloLenType"][subhalo, part_type])
    if stop - group_start > int(cat["GroupLenType"][grp, part_type]):
        raise ValueError("subhalo particles extend beyond their FoF group: catalogue is not Subfind-ordered")
    return start, stop


def host_bound_ids(src, halo: int, snap: int, host: int, part_type: int = 4) -> np.ndarray:
    """Sorted ParticleIDs of the particles of ``part_type`` bound to the host subhalo."""
    from .io import read_group_catalogue

    cat = read_group_catalogue(src, halo, snap)
    start, stop = subhalo_index_range(cat, host, part_type)
    ids = []
    for name in src.snapshot_chunks(halo, snap):
        with src.open(name) as f:
            key = f"PartType{part_type}"
            if key in f:
                ids.append(f[key]["ParticleIDs"][:])
    ids = np.concatenate(ids)
    if len(ids) < stop:
        raise OSError(f"halo {halo} snap {snap}: {len(ids)} type-{part_type} particles, the host range ends at {stop}")
    out = np.sort(ids[start:stop].astype(np.uint64))
    if len(out) != stop - start or np.any(out[1:] == out[:-1]):
        raise OSError(f"halo {halo} snap {snap}: host IDs are incomplete or not unique")
    return out
