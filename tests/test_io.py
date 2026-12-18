"""Reading a synthetic, chunked Auriga-like release from a directory tree and from a ZIP archive."""

import json
import zipfile
from pathlib import Path

import h5py
import numpy as np
import pytest

from dmtracers.catalogue import check_catalogues
from dmtracers.io import DirectorySource, open_source, read_group_catalogue, read_header

HALO, SNAP = 6, 127
N_GROUPS, N_SUBS = 3, 5


def _full_catalogue():
    rng = np.random.default_rng(1)
    return {
        "Group": {
            "GroupFirstSub": np.array([0, 3, -1]),
            "GroupNsubs": np.array([3, 2, 0]),
            "GroupLenType": rng.integers(1, 100, (N_GROUPS, 6)),
            "GroupPos": rng.uniform(0, 100, (N_GROUPS, 3)),
            "Group_M_Crit200": rng.uniform(1, 100, N_GROUPS),
            "Group_R_Crit200": rng.uniform(1, 300, N_GROUPS),
        },
        "Subhalo": {
            "SubhaloPos": rng.uniform(0, 100, (N_SUBS, 3)),
            "SubhaloVel": rng.normal(0, 100, (N_SUBS, 3)),
            "SubhaloMass": rng.uniform(0, 10, N_SUBS),
            "SubhaloMassType": rng.uniform(0, 10, (N_SUBS, 6)),
            "SubhaloGrNr": np.array([0, 0, 0, 1, 1]),
            "SubhaloHalfmassRadType": rng.uniform(0, 10, (N_SUBS, 6)),
            "SubhaloVmax": rng.uniform(50, 250, N_SUBS),
            "SubhaloLenType": rng.integers(1, 30, (N_SUBS, 6)),
        },
    }


def _write_release(root, n_chunks=2):
    """Snapshot and group catalogue of one halo, each split into ``n_chunks`` HDF5 files."""
    snapdir = root / f"halo_{HALO}" / f"snapdir_{SNAP:03d}"
    groupdir = root / f"halo_{HALO}" / f"groups_{SNAP:03d}"
    snapdir.mkdir(parents=True)
    groupdir.mkdir(parents=True)
    full = _full_catalogue()
    split = {
        "Group": np.array_split(np.arange(N_GROUPS), n_chunks),
        "Subhalo": np.array_split(np.arange(N_SUBS), n_chunks),
    }
    for i in range(n_chunks):
        with h5py.File(snapdir / f"snapshot_{SNAP:03d}.{i}.hdf5", "w") as f:
            f.create_group("Header").attrs.update({"NumFilesPerSnapshot": n_chunks, "Time": 0.93, "BoxSize": 100.0})
        with h5py.File(groupdir / f"fof_subhalo_tab_{SNAP:03d}.{i}.hdf5", "w") as f:
            f.create_group("Header").attrs.update(
                {"NumFiles": n_chunks, "Ngroups_Total": N_GROUPS, "Nsubgroups_Total": N_SUBS}
            )
            for grp, fields in full.items():
                g = f.create_group(grp)
                for k, v in fields.items():
                    g[k] = v[split[grp][i]]
    return full


def test_group_catalogue_concatenates_chunks_in_order(tmp_path):
    full = _write_release(tmp_path, n_chunks=2)
    cat = read_group_catalogue(DirectorySource(tmp_path), HALO, SNAP)
    for grp in full.values():
        for k, v in grp.items():
            np.testing.assert_array_equal(cat[k], v)


def test_missing_group_chunk_is_rejected(tmp_path):
    _write_release(tmp_path, n_chunks=3)
    (tmp_path / f"halo_{HALO}" / f"groups_{SNAP:03d}" / f"fof_subhalo_tab_{SNAP:03d}.2.hdf5").unlink()
    with pytest.raises(OSError, match="group chunks"):
        read_group_catalogue(DirectorySource(tmp_path), HALO, SNAP)


def test_missing_snapshot_chunk_is_rejected(tmp_path):
    _write_release(tmp_path, n_chunks=2)
    (tmp_path / f"halo_{HALO}" / f"snapdir_{SNAP:03d}" / f"snapshot_{SNAP:03d}.1.hdf5").unlink()
    with pytest.raises(OSError, match="chunks"):
        read_header(DirectorySource(tmp_path), HALO, SNAP)


def test_zip_source_reads_the_same_catalogue(tmp_path):
    tree = tmp_path / "tree"
    full = _write_release(tree, n_chunks=2)
    archive = tmp_path / "release.zip"
    with zipfile.ZipFile(archive, "w") as z:
        for path in tree.rglob("*.hdf5"):
            z.write(path, "Auriga/" + path.relative_to(tree).as_posix())
    src = open_source(archive)
    assert src.available() == {HALO: [SNAP]}
    assert read_header(src, HALO, SNAP)["NumFilesPerSnapshot"] == 2
    cat = read_group_catalogue(src, HALO, SNAP)
    np.testing.assert_array_equal(cat["SubhaloLenType"], full["Subhalo"]["SubhaloLenType"])


def _fake_catalogue(path, halo, snap, host, first_sub=0, r_keep=25.0):
    meta = {"halo": halo, "snap": snap, "host_subhalo": host, "group_first_sub0": first_sub, "r_keep": r_keep}
    np.savez_compressed(path / f"au{halo:02d}_s{snap:03d}.npz", meta_json=np.array(json.dumps(meta)))


def test_catalogue_check_accepts_configured_hosts_and_rejects_stale_ones(tmp_path):
    hosts = [{"halo": 1, "snapshots": [83, 97], "host_subhalo_override": {"97": 349}}]
    _fake_catalogue(tmp_path, 1, 83, host=0)
    _fake_catalogue(tmp_path, 1, 97, host=349)
    _fake_catalogue(tmp_path, 2, 50, host=0)  # not configured: ignored
    paths = sorted(tmp_path.glob("*.npz"))
    assert [Path(p).name for p in check_catalogues(paths, hosts)] == [
        "au01_s083.npz",
        "au01_s097.npz",
    ]
    _fake_catalogue(tmp_path, 1, 97, host=0)  # built without the override
    with pytest.raises(RuntimeError, match="configuration says 349"):
        check_catalogues(sorted(tmp_path.glob("*.npz")), hosts)
    (tmp_path / "au01_s083.npz").unlink()
    with pytest.raises(RuntimeError, match="missing"):
        check_catalogues(sorted(tmp_path.glob("*.npz")), hosts)


def test_non_contiguous_chunk_numbers_are_rejected(tmp_path):
    _write_release(tmp_path, n_chunks=2)
    snapdir = tmp_path / f"halo_{HALO}" / f"snapdir_{SNAP:03d}"
    (snapdir / f"snapshot_{SNAP:03d}.1.hdf5").rename(snapdir / f"snapshot_{SNAP:03d}.7.hdf5")
    with pytest.raises(OSError, match="contiguous"):
        read_header(DirectorySource(tmp_path), HALO, SNAP)


def test_a_field_missing_from_one_chunk_is_rejected(tmp_path):
    _write_release(tmp_path, n_chunks=2)
    with h5py.File(tmp_path / f"halo_{HALO}" / f"groups_{SNAP:03d}" / f"fof_subhalo_tab_{SNAP:03d}.1.hdf5", "a") as f:
        del f["Subhalo"]["SubhaloVel"]
    with pytest.raises(OSError, match="SubhaloVel"):
        read_group_catalogue(DirectorySource(tmp_path), HALO, SNAP)


def test_catalogue_check_rejects_wrong_identity_and_ignores_temporary_files(tmp_path):
    hosts = [{"halo": 6, "snapshots": [121]}]
    meta = {"halo": 7, "snap": 102, "host_subhalo": 0, "group_first_sub0": 0, "r_keep": 25.0}
    np.savez_compressed(tmp_path / "au06_s121.npz", meta_json=np.array(json.dumps(meta)))
    with pytest.raises(RuntimeError, match="metadata says Au-7"):
        check_catalogues(sorted(tmp_path.glob("*.npz")), hosts)
    meta.update(halo=6, snap=121)
    np.savez_compressed(tmp_path / "au06_s121.npz", meta_json=np.array(json.dumps(meta)))
    np.savez_compressed(tmp_path / "au06_s121.tmp.npz", meta_json=np.array(json.dumps(meta | {"host_subhalo": 5})))
    assert [Path(p).name for p in check_catalogues(sorted(tmp_path.glob("*.npz")), hosts)] == ["au06_s121.npz"]
