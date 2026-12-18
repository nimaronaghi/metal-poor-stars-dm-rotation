"""Step 1: reduce Auriga snapshots to compact per-host particle catalogues.

Examples
--------
Primary epochs only, data inside the release ZIP, three worker processes::

    python scripts/01_extract_catalogues.py --source /path/Nassim_Simulation_Downloads.zip \
        --out cache/catalogues --epochs primary --workers 3

Every locally available epoch from an unpacked public-release tree::

    python scripts/01_extract_catalogues.py --source /path/auriga_public --epochs all
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dmtracers.catalogue import catalogue_meta, extract_catalogue, save_catalogue  # noqa: E402
from dmtracers.io import open_source  # noqa: E402


def _work(source: str, halo: int, snap: int, out: str, r_keep: float, host: int | None, force: bool = False) -> str:
    path = Path(out) / f"au{halo:02d}_s{snap:03d}.npz"
    if path.exists() and not force:
        meta = catalogue_meta(path)
        want = int(host) if host is not None else int(meta["group_first_sub0"])
        same = (int(meta["halo"]), int(meta["snap"])) == (halo, snap) and int(meta["host_subhalo"]) == want
        if same and abs(float(meta["r_keep"]) - r_keep) < 1e-9:
            return f"Au-{halo:2d} snap {snap:3d}: exists and matches the configuration, skipped"
        # built with another host or aperture: rebuild
    src = open_source(source)
    t0 = time.time()
    cat = extract_catalogue(src, halo, snap, r_keep=r_keep, host_subhalo=host)
    save_catalogue(cat, path)
    meta = json.loads(str(cat["meta_json"]))
    return (
        f"Au-{halo:2d} snap {snap:3d}: host sub {meta['host_subhalo']} (GroupFirstSub0 {meta['group_first_sub0']}), "
        f"N_dm {len(cat['dm_pos']):,} N_star {len(cat['star_pos']):,}, {time.time() - t0:.0f} s"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True, help="Auriga ZIP archive or unpacked public-release directory")
    ap.add_argument("--out", default=str(ROOT / "cache" / "catalogues"))
    ap.add_argument("--config", default=str(ROOT / "config" / "hosts.json"))
    ap.add_argument("--epochs", choices=("primary", "all"), default="primary")
    ap.add_argument("--halos", type=int, nargs="*", help="restrict to these halo numbers")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--r-keep", type=float, default=25.0)
    ap.add_argument("--force", action="store_true", help="rebuild catalogues that already exist")
    args = ap.parse_args()

    hosts = json.loads(Path(args.config).read_text())["hosts"]
    jobs = []
    for h in hosts:
        if args.halos and h["halo"] not in args.halos:
            continue
        snaps = [h["primary_snap"]] if args.epochs == "primary" else h["snapshots"]
        over = h.get("host_subhalo_override", {})
        jobs += [(h["halo"], s, over.get(str(s))) for s in snaps]
    # Primary epochs first so the headline analysis can start early.
    prim = {(h["halo"], h["primary_snap"]) for h in hosts}
    jobs.sort(key=lambda j: ((j[0], j[1]) not in prim, j[0], j[1]))
    print(f"{len(jobs)} catalogues to build with {args.workers} workers", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(_work, args.source, h, s, args.out, args.r_keep, o, args.force): (h, s) for h, s, o in jobs}
        for fut in as_completed(futs):
            print(fut.result(), f"[{time.time() - t0:.0f} s elapsed]", flush=True)


if __name__ == "__main__":
    main()
