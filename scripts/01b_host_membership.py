"""Step 1b: IDs of the star particles bound to each host (primary epochs).

Bozorgnia et al. (2019) compare dark matter with the stars *bound to the host*, excluding stars of
satellites. This step stores, for every primary epoch, the sorted ParticleIDs of the host-bound star
particles (recovered from the Subfind ordering of the snapshot, see ``dmtracers.membership``).

    python scripts/01b_host_membership.py --source <auriga dir or .zip> --out cache/membership
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from dmtracers.catalogue import choose_host  # noqa: E402
from dmtracers.io import open_source, read_group_catalogue  # noqa: E402
from dmtracers.membership import host_bound_ids  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", required=True)
    ap.add_argument("--out", default=str(ROOT / "cache" / "membership"))
    ap.add_argument("--config", default=str(ROOT / "config" / "hosts.json"))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    src = open_source(args.source)
    for h in json.loads(Path(args.config).read_text())["hosts"]:
        t0 = time.time()
        snap = h["primary_snap"]
        override = h.get("host_subhalo_override", {}).get(str(snap))
        host = choose_host(read_group_catalogue(src, h["halo"], snap), override)
        ids = host_bound_ids(src, h["halo"], snap, host, part_type=4)
        np.save(out / f"au{h['halo']:02d}_s{snap:03d}_host_star_ids.npy", ids)
        print(
            f"Au-{h['halo']:2d} snap {snap}: host subhalo {host}, {len(ids):,} bound star particles "
            f"({time.time() - t0:.0f} s)",
            flush=True,
        )


if __name__ == "__main__":
    main()
