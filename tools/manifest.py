"""SHA-256 manifest of the shipped derived data and results.

    python tools/manifest.py           # write MANIFEST.sha256
    python tools/manifest.py --check   # verify the files against it (exit status 1 on any mismatch)

Text files are hashed with LF line endings so that the manifest does not depend on the platform's
checkout (the repository stores text with LF, see .gitattributes).
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FOLDERS = ("data/derived", "results")
TEXT = {".csv", ".json", ".md", ".txt"}
MANIFEST = ROOT / "MANIFEST.sha256"


def digest(path: Path) -> str:
    data = path.read_bytes()
    if path.suffix in TEXT:
        data = data.replace(b"\r\n", b"\n")
    return hashlib.sha256(data).hexdigest()


def files() -> list[Path]:
    return sorted(p for folder in FOLDERS for p in (ROOT / folder).rglob("*") if p.is_file())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    current = {p.relative_to(ROOT).as_posix(): digest(p) for p in files()}
    if not args.check:
        MANIFEST.write_text("".join(f"{h}  {name}\n" for name, h in current.items()), encoding="utf-8", newline="\n")
        print(f"wrote {MANIFEST.name} ({len(current)} files)")
        return
    recorded = dict(line.split("  ", 1)[::-1] for line in MANIFEST.read_text(encoding="utf-8").splitlines() if line)
    bad = [n for n in sorted(set(recorded) | set(current)) if recorded.get(n) != current.get(n)]
    if bad:
        print("files differ from MANIFEST.sha256:\n  " + "\n  ".join(bad))
        sys.exit(1)
    print(f"all {len(current)} files match MANIFEST.sha256")


if __name__ == "__main__":
    main()
