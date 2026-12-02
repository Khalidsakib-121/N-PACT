"""Write or check RELEASE_MANIFEST.json: the SHA-256 of every file of the release (except the manifest itself) and one release digest.

  python -I -B tools/make_release_manifest.py            write RELEASE_MANIFEST.json (re-run after any change to the release)
  python -I -B tools/make_release_manifest.py --check    compare the files with RELEASE_MANIFEST.json; exit code 1 on any difference

Release digest = SHA-256 of the text "<sha256>  <path>\\n" over all files, sorted by path (forward slashes). It has no time stamp: the same
files always give the same digest. Not part of the release (as in .gitignore): outputs/, Python caches, .git/, and the generator fixtures that
scripts/_repo.py unpacks from their .gz copies on first use."""
import hashlib
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
NAME = "RELEASE_MANIFEST.json"
SKIP_DIRS = {"__pycache__", ".pytest_cache", ".git"}        # at any depth; outputs/ is skipped only at the top level (data/ has its own outputs folder)


def release_files():
    unpacked = {p[:-3] for p in (q.relative_to(REPO).as_posix() for q in (REPO / "npact/shared/fixtures/v3_generator").rglob("*.gz"))}
    for p in REPO.rglob("*"):
        rel = p.relative_to(REPO)
        if p.is_file() and rel.parts[0] != "outputs" and not SKIP_DIRS & set(rel.parts) and p.suffix != ".pyc" and rel.as_posix() not in unpacked | {NAME}:
            yield rel.as_posix(), p


def build():
    files = {r: hashlib.sha256(p.read_bytes()).hexdigest() for r, p in sorted(release_files())}
    digest = hashlib.sha256("".join(f"{h}  {r}\n" for r, h in files.items()).encode("utf-8")).hexdigest()
    return {"release": "N-PACT code and data", "version": (REPO / "VERSION").read_text(encoding="utf-8").strip(), "release_digest_sha256": digest,
            "n_files": len(files), "total_bytes": sum(p.stat().st_size for _, p in release_files()), "files": files}


def main():
    new = build(); path = REPO / NAME
    if "--check" not in sys.argv:
        path.write_text(json.dumps(new, indent=1) + "\n", encoding="utf-8", newline="\n")
        print(f"{NAME}: version {new['version']}, {new['n_files']} files, {new['total_bytes']:,} bytes\nrelease digest {new['release_digest_sha256']}"); return 0
    old = json.loads(path.read_text(encoding="utf-8")); a, b = old["files"], new["files"]
    bad = [("missing", r) for r in a if r not in b] + [("not in manifest", r) for r in b if r not in a] + [("changed", r) for r in a if r in b and a[r] != b[r]]
    for kind, r in bad:
        print(f"[FAIL] {kind}: {r}")
    ok = not bad and all(old[k] == new[k] for k in old)
    print(f"[{'PASS' if ok else 'FAIL'}] version {old['version']}, {new['n_files']} files, release digest {old['release_digest_sha256']}"
          + ("" if ok else f" (files on disk give {new['release_digest_sha256']})")); return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
