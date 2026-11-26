"""Reproduce the deposited cutoff computation with Python 3.8+."""
import argparse
import gzip
import hashlib
import json
import subprocess
import sys
import tarfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def digest(stream):
    hasher = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
        hasher.update(chunk)
    return hasher.hexdigest()


def check_digest(actual, expected, name):
    if actual != expected:
        raise SystemExit(f"SHA-256 mismatch for {name}: {actual}")


def check_upstream(path, source, prefix):
    with path.open("rb") as archive:
        check_digest(digest(archive), source["archive_sha256"], path)
    # Streaming tar reads only the selected member and does not extract files.
    with tarfile.open(path, "r|bz2") as archive:
        for member in archive:
            if member.name != source["member"]:
                continue
            if not member.isfile() or member.size != source["member_bytes"]:
                raise SystemExit(f"Unexpected archive member: {member.name}")
            with archive.extractfile(member) as table:
                head = table.read(len(prefix))
                if head != prefix:
                    raise SystemExit("The deposited input differs from the original table prefix")
                hasher = hashlib.sha256(head)
                for chunk in iter(lambda: table.read(1024 * 1024), b""):
                    hasher.update(chunk)
                check_digest(hasher.hexdigest(), source["member_sha256"], member.name)
            return
    raise SystemExit(f"Missing {source['member']} in {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path,
                        help="also verify a complete upstream twobillion.tar.bz2")
    args = parser.parse_args()
    cert = json.loads((HERE / "certificate.json").read_text(encoding="utf-8"))
    for filename, expected in cert["files_sha256"].items():
        with (ROOT / filename).open("rb") as file:
            check_digest(digest(file), expected, filename)
    with gzip.open(ROOT / cert["table_prefix"]["file"], "rb") as table:
        rows = table.read()
    check_digest(hashlib.sha256(rows).hexdigest(),
                 cert["table_prefix"]["sha256_including_sentinel"], "uncompressed input")
    if args.archive:
        check_upstream(args.archive, cert["source"], rows)
    run = subprocess.run(
        [sys.executable, str(HERE / "check_minimum_range.py"),
         str(cert["range"]["upper_exclusive"]), str(ROOT / cert["census"])],
        input=rows, stdout=subprocess.PIPE, check=True,
    )
    if run.stdout != (ROOT / cert["output"]).read_bytes():
        raise SystemExit("Computed output differs from the archived certificate")
    sys.stdout.buffer.write(run.stdout)


if __name__ == "__main__":
    main()
