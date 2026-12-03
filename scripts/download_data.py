"""Download the missing data sources and write data/MANIFEST.tsv.

Usage (from the repository root):
    python scripts/download_data.py              # fetch what is missing, then manifest
    python scripts/download_data.py --manifest-only

Files already present are never overwritten: the versions frozen at the start
of the project stay the reference. The manifest records, for every file, its
size, SHA-256 and the version line found in its header.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as dt
import hashlib
import re
import shutil
import ssl
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
USER_AGENT = "data-leakage-student-project/1.0 (python urllib)"
TIMEOUT = 120


def fetch(url: str, dest: Path) -> int:
    """Download url to dest atomically; return the number of bytes written.

    If Python's OpenSSL rejects the server certificate chain, the download is
    retried with curl, which on Windows validates against the system store.
    Certificate verification is never disabled.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=TIMEOUT) as resp, open(tmp, "wb") as out:
            while chunk := resp.read(1 << 20):
                out.write(chunk)
    except urllib.error.URLError as exc:
        if not isinstance(exc.reason, ssl.SSLCertVerificationError) or not shutil.which("curl"):
            raise
        print(f"  python TLS check failed for {url} ({exc.reason.verify_message}); retrying with curl")
        subprocess.run(["curl", "-fsSL", "--max-time", str(TIMEOUT * 5), "-A", USER_AGENT,
                        "-o", str(tmp), url], check=True)
    tmp.replace(dest)
    return dest.stat().st_size


def fetch_if_missing(url: str, dest: Path) -> str:
    if dest.exists():
        return f"present  {dest.relative_to(ROOT)}"
    n = fetch(url, dest)
    return f"fetched  {dest.relative_to(ROOT)} ({n:,} bytes)"


def list_gocam_files(listing_url: str) -> list[str]:
    req = urllib.request.Request(listing_url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        html = resp.read().decode("utf-8", "replace")
    return sorted(set(re.findall(r'href="[^"]*/([0-9A-Za-z_.-]+\.json)"', html)))


def download_gocam(src: dict) -> None:
    base = ROOT / src["local"]
    json_url = src["url"].rstrip("/") + "/"
    names = list_gocam_files(json_url)
    print(f"GO-CAM listing: {len(names)} model files")
    todo = [n for n in names if not (base / "json" / n).exists()]
    with cf.ThreadPoolExecutor(max_workers=8) as pool:
        futures = {pool.submit(fetch, json_url + n, base / "json" / n): n for n in todo}
        failed = []
        for i, fut in enumerate(cf.as_completed(futures), 1):
            try:
                fut.result()
            except Exception as exc:  # report every failure, never hide one
                failed.append((futures[fut], repr(exc)))
            if i % 250 == 0:
                print(f"  {i}/{len(todo)}")
    if failed:
        print(f"GO-CAM: {len(failed)} files failed:", *failed[:10], sep="\n  ")
    # the listing itself is kept so that the exact set of models is documented
    (base / "json_listing.txt").write_text("\n".join(names) + "\n", encoding="utf-8")
    idx_url = src["index_url"].rstrip("/") + "/"
    for name in ["contributor_index.json", "entity_index.json", "evidence_index.json",
                 "provided_by_index.json", "source_index.json", "taxon_index.json"]:
        print(fetch_if_missing(idx_url + name, base / "index-json" / name))
    print(fetch_if_missing("https://current.geneontology.org/metadata/release-date.json",
                           base / "release-date.json"))


HEADER_KEYS = ("gaf-version", "generated-by", "date-generated", "Project-release",
               "go-version", "format-version", "data-version")


def header_version(path: Path) -> str:
    """Return the version-bearing header lines of a text file (gz or not)."""
    import gzip

    opener = gzip.open if path.suffix == ".gz" else open
    found = []
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            for _, line in zip(range(40), fh):
                line = line.strip().lstrip("!")
                key = line.split(":", 1)[0].strip()
                if key in HEADER_KEYS:
                    found.append(line)
    except OSError:
        return ""
    return " | ".join(found)


def digests(path: Path) -> tuple[str, str, str]:
    """Return (md5, sha256, sha256 after CRLF->LF normalisation) of a file.

    The third digest makes text files comparable across operating systems
    (git core.autocrlf rewrites line endings on Windows checkouts).
    """
    md5, sha, sha_lf = hashlib.md5(), hashlib.sha256(), hashlib.sha256()
    pending_cr = False
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            md5.update(chunk)
            sha.update(chunk)
            if pending_cr:
                chunk = b"\r" + chunk
            pending_cr = chunk.endswith(b"\r")
            if pending_cr:
                chunk = chunk[:-1]
            sha_lf.update(chunk.replace(b"\r\n", b"\n"))
    if pending_cr:
        sha_lf.update(b"\r")
    return md5.hexdigest(), sha.hexdigest(), sha_lf.hexdigest()


def write_manifest(cfg: dict) -> None:
    rows = ["source\tpath\tbytes\tmd5\tsha256\tsha256_lf_normalised\tversion_in_header\taccessed"]
    for key, src in cfg["sources"].items():
        paths: list[Path] = []
        local = src.get("local")
        if local and (ROOT / local).is_dir():
            # one aggregated line for a directory of many files (GO-CAM)
            files = sorted(p for p in (ROOT / local).rglob("*") if p.is_file())
            h = hashlib.sha256()
            total = 0
            for p in files:
                h.update(p.relative_to(ROOT / local).as_posix().encode())
                h.update(digests(p)[1].encode())
                total += p.stat().st_size
            # md5 left empty: the sha256 is a digest of (relative path, file sha256) pairs
            rows.append(f"{key}\t{local}/ ({len(files)} files)\t{total}\t\t{h.hexdigest()}"
                        f"\t\t\t{src.get('accessed') or ''}")
            continue
        if local:
            paths.append(ROOT / local)
        paths += [ROOT / p for p in src.get("files", [])]
        for p in paths:
            rel = p.relative_to(ROOT).as_posix()
            if not p.exists():
                rows.append(f"{key}\t{rel}\tMISSING\t\t\t\t\t")
                continue
            is_text = p.suffix in {".obo", ".txt", ".csv", ".yaml", ".tsv"}
            md5, sha, sha_lf = digests(p)
            rows.append("\t".join([
                key, rel, str(p.stat().st_size), md5, sha,
                sha_lf if is_text else "",
                header_version(p), str(src.get("accessed") or ""),
            ]))
    out = ROOT / cfg["data_dir"] / "MANIFEST.tsv"
    out.write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(f"manifest written: {out.relative_to(ROOT)} "
          f"({dt.datetime.now().isoformat(timespec='seconds')})")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default=ROOT / "config" / "data_sources.yaml", type=Path)
    ap.add_argument("--manifest-only", action="store_true")
    args = ap.parse_args()
    cfg = yaml.safe_load(args.config.read_text(encoding="utf-8"))

    if not args.manifest_only:
        for key, src in cfg["sources"].items():
            if key == "gocam_json":
                download_gocam(src)
            elif key == "pathbank":
                missing = [f for f in src["files"] if not (ROOT / f).exists()]
                if missing:
                    print("pathbank: manual download required ->", src["url"])
                    print("  missing:", *missing)
            else:
                try:
                    print(fetch_if_missing(src["url"], ROOT / src["local"]))
                except Exception as exc:
                    print(f"FAILED   {key}: {exc!r}", file=sys.stderr)
    write_manifest(cfg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
