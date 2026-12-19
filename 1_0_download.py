"""Step 1.0: check or download raw datasets into data/raw/."""

from __future__ import annotations

import argparse
import shutil
import zipfile
from pathlib import Path

import requests

import config as cfg

HEADERS = {"User-Agent": "Mozilla/5.0"}


def download_file(
    urls: str | tuple[str, ...],
    dest: Path,
    force: bool = False,
    timeout: int = 120,
) -> Path:
    """Stream a remote file to dest atomically, skipping if already present."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return dest

    url_list = (urls,) if isinstance(urls, str) else urls
    cfg.ensure_dirs(dest.parent)
    tmp = dest.with_suffix(dest.suffix + ".part")

    last_err: Exception | None = None
    for url in url_list:
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=timeout) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1 << 20):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink()

    raise RuntimeError(f"Failed to download {dest.name} from {url_list}: {last_err}")


def extract_from_zip(
    zip_path: Path,
    dest: Path,
    match_substr: str,
    force: bool = False,
) -> Path:
    """Extract the first zip member whose name contains match_substr to dest."""
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return dest

    zip_path = Path(zip_path)
    if not zip_path.exists():
        raise FileNotFoundError(f"Archive not found: {zip_path}")

    with zipfile.ZipFile(zip_path, "r") as zf:
        matches = [name for name in zf.namelist() if match_substr in name and not name.endswith("/")]
        if not matches:
            raise FileNotFoundError(f"No entry matching {match_substr!r} in {zip_path}")
        member = matches[0]
        cfg.ensure_dirs(dest.parent)
        tmp = dest.with_suffix(dest.suffix + ".part")
        with zf.open(member) as src, tmp.open("wb") as out:
            shutil.copyfileobj(src, out)
        tmp.replace(dest)

    return dest


def ensure_biogrid(force: bool = False) -> Path:
    """Ensure the human BioGRID tab3 file is available locally."""
    if cfg.BIOGRID_HUMAN_FILE.exists() and cfg.BIOGRID_HUMAN_FILE.stat().st_size > 0 and not force:
        return cfg.BIOGRID_HUMAN_FILE
    download_file(cfg.BIOGRID_ZIP_URL, cfg.BIOGRID_ZIP_FILE, force=force)
    return extract_from_zip(
        cfg.BIOGRID_ZIP_FILE,
        cfg.BIOGRID_HUMAN_FILE,
        f"Homo_sapiens-{cfg.BIOGRID_RELEASE}.tab3.txt",
        force=force,
    )


def ensure_reactome_fi(force: bool = False) -> Path:
    """Ensure the Reactome FI interaction file is available locally."""
    if cfg.REACTOME_FI_FILE.exists() and cfg.REACTOME_FI_FILE.stat().st_size > 0 and not force:
        return cfg.REACTOME_FI_FILE
    download_file(cfg.REACTOME_FI_URLS, cfg.REACTOME_FI_ZIP, force=force)
    return extract_from_zip(
        cfg.REACTOME_FI_ZIP,
        cfg.REACTOME_FI_FILE,
        cfg.REACTOME_FI_FILE.name,
        force=force,
    )


def ensure_reactome_gmt(force: bool = False) -> Path:
    """Ensure ReactomePathways.gmt.zip is available locally."""
    return download_file(cfg.REACTOME_GMT_URL, cfg.REACTOME_GMT_ZIP, force=force, timeout=60)


def ensure_hgnc(force: bool = False) -> Path:
    """Ensure the HGNC complete symbol table is available locally."""
    return download_file(cfg.HGNC_URL, cfg.HGNC_FILE, force=force)


def check_gedipnet() -> Path:
    """Verify the manually exported GeDiPNet TSV exists."""
    if cfg.GEDIPNET_FILE.exists() and cfg.GEDIPNET_FILE.stat().st_size > 0:
        return cfg.GEDIPNET_FILE
    raise FileNotFoundError(
        f"Missing {cfg.GEDIPNET_FILE.relative_to(cfg.ROOT_DIR)}. "
        f"Export filtered_diseases.tsv for the 20 diseases in {cfg.DISEASES_CSV.name} "
        f"from {cfg.GEDIPNET_URL}."
    )


_TARGETS = {
    "biogrid": ("BioGRID", cfg.BIOGRID_HUMAN_FILE, ensure_biogrid),
    "reactome-fi": ("Reactome FI", cfg.REACTOME_FI_FILE, ensure_reactome_fi),
    "reactome-gmt": ("Reactome GMT", cfg.REACTOME_GMT_ZIP, ensure_reactome_gmt),
    "hgnc": ("HGNC", cfg.HGNC_FILE, ensure_hgnc),
    "gedipnet": ("GeDiPNet", cfg.GEDIPNET_FILE, lambda force=False: check_gedipnet()),
}


def ensure_all_raw_data(
    force: bool = False,
    check_only: bool = False,
    only: str | None = None,
) -> dict[str, Path]:
    """Check or fetch raw Step 1 inputs and print a short status summary."""
    keys = [only] if only else list(_TARGETS)
    resolved: dict[str, Path] = {}
    missing: list[str] = []

    for key in keys:
        label, path, fn = _TARGETS[key]
        rel = path.relative_to(cfg.ROOT_DIR)
        if check_only:
            if path.exists() and path.stat().st_size > 0:
                size_mb = path.stat().st_size / (1024 * 1024)
                print(f"[ok] {label}: {rel} ({size_mb:.2f} MB)")
                resolved[label] = path
            else:
                print(f"[missing] {label}: {rel}")
                missing.append(label)
        else:
            out = fn(force=force)
            size_mb = out.stat().st_size / (1024 * 1024)
            print(f"[ok] {label}: {out.relative_to(cfg.ROOT_DIR)} ({size_mb:.2f} MB)")
            resolved[label] = out

    if missing:
        raise FileNotFoundError(f"Missing raw datasets: {', '.join(missing)}")
    return resolved


def main() -> None:
    cfg.ensure_hash_seed()
    parser = argparse.ArgumentParser(description="Check or download Step 1 raw datasets.")
    parser.add_argument("--force", action="store_true", help="Re-download/re-extract existing files.")
    parser.add_argument("--check", action="store_true", help="Only verify local files without downloading.")
    parser.add_argument("--only", choices=sorted(_TARGETS), help="Process a single dataset.")
    args = parser.parse_args()
    ensure_all_raw_data(force=args.force, check_only=args.check, only=args.only)


if __name__ == "__main__":
    main()