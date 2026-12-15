"""Download LINCS inputs and extract per-cell matrices from GCTX files."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import re
import urllib.request


def download_file(url: str, destination: str | Path, sha256: str | None = None) -> Path:
    """Download an explicit source URL atomically, optionally checking its SHA256.

    Existing matching files are reused. A checksum mismatch raises an error;
    an existing destination is never silently overwritten.
    """
    destination = Path(destination)
    if destination.exists():
        if sha256 and file_sha256(destination) != sha256.lower():
            raise ValueError(f"Checksum mismatch: {destination}")
        return destination
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".part")
    if temporary.exists():
        raise FileExistsError(temporary)
    try:
        with urllib.request.urlopen(url) as response, temporary.open("xb") as output:
            for block in iter(lambda: response.read(1024 * 1024), b""):
                output.write(block)
        if sha256 and file_sha256(temporary) != sha256.lower():
            raise ValueError(f"Checksum mismatch: {destination}")
        temporary.rename(destination)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    return destination


def file_sha256(path: str | Path) -> str:
    """Return a file checksum without loading the whole file into memory."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_gctx_by_cell(
    gctx_path: str | Path,
    metadata_path: str | Path,
    output_dir: str | Path,
    profile_column: str = "Column_name",
    cell_column: str = "cell_mfc_name",
    cells: list[str] | None = None,
    gene_chunk_size: int = 256,
    orientation: str = "auto",
) -> list[Path]:
    """Write gene-by-profile TSVs for cell models listed in explicit metadata.

    Metadata must contain GCTX column IDs in ``profile_column``. For Level 3
    sample metadata, pass ``profile_column='sample_id'``. Matrix orientation is
    checked against ROW/COL IDs; ambiguous square matrices require an explicit
    ``genes_by_profiles`` or ``profiles_by_genes`` orientation. Gene chunks
    bound memory use. Existing outputs are left untouched and raise an error.
    """
    import h5py
    import numpy as np
    import pandas as pd

    if gene_chunk_size < 1:
        raise ValueError("gene_chunk_size must be positive")
    if orientation not in {"auto", "genes_by_profiles", "profiles_by_genes"}:
        raise ValueError("Unknown matrix orientation")
    metadata = pd.read_csv(metadata_path, sep="\t", dtype=str)
    missing = {profile_column, cell_column} - set(metadata.columns)
    if missing:
        raise ValueError(f"Missing metadata columns: {sorted(missing)}")
    metadata = metadata.dropna(subset=[profile_column, cell_column])
    if cells is not None:
        metadata = metadata[metadata[cell_column].isin(cells)]
    if metadata.empty:
        raise ValueError("No selected profiles in metadata")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    outputs = []
    with h5py.File(gctx_path, "r") as source:
        genes = source["0/META/ROW/id"].asstr()[:]
        profiles = source["0/META/COL/id"].asstr()[:]
        matrix = source["0/DATA/0/matrix"]
        if len(set(genes)) != len(genes) or len(set(profiles)) != len(profiles):
            raise ValueError("GCTX ROW/COL identifiers must be unique")
        expected = (len(genes), len(profiles))
        if orientation == "auto":
            if expected[0] == expected[1]:
                raise ValueError("Square matrix requires explicit orientation")
            orientation = "genes_by_profiles" if matrix.shape == expected else "profiles_by_genes"
        shape = expected if orientation == "genes_by_profiles" else expected[::-1]
        if matrix.shape != shape:
            raise ValueError(f"Matrix shape {matrix.shape} does not match ROW/COL IDs {shape}")
        lookup = {profile: index for index, profile in enumerate(profiles)}
        for cell, group in metadata.groupby(cell_column, sort=True):
            if not re.fullmatch(r"[A-Za-z0-9_.-]+", cell) or cell in {".", ".."}:
                raise ValueError(f"Invalid cell model filename: {cell}")
            selected = sorted({lookup[x] for x in group[profile_column] if x in lookup})
            if not selected:
                raise ValueError(f"No GCTX profile IDs match metadata for {cell}")
            output = output_dir / f"Zscore_{cell}.tsv"
            temporary = output.with_suffix(".tsv.part")
            if output.exists() or temporary.exists():
                raise FileExistsError(output if output.exists() else temporary)
            try:
                with temporary.open("x") as handle:
                    for start in range(0, len(genes), gene_chunk_size):
                        stop = min(start + gene_chunk_size, len(genes))
                        block = (matrix[start:stop, selected] if orientation == "genes_by_profiles"
                                 else matrix[selected, start:stop].T)
                        pd.DataFrame(np.asarray(block), index=genes[start:stop],
                                     columns=profiles[selected]).to_csv(
                                         handle, sep="\t", index_label="rid", header=start == 0)
                temporary.rename(output)
            except BaseException:
                temporary.unlink(missing_ok=True)
                raise
            outputs.append(output)
    return outputs


def main() -> None:
    """Run a download or GCTX extraction from the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    download = commands.add_parser("download")
    download.add_argument("--url", required=True)
    download.add_argument("--output", required=True)
    download.add_argument("--sha256")
    extract = commands.add_parser("parse")
    extract.add_argument("--gctx", required=True)
    extract.add_argument("--metadata", required=True)
    extract.add_argument("--output-dir", required=True)
    extract.add_argument("--profile-column", default="Column_name")
    extract.add_argument("--cell-column", default="cell_mfc_name")
    extract.add_argument("--cells", nargs="+")
    extract.add_argument("--orientation", default="auto",
                         choices=["auto", "genes_by_profiles", "profiles_by_genes"])
    args = parser.parse_args()
    if args.command == "download":
        print(download_file(args.url, args.output, args.sha256))
    else:
        for output in parse_gctx_by_cell(args.gctx, args.metadata, args.output_dir,
                                         args.profile_column, args.cell_column,
                                         args.cells, orientation=args.orientation):
            print(output)


if __name__ == "__main__":
    main()
