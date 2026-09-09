"""Utility functions and data loaders for HeartOmicsAtlas."""

import json
import os
from pathlib import Path
from typing import List

import fitz

from mySecrets import hexToStr

__all__ = ['binary_to_str', 'pdf_to_png_bytes', 'spatial_meta', 'rna_atac_genes', 'st_genes']

# Base directory for data files
DATA_DIR = Path(__file__).parent / "data"


def binary_to_str(data: bytes) -> str:
    """Convert bytes to string, handling encoding errors gracefully."""
    try:
        return data.decode('utf-8')
    except Exception:
        return str(data)[2:-1]


def pdf_to_png_bytes(pdf_path: str, dpi: int = 300) -> bytes:
    """Convert first page of PDF to PNG bytes."""
    document = fitz.open(pdf_path)
    if document.page_count > 0:
        page = document.load_page(0)
        zoom = dpi / 72
        mat = fitz.Matrix(zoom, zoom)
        pix = page.get_pixmap(matrix=mat)
        return pix.tobytes("png")
    return b""


def _load_json(filename: str) -> list:
    """Load a JSON file from the data directory."""
    filepath = DATA_DIR / filename
    with open(filepath, 'r', encoding='utf-8') as f:
        return json.load(f)


def _load_lines(filename: str) -> List[str]:
    """Load a text file as a list of lines from the data directory."""
    filepath = DATA_DIR / filename
    with open(filepath, 'r', encoding='utf-8') as f:
        return [line.strip() for line in f if line.strip()]


# Load gene lists
rna_atac_genes: List[str] = _load_json("rna_atac_genes.json")
st_genes: List[str] = _load_json("st_genes.json")

# Load spatial metabolites list
spatial_meta: List[str] = _load_lines("spatial_metabolites.txt")
assert len(spatial_meta) == 295, f"Expected 295 spatial metabolites, got {len(spatial_meta)}"
