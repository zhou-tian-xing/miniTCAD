"""Conda MKL dispatch libraries are loaded by name, outside the static PE import table.

The standard NumPy hook handles wheel-local DLLs. Conda instead keeps delayed MKL
and OpenMP libraries in Library/bin; include them when that layout is present.
"""
from pathlib import Path
import sys

binaries = []
seen = set()
for prefix in (sys.prefix, sys.base_prefix):
    directory = Path(prefix) / "Library" / "bin"
    for pattern in ("mkl*.dll", "libiomp5md.dll", "tbb12.dll"):
        for path in sorted(directory.glob(pattern)):
            if path.name.lower() not in seen:
                binaries.append((str(path), "."))
                seen.add(path.name.lower())
