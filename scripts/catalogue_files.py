"""Enumerate shared data, skipping the local evidence directories that .gitignore excludes."""
import os
from pathlib import Path

LOCAL_EVIDENCE = frozenset({'evidence', 'runs', 'snapshots', 'proofs', 'certificates', 'build', 'logs', 'checkpoints', 'raw'})


def data_files(root):
    for folder, directories, filenames in os.walk(root):
        folder = Path(folder)
        directories[:] = [d for d in directories if d not in LOCAL_EVIDENCE]
        for name in filenames:
            path = folder / name
            if path.suffix in ('.json', '.cpm') or name.endswith('.json.gz'):
                yield path
