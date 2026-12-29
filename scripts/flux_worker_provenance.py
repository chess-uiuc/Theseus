#!/usr/bin/env python3
"""Record tracked and untracked source contents without copying builds or dependencies."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

output, *inputs = sys.argv[1:]
records = {}
for argument in inputs:
    path = Path(argument).resolve()
    if path.is_file():
        records[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
        continue
    names = subprocess.check_output(['git', '-C', str(path), 'ls-files', '-z',
                                     '--cached', '--others', '--exclude-standard']).split(b'\0')
    records[str(path)] = {
        'head': subprocess.check_output(['git', '-C', str(path), 'rev-parse', 'HEAD'], text=True).strip(),
        'files': {name.decode(): hashlib.sha256((path/name.decode()).read_bytes()).hexdigest()
                  if (path/name.decode()).is_file() else 'MISSING'
                  for name in sorted(set(names)) if name}}
Path(output).write_text(json.dumps(records, indent=2, sort_keys=True)+'\n')
