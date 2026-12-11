"""Small, dependency-light IO helpers. All writes are atomic (rename-on-close)."""

from __future__ import annotations

import csv
import json
import os
import tempfile
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Sequence


def atomic_write_text(path: str | Path, text: str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=str(path.parent), suffix=".tmp")
    try:
        # mkstemp deliberately creates mode 0600.  These benchmark outputs are
        # shared by collaborators in the project group, so retain atomic writes
        # while making the final renamed file group-readable and group-writable.
        os.fchmod(fd, 0o660)
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    return path


def read_jsonl(path: str | Path) -> Iterator[Dict[str, Any]]:
    with open(path, "r", encoding="utf-8") as fh:
        for line_no, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            try:
                yield json.loads(line)
            except json.JSONDecodeError as exc:  # pragma: no cover - defensive
                raise ValueError(f"{path}:{line_no}: bad JSON ({exc})") from exc


def write_jsonl(path: str | Path, records: Iterable[Dict[str, Any]]) -> int:
    n = 0
    buf: List[str] = []
    for rec in records:
        buf.append(json.dumps(rec, ensure_ascii=False, sort_keys=True))
        n += 1
    atomic_write_text(path, "\n".join(buf) + ("\n" if buf else ""))
    return n


def read_json(path: str | Path) -> Any:
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def write_json(path: str | Path, obj: Any, indent: int = 2) -> Path:
    return atomic_write_text(path, json.dumps(obj, indent=indent, ensure_ascii=False, sort_keys=True) + "\n")


def read_tsv(path: str | Path) -> List[Dict[str, str]]:
    with open(path, "r", encoding="utf-8", newline="") as fh:
        return [dict(row) for row in csv.DictReader(fh, delimiter="\t")]


def write_tsv(path: str | Path, rows: Sequence[Dict[str, Any]], columns: Sequence[str] | None = None) -> int:
    rows = list(rows)
    if not rows:
        atomic_write_text(path, "")
        return 0
    columns = list(columns) if columns else list(rows[0].keys())
    lines = ["\t".join(columns)]
    for row in rows:
        lines.append("\t".join("" if row.get(c) is None else str(row.get(c)) for c in columns))
    atomic_write_text(path, "\n".join(lines) + "\n")
    return len(rows)
