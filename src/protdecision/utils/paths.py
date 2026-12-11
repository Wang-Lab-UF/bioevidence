"""Canonical project paths.

Root resolution order:
    1. $PROTDECISION_ROOT
    2. three levels up from this file (src/protdecision/utils/paths.py)
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path


def project_root() -> Path:
    env = os.environ.get("PROTDECISION_ROOT")
    if env:
        return Path(env).resolve()
    return Path(__file__).resolve().parents[3]


@dataclass(frozen=True)
class ProjectPaths:
    root: Path

    @property
    def configs(self) -> Path:
        return self.root / "configs"

    @property
    def data(self) -> Path:
        return self.root / "data"

    @property
    def proteingym(self) -> Path:
        return self.data / "proteingym"

    @property
    def pg_llm(self) -> Path:
        return self.data / "pg_llm"

    @property
    def pdb(self) -> Path:
        return self.data / "pdb"

    @property
    def processed(self) -> Path:
        return self.data / "processed"

    @property
    def cache(self) -> Path:
        return self.data / "processed" / "cache"

    @property
    def metadata(self) -> Path:
        return self.root / "metadata"

    @property
    def results(self) -> Path:
        return self.root / "results"

    @property
    def logs(self) -> Path:
        return self.root / "logs"

    @property
    def checkpoints(self) -> Path:
        return self.root / "checkpoints"

    def ensure(self, *subpaths: Path) -> None:
        for p in subpaths:
            Path(p).mkdir(parents=True, exist_ok=True)


paths = ProjectPaths(project_root())


def rel_to_root(p, root=None) -> str:
    """相对 project root 的路径字符串；**不在 root 下也不报错**。

    `Path.relative_to()` 要求 self 与 other 前缀相容：对**相对路径**调用它会抛
    `ValueError: '...' is not in the subpath of '...'`。这个坑在 Stage 2.5 里
    连犯两次——`train_recovery.py` 写 `run_meta.json` 时（作业 41452217 崩），
    以及 `export_recovery_checkpoint.py` 里同一行写法。两次的触发条件相同：
    argparse 的 default 是绝对路径，所以**只有从命令行/SLURM 显式传相对路径**
    才暴露。

    第一次我只在出问题的那个文件里加了个局部 helper，于是第二个脚本原样复发。
    放到这里是为了让"记录路径"这件事只有一个实现。
    """
    r = Path(root) if root is not None else project_root()
    q = Path(p)
    q = q if q.is_absolute() else (r / q)
    try:
        return str(q.resolve().relative_to(r.resolve()))
    except ValueError:
        return str(q)
