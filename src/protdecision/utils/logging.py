"""Uniform logging for scripts and library code."""

from __future__ import annotations

import logging
import os
import sys

_FMT = "%(asctime)s %(levelname)-7s %(name)s | %(message)s"
_DATEFMT = "%Y-%m-%d %H:%M:%S"
_configured = False


def _configure() -> None:
    global _configured
    if _configured:
        return
    level = os.environ.get("PROTDECISION_LOGLEVEL", "INFO").upper()
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(logging.Formatter(_FMT, datefmt=_DATEFMT))
    root = logging.getLogger("protdecision")
    root.handlers[:] = [handler]
    root.setLevel(level)
    root.propagate = False
    _configured = True


def get_logger(name: str = "protdecision") -> logging.Logger:
    """Return a project logger. `name` may be a module __name__."""
    _configure()
    if not name.startswith("protdecision"):
        name = f"protdecision.{name.rsplit('.', 1)[-1]}"
    return logging.getLogger(name)
