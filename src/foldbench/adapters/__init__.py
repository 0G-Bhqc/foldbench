"""Adapter package: per-model loaders turning frozen artifacts into records."""

from __future__ import annotations

from .registry import REGISTRY, get

__all__ = ["REGISTRY", "get"]
