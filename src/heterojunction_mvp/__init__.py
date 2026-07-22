"""Ranked, fail-closed 2D heterostructure construction."""

from .core import (
    BUILD_MANIFEST_SCHEMA,
    SEARCH_SCHEMA,
    HeterojunctionError,
    MatchCandidate,
    build_candidate,
    build_from_candidate_file,
    read_layer,
    search_candidates,
    write_candidate_search,
)

__all__ = [
    "BUILD_MANIFEST_SCHEMA",
    "SEARCH_SCHEMA",
    "HeterojunctionError",
    "MatchCandidate",
    "build_candidate",
    "build_from_candidate_file",
    "read_layer",
    "search_candidates",
    "write_candidate_search",
]

__version__ = "0.1.0a1"
