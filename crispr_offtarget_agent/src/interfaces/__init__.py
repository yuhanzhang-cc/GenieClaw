"""Interfaces package — Protocol definitions for scanner, scorer, and annotator."""

from src.interfaces.scanner import ScannerProtocol
from src.interfaces.scorer import ScorerProtocol
from src.interfaces.annotator import AnnotatorProtocol

__all__ = [
    "ScannerProtocol",
    "ScorerProtocol",
    "AnnotatorProtocol",
]
