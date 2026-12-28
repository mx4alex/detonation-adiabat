"""Расчёт термодинамических свойств газов и сверка с контрольными таблицами."""

from .checks import VerificationResult
from .verification import DEFAULT_DATA, run, verify

__all__ = ["DEFAULT_DATA", "VerificationResult", "run", "verify"]
