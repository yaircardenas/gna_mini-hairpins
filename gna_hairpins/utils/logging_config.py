"""Structured logging configuration for gna_hairpins."""

import logging
import sys
from typing import Optional


def setup_logging(
    level: int = logging.INFO,
    log_file: Optional[str] = None,
    quiet: bool = False,
    verbose: bool = False,
) -> logging.Logger:
    """
    Configure logging for the application.

    Args:
        level: Base logging level (default INFO)
        log_file: Optional file path to write logs
        quiet: If True, suppress console output (only errors)
        verbose: If True, enable DEBUG level logging

    Returns:
        Configured root logger for gna_hairpins
    """
    # Determine effective level
    if verbose:
        effective_level = logging.DEBUG
    elif quiet:
        effective_level = logging.ERROR
    else:
        effective_level = level

    # Create logger
    logger = logging.getLogger("gna_hairpins")
    logger.setLevel(effective_level)

    # Clear existing handlers
    logger.handlers.clear()

    # Console handler
    console_handler = logging.StreamHandler(sys.stderr)
    console_handler.setLevel(effective_level)

    # Format: simple for INFO, detailed for DEBUG
    if effective_level == logging.DEBUG:
        console_format = logging.Formatter(
            "%(asctime)s | %(name)s | %(levelname)s | %(message)s",
            datefmt="%H:%M:%S"
        )
    else:
        console_format = logging.Formatter("%(levelname)s: %(message)s")

    console_handler.setFormatter(console_format)
    logger.addHandler(console_handler)

    # File handler (optional)
    if log_file:
        file_handler = logging.FileHandler(log_file, mode="w", encoding="utf-8")
        file_handler.setLevel(logging.DEBUG)  # Always capture everything in file
        file_format = logging.Formatter(
            "%(asctime)s | %(name)s | %(levelname)s | %(funcName)s:%(lineno)d | %(message)s"
        )
        file_handler.setFormatter(file_format)
        logger.addHandler(file_handler)

    return logger


def get_logger(name: str = "gna_hairpins") -> logging.Logger:
    """
    Get a logger instance.

    Args:
        name: Logger name (will be prefixed with gna_hairpins.)

    Returns:
        Logger instance
    """
    if name == "gna_hairpins":
        return logging.getLogger(name)
    return logging.getLogger(f"gna_hairpins.{name}")
