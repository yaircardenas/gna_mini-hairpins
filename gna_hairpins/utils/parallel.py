"""Parallel processing utilities for gna_hairpins."""

import multiprocessing as mp
from typing import Callable, Iterable, List, TypeVar, Optional, Any
from functools import partial
import logging

from .logging_config import get_logger

T = TypeVar("T")
R = TypeVar("R")

logger = get_logger("parallel")


def chunked_iterable(iterable: Iterable[T], chunk_size: int) -> Iterable[List[T]]:
    """
    Split an iterable into chunks of specified size.

    Args:
        iterable: Input iterable
        chunk_size: Maximum size of each chunk

    Yields:
        Lists of items, each with at most chunk_size elements
    """
    chunk = []
    for item in iterable:
        chunk.append(item)
        if len(chunk) >= chunk_size:
            yield chunk
            chunk = []
    if chunk:
        yield chunk


def _worker_init():
    """Initialize worker process (suppress keyboard interrupt)."""
    import signal
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def parallel_process(
    func: Callable[[T], R],
    items: List[T],
    workers: int = 1,
    chunk_size: Optional[int] = None,
    desc: str = "Processing",
    show_progress: bool = True,
) -> List[R]:
    """
    Process items in parallel using multiprocessing.

    Args:
        func: Function to apply to each item
        items: List of items to process
        workers: Number of worker processes (1 = no parallelism)
        chunk_size: Items per chunk for imap_unordered
        desc: Description for progress bar
        show_progress: Whether to show progress bar

    Returns:
        List of results in same order as input items
    """
    if not items:
        return []

    n_items = len(items)

    # Calculate chunk size if not provided
    if chunk_size is None:
        chunk_size = max(1, n_items // (workers * 4)) if workers > 1 else n_items

    # Single worker: just map directly
    if workers == 1:
        if show_progress:
            try:
                from tqdm import tqdm
                return list(tqdm(map(func, items), total=n_items, desc=desc))
            except ImportError:
                pass
        return list(map(func, items))

    # Multiple workers: use multiprocessing
    logger.debug(f"Starting parallel processing with {workers} workers")

    results = []

    try:
        # Use 'spawn' on Windows for safety
        ctx = mp.get_context("spawn")

        with ctx.Pool(
            processes=workers,
            initializer=_worker_init,
        ) as pool:
            if show_progress:
                try:
                    from tqdm import tqdm
                    with tqdm(total=n_items, desc=desc) as pbar:
                        for result in pool.imap(func, items, chunksize=chunk_size):
                            results.append(result)
                            pbar.update(1)
                except ImportError:
                    results = pool.map(func, items, chunksize=chunk_size)
            else:
                results = pool.map(func, items, chunksize=chunk_size)

    except Exception as e:
        logger.error(f"Parallel processing error: {e}")
        logger.info("Falling back to sequential processing")
        results = list(map(func, items))

    return results


class ParallelContext:
    """
    Context manager for parallel processing with shared state.

    Example:
        with ParallelContext(workers=4) as ctx:
            results = ctx.map(process_sequence, sequences)
    """

    def __init__(self, workers: int = 1):
        self.workers = workers
        self.pool = None

    def __enter__(self):
        if self.workers > 1:
            ctx = mp.get_context("spawn")
            self.pool = ctx.Pool(
                processes=self.workers,
                initializer=_worker_init,
            )
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self.pool is not None:
            self.pool.close()
            self.pool.join()
            self.pool = None
        return False

    def map(
        self,
        func: Callable[[T], R],
        items: List[T],
        chunk_size: Optional[int] = None,
    ) -> List[R]:
        """Map function over items using pool or sequential fallback."""
        if not items:
            return []

        if self.pool is None:
            return list(map(func, items))

        if chunk_size is None:
            chunk_size = max(1, len(items) // (self.workers * 4))

        return self.pool.map(func, items, chunksize=chunk_size)
