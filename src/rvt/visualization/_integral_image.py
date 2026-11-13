"""
Fast window sums via integral images (summed-area tables), shared by the
simple local relief model and the multi-scale topographic position.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray


def integral_image(
    array: NDArray[np.floating], data_type: type = np.float64
) -> NDArray[np.floating]:
    """Return the summed-area table of ``array``, origin in the upper-left corner."""
    return array.astype(data_type).cumsum(axis=0).cumsum(axis=1)


def window_sums(integral: NDArray[np.floating], radius: int) -> NDArray[np.floating]:
    """
    Return, for every pixel, the sum over a ``2 * radius + 1`` square window,
    read from the integral image with four shifted copies.

    Version 2's shifts place the window one pixel up and left of the pixel;
    callers pad the input asymmetrically (one extra row and column at the
    start) to compensate, and the order of the four terms is kept for
    golden-master parity.
    """
    return (
        np.roll(integral, (radius, radius), axis=(0, 1))
        + np.roll(integral, (-radius - 1, -radius - 1), axis=(0, 1))
        - np.roll(integral, (-radius - 1, radius), axis=(0, 1))
        - np.roll(integral, (radius, -radius - 1), axis=(0, 1))
    )
