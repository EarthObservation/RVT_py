"""
The pixel offsets a horizon search visits, shared by the sky-view factor and
sky illumination.

From every pixel the search walks outwards along a number of evenly spaced
directions and records the steepest elevation angle it meets: the horizon.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray

# Radii are sampled three times per pixel so that no pixel along a ray is skipped.
_RADIUS_SAMPLES_PER_PIXEL = 3.0


class DirectionSearch(NamedTuple):
    """
    The pixels searched in one direction, nearest first.

    :param azimuth: Direction in degrees, rounded to one decimal; sky
        illumination derives its direction angle from this rounded value, a
        version 2 quirk kept for golden-master parity.
    :param offsets: ``(row, column)`` shift of each searched pixel, as passed
        to :func:`numpy.roll`.
    :param distances: Distance in pixels of each offset.
    """

    azimuth: float
    offsets: list[tuple[int, int]]
    distances: NDArray[np.float64]


def horizon_searches(
    direction_count: int, maximum_radius: float, minimum_radius: float
) -> list[DirectionSearch]:
    """
    Return the pixels to search in each of ``direction_count`` directions,
    between ``minimum_radius`` and ``maximum_radius`` pixels away. Ported from
    version 2 without changing the arithmetic, for golden-master parity.
    """
    angles = (2 * np.pi / direction_count) * np.arange(direction_count)
    row_steps = np.cos(angles)
    column_steps = np.sin(angles)
    rounded_azimuths = np.round(np.degrees(angles), decimals=1)

    radii = (
        np.arange((maximum_radius - minimum_radius) * _RADIUS_SAMPLES_PER_PIXEL + 1)
        / _RADIUS_SAMPLES_PER_PIXEL
        + minimum_radius
    )

    searches = []
    for direction_index in range(direction_count):
        row_offsets = np.round(row_steps[direction_index] * radii, decimals=0)
        column_offsets = np.round(column_steps[direction_index] * radii, decimals=0)
        # Neighbouring radii round to the same pixel; a set of complex numbers
        # keeps each pixel once.
        unique_pixels = set(row_offsets + 1j * column_offsets)
        offsets = np.array(
            [(pixel.real, pixel.imag) for pixel in unique_pixels]
        ).astype(int)
        distances = np.sqrt(np.sum(offsets**2, axis=1))
        nearest_first = np.argsort(distances)
        searches.append(
            DirectionSearch(
                azimuth=float(rounded_azimuths[direction_index]),
                offsets=[(offset[0], offset[1]) for offset in offsets[nearest_first]],
                distances=distances[nearest_first],
            )
        )
    return searches
