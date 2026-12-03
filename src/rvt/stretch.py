"""
Scaling of float visualizations onto 0-1 and onto 8-bit (0-255).

:class:`Stretch` describes the 8-bit rendering of a visualization. The same
0-1 scaling also normalises blend layers (:class:`rvt.blending.Normalisation`).
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum, auto

import numpy as np
from numpy.typing import NDArray

_MAXIMUM_BYTE = 255


class RangeMode(StrEnum):
    """
    How the ``minimum`` and ``maximum`` of a range are read: as absolute values,
    or as percentages of pixels to cut from the low and high end.
    """

    VALUE = auto()
    PERCENT = auto()


def validate_range(mode: RangeMode, minimum: float, maximum: float) -> None:
    """
    Check that ``minimum`` and ``maximum`` form a valid range for ``mode``.

    :param mode: How the bounds are read.
    :param minimum: Lower bound, or percentage cut from the low end.
    :param maximum: Upper bound, or percentage cut from the high end.
    :raises ValueError: If a value range is empty, or the percentages are
        outside 0-100 or add up to more than 100.
    """
    match mode:
        case RangeMode.VALUE:
            if minimum >= maximum:
                raise ValueError(
                    f"minimum must be smaller than maximum, got '{minimum}'"
                    f" and '{maximum}'!"
                )
        case RangeMode.PERCENT:
            if not (0 <= minimum <= 100 and 0 <= maximum <= 100):
                raise ValueError(
                    f"percent cutoffs must be in range 0-100, got '{minimum}'"
                    f" and '{maximum}'!"
                )
            if minimum + maximum > 100:
                raise ValueError(
                    f"percent cutoffs must sum below 100, got '{minimum}'"
                    f" and '{maximum}'!"
                )
        case _:
            raise ValueError(
                f"mode must be one of"
                f" {', '.join(mode.value for mode in RangeMode)}, got '{mode}'!"
            )


def normalise(
    image: NDArray[np.floating], mode: RangeMode, minimum: float, maximum: float
) -> NDArray[np.float32]:
    """
    Scale ``image`` linearly onto 0-1, clipping everything outside the range.

    :param image: Visualization image (single band, or bands-first RGB). Not
        modified.
    :param mode: How ``minimum`` and ``maximum`` are read.
    :param minimum: Lower bound, or percentage cut from the low end.
    :param maximum: Upper bound, or percentage cut from the high end.
    :returns: The scaled float32 image.
    """
    match mode:
        case RangeMode.VALUE:
            return _normalise_linear(image, minimum, maximum)
        case RangeMode.PERCENT:
            return _normalise_percent(image, minimum, maximum)
        case _:
            raise ValueError(f"Unknown range mode '{mode}'!")


def _normalise_linear(
    image: NDArray[np.floating],
    minimum: float | np.floating,
    maximum: float | np.floating,
) -> NDArray[np.float32]:
    """Version 2's linear cut-off and stretch, ported verbatim but pure."""
    image = image.copy()
    image[image > maximum] = maximum
    image[image < minimum] = minimum
    image = (image - minimum) / (maximum - minimum)
    image[image > 1] = 1
    image[image < 0] = 0
    return image.astype(np.float32)


def _normalise_percent(
    image: NDArray[np.floating], minimum: float, maximum: float
) -> NDArray[np.float32]:
    """
    Version 2's percentile cut-off, ported verbatim: falls back to the image's
    own minimum and maximum when the two percentiles coincide.
    """
    distribution = np.nanpercentile(a=image, q=np.array([minimum, 100 - maximum]))
    minimum_value = distribution[0]
    maximum_value = distribution[1]
    if minimum_value == maximum_value:
        minimum_value = np.nanmin(image)
        maximum_value = np.nanmax(image)
    # The numpy float64 scalars are passed through unconverted: version 2 did
    # this arithmetic in float64, and parity requires the same rounding.
    return _normalise_linear(image, minimum_value, maximum_value)


def byte_scale(image: NDArray[np.floating]) -> NDArray[np.uint8]:
    """
    Scale a 0-1 image linearly onto 0-255, with NaN encoded as 255 (a port of
    IDL's ``BYTSCL``, as in version 2).

    :param image: Image on the 0-1 range. Not modified.
    :returns: The uint8 image.
    """
    byte_image = (_MAXIMUM_BYTE + 0.9999) * image
    byte_image[byte_image > _MAXIMUM_BYTE] = _MAXIMUM_BYTE
    byte_image[byte_image < 0] = 0
    byte_image[np.isnan(byte_image)] = _MAXIMUM_BYTE
    return np.asarray(byte_image, dtype=np.uint8)


@dataclass(frozen=True)
class Stretch:
    """
    How a float visualization is rendered to 8-bit: scaled onto 0-1 with a
    range, optionally inverted, then onto 0-255.

    :param mode: Whether ``minimum`` and ``maximum`` are absolute values or
        percentages of pixels cut from each end.
    :param minimum: Lower bound, or percentage cut from the low end.
    :param maximum: Upper bound, or percentage cut from the high end.
    :param invert: Invert the scale after normalising (version 2 behaviour for
        slope gradient and negative openness, where high values render dark).
    """

    mode: RangeMode
    minimum: float
    maximum: float
    invert: bool = False

    def __post_init__(self) -> None:
        validate_range(self.mode, self.minimum, self.maximum)


def to_8bit(array: NDArray[np.float32], stretch: Stretch) -> NDArray[np.uint8]:
    """
    Render a float visualization to 8-bit with a stretch.

    :param array: 2D float visualization with NaN as nodata. Not modified.
    :param stretch: The stretch; each visualization config carries a suitable
        default as ``EIGHT_BIT_STRETCH``.
    :returns: The uint8 array, with NaN encoded as 255.
    """
    normalised = normalise(array, stretch.mode, stretch.minimum, stretch.maximum)
    if stretch.invert:
        normalised = 1 - normalised
    return byte_scale(normalised)
