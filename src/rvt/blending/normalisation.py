"""
Normalisation of visualization images onto the 0-1 range before blending.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from rvt.stretch import RangeMode, normalise, validate_range


@dataclass(frozen=True)
class Normalisation:
    """
    Linear normalisation of a blend layer's image onto the 0-1 range.

    :param mode: Whether ``minimum`` and ``maximum`` are absolute values or
        percentages of pixels cut from each end.
    :param minimum: Lower bound, or percentage cut from the low end.
    :param maximum: Upper bound, or percentage cut from the high end.
    """

    mode: RangeMode
    minimum: float
    maximum: float

    def __post_init__(self) -> None:
        validate_range(self.mode, self.minimum, self.maximum)

    def apply(self, image: NDArray[np.floating]) -> NDArray[np.float32]:
        """
        Normalise ``image`` to 0-1. Pure: the input array is not modified.

        :param image: Visualization image (single band, or bands-first RGB).
        :returns: The normalised float32 array.
        """
        return normalise(image, self.mode, self.minimum, self.maximum)


def normalise_image(
    image: NDArray[np.floating],
    normalisation: Normalisation,
    invert: bool = False,
) -> NDArray[np.float32]:
    """
    Normalise a layer image for blending: apply the normalisation, rescue the
    scale when the result leaves 0-1 (legacy heuristic, with a warning), and
    optionally invert (legacy identity for slope gradient and negative
    openness, where high values render dark).

    :param image: Visualization image (single band, or bands-first RGB). Not
        modified.
    :param normalisation: The normalisation specification.
    :param invert: Invert the scale after normalisation.
    :returns: The normalised float32 array.
    """
    normalised = normalisation.apply(image)

    if np.nanmax(normalised) > 1:
        normalised = scale_0_to_1(normalised)
        warnings.warn(
            "rvt.blending.normalise_image: unexpected values! max > 1", stacklevel=2
        )
    if np.nanmin(normalised) < 0:
        normalised = scale_0_to_1(normalised)
        warnings.warn(
            "rvt.blending.normalise_image: unexpected values! min < 0", stacklevel=2
        )

    if invert:
        normalised = 1 - normalised
    return normalised


def scale_0_to_1(image: NDArray[np.floating]) -> NDArray[np.floating]:
    """
    Legacy heuristic rescue of an image onto the 0-1 range, ported verbatim
    (made pure): already-scaled images pass through, wide-range images are
    scaled within 0-1, narrow-range images are stretched strictly to 0-1.

    :param image: Image to rescale. Not modified.
    :returns: The rescaled array.
    """
    if 1 >= np.nanmax(image) > 0.9 and np.nanmin(image) == 0:
        return image
    if np.nanmax(image) - np.nanmin(image) > 0.3:
        return _scale_within_0_and_1(image)
    return _scale_strict_0_to_1(image)


def _scale_within_0_and_1(image: NDArray[np.floating]) -> NDArray[np.floating]:
    """Legacy ``scale_within_0_and_1``, ported verbatim (made pure)."""
    if np.nanmin(image) >= 0 and np.nanmax(image) <= 1:
        return image

    image = image.copy()
    image[np.isnan(image)] = np.nanmin(image)

    actual_minimum = np.nanmin(image)
    actual_maximum = np.nanmax(image)

    # 8-bit-looking images are scaled by 255 instead of min/max.
    if (
        255 >= actual_maximum > 1
        and actual_maximum - actual_minimum > 30
        and actual_minimum > 0
    ):
        return image / 255

    # The legacy bounds computation `np.nanmax(np.array(0, actual_min))` treats
    # the second argument as a dtype, so the bounds are the constants 0 and 1.
    scaled = (image - 0.0) / (1.0 - 0.0)

    if np.nanmin(scaled) > -0.01:
        scaled[(scaled < 0) & (scaled > -0.01)] = 0
    return scaled


def _scale_strict_0_to_1(image: NDArray[np.floating]) -> NDArray[np.floating]:
    """Legacy ``scale_strict_0_to_1``, ported verbatim (made pure)."""
    if np.nanmin(image) == 0 and np.nanmax(image) == 1:
        return image

    image = image.copy()
    image[np.isnan(image)] = 0

    minimum = np.nanmin(image)
    maximum = np.nanmax(image)
    scaled = (image - minimum) / (maximum - minimum)

    # Legacy wrote `scaled[0 > scaled > -0.01]`, which raises on arrays; the
    # intended elementwise snap of tiny negatives to 0 is a no-op here anyway.
    if np.nanmin(scaled) > -0.01:
        scaled[(scaled < 0) & (scaled > -0.01)] = 0
    return scaled
