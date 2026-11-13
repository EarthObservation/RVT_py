"""
Simple local relief model.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar

import numpy as np
from numpy.typing import NDArray

from rvt.core import (
    Resolution,
    Visualization,
    VisualizationOutput,
    validate_dem_and_resolution,
    validate_vertical_exaggeration,
)
from rvt.stretch import RangeMode, Stretch
from rvt.visualization._integral_image import integral_image, window_sums

MINIMUM_RADIUS_CELLS = 10
MAXIMUM_RADIUS_CELLS = 50


def _mean_filter(dem: NDArray[np.float32], kernel_radius: int) -> NDArray[np.float32]:
    """
    Smooth the DEM with a square mean filter of size ``2 * kernel_radius + 1``,
    ignoring NaN pixels. Ported from version 2 without changing the arithmetic,
    for golden-master parity.
    """
    if kernel_radius == 0:
        return dem

    nan_mask = np.isnan(dem)

    dem_padded = np.pad(dem, (kernel_radius + 1, kernel_radius), mode="edge")
    padded_nan_mask = np.isnan(dem_padded)
    dem_padded[padded_nan_mask] = 0

    # Each window's mean is its sum of heights divided by its count of valid
    # (non-NaN) pixels.
    valid_pixels = np.ones(dem_padded.shape)
    valid_pixels[padded_nan_mask] = 0
    valid_pixel_counts = window_sums(
        integral_image(valid_pixels, np.int64), kernel_radius
    )
    height_sums = window_sums(integral_image(dem_padded), kernel_radius)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = height_sums / valid_pixel_counts
    mean = mean.astype(np.float32)
    mean = mean[
        kernel_radius : -(kernel_radius + 1), kernel_radius : -(kernel_radius + 1)
    ]
    mean[nan_mask] = np.nan

    return mean


@dataclass(frozen=True)
class SimpleLocalReliefModel(Visualization[NDArray[np.float32]]):
    """
    Simple local relief model: the DEM minus its mean-filtered trend surface.

    :param radius_cells: Radius for trend assessment in pixels, 10-50.
    :param vertical_exaggeration: Factor the DEM heights are multiplied by.
    """

    EIGHT_BIT_STRETCH: ClassVar[Stretch] = Stretch(RangeMode.VALUE, -2.0, 2.0)
    TILEABLE: ClassVar[bool] = True

    radius_cells: int = 20
    vertical_exaggeration: float = 1.0

    def __post_init__(self) -> None:
        validate_vertical_exaggeration(self.vertical_exaggeration)
        if not (MINIMUM_RADIUS_CELLS <= self.radius_cells <= MAXIMUM_RADIUS_CELLS):
            raise ValueError(
                f"radius_cells must be between {MINIMUM_RADIUS_CELLS} and"
                f" {MAXIMUM_RADIUS_CELLS}, got '{self.radius_cells}'!"
            )

    def output_stem(self, dem_name: str) -> str:
        """
        Return the parameter-encoded output file stem, e.g. ``dem_SLRM_R20``.

        :param dem_name: Stem of the DEM file name.
        :returns: The output file stem, without extension.
        """
        return f"{dem_name}_SLRM_R{self.radius_cells}"

    def outputs(self, dem_name: str) -> tuple[VisualizationOutput, ...]:
        """
        Return the single output this config produces.

        :param dem_name: Stem of the DEM file name.
        :returns: One output: the computed array, under
            :meth:`output_stem`, rendered with ``EIGHT_BIT_STRETCH``.
        """
        return (
            VisualizationOutput(
                None, self.output_stem(dem_name), self.EIGHT_BIT_STRETCH
            ),
        )

    def required_overlap(self, resolution: Resolution) -> int:
        """
        Return the tiling overlap in pixels: ``radius_cells + 1`` — the legacy
        integral-image window is shifted one pixel up-left of the kernel
        centre, so the neighbourhood extends one pixel past the radius.

        :param resolution: Cell size of the DEM (unused; the radius is in cells).
        :returns: The neighbourhood radius in pixels.
        """
        return self.radius_cells + 1

    def compute(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.float32]:
        """
        Compute the simple local relief model of a DEM.

        NaN propagates from the DEM's nodata pixels.

        :param dem: 2D float32 DEM with NaN as nodata. Not modified.
        :param resolution: Cell size of the DEM.
        :returns: Simple local relief model array of the DEM's shape.
        :raises ValueError: If the DEM is not 2D or the resolution is not positive.
        """
        validate_dem_and_resolution(dem.ndim, resolution)

        dem = dem.astype(np.float32)
        dem = dem * self.vertical_exaggeration

        dem_trend = _mean_filter(dem=dem, kernel_radius=self.radius_cells)
        return dem - dem_trend
