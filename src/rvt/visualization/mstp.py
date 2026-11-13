"""
Multi-scale topographic position.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import ClassVar, NamedTuple

import numpy as np
from numpy.typing import NDArray

from rvt.core import (
    Resolution,
    Visualization,
    VisualizationOutput,
    format_parameter,
    validate_dem_and_resolution,
    validate_vertical_exaggeration,
)
from rvt.stretch import RangeMode, Stretch
from rvt.visualization._integral_image import integral_image, window_sums


class ScaleRange(NamedTuple):
    """
    A range of kernel radii in pixels, searched from ``minimum_radius`` to
    ``maximum_radius`` in steps of ``step``.
    """

    minimum_radius: int
    maximum_radius: int
    step: int


def _topographic_deviation(
    dem: NDArray[np.floating],
    valid_pixels_integral: NDArray[np.floating],
    dem_integral: NDArray[np.floating],
    dem_squared_integral: NDArray[np.floating],
    kernel_radius: int,
) -> NDArray[np.floating]:
    """
    Return the deviation from mean elevation, ``(height - mean) / standard
    deviation`` over a window of radius ``kernel_radius``. Ported from version 2
    without changing the arithmetic, for golden-master parity.
    """
    if kernel_radius <= 0:
        return dem

    valid_pixel_counts = window_sums(valid_pixels_integral, kernel_radius)

    dem_mean = window_sums(dem_integral, kernel_radius)
    with np.errstate(divide="ignore", invalid="ignore"):
        dem_mean = dem_mean / valid_pixel_counts

    dem_standard_deviation = window_sums(dem_squared_integral, kernel_radius)
    with np.errstate(divide="ignore", invalid="ignore"):
        dem_standard_deviation = np.sqrt(
            np.abs(dem_standard_deviation / valid_pixel_counts - dem_mean**2)
        )

    # The 1e-6 prevents a division by zero on perfectly flat windows.
    return (np.roll(dem, (-1, -1), axis=(0, 1)) - dem_mean) / (
        dem_standard_deviation + 1e-6
    )


def _max_elevation_deviation(
    dem: NDArray[np.float32], scale: ScaleRange
) -> NDArray[np.float32]:
    """
    Return, per pixel, the strongest deviation from mean elevation over all the
    kernel radii of ``scale``. Ported from version 2 without changing the
    arithmetic, for golden-master parity.
    """
    minimum_radius = int(scale.minimum_radius)
    maximum_radius = int(scale.maximum_radius)
    step = int(scale.step)

    dem_nan_mask = np.isnan(dem)

    dem_padded = np.pad(dem, (maximum_radius + 1, maximum_radius), mode="symmetric")
    padded_nan_mask = np.isnan(dem_padded)
    dem_padded[padded_nan_mask] = 0

    valid_pixels = np.ones(dem_padded.shape)
    valid_pixels[padded_nan_mask] = 0
    valid_pixels_integral = integral_image(valid_pixels, np.int64)

    # Float64 integral images by design; the result is cast to float32 at return.
    dem_integral = integral_image(dem_padded)
    dem_squared_integral = integral_image(dem_padded**2)

    maximum_deviation = np.empty(0)
    for kernel_radius in range(minimum_radius, maximum_radius + 1, step):
        deviation = _topographic_deviation(
            dem_padded,
            valid_pixels_integral,
            dem_integral,
            dem_squared_integral,
            kernel_radius,
        )[
            maximum_radius : -(maximum_radius + 1),
            maximum_radius : -(maximum_radius + 1),
        ]
        if kernel_radius == minimum_radius:
            maximum_deviation = deviation
        else:
            maximum_deviation = np.where(
                np.abs(maximum_deviation) >= np.abs(deviation),
                maximum_deviation,
                deviation,
            )

    maximum_deviation[dem_nan_mask] = np.nan

    return maximum_deviation.astype(np.float32)


def _validate_scale(name: str, scale: ScaleRange) -> None:
    if scale.minimum_radius > scale.maximum_radius:
        raise ValueError(
            f"{name} minimum radius has to be smaller than maximum radius,"
            f" got '{tuple(scale)}'!"
        )
    if scale.maximum_radius - scale.minimum_radius < scale.step:
        raise ValueError(
            f"{name} step has to be within minimum and maximum radius,"
            f" got '{tuple(scale)}'!"
        )


@dataclass(frozen=True)
class MultiScaleTopographicPosition(Visualization[NDArray[np.float32]]):
    """
    Multi-scale topographic position: an RGB composite of the maximum deviation
    from mean elevation at broad (red), meso (green) and local (blue) scales.

    :param local_scale: Kernel radii of the local scale, in pixels.
    :param meso_scale: Kernel radii of the meso scale, in pixels.
    :param broad_scale: Kernel radii of the broad scale, in pixels.
    :param lightness: Lightness of the image.
    :param vertical_exaggeration: Factor the DEM heights are multiplied by.
    """

    EIGHT_BIT_STRETCH: ClassVar[Stretch] = Stretch(RangeMode.VALUE, 0.0, 1.0)
    TILEABLE: ClassVar[bool] = True

    local_scale: ScaleRange = ScaleRange(1, 5, 1)
    meso_scale: ScaleRange = ScaleRange(5, 50, 5)
    broad_scale: ScaleRange = ScaleRange(50, 500, 50)
    lightness: float = 1.2
    vertical_exaggeration: float = 1.0

    def __post_init__(self) -> None:
        validate_vertical_exaggeration(self.vertical_exaggeration)
        for name in ("local_scale", "meso_scale", "broad_scale"):
            # Plain tuples are accepted too and stored as ScaleRange, so the
            # radii can be read by name. A frozen dataclass forbids normal
            # assignment, hence object.__setattr__.
            object.__setattr__(self, name, ScaleRange(*getattr(self, name)))
        _validate_scale("local_scale", self.local_scale)
        _validate_scale("meso_scale", self.meso_scale)
        _validate_scale("broad_scale", self.broad_scale)

    def output_stem(self, dem_name: str) -> str:
        """
        Return the parameter-encoded output file stem — the maximum radius of
        each scale plus the lightness, e.g. ``dem_MSTP_5_50_500_L1.2``.

        :param dem_name: Stem of the DEM file name.
        :returns: The output file stem, without extension.
        """
        return (
            f"{dem_name}_MSTP_{self.local_scale.maximum_radius}"
            f"_{self.meso_scale.maximum_radius}_{self.broad_scale.maximum_radius}"
            f"_L{format_parameter(self.lightness)}"
        )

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
        Return the tiling overlap in pixels: the broad scale's maximum radius
        plus one (the integral-image window sits one pixel up-left of the
        kernel centre).

        With the default broad scale this is 501 pixels, so tiles smaller than
        that read most of the raster anyway — tiling pays off only for rasters
        much larger than the overlap.

        :param resolution: Cell size of the DEM (unused; the scales are in pixels).
        :returns: The neighbourhood radius in pixels.
        """
        return self.broad_scale.maximum_radius + 1

    def compute(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.float32]:
        """
        Compute the multi-scale topographic position of a DEM.

        NaN propagates from the DEM's nodata pixels.

        :param dem: 2D float32 DEM with NaN as nodata. Not modified.
        :param resolution: Cell size of the DEM.
        :returns: RGB float array of shape ``(3, rows, columns)`` with values 0-1.
        :raises ValueError: If the DEM is not 2D or the resolution is not positive.
        """
        validate_dem_and_resolution(dem.ndim, resolution)

        dem = dem.astype(np.float32)
        dem = dem * self.vertical_exaggeration

        local_deviation = _max_elevation_deviation(dem, self.local_scale)
        meso_deviation = _max_elevation_deviation(dem, self.meso_scale)
        broad_deviation = _max_elevation_deviation(dem, self.broad_scale)

        # RGB order - broad, meso, local (legacy behaviour).
        red = 1 - np.exp(-self.lightness * np.abs(broad_deviation))
        green = 1 - np.exp(-self.lightness * np.abs(meso_deviation))
        blue = 1 - np.exp(-self.lightness * np.abs(local_deviation))

        red[red < 0] = 0
        green[green < 0] = 0
        blue[blue < 0] = 0

        red[red > 1] = 1
        green[green > 1] = 1
        blue[blue > 1] = 1

        return np.asarray([red, green, blue])
