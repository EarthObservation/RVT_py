"""
Sky illumination: topographic correction under a uniform or overcast sky model,
with an optional cast-shadow component, via long-distance horizon search on a
max-pooling DEM pyramid.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum, auto
from typing import ClassVar, NamedTuple

import numpy as np
from numpy.typing import NDArray
from scipy.interpolate import RectBivariateSpline

from rvt.core import (
    Resolution,
    Visualization,
    VisualizationOutput,
    validate_dem_and_resolution,
    validate_vertical_exaggeration,
)
from rvt.stretch import RangeMode, Stretch
from rvt.visualization._horizon_search import DirectionSearch, horizon_searches
from rvt.visualization.slope import SlopeUnits, _slope_aspect

_PYRAMID_SCALE = 2
_MAXIMUM_PYRAMID_RADIUS = 20


class SkyModel(StrEnum):
    """
    Sky luminance distribution model.
    """

    OVERCAST = auto()
    UNIFORM = auto()


class _PoolingWindow(NamedTuple):
    """
    The row and column offsets, relative to a coarse pixel, of the fine pixels
    it pools: ``first_offset`` to ``last_offset`` inclusive.
    """

    first_offset: int
    last_offset: int


class _PyramidLevel(NamedTuple):
    """One DEM pyramid level with the horizon search offsets used on it."""

    dem: NDArray[np.floating]
    searches: list[DirectionSearch]
    row_indices: NDArray[np.int_]
    column_indices: NDArray[np.int_]


class _SkyIlluminationOutputs(NamedTuple):
    illumination: NDArray[np.float32] | None
    shadow: NDArray[np.float32] | None
    horizon: NDArray[np.float32] | None


def _pooling_window(pyramid_scale: int) -> _PoolingWindow:
    half_scale = int(np.floor(pyramid_scale / 2.0))
    first_offset = 1 - half_scale if pyramid_scale % 2 == 0 else -half_scale
    return _PoolingWindow(first_offset=first_offset, last_offset=half_scale)


def _coarser_level(
    dem: NDArray[np.floating],
    pyramid_scale: int,
    window: _PoolingWindow,
    edge_width: int,
) -> NDArray[np.floating]:
    """
    Downsample one pyramid level by ``pyramid_scale`` with max pooling, so the
    coarse level keeps the highest point of every block. Ported from version 2
    without changing the arithmetic, for golden-master parity.
    """
    # Remove the edge that was added for the horizon search.
    dem = dem[edge_width:-edge_width, edge_width:-edge_width]

    row_count, column_count = dem.shape
    coarse_row_count = int(np.floor(row_count / pyramid_scale)) + 1
    coarse_column_count = int(np.floor(column_count / pyramid_scale)) + 1
    # The corner points must fit the coarse grid, so pad rows below and columns
    # to the right until each count is a multiple of the scale plus one.
    row_remainder = row_count % pyramid_scale
    pad_rows = 0 if row_remainder == 1 else np.abs(1 - row_remainder)
    column_remainder = column_count % pyramid_scale
    pad_columns = 0 if column_remainder == 1 else np.abs(1 - column_remainder)
    # Padding only right and below, so edge padding adds no artefacts here.
    dem = np.pad(dem, ((0, pad_rows), (0, pad_columns)), mode="edge")

    # Pad so the pooling window also fits around the border pixels.
    window_padding = (-window.first_offset, window.last_offset)
    dem = np.pad(dem, (window_padding, window_padding), mode="symmetric")

    # Max pooling. Starting from zeros also clips negative heights to 0
    # (version 2 behaviour, kept for parity).
    pooled = np.zeros(dem.shape)
    for row_shift in np.arange(pyramid_scale) + window.first_offset:
        for column_shift in np.arange(pyramid_scale) + window.first_offset:
            pooled = np.maximum(
                pooled, np.roll(dem, (row_shift, column_shift), axis=(0, 1))
            )
    # Distances on the coarse level count coarse pixels, so heights shrink by
    # the same scale to keep every elevation angle unchanged.
    pooled = pooled / pyramid_scale

    # Keep one pooled pixel per block; each slice end is one past the last
    # index so the last block is included.
    coarse_dem = pooled[
        -window.first_offset : (coarse_row_count * pyramid_scale + 1) : pyramid_scale,
        -window.first_offset : (
            coarse_column_count * pyramid_scale + 1
        ) : pyramid_scale,
    ]

    # Add an edge for the next horizon search, at the lowest height so it never
    # becomes the horizon. A NaN anywhere makes that minimum NaN and poisons the
    # whole level (version 2 behaviour, kept for parity).
    return np.pad(
        coarse_dem,
        ((edge_width, edge_width), (edge_width, edge_width)),
        mode="constant",
        constant_values=coarse_dem.min(),
    )


def _build_pyramid(
    dem: NDArray[np.float32],
    direction_count: int,
    maximum_fine_radius: int,
    maximum_level_radius: int,
    pyramid_scale: int,
) -> list[_PyramidLevel]:
    """
    Build the DEM pyramid for a long-distance horizon search: each level is
    ``pyramid_scale`` times coarser, and searches at most
    ``maximum_level_radius`` of its own pixels, so far terrain is searched on
    coarse levels at a fraction of the cost. Ported from version 2 without
    changing the arithmetic, for golden-master parity.
    """
    window = _pooling_window(pyramid_scale)
    # Above level 0 the search starts at the first radius the finer level
    # could not reach.
    coarse_minimum_radius = int(np.floor(maximum_level_radius / pyramid_scale)) + 1

    top_level = 0
    while maximum_fine_radius / pyramid_scale**top_level > maximum_level_radius:
        top_level = top_level + 1
    top_level_radius = np.round(
        maximum_fine_radius / pyramid_scale**top_level, decimals=0
    )

    pyramid = []
    coarser_dem = dem
    for level in range(top_level + 1):
        if level == 0:
            minimum_radius = 1
            level_dem = np.copy(
                np.pad(
                    dem,
                    maximum_level_radius,
                    mode="constant",
                    constant_values=dem.min(),
                )
            )
        else:
            minimum_radius = coarse_minimum_radius - 1
            level_dem = np.copy(coarser_dem)
        maximum_radius = (
            top_level_radius if level == top_level else maximum_level_radius
        )
        searches = horizon_searches(direction_count, maximum_radius, minimum_radius)
        coarser_dem = _coarser_level(
            level_dem, pyramid_scale, window, maximum_level_radius
        )
        pyramid.append(
            _PyramidLevel(
                dem=level_dem,
                searches=searches,
                row_indices=np.arange(level_dem.shape[0], dtype=np.int_),
                column_indices=np.arange(level_dem.shape[1], dtype=np.int_),
            )
        )

    return pyramid


def _compute_sky_illumination(
    dem: NDArray[np.float32],
    resolution: Resolution,
    compute_overcast: bool,
    compute_shadow: bool,
    shadow_and_horizon_only: bool,
    maximum_fine_radius: int,
    directions: int,
    shadow_azimuth: float,
    shadow_elevation: float,
    vertical_exaggeration: float,
) -> _SkyIlluminationOutputs:
    """
    Version 2's ``sky_illumination``, ported without changing the arithmetic
    for golden-master parity.

    Version 2 quirks reproduced here: the overcast result is divided by its own
    maximum (so it depends on the data), the uniform-plus-shadow blend skips the
    division by pi the plain uniform result gets, direction angles are the
    azimuths rounded to one decimal, the horizon slopes ignore the map
    resolution (distances are in pixels), and a DEM containing NaN poisons the
    pyramid padding (``dem.min()`` is NaN), so the illumination and horizon come
    out all-NaN while the binary shadow is all zeros.
    """
    pyramid_scale = _PYRAMID_SCALE
    maximum_level_radius = _MAXIMUM_PYRAMID_RADIUS

    dem = dem.astype(np.float32)
    dem = dem * vertical_exaggeration

    slope, aspect = _slope_aspect(
        np.pad(dem, maximum_level_radius, mode="symmetric"),
        resolution,
        SlopeUnits.RADIAN,
        vertical_exaggeration=1.0,
    )

    pyramid = _build_pyramid(
        dem,
        direction_count=directions,
        maximum_fine_radius=maximum_fine_radius,
        maximum_level_radius=maximum_level_radius,
        pyramid_scale=pyramid_scale,
    )
    top_level = len(pyramid) - 1
    window = _pooling_window(pyramid_scale)
    # Each direction stands for a wedge of the sky; this is half its angle.
    direction_half_angle = np.pi / directions

    padded_shape = (
        dem.shape[0] + 2 * maximum_level_radius,
        dem.shape[1] + 2 * maximum_level_radius,
    )
    # The four sums of the sky illumination formula, accumulated per direction:
    # the cosine terms model light from the open sky above the horizon, the
    # aspect terms model how the slope faces that light.
    uniform_cosine_sum: NDArray[np.floating] = np.zeros(padded_shape, dtype=np.float32)
    uniform_aspect_sum: NDArray[np.floating] = np.copy(uniform_cosine_sum)
    overcast_cosine_sum: NDArray[np.floating] = np.zeros(padded_shape, dtype=np.float32)
    overcast_aspect_sum: NDArray[np.floating] = np.copy(overcast_cosine_sum)

    # The searched direction closest to the sun stands in for the sun azimuth.
    azimuths = np.array([search.azimuth for search in pyramid[0].searches])
    shadow_direction_index = int(np.argmin(np.abs(azimuths - (360 - shadow_azimuth))))
    shadow: NDArray[np.floating] | None = None
    horizon: NDArray[np.floating] | None = None
    inner = (
        slice(maximum_level_radius, -maximum_level_radius),
        slice(maximum_level_radius, -maximum_level_radius),
    )

    for direction_index, direction in enumerate(pyramid[0].searches):
        direction_radians = np.radians(direction.azimuth)
        steepest_slope: NDArray[np.floating] = (
            np.zeros(pyramid[top_level].dem.shape, dtype=np.float32) - 1000
        )

        # Search from the coarsest level down, refining the steepest slope at
        # each finer level.
        for level in reversed(range(top_level + 1)):
            level_dem = pyramid[level].dem
            search = pyramid[level].searches[direction_index]

            for offset, distance in zip(search.offsets, search.distances, strict=True):
                elevation_slope = np.maximum(
                    (np.roll(level_dem, offset, axis=(0, 1)) - level_dem) / distance,
                    0.0,
                )
                steepest_slope = np.maximum(steepest_slope, elevation_slope)

            # Resample the steepest slope onto the next finer level.
            if level > 0:
                fine_to_coarse_shift = (
                    window.first_offset
                    + maximum_level_radius * pyramid_scale
                    - maximum_level_radius
                )
                fine_rows = pyramid[level - 1].row_indices + fine_to_coarse_shift
                fine_columns = pyramid[level - 1].column_indices + fine_to_coarse_shift
                coarse_rows = pyramid[level].row_indices * pyramid_scale
                coarse_columns = pyramid[level].column_indices * pyramid_scale
                interpolation = RectBivariateSpline(
                    coarse_rows, coarse_columns, steepest_slope, kx=1, ky=1
                )
                steepest_slope = interpolation(fine_rows, fine_columns)

        horizon_angle = np.arctan(steepest_slope)
        uniform_cosine_sum = uniform_cosine_sum + (np.cos(horizon_angle)) ** 2
        aspect_factor = (
            -2 * np.sin(direction_half_angle) * np.cos(direction_radians - aspect)
        )
        uniform_aspect_sum = uniform_aspect_sum + np.maximum(
            aspect_factor
            * (np.pi / 4.0 - horizon_angle / 2.0 - np.sin(2.0 * horizon_angle) / 4.0),
            0,
        )
        if compute_overcast:
            cosine_cubed = (np.cos(horizon_angle)) ** 3
            overcast_cosine_sum = overcast_cosine_sum + np.maximum(cosine_cubed, 0)
            overcast_aspect_sum = overcast_aspect_sum + np.maximum(
                aspect_factor
                * (2.0 / 3.0 - np.cos(horizon_angle) + cosine_cubed / 3.0),
                0,
            )
        if compute_shadow and direction_index == shadow_direction_index:
            horizon = np.degrees(horizon_angle[inner])
            # 1 where the horizon is below the sun, so the pixel is lit.
            shadow = (horizon < shadow_elevation) * 1
            if shadow_and_horizon_only:
                return _SkyIlluminationOutputs(
                    illumination=None,
                    shadow=shadow.astype(np.float32),
                    horizon=horizon.astype(np.float32),
                )

    # The aspect sum is capped at pi for numeric stability.
    uniform = direction_half_angle * np.cos(slope) * uniform_cosine_sum + np.sin(
        slope
    ) * np.minimum(uniform_aspect_sum, np.pi)
    uniform = uniform[inner]

    if compute_overcast:
        overcast = (2.0 * direction_half_angle / 3.0) * np.cos(
            slope
        ) * overcast_cosine_sum + np.sin(slope) * overcast_aspect_sum
        overcast = overcast[inner]
        overcast = 0.33 * uniform + 0.67 * overcast
        overcast = overcast / overcast.max()
        if compute_shadow:
            assert shadow is not None
            illumination = 0.8 * overcast + 0.2 * shadow
        else:
            illumination = overcast
    elif compute_shadow:
        assert shadow is not None
        # Version 2 quirk: this blend uses the uniform result before its
        # division by pi.
        illumination = 0.8 * uniform + 0.2 * shadow
    else:
        illumination = uniform / np.pi

    return _SkyIlluminationOutputs(
        illumination=illumination.astype(np.float32),
        shadow=None if shadow is None else shadow.astype(np.float32),
        horizon=None if horizon is None else horizon.astype(np.float32),
    )


@dataclass(frozen=True)
class SkyIllumination(Visualization[NDArray[np.float32]]):
    """
    Topographic correction for illumination under a uniform or overcast sky.

    :param sky_model: Sky luminance distribution to integrate over.
    :param compute_shadow: Blend a binary cast-shadow component into the result.
    :param maximum_fine_radius: Maximal shadow-modelling distance in pixels.
    :param directions: Number of azimuths searched for the horizon.
    :param shadow_azimuth: Cast-shadow sun azimuth in degrees, clockwise from
        north, 0-360.
    :param shadow_elevation: Cast-shadow sun elevation above the horizon in
        degrees, 0-90.
    :param vertical_exaggeration: Factor the DEM heights are multiplied by.
    """

    EIGHT_BIT_STRETCH: ClassVar[Stretch] = Stretch(RangeMode.PERCENT, 0.25, 0.0)
    # Two reasons this cannot be tiled: the overcast model divides the result by
    # the array's own maximum, and the horizon pyramid pads with the array's own
    # minimum elevation — both differ between a tile and the whole raster.
    TILEABLE: ClassVar[bool] = False

    sky_model: SkyModel = SkyModel.OVERCAST
    compute_shadow: bool = False
    maximum_fine_radius: int = 100
    directions: int = 32
    shadow_azimuth: float = 315.0
    shadow_elevation: float = 35.0
    vertical_exaggeration: float = 1.0

    def __post_init__(self) -> None:
        validate_vertical_exaggeration(self.vertical_exaggeration)
        if not (0 <= self.shadow_azimuth <= 360):
            raise ValueError(
                f"shadow_azimuth must be between 0 and 360, got '{self.shadow_azimuth}'!"
            )
        if not (0 <= self.shadow_elevation <= 90):
            raise ValueError(
                f"shadow_elevation must be between 0 and 90, got '{self.shadow_elevation}'!"
            )
        if self.directions < 1:
            raise ValueError(f"directions must be positive, got '{self.directions}'!")
        if self.maximum_fine_radius < 1:
            raise ValueError(
                f"maximum_fine_radius must be positive, got '{self.maximum_fine_radius}'!"
            )

    def output_stem(self, dem_name: str) -> str:
        """
        Return the parameter-encoded output file stem, e.g.
        ``dem_SIM_overcast_D32_100px``.

        :param dem_name: Stem of the DEM file name.
        :returns: The output file stem, without extension.
        """
        return (
            f"{dem_name}_SIM_{self.sky_model}_D{self.directions}"
            f"_{self.maximum_fine_radius}px"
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
        Return the shadow-modelling distance in pixels (informational — the
        config is not tileable, see ``TILEABLE``).

        :param resolution: Cell size of the DEM (unused; the distance is in pixels).
        :returns: The neighbourhood radius in pixels.
        """
        return self.maximum_fine_radius

    def compute(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.float32]:
        """
        Compute the sky illumination of a DEM.

        The overcast result is normalised by its own maximum (a data-dependent
        legacy behaviour, kept for parity); a DEM containing any NaN yields an
        all-NaN result because the NaN poisons the horizon pyramid padding.

        :param dem: 2D float32 DEM with NaN as nodata. Not modified.
        :param resolution: Cell size of the DEM.
        :returns: Sky illumination array of the DEM's shape.
        :raises ValueError: If the DEM is not 2D or the resolution is not positive.
        """
        validate_dem_and_resolution(dem.ndim, resolution)
        outputs = _compute_sky_illumination(
            dem,
            resolution,
            compute_overcast=self.sky_model == SkyModel.OVERCAST,
            compute_shadow=self.compute_shadow,
            shadow_and_horizon_only=False,
            maximum_fine_radius=self.maximum_fine_radius,
            directions=self.directions,
            shadow_azimuth=self.shadow_azimuth,
            shadow_elevation=self.shadow_elevation,
            vertical_exaggeration=self.vertical_exaggeration,
        )
        assert outputs.illumination is not None
        return outputs.illumination
