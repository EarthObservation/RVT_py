"""
Sky-view factor, anisotropic sky-view factor, and openness.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum, auto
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
from rvt.visualization._horizon_search import horizon_searches


class NoiseRemoval(StrEnum):
    """
    Noise removal level for horizon searches; higher levels skip a larger
    share of the search radius closest to the pixel.
    """

    NONE = auto()
    LOW = auto()
    MEDIUM = auto()
    HIGH = auto()

    def _file_name_suffix(self) -> str:
        """Return the file name suffix encoding this level, empty for ``NONE``."""
        if self == NoiseRemoval.NONE:
            return ""
        return f"_NR{self.value}"

    def _minimum_radius_percent(self) -> float:
        """Return the percent of the maximal search radius ignored near the pixel."""
        match self:
            case NoiseRemoval.NONE:
                return 0.0
            case NoiseRemoval.LOW:
                return 10.0
            case NoiseRemoval.MEDIUM:
                return 20.0
            case NoiseRemoval.HIGH:
                return 40.0


class AnisotropyLevel(StrEnum):
    """
    How strongly the anisotropic sky-view factor favours the sky in its main
    direction over the sky in other directions.
    """

    LOW = auto()
    HIGH = auto()

    def _polynomial_level(self) -> int:
        """Return the exponent of the direction weighting; higher is narrower."""
        match self:
            case AnisotropyLevel.LOW:
                return 4
            case AnisotropyLevel.HIGH:
                return 8

    def _minimum_weight(self) -> float:
        """Return the weight of the direction opposite the main one."""
        match self:
            case AnisotropyLevel.LOW:
                return 0.4
            case AnisotropyLevel.HIGH:
                return 0.1


class SkyViewFactorResult(NamedTuple):
    """
    Result of a sky-view factor computation.

    :param sky_view_factor: Sky-view factor, the visible portion of the sky
        hemisphere, 0-1.
    :param anisotropic: Anisotropic sky-view factor, or ``None`` when it was
        not requested.
    :param positive_openness: Positive openness (mean horizon elevation angle
        in degrees), or ``None`` when it was not requested.
    """

    sky_view_factor: NDArray[np.float32]
    anisotropic: NDArray[np.float32] | None
    positive_openness: NDArray[np.float32] | None


class _HorizonOutputs(NamedTuple):
    """The raw outputs of one horizon search; each is ``None`` unless requested."""

    sky_view_factor: NDArray[np.floating] | None
    anisotropic: NDArray[np.floating] | None
    positive_openness: NDArray[np.floating] | None


class _SkyViewFamily(NamedTuple):
    """The float32 outputs with the DEM's nodata restored; ``None`` unless requested."""

    sky_view_factor: NDArray[np.float32] | None
    anisotropic: NDArray[np.float32] | None
    positive_openness: NDArray[np.float32] | None


def _search_horizons(
    dem: NDArray[np.float32],
    maximum_radius: int,
    minimum_radius: float,
    direction_count: int,
    include_sky_view_factor: bool,
    include_anisotropic: bool,
    include_positive_openness: bool,
    anisotropy_direction: float,
    anisotropy_level: AnisotropyLevel,
) -> _HorizonOutputs:
    """
    Search the horizon in every direction and accumulate the requested outputs.
    Ported from version 2 without changing the arithmetic, for golden-master
    parity.
    """
    padded_dem = np.pad(dem, maximum_radius, mode="reflect")
    searches = horizon_searches(direction_count, maximum_radius, minimum_radius)

    # Multiplying by 0 instead of using np.zeros keeps the NaN pixels.
    sky_view_factor = padded_dem * 0 if include_sky_view_factor else None
    anisotropic = padded_dem * 0 if include_anisotropic else None
    positive_openness = padded_dem * 0 if include_positive_openness else None

    # The anisotropic sky-view factor weighs directions near its main direction
    # more than the others.
    minimum_weight = anisotropy_level._minimum_weight()
    main_direction_radians = np.deg2rad(anisotropy_direction)
    direction_weights = np.arange(direction_count) * (2 * np.pi / direction_count)
    direction_weights = (1 - minimum_weight) * (
        np.cos((direction_weights - main_direction_radians) / 2)
    ) ** anisotropy_level._polynomial_level() + minimum_weight

    for direction_index, search in enumerate(searches):
        # A slope tangent of -1000 is about -90 degrees, below any real horizon.
        steepest_slope = np.zeros(padded_dem.shape, dtype=np.float32) - 1000

        for offset, distance in zip(search.offsets, search.distances, strict=True):
            slope = (np.roll(padded_dem, offset, axis=(0, 1)) - padded_dem) / (distance)
            # np.fmax ignores NaN, so NaNs rolled in from the edge do not spread.
            steepest_slope = np.fmax(steepest_slope, slope)

        horizon_angle = np.arctan(steepest_slope)

        if sky_view_factor is not None:
            # Only the upper hemisphere is sky: angles below 0 count as 0, and
            # np.fmax also turns NaN into 0.
            sky_view_factor = sky_view_factor + (1 - np.sin(np.fmax(horizon_angle, 0)))
        if anisotropic is not None:
            anisotropic = (
                anisotropic
                + (1 - np.sin(np.fmax(horizon_angle, 0)))
                * direction_weights[direction_index]
            )
        if positive_openness is not None:
            # Openness uses the whole sphere, so angles below 0 count.
            positive_openness = positive_openness + horizon_angle

    # Crop the padding off and average over the directions.
    inner = (
        slice(maximum_radius, -maximum_radius),
        slice(maximum_radius, -maximum_radius),
    )
    if sky_view_factor is not None:
        sky_view_factor = sky_view_factor[inner] / (direction_count)
    if anisotropic is not None:
        anisotropic = anisotropic[inner] / np.sum(direction_weights)
    if positive_openness is not None:
        positive_openness = np.rad2deg(
            0.5 * np.pi - (positive_openness[inner]) / direction_count
        )

    return _HorizonOutputs(sky_view_factor, anisotropic, positive_openness)


def _compute_sky_view_family(
    dem: NDArray[np.float32],
    resolution: Resolution,
    directions: int,
    max_radius: int,
    noise_removal: NoiseRemoval,
    include_sky_view_factor: bool,
    include_anisotropic: bool,
    include_positive_openness: bool,
    anisotropy_direction: float,
    anisotropy_level: AnisotropyLevel,
    vertical_exaggeration: float,
) -> _SkyViewFamily:
    """
    Prepare the DEM, search its horizons, and restore its nodata pixels in the
    outputs. Ported from version 2 for golden-master parity.
    """
    validate_dem_and_resolution(dem.ndim, resolution)
    if resolution.x != resolution.y:
        raise ValueError(
            f"sky-view computations require square pixels, got '{resolution}'!"
        )

    dem = dem.astype(np.float32)
    # Processing may turn NaN into arbitrary values, so remember where it was.
    nan_mask = np.isnan(dem)

    dem = dem * vertical_exaggeration
    # The search measures distances in pixels, so heights are converted to pixels too.
    dem = dem / resolution.x

    minimum_radius = max(
        np.round(
            max_radius * noise_removal._minimum_radius_percent() * 0.01, decimals=0
        ),
        1,
    )

    outputs = _search_horizons(
        dem,
        maximum_radius=max_radius,
        minimum_radius=minimum_radius,
        direction_count=directions,
        include_sky_view_factor=include_sky_view_factor,
        include_anisotropic=include_anisotropic,
        include_positive_openness=include_positive_openness,
        anisotropy_direction=anisotropy_direction,
        anisotropy_level=anisotropy_level,
    )
    return _SkyViewFamily(*(_with_nodata(output, nan_mask) for output in outputs))


def _with_nodata(
    output: NDArray[np.floating] | None, nan_mask: NDArray[np.bool_]
) -> NDArray[np.float32] | None:
    if output is None:
        return None
    output = output.astype(np.float32)
    output[nan_mask] = np.nan
    return output


def _validate_search_parameters(directions: int, max_radius: int) -> None:
    if directions < 1:
        raise ValueError(f"directions must be a positive integer, got '{directions}'!")
    if max_radius < 1:
        raise ValueError(f"max_radius must be a positive integer, got '{max_radius}'!")


@dataclass(frozen=True)
class SkyViewFactor(Visualization[SkyViewFactorResult]):
    """
    Sky-view factor with optional anisotropic variant and positive openness.

    All three visualizations share one horizon search, so requesting the
    optional outputs alongside the sky-view factor is much cheaper than
    computing them separately.

    :param directions: Number of horizon search directions.
    :param max_radius: Maximal search radius in pixels.
    :param noise_removal: Noise removal level; higher levels ignore a larger
        share of the search radius closest to the pixel.
    :param include_anisotropic: Also compute the anisotropic sky-view factor.
    :param include_positive_openness: Also compute positive openness.
    :param anisotropy_direction: Main direction of anisotropy in degrees.
    :param anisotropy_level: How strongly the anisotropic variant favours its
        main direction.
    :param vertical_exaggeration: Factor the DEM heights are multiplied by.
    """

    EIGHT_BIT_STRETCH: ClassVar[Stretch] = Stretch(RangeMode.VALUE, 0.6375, 1.0)
    ANISOTROPIC_EIGHT_BIT_STRETCH: ClassVar[Stretch] = Stretch(
        RangeMode.VALUE, 0.7, 0.9
    )
    POSITIVE_OPENNESS_EIGHT_BIT_STRETCH: ClassVar[Stretch] = Stretch(
        RangeMode.VALUE, 60.0, 95.0
    )
    TILEABLE: ClassVar[bool] = True

    directions: int = 16
    max_radius: int = 10
    noise_removal: NoiseRemoval = NoiseRemoval.NONE
    include_anisotropic: bool = False
    include_positive_openness: bool = False
    anisotropy_direction: float = 315.0
    anisotropy_level: AnisotropyLevel = AnisotropyLevel.LOW
    vertical_exaggeration: float = 1.0

    def __post_init__(self) -> None:
        validate_vertical_exaggeration(self.vertical_exaggeration)
        _validate_search_parameters(self.directions, self.max_radius)
        if self.anisotropy_level not in AnisotropyLevel:
            raise ValueError(
                f"anisotropy_level must be one of"
                f" {', '.join(level.value for level in AnisotropyLevel)},"
                f" got '{self.anisotropy_level}'!"
            )

    def outputs(self, dem_name: str) -> tuple[VisualizationOutput, ...]:
        """
        Return the outputs this config produces: the sky-view factor
        (``dem_SVF_R10_D16``), plus the anisotropic variant
        (``dem_SVF-A_R10_D16_A315_ALlow``) and positive openness
        (``dem_OPEN-POS_R10_D16``) when requested. A noise-removal suffix such
        as ``_NRhigh`` is appended to every stem when noise removal is enabled.

        :param dem_name: Stem of the DEM file name.
        :returns: The requested outputs, sky-view factor first.
        """
        search = f"_R{self.max_radius}_D{self.directions}"
        noise = self.noise_removal._file_name_suffix()
        outputs = [
            VisualizationOutput(
                "sky_view_factor",
                f"{dem_name}_SVF{search}{noise}",
                self.EIGHT_BIT_STRETCH,
            )
        ]
        if self.include_anisotropic:
            outputs.append(
                VisualizationOutput(
                    "anisotropic",
                    f"{dem_name}_SVF-A{search}"
                    f"_A{format_parameter(self.anisotropy_direction)}"
                    f"_AL{self.anisotropy_level}{noise}",
                    self.ANISOTROPIC_EIGHT_BIT_STRETCH,
                )
            )
        if self.include_positive_openness:
            outputs.append(
                VisualizationOutput(
                    "positive_openness",
                    f"{dem_name}_OPEN-POS{search}{noise}",
                    self.POSITIVE_OPENNESS_EIGHT_BIT_STRETCH,
                )
            )
        return tuple(outputs)

    def required_overlap(self, resolution: Resolution) -> int:
        """
        Return the tiling overlap in pixels: the horizon search radius.

        :param resolution: Cell size of the DEM (unused; the radius is in pixels).
        :returns: The neighbourhood radius in pixels.
        """
        return self.max_radius

    def compute(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> SkyViewFactorResult:
        """
        Compute the sky-view factor (and requested companions) of a DEM.

        :param dem: 2D float32 DEM with NaN as nodata. Not modified.
        :param resolution: Cell size of the DEM; pixels must be square.
        :returns: Result with the optional members ``None`` when not requested.
        :raises ValueError: If the DEM is not 2D, the resolution is not
            positive, or the pixels are not square.
        """
        outputs = _compute_sky_view_family(
            dem,
            resolution,
            directions=self.directions,
            max_radius=self.max_radius,
            noise_removal=self.noise_removal,
            include_sky_view_factor=True,
            include_anisotropic=self.include_anisotropic,
            include_positive_openness=self.include_positive_openness,
            anisotropy_direction=self.anisotropy_direction,
            anisotropy_level=self.anisotropy_level,
            vertical_exaggeration=self.vertical_exaggeration,
        )
        assert outputs.sky_view_factor is not None
        return SkyViewFactorResult(
            sky_view_factor=outputs.sky_view_factor,
            anisotropic=outputs.anisotropic,
            positive_openness=outputs.positive_openness,
        )


@dataclass(frozen=True)
class NegativeOpenness(Visualization[NDArray[np.float32]]):
    """
    Negative openness: positive openness of the negated DEM (mean horizon
    depression angle in degrees).

    :param directions: Number of horizon search directions.
    :param max_radius: Maximal search radius in pixels.
    :param noise_removal: Noise removal level; higher levels ignore a larger
        share of the search radius closest to the pixel.
    :param vertical_exaggeration: Factor the DEM heights are multiplied by.
    """

    # Legacy 8-bit negative openness is inverted (deep is dark).
    EIGHT_BIT_STRETCH: ClassVar[Stretch] = Stretch(
        RangeMode.VALUE, 60.0, 95.0, invert=True
    )
    TILEABLE: ClassVar[bool] = True

    directions: int = 16
    max_radius: int = 10
    noise_removal: NoiseRemoval = NoiseRemoval.NONE
    vertical_exaggeration: float = 1.0

    def __post_init__(self) -> None:
        validate_vertical_exaggeration(self.vertical_exaggeration)
        _validate_search_parameters(self.directions, self.max_radius)

    def output_stem(self, dem_name: str) -> str:
        """
        Return the parameter-encoded output file stem, e.g. ``dem_OPEN-NEG_R10_D16``
        (the noise-removal suffix for level 3 is ``_NRhigh``, consistently with the
        other sky-view visualizations, where legacy used ``_NRstrong`` here).

        :param dem_name: Stem of the DEM file name.
        :returns: The output file stem, without extension.
        """
        return (
            f"{dem_name}_OPEN-NEG_R{self.max_radius}_D{self.directions}"
            f"{self.noise_removal._file_name_suffix()}"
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
        Return the tiling overlap in pixels: the horizon search radius.

        :param resolution: Cell size of the DEM (unused; the radius is in pixels).
        :returns: The neighbourhood radius in pixels.
        """
        return self.max_radius

    def compute(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.float32]:
        """
        Compute the negative openness of a DEM.

        :param dem: 2D float32 DEM with NaN as nodata. Not modified.
        :param resolution: Cell size of the DEM; pixels must be square.
        :returns: Negative openness array of the DEM's shape, in degrees.
        :raises ValueError: If the DEM is not 2D, the resolution is not
            positive, or the pixels are not square.
        """
        # Negative openness is the positive openness of the upside-down DEM.
        # Version 2 negates the DEM before the vertical exaggeration.
        dem = -1 * dem
        outputs = _compute_sky_view_family(
            dem,
            resolution,
            directions=self.directions,
            max_radius=self.max_radius,
            noise_removal=self.noise_removal,
            include_sky_view_factor=False,
            include_anisotropic=False,
            include_positive_openness=True,
            anisotropy_direction=315.0,
            anisotropy_level=AnisotropyLevel.LOW,
            vertical_exaggeration=self.vertical_exaggeration,
        )
        assert outputs.positive_openness is not None
        return outputs.positive_openness
