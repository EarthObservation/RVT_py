"""
Blend layers and combinations: the typed shell around the legacy blending
engine (bottom-up rendering, last layer is the base).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Protocol

import numpy as np
from numpy.typing import NDArray

from rvt.blending.blend_modes import BlendMode, blend_images_inplace
from rvt.blending.colormap import ColourRamp
from rvt.blending.normalisation import Normalisation, normalise_image, scale_0_to_1
from rvt.core import Resolution, Visualization
from rvt.stretch import byte_scale
from rvt.visualization import (
    MultiHillshade,
    NegativeOpenness,
    ShadowHorizon,
    SkyViewFactor,
    SlopeAspect,
    SlopeUnits,
)


class _ImageVisualization(Protocol):
    """A visualization config whose ``compute`` returns a bare image array."""

    def compute(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.float32]: ...


@dataclass(frozen=True)
class ImageSource:
    """
    A precomputed image used as a blend layer.

    :param image: The image array (single band, or bands-first RGB).
    :param inverts_normalisation: Invert the normalised image (set for images
        that carry the slope-gradient or negative-openness identity, where
        legacy renders high values dark).
    """

    image: NDArray[np.floating]
    inverts_normalisation: bool = False

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Return the precomputed image; the DEM is ignored."""
        return self.image


@dataclass(frozen=True)
class VisualizationSource:
    """
    A blend layer computed from any visualization config that returns a bare
    image array (e.g. :class:`rvt.visualization.Hillshade`,
    :class:`rvt.visualization.SimpleLocalReliefModel`,
    :class:`rvt.visualization.LocalDominance`).

    :param config: The visualization config.
    :param inverts_normalisation: Invert the normalised image.
    """

    config: _ImageVisualization
    inverts_normalisation: bool = False

    def __post_init__(self) -> None:
        if isinstance(self.config, Visualization) and any(
            output.member is not None for output in self.config.outputs("dem")
        ):
            raise ValueError(
                f"VisualizationSource needs a config that computes a single"
                f" image, got the multi-output '{type(self.config).__name__}';"
                f" use SlopeGradientSource, ShadowSource, SkyViewFactorSource or"
                f" PositiveOpennessSource instead!"
            )

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Compute the visualization image from the DEM."""
        return self.config.compute(dem, resolution)


@dataclass(frozen=True)
class SlopeGradientSource:
    """
    The slope band of :class:`rvt.visualization.SlopeAspect` as a blend
    layer. Defaults to degrees (the legacy blender's slope unit) and to the
    legacy inverted normalisation (steep is dark).

    :param config: The slope/aspect config.
    :param inverts_normalisation: Invert the normalised image.
    """

    config: SlopeAspect = field(default=SlopeAspect(units=SlopeUnits.DEGREE))
    inverts_normalisation: bool = True

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Compute the slope image from the DEM."""
        return self.config.compute(dem, resolution).slope


@dataclass(frozen=True)
class ShadowSource:
    """
    The binary cast-shadow band of :class:`rvt.visualization.ShadowHorizon` as
    a blend layer (the legacy blender's "Shadow" layer).

    :param config: The shadow/horizon config.
    :param inverts_normalisation: Invert the normalised image.
    """

    config: ShadowHorizon = field(default=ShadowHorizon())
    inverts_normalisation: bool = False

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Compute the cast-shadow image from the DEM."""
        return self.config.compute(dem, resolution).shadow


@dataclass(frozen=True)
class SkyViewFactorSource:
    """
    The sky-view factor band of :class:`rvt.visualization.SkyViewFactor` as a
    blend layer.

    :param config: The sky-view factor config.
    :param inverts_normalisation: Invert the normalised image.
    """

    config: SkyViewFactor = field(default=SkyViewFactor())
    inverts_normalisation: bool = False

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Compute the sky-view factor image from the DEM."""
        return self.config.compute(dem, resolution).sky_view_factor


@dataclass(frozen=True)
class PositiveOpennessSource:
    """
    The positive-openness band of :class:`rvt.visualization.SkyViewFactor` as
    a blend layer.

    :param config: The sky-view factor config; must request positive openness.
    :param inverts_normalisation: Invert the normalised image.
    """

    config: SkyViewFactor = field(default=SkyViewFactor(include_positive_openness=True))
    inverts_normalisation: bool = False

    def __post_init__(self) -> None:
        if not self.config.include_positive_openness:
            raise ValueError(
                "PositiveOpennessSource requires a config with"
                " include_positive_openness=True!"
            )

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Compute the positive-openness image from the DEM."""
        positive_openness = self.config.compute(dem, resolution).positive_openness
        assert positive_openness is not None  # guaranteed by __post_init__
        return positive_openness


@dataclass(frozen=True)
class NegativeOpennessSource:
    """
    :class:`rvt.visualization.NegativeOpenness` as a blend layer, with the
    legacy inverted normalisation (deep is dark).

    :param config: The negative-openness config.
    :param inverts_normalisation: Invert the normalised image.
    """

    config: NegativeOpenness = field(default=NegativeOpenness())
    inverts_normalisation: bool = True

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Compute the negative-openness image from the DEM."""
        return self.config.compute(dem, resolution)


@dataclass(frozen=True)
class OpennessDifferenceSource:
    """
    Positive minus negative openness as a blend layer (the difference layers
    of the legacy CRIM and e4MSTP blends).

    :param positive_config: The sky-view factor config providing positive
        openness; must request positive openness.
    :param negative_config: The negative-openness config.
    :param inverts_normalisation: Invert the normalised image.
    """

    positive_config: SkyViewFactor = field(
        default=SkyViewFactor(include_positive_openness=True)
    )
    negative_config: NegativeOpenness = field(default=NegativeOpenness())
    inverts_normalisation: bool = False

    def __post_init__(self) -> None:
        if not self.positive_config.include_positive_openness:
            raise ValueError(
                "OpennessDifferenceSource requires a positive_config with"
                " include_positive_openness=True!"
            )

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Compute positive openness minus negative openness from the DEM."""
        positive = self.positive_config.compute(dem, resolution).positive_openness
        assert positive is not None  # guaranteed by __post_init__
        return positive - self.negative_config.compute(dem, resolution)


@dataclass(frozen=True)
class MultiDirectionalHillshadeRgbSource:
    """
    The legacy blender's in-memory "multiple directions hillshade" layer: a
    bands-first RGB stack of hillshades at azimuths 315, 22.5, and 90 degrees.

    :param sun_elevation: Solar vertical angle above the horizon in degrees
        (legacy ``mhs_sun_el``).
    :param vertical_exaggeration: Factor the DEM heights are multiplied by.
    :param inverts_normalisation: Invert the normalised image.
    """

    sun_elevation: float = 35.0
    vertical_exaggeration: float = 1.0
    inverts_normalisation: bool = False

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Compute the three-azimuth hillshade RGB stack from the DEM."""
        return MultiHillshade(
            sun_elevation=self.sun_elevation,
            vertical_exaggeration=self.vertical_exaggeration,
        ).rgb_image(dem, resolution)


@dataclass(frozen=True)
class ColormappedSource:
    """
    A single-band layer coloured with a matplotlib colour ramp.

    Mirrors the legacy blender's dataflow: the wrapped source's image is
    normalised (and inverted when the source requires it) before the ramp is
    applied, so the enclosing :class:`BlendLayer` should use the identity
    ``Normalisation(RangeMode.VALUE, 0.0, 1.0)``.

    :param source: The single-band layer source to colour.
    :param normalisation: How the source image is normalised to 0-1 before
        the ramp is applied.
    :param colour_ramp: The colour ramp.
    :param inverts_normalisation: Invert the enclosing layer's normalisation
        of the RGB result (the legacy blender never did).
    """

    source: LayerSource
    normalisation: Normalisation
    colour_ramp: ColourRamp
    inverts_normalisation: bool = False

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Compute, normalise, and colour the wrapped source's image."""
        image = self.source.compute_image(dem, resolution)
        if image.ndim == 3:
            raise ValueError("ColormappedSource requires a single-band source image!")
        normalised = normalise_image(
            image, self.normalisation, invert=self.source.inverts_normalisation
        )
        return self.colour_ramp.apply(normalised)


@dataclass(frozen=True)
class BlendedSource:
    """
    A nested blend combination rendered as a layer image (the legacy e3MSTP
    CRIM layer and the e4MSTP sub-blends). The rendered image is cast to
    float32, mirroring the legacy e4MSTP sub-blend handling.

    :param combination: The combination rendered as this layer's image.
    :param inverts_normalisation: Invert the normalised image.
    """

    combination: BlendCombination
    inverts_normalisation: bool = False

    def compute_image(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.floating]:
        """Render the nested combination from the DEM."""
        return self.combination.render(dem, resolution).astype(np.float32)


type LayerSource = (
    ImageSource
    | VisualizationSource
    | SlopeGradientSource
    | ShadowSource
    | SkyViewFactorSource
    | PositiveOpennessSource
    | NegativeOpennessSource
    | OpennessDifferenceSource
    | MultiDirectionalHillshadeRgbSource
    | ColormappedSource
    | BlendedSource
)


@dataclass(frozen=True)
class BlendLayer:
    """
    One layer of a blend combination.

    :param source: What image the layer contributes (a visualization computed
        from the DEM, or a precomputed image).
    :param normalisation: How the image is normalised to 0-1 before blending.
    :param blend_mode: How the layer combines with the layers below it.
    :param opacity: Layer opacity in percent, 0-100.
    """

    source: LayerSource
    normalisation: Normalisation
    blend_mode: BlendMode = BlendMode.NORMAL
    opacity: float = 100.0

    def __post_init__(self) -> None:
        if not (0 <= self.opacity <= 100):
            raise ValueError(
                f"opacity must be between 0 and 100, got '{self.opacity}'!"
            )


@dataclass(frozen=True)
class BlendCombination:
    """
    An ordered stack of blend layers, rendered bottom-up: the last layer is
    the base, and each earlier layer is blended over the result.

    :param name: Human-readable name of the combination.
    :param layers: The layer stack, top first (legacy order).
    """

    name: str
    layers: tuple[BlendLayer, ...]

    def __post_init__(self) -> None:
        if not self.layers:
            raise ValueError("A blend combination needs at least one layer!")

    def render(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.float32]:
        """
        Render the combination over a DEM: per layer compute, normalise, then
        blend and composite with the layer's opacity (legacy engine, ported
        verbatim but pure).

        :param dem: 2D float32 DEM with NaN as nodata. Not modified.
        :param resolution: Cell size of the DEM.
        :returns: The rendered float image on the 0-1 range (single band, or
            bands-first RGB when a layer contributes RGB).
        """
        rendered: NDArray[np.floating] | None = None
        for layer in reversed(self.layers):
            image = layer.source.compute_image(dem, resolution)
            normalised = normalise_image(
                image, layer.normalisation, invert=layer.source.inverts_normalisation
            )

            if rendered is None:
                rendered = normalised
                continue

            active = normalised
            background = rendered
            if np.nanmin(active) < 0 or np.nanmax(active) > 1:
                active = scale_0_to_1(active)
            if np.nanmin(background) < 0 or np.nanmax(background) > 1:
                background = scale_0_to_1(background)

            # The engine owns `background` (rendered state), so the legacy
            # in-place blend is safe here; overlay and soft-light overwrite it
            # with the blended values, which makes the opacity mix below blend
            # the result with itself — the legacy quirk parity requires.
            top = blend_images_inplace(layer.blend_mode, active, background)
            rendered = _composite(top, background, layer.opacity)

            if np.nanmin(rendered) < 0 or np.nanmax(rendered) > 1:
                warnings.warn(
                    "rvt.blending.BlendCombination.render: rendered image"
                    " scale distorted",
                    stacklevel=2,
                )
        assert rendered is not None  # at least one layer is guaranteed
        return rendered

    def render_8bit(
        self, dem: NDArray[np.float32], resolution: Resolution
    ) -> NDArray[np.uint8]:
        """
        Render the combination and byte-scale the 0-1 result to 0-255 with
        NaN encoded as 255 (legacy semantics).

        :param dem: 2D float32 DEM with NaN as nodata. Not modified.
        :param resolution: Cell size of the DEM.
        :returns: The uint8 array.
        """
        return byte_scale(self.render(dem, resolution))

    def to_json(self) -> str:
        """
        Serialise the combination to its ``rvt-blend/1`` JSON document (see
        :func:`rvt.blending.serialisation.combination_to_json`).

        :returns: The JSON text.
        :raises ValueError: If any layer uses :class:`ImageSource`, whose raw
            array cannot be serialised.
        """
        # Imported here: serialisation imports this module.
        from rvt.blending.serialisation import combination_to_json

        return combination_to_json(self)

    @classmethod
    def from_json(cls, text: str) -> BlendCombination:
        """
        Deserialise a combination from its ``rvt-blend/1`` JSON document (see
        :func:`rvt.blending.serialisation.combination_from_json`).

        :param text: JSON text produced by :meth:`to_json`.
        :returns: The combination, equal to the one serialised.
        :raises ValueError: If the schema version, a layer source kind, an
            enum value, or any field is unknown, or the document is malformed.
        """
        # Imported here: serialisation imports this module.
        from rvt.blending.serialisation import combination_from_json

        return combination_from_json(text)


def _apply_opacity(
    active: NDArray[np.floating], background: NDArray[np.floating], opacity: float
) -> NDArray[np.floating]:
    # Legacy treated opacity values of at most 1 as fractions; BlendLayer
    # validates a real 0-100 percentage, so the division is unconditional.
    fraction = opacity / 100
    return active * fraction + background * (1 - fraction)


def _composite(
    active: NDArray[np.floating], background: NDArray[np.floating], opacity: float
) -> NDArray[np.floating]:
    """Legacy ``render_images``: rescale out-of-range inputs, mix per band by opacity."""
    if np.nanmin(active) < 0 or np.nanmax(active) > 1:
        active = scale_0_to_1(active)
    if np.nanmin(background) < 0 or np.nanmax(background) > 1:
        background = scale_0_to_1(background)

    active_is_rgb = active.ndim == 3
    background_is_rgb = background.ndim == 3

    if not active_is_rgb and not background_is_rgb:
        return _apply_opacity(active, background, opacity)

    composited = np.zeros(background.shape if background_is_rgb else active.shape)
    for band in range(3):
        active_band = active[band] if active_is_rgb else active
        background_band = background[band] if background_is_rgb else background
        composited[band] = _apply_opacity(active_band, background_band, opacity)
    return composited
