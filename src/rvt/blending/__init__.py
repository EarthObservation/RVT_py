"""
Blending of visualizations: typed layers, blend modes, and combinations with
golden-master parity to the legacy blender.
"""

from rvt.blending import presets
from rvt.blending.blend_modes import BlendMode
from rvt.blending.colormap import ColourRamp
from rvt.blending.combination import (
    BlendCombination,
    BlendedSource,
    BlendLayer,
    ColormappedSource,
    ImageSource,
    LayerSource,
    MultiDirectionalHillshadeRgbSource,
    NegativeOpennessSource,
    OpennessDifferenceSource,
    PositiveOpennessSource,
    ShadowSource,
    SkyViewFactorSource,
    SlopeGradientSource,
    VisualizationSource,
)
from rvt.blending.normalisation import Normalisation
from rvt.blending.serialisation import combination_from_json, combination_to_json
from rvt.blending.terrain import Terrain, TerrainSettings
from rvt.stretch import RangeMode

__all__ = [
    "BlendCombination",
    "BlendLayer",
    "BlendMode",
    "BlendedSource",
    "ColourRamp",
    "ColormappedSource",
    "ImageSource",
    "LayerSource",
    "MultiDirectionalHillshadeRgbSource",
    "NegativeOpennessSource",
    "Normalisation",
    "RangeMode",
    "OpennessDifferenceSource",
    "PositiveOpennessSource",
    "ShadowSource",
    "SkyViewFactorSource",
    "SlopeGradientSource",
    "Terrain",
    "TerrainSettings",
    "VisualizationSource",
    "combination_from_json",
    "combination_to_json",
    "presets",
]
