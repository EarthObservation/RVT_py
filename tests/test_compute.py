from __future__ import annotations

import numpy as np
from affine import Affine

import rvt
from rvt.io import read
from rvt.visualization import Hillshade, MultiHillshade, MultiScaleTopographicPosition
from tests.conftest import GOLDEN_DIRECTORY, read_golden_array


def test_compute_wraps_result_with_georeferencing() -> None:
    dem = read(GOLDEN_DIRECTORY / "inputs" / "TM1_564_146_crop.tif")

    hillshade = rvt.compute(Hillshade(), dem)

    np.testing.assert_allclose(
        hillshade.array.astype(np.float32),
        read_golden_array("vis/hillshade/defaults__float.tif"),
        rtol=1e-7,
    )
    assert hillshade.transform == dem.transform
    assert hillshade.crs == dem.crs
    assert hillshade.resolution == dem.resolution


def test_compute_supports_multiband_results() -> None:
    dem = read(GOLDEN_DIRECTORY / "inputs" / "TM1_564_146_crop.tif")

    mstp = rvt.compute(MultiScaleTopographicPosition(), dem)

    assert mstp.band_count == 3
    assert mstp.transform == dem.transform


def test_compute_shifts_the_transform_of_a_trimmed_visualization() -> None:
    dem = read(GOLDEN_DIRECTORY / "inputs" / "TM1_564_146_crop.tif")

    result = rvt.compute(MultiHillshade(), dem)

    assert result.array.shape[-2:] == (dem.array.shape[0] - 2, dem.array.shape[1] - 2)
    assert result.transform == dem.transform * Affine.translation(1, 1)
