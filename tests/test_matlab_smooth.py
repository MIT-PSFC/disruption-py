"""Check the shrinking, centered windows at both ends of a signal."""

import numpy as np
import pytest

from disruption_py.core.utils.math import matlab_smooth


@pytest.mark.parametrize("window", [1, 3, 5, 7])
def test_matlab_smooth_matches_centered_windows(window):
    """Each output sample uses the largest symmetric window that fits."""
    signal = np.array([2.0, 9.0, -1.0, 3.0, 7.0, 0.0, 5.0, 6.0, 8.0])
    expected = []
    for i in range(len(signal)):
        radius = min(i, len(signal) - 1 - i, window // 2)
        expected.append(signal[i - radius : i + radius + 1].mean())

    np.testing.assert_allclose(matlab_smooth(signal, window), expected)


def test_matlab_smooth_preserves_constant_signal():
    """A constant input must stay constant, including the first few samples."""
    signal = np.ones(9)
    np.testing.assert_allclose(matlab_smooth(signal, 7), signal)
