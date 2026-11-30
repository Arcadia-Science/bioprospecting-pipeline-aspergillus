"""Dataset overview helpers."""

import numpy as np

from pub.src.overview_figure import capped


def test_capped_histogram_folds_tail_without_losing_counts():
    folded = capped({"0": 2, "3": 1, "12": 4, "10": 1}, 10)
    assert folded.sum() == 8
    assert folded[0] == 2 and folded[3] == 1 and folded[10] == 5
    assert np.array_equal(capped({}, 3), np.zeros(4, dtype=int))
