import pytest

from scripts.popgen_stats import expected, project


def test_deletion_null():
    assert expected(3, 1) == pytest.approx((47 / 36, 47 / 54))
    assert expected(3, 0) == pytest.approx((1.5, 1))


def test_projection():
    assert project({(4, 2): 1}, 3, True) == [0, 1]
    assert project({(4, 3): 1, (2, 1): 1}, 3, False) == [0, 0, 0.75, 0.25]
