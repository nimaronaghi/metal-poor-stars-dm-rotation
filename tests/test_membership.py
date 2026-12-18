"""Subfind-order membership: index ranges of subhaloes inside FoF groups."""

import numpy as np
import pytest

from dmtracers.membership import subhalo_index_range


def _cat():
    # two FoF groups; group 0 has three subhaloes and 10 unbound "fuzz" stars, group 1 has two subhaloes
    glt = np.zeros((2, 6), int)
    slt = np.zeros((5, 6), int)
    glt[:, 4] = [100, 50]
    slt[:, 4] = [60, 20, 10, 30, 15]
    return {
        "GroupLenType": glt,
        "SubhaloLenType": slt,
        "SubhaloGrNr": np.array([0, 0, 0, 1, 1]),
        "GroupFirstSub": np.array([0, 3]),
    }


@pytest.mark.parametrize(
    "sub, expected", [(0, (0, 60)), (1, (60, 80)), (2, (80, 90)), (3, (100, 130)), (4, (130, 145))]
)
def test_subhalo_ranges(sub, expected):
    assert subhalo_index_range(_cat(), sub, 4) == expected


def test_inconsistent_catalogue_is_rejected():
    cat = _cat()
    cat["SubhaloLenType"][1, 4] = 45  # subhaloes would overflow group 0
    with pytest.raises(ValueError):
        subhalo_index_range(cat, 2, 4)
