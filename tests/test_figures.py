"""Labels printed on the figures."""

import importlib.util
from pathlib import Path

import pytest

_spec = importlib.util.spec_from_file_location(
    "figures", Path(__file__).resolve().parents[1] / "scripts" / "05_figures.py"
)
figures = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(figures)


@pytest.mark.parametrize(
    "p, text",
    [
        (0.0487, "0.0487"),
        (0.0548, "0.0548"),
        (0.656, "0.656"),
        (2.97049e-30, r"3.0\times10^{-30}"),
        (9.96e-5, r"1.0\times10^{-4}"),
        (2.1e-11, r"2.1\times10^{-11}"),
    ],
)
def test_p_values_keep_a_fixed_precision(p, text):
    assert text in figures._fmt_p(p)
