"""Parsing GSE314342's guide names.

Two landmines that silently drop data, each with a set of tests guarding it.
"""

from __future__ import annotations

import sys
from importlib import import_module
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
guide_target = import_module("11_build_cd4_table").guide_target


@pytest.mark.parametrize(
    ("name", "want"),
    [
        ("ARMC5-1", "ARMC5"),
        ("DDB1-2", "DDB1"),
        ("SLC35F6-3", "SLC35F6"),
        ("C22orf46-1", "C22ORF46"),  # mixed case must be normalised to upper case
    ],
)
def test_strips_guide_suffix(name: str, want: str) -> None:
    assert guide_target(name) == want


@pytest.mark.parametrize("name", ["NTC-001", "ntc-042", "NTC-1762"])
def test_control_guides_return_none(name: str) -> None:
    """Control guides are called NTC-xxx. **Check for NTC before stripping the suffix** --
    with the order reversed, `NTC-001` becomes a target gene called "NTC"."""
    assert guide_target(name) is None


@pytest.mark.parametrize(("name", "want"), [("1-Jun", "JUN"), ("2-Jun", "JUN")])
def test_excel_date_corruption_is_recovered(name: str, want: str) -> None:
    """`JUN-1` gets saved by Excel as `1-Jun`. Unhandled, this gene disappears silently.

    This is the most famous gene-name data corruption (MARCH1, SEPT2 and others are hit too).
    """
    assert guide_target(name) == want


def test_knt_prefixed_gene_is_not_mistaken_for_control() -> None:
    """KNTC1 contains 'ntc' in its name, but it is a real target gene, not a control."""
    assert guide_target("KNTC1-1") == "KNTC1"
