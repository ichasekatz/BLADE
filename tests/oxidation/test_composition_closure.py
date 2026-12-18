"""Test that OxideCompositions generates the full sub-chemsys closure.

Every chemsys that is a subset of elements(T) ∪ {O} for any target T must
appear in the composition list so Materials Project queries cover all
competing phases.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from blade.oxidation.compositions import OxideCompositions


@pytest.fixture()
def tmp_files_dir(tmp_path: Path) -> Path:
    return tmp_path / "compositions"


def _run_and_collect(files_dir: Path, **kwargs) -> set[tuple[str, ...]]:
    """Run OxideCompositions and return composition set as sorted tuples."""
    oc = OxideCompositions(files_dir=files_dir, **kwargs)
    oc.run()
    import pandas as pd

    df = pd.read_excel(files_dir / "composition_list.xlsx")
    result: set[tuple[str, ...]] = set()
    for _, row in df.iterrows():
        els = tuple(e for e in str(row["elements"]).split(",") if e)
        result.add(els)
    return result


def test_subset_closure_2plus2_config(tmp_files_dir: Path) -> None:
    """2M+2A+C config: all primary-only and mixed sub-chemsys must be present.

    Config: M = Ti, Nb; A = Al, Si; fixed_elements = {C}
    Representative required sub-chemsys that the old code missed:
      - ("Nb", "Ti")          pure primary binary
      - ("C", "Nb", "Ti")     primary binary + fixed
      - ("Nb", "O", "Ti")     primary binary + O
      - ("Al", "O")           secondary + O  (round-7)
      - ("O", "Si")           secondary + O  (round-7)
    """
    comps = _run_and_collect(
        tmp_files_dir,
        primary_elements=["Ti", "Nb"],
        secondary_elements=["Al", "Si"],
        primary_min=1,
        primary_max=2,
        secondary_min=1,
        secondary_max=2,
        fixed_elements=frozenset({"C"}),
        include_no_oxygen=True,
        include_fixed=True,
        include_added_oxygen=True,
        include_fixed_oxygen=True,
    )

    required = [
        ("Nb", "Ti"),
        ("C", "Nb", "Ti"),
        ("Nb", "O", "Ti"),
        ("Al", "O"),
        ("O", "Si"),
    ]
    missing = [r for r in required if r not in comps]
    assert not missing, f"Missing sub-chemsys: {missing}"
