"""Test that streaming combine handles per-system parquets with different x_ columns."""

from __future__ import annotations

from pathlib import Path

import pytest

pa = pytest.importorskip("pyarrow")
pq = pytest.importorskip("pyarrow.parquet")

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402


def _make_per_system_parquet(path: Path, system: str, x_cols: dict[str, float], n_rows: int = 5) -> Path:
    """Write a minimal per-system stability parquet with the given x_ columns."""
    data: dict[str, object] = {
        "system": [system] * n_rows,
        "composition": [f"comp_{i}" for i in range(n_rows)],
        "T": [1000.0] * n_rows,
        "dG_hull": np.linspace(-0.1, 0.0, n_rows).tolist(),
        "is_stable": [True] * n_rows,
    }
    for col, val in x_cols.items():
        data[col] = [val] * n_rows
    df = pd.DataFrame(data)
    df.to_parquet(path, index=False)
    return path


def _pad_to_schema(tbl: pa.Table, schema: pa.Schema) -> pa.Table:
    for field in schema:
        if tbl.schema.get_field_index(field.name) == -1:
            tbl = tbl.append_column(field, pa.array([None] * len(tbl), type=field.type))
    return tbl.select([f.name for f in schema])


def _stream_union(per_system: list[Path], out: Path) -> None:
    """Reproduce the fixed streaming path from BladeStability.run()."""
    schemas = [pq.read_schema(p).remove_metadata() for p in per_system]
    union_schema = pa.unify_schemas(schemas)
    writer = None
    try:
        for p in per_system:
            tbl = _pad_to_schema(pq.read_table(p), union_schema)
            if writer is None:
                writer = pq.ParquetWriter(out, union_schema)
            writer.write_table(tbl)
    finally:
        if writer:
            writer.close()


def test_stream_union_different_x_columns(tmp_path: Path) -> None:
    """Two per-system parquets with disjoint x_ columns merge without schema error."""
    p1 = _make_per_system_parquet(tmp_path / "CrMoB_stability.parquet", "CrMoB", {"x_Cr": 0.5, "x_Mo": 0.5})
    p2 = _make_per_system_parquet(tmp_path / "AlNiB_stability.parquet", "AlNiB", {"x_Al": 0.5, "x_Ni": 0.5})

    out = tmp_path / "stability_results.parquet"
    _stream_union([p1, p2], out)

    combined = pd.read_parquet(out)
    assert len(combined) == 10
    assert set(combined["system"].unique()) == {"CrMoB", "AlNiB"}
    # Missing x_ columns are null, not absent
    assert "x_Cr" in combined.columns
    assert "x_Al" in combined.columns
    assert combined.loc[combined["system"] == "AlNiB", "x_Cr"].isna().all()
    assert combined.loc[combined["system"] == "CrMoB", "x_Al"].isna().all()


def test_stream_union_overlapping_x_columns(tmp_path: Path) -> None:
    """Systems sharing some but not all x_ columns also merge cleanly."""
    p1 = _make_per_system_parquet(tmp_path / "CrTiB_stability.parquet", "CrTiB", {"x_Cr": 0.5, "x_Ti": 0.5})
    p2 = _make_per_system_parquet(tmp_path / "CrTiMoB_stability.parquet", "CrTiMoB", {"x_Cr": 0.33, "x_Ti": 0.33, "x_Mo": 0.34})

    out = tmp_path / "stability_results.parquet"
    _stream_union([p1, p2], out)

    combined = pd.read_parquet(out)
    assert len(combined) == 10
    assert "x_Mo" in combined.columns
    assert combined.loc[combined["system"] == "CrTiB", "x_Mo"].isna().all()
    assert not combined.loc[combined["system"] == "CrTiMoB", "x_Mo"].isna().any()
