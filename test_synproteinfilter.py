from __future__ import annotations

import math
import sys
import types
from pathlib import Path

import pytest

PLUMA = Path(__file__).resolve().parent.parent / "PluMA"
sys.path.insert(0, str(PLUMA))

stub = types.ModuleType("PyPluMA")
stub._prefix = ""
stub.prefix = lambda: stub._prefix
sys.modules["PyPluMA"] = stub

from SynProteinFilterPlugin import SynProteinFilterPlugin  # noqa: E402


MAXQUANT_ROWS = [
    "Majority protein IDs\tModifications\tIntensity PD_001\tIntensity CTRL_001",
    "P37840;P37840-2\tUnmodified\t100\t200",
    "P37840\tPhospho (S129)\t50\t60",
    "P10636\tUnmodified\t9999\t9999",
]

LFQ_ROWS = [
    "Majority protein IDs\tModifications\tLFQ intensity PD_001\tLFQ intensity CTRL_001",
    "P37840;P37840-2\tUnmodified\t100\t200",
    "P10636\tUnmodified\t9999\t9999",
]


def write_input(tmp_path: Path, rows: list[str], name: str = "input.txt") -> None:
    (tmp_path / name).write_text("\n".join(rows) + "\n")


def write_params(tmp_path: Path, **kv: str) -> Path:
    params = tmp_path / "params.txt"
    lines = "\n".join(f"{k}\t{v}" for k, v in kv.items())
    params.write_text(lines + "\n")
    return params


def run(params: Path, tmp_path: Path) -> list[str]:
    stub._prefix = str(tmp_path)
    plugin = SynProteinFilterPlugin()
    plugin.input(str(params))
    plugin.run()
    out = tmp_path / "out.csv"
    plugin.output(str(out))
    return out.read_text().splitlines()


def test_form_total_sums_all_matching_modifications(tmp_path: Path) -> None:
    write_input(tmp_path, MAXQUANT_ROWS)
    params = write_params(
        tmp_path, input="input.txt", accession="P37840", form="total", normalize="none"
    )
    lines = run(params, tmp_path)
    assert lines[0] == '"","alpha_synuclein_total"'
    # total: row1 (unmodified) + row2 (phospho) = 150 / 260
    assert lines[1] == '"PD_001",150.0'
    assert lines[2] == '"CTRL_001",260.0'


def test_form_ps129_filters_by_modification_column(tmp_path: Path) -> None:
    write_input(tmp_path, MAXQUANT_ROWS)
    params = write_params(
        tmp_path,
        input="input.txt",
        accession="P37840",
        form="ps129",
        normalize="none",
        feature_name="alpha_synuclein_ps129",
    )
    lines = run(params, tmp_path)
    assert lines[0] == '"","alpha_synuclein_ps129"'
    # only the "Phospho (S129)" row matches
    assert lines[1] == '"PD_001",50.0'
    assert lines[2] == '"CTRL_001",60.0'


def test_background_protein_never_matches_accession(tmp_path: Path) -> None:
    write_input(tmp_path, MAXQUANT_ROWS)
    params = write_params(
        tmp_path, input="input.txt", accession="P10636", form="ps129", normalize="none"
    )
    lines = run(params, tmp_path)
    # P10636 rows are all "Unmodified" so ps129 form matches none of them
    assert lines[1] == '"PD_001",0'
    assert lines[2] == '"CTRL_001",0'


def test_multi_accession_cell_matches_base_accession(tmp_path: Path) -> None:
    write_input(tmp_path, MAXQUANT_ROWS)
    params = write_params(
        tmp_path, input="input.txt", accession="P37840", form="total", normalize="none"
    )
    lines = run(params, tmp_path)
    # "P37840;P37840-2" row contributes despite the trailing isoform suffix
    assert lines[1] == '"PD_001",150.0'


def test_normalize_log2(tmp_path: Path) -> None:
    write_input(tmp_path, MAXQUANT_ROWS)
    params = write_params(
        tmp_path, input="input.txt", accession="P37840", form="total", normalize="log2"
    )
    lines = run(params, tmp_path)
    value = float(lines[1].split(",", 1)[1])
    assert value == pytest.approx(math.log2(150.0 + 1.0))


def test_normalize_none_is_raw_sum(tmp_path: Path) -> None:
    write_input(tmp_path, MAXQUANT_ROWS)
    params = write_params(
        tmp_path, input="input.txt", accession="P37840", form="total", normalize="none"
    )
    lines = run(params, tmp_path)
    assert lines[1] == '"PD_001",150.0'


def test_lfq_intensity_columns_are_detected(tmp_path: Path) -> None:
    write_input(tmp_path, LFQ_ROWS)
    params = write_params(
        tmp_path, input="input.txt", accession="P37840", form="total", normalize="none"
    )
    lines = run(params, tmp_path)
    assert lines[0] == '"","alpha_synuclein_total"'
    assert lines[1] == '"PD_001",100.0'
    assert lines[2] == '"CTRL_001",200.0'


def test_unknown_form_raises_value_error(tmp_path: Path) -> None:
    write_input(tmp_path, MAXQUANT_ROWS)
    params = write_params(tmp_path, input="input.txt", form="bogus")
    stub._prefix = str(tmp_path)
    plugin = SynProteinFilterPlugin()
    with pytest.raises(ValueError, match="unknown form"):
        plugin.input(str(params))


def test_unknown_normalize_raises_value_error(tmp_path: Path) -> None:
    write_input(tmp_path, MAXQUANT_ROWS)
    params = write_params(tmp_path, input="input.txt", normalize="bogus")
    stub._prefix = str(tmp_path)
    plugin = SynProteinFilterPlugin()
    with pytest.raises(ValueError, match="unknown normalize"):
        plugin.input(str(params))


def test_output_format_header_and_quoted_rows(tmp_path: Path) -> None:
    write_input(tmp_path, MAXQUANT_ROWS)
    params = write_params(
        tmp_path,
        input="input.txt",
        accession="P37840",
        form="total",
        normalize="none",
        feature_name="alpha_synuclein_total",
    )
    lines = run(params, tmp_path)
    assert lines[0] == '"","alpha_synuclein_total"'
    assert lines[1].startswith('"PD_001",')
    assert lines[2].startswith('"CTRL_001",')
