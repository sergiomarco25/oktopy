"""survey.de_dataset must treat an empty or header-only de_log.tsv like a missing one."""
from pathlib import Path

from oktopy import survey


def _cache(tmp_path, ds, text=None):
    d = Path(tmp_path) / ds
    d.mkdir(parents=True)
    if text is not None:
        (d / "de_log.tsv").write_text(text)
    return d


def test_zero_byte_log_returns_empty(tmp_path):
    d = _cache(tmp_path, "ds_empty", "")
    out = survey.de_dataset(tmp_path, "ds_empty", ["case_vs_control"], survey.opts())
    assert out.empty


def test_missing_log_returns_empty(tmp_path):
    d = _cache(tmp_path, "ds_missing", None)
    out = survey.de_dataset(tmp_path, "ds_missing", ["case_vs_control"], survey.opts())
    assert out.empty


def test_header_only_log_returns_empty(tmp_path):
    d = _cache(tmp_path, "ds_header", "gene\tlogFC\tp\tpadj\tregion\tcell_class\tcontrast\tn_case\tn_ref\n")
    out = survey.de_dataset(tmp_path, "ds_header", ["case_vs_control"], survey.opts())
    assert out.empty


def test_whitespace_only_log_returns_empty(tmp_path):
    d = _cache(tmp_path, "ds_ws", "\n")
    out = survey.de_dataset(tmp_path, "ds_ws", ["case_vs_control"], survey.opts())
    assert out.empty
