"""Donor metadata per dataset: what each harmonised dataset reports about its donors, summarised per diagnosis group.

The columns come from the project's config/harmonise.toml, so the engine names none of them:
  obs            the schema columns every dataset carries; those between the unit keys and the cell labels are the
                 donor-level ones of harmonised/<dataset>_donors.tsv (sex, age, the stage column, ...)
  donor_extras   further donor-level columns a dataset may carry (genotype, other stagings, cognition, ...), kept in
                 the cell obs of harmonised/<dataset>.h5ad

`load` returns one row per dataset x column x group ("all" and each diagnosis) with the donors that report a value,
the donors that do not, and a summary: counts per value for categories and for numbers with few distinct values
(stages, scores), otherwise the median and range. Only aggregates leave this module, never a donor's row. The store
keeps them as table `donor_meta`; the atlas shows them on the dataset pages and the Datasets page. Nothing here is
read by the rating.
"""
from __future__ import annotations

import json
import tomllib
from pathlib import Path

import pandas as pd

KEYS = ("dataset", "donor", "sample", "region", "author_cell_type", "cell_class")
GROUP_COLS = ("disease", "disease_raw")  # the grouping itself, not summarised
DEFAULT_OBS = ["dataset", "donor", "sample", "region", "disease", "disease_raw", "sex", "age", "pmi", "stage",
               "author_cell_type", "cell_class"]
LEVELS = 12        # numbers are counted per value (stages, scores) when they have at most 7 distinct values, or at
FEW = 7            # most LEVELS with at least 3 donors per value; otherwise median and range (age, PMI)
MISSING = {"", "nan", "none", "na", "n/a", "unknown", "not reported", "not_reported", "<na>"}
COLUMNS = ["dataset", "column", "grp", "kind", "n", "n_missing", "summary", "counts"]
ALL = "all"


def spec(root: Path) -> dict:
    f = Path(root) / "config" / "harmonise.toml"
    return tomllib.loads(f.read_text()) if f.is_file() else {}


def columns(sp: dict) -> tuple[list[str], list[str]]:
    """(donor-table columns, donor_extras) of a harmonise spec, without the unit keys and the diagnosis."""
    obs = list(sp.get("obs", DEFAULT_OBS))
    base = [c for c in obs if c not in KEYS and c not in GROUP_COLS]
    extras = [c for c in sp.get("donor_extras", []) if c not in base and c not in KEYS and c not in GROUP_COLS]
    return base, extras


def _clean(s: pd.Series) -> pd.Series:
    s = s.astype(object).where(s.notna(), None)
    return s.map(lambda v: None if v is None or str(v).strip().lower() in MISSING else v)


def _num(v: float) -> str:
    return f"{v:g}" if abs(v) < 1e6 else f"{v:.3g}"


def kind_of(values: pd.Series) -> str:
    """How a column is summarised, decided once over all donors of a dataset: levels, numeric, categories, many or
    none."""
    have = _clean(values).dropna()
    if not len(have):
        return "none"
    num = pd.to_numeric(have, errors="coerce")
    k = (num if num.notna().all() else have.astype(str)).nunique()
    if num.notna().all():
        return "levels" if k <= FEW or (k <= LEVELS and len(have) >= 3 * k) else "numeric"
    return "categories" if k <= LEVELS else "many"


def summarise(values: pd.Series, kind: str | None = None) -> dict:
    """{kind, n, n_missing, summary, counts} of one column's per-donor values (one value per donor); `kind` as
    kind_of decides it for the dataset's donors (default: from these values)."""
    kind = kind or kind_of(values)
    v = _clean(values)
    have = v.dropna()
    out = dict(n=int(len(have)), n_missing=int(len(v) - len(have)), counts="")
    if not len(have):
        return dict(out, kind=kind, summary="not reported")
    num = pd.to_numeric(have, errors="coerce")
    if kind in ("levels", "numeric"):
        if kind == "levels":
            c = num.value_counts().sort_index()
            counts = {_num(k): int(n) for k, n in c.items()}
            return dict(out, kind="levels", counts=json.dumps(counts),
                        summary="; ".join(f"{k}: {n}" for k, n in counts.items()))
        return dict(out, kind="numeric", summary=f"median {_num(num.median())} ({_num(num.min())}-{_num(num.max())})")
    c = have.astype(str).value_counts()
    if kind == "many":
        return dict(out, kind="many", summary=f"{len(c)} distinct values")
    counts = {k: int(n) for k, n in c.items()}
    return dict(out, kind="categories", counts=json.dumps(counts), summary="; ".join(f"{k}: {n}" for k, n in counts.items()))


def obs_columns(h5ad: Path, cols: list[str]) -> pd.DataFrame:
    """The donor column and the named obs columns of an h5ad file, read without the matrix (h5py and anndata's
    read_elem); empty when the file, the columns or the readers are missing."""
    try:
        import h5py
        try:
            from anndata.io import read_elem
        except ImportError:
            from anndata.experimental import read_elem
    except ImportError:
        return pd.DataFrame()
    if not Path(h5ad).is_file():
        return pd.DataFrame()
    with h5py.File(h5ad, "r") as h:
        obs = h["obs"]
        have = [c for c in cols if c in obs and c != "donor"]
        if "donor" not in obs or not have:
            return pd.DataFrame()
        return pd.DataFrame({c: pd.Series(read_elem(obs[c])) for c in ["donor", *have]})


def per_donor(donor_table: pd.DataFrame, extras: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per donor: the donor table's first row of each donor, joined with the first non-missing value of each
    extra column per donor."""
    d = donor_table.drop_duplicates("donor").set_index("donor")
    if extras is not None and len(extras):
        e = extras.copy()
        for c in e.columns:
            if c != "donor":
                e[c] = _clean(e[c])
        e = e.groupby(e["donor"].astype(str), observed=True).first().drop(columns="donor", errors="ignore")
        d.index = d.index.astype(str)
        d = d.join(e[[c for c in e.columns if c not in d.columns]], how="left")
    return d.reset_index()


def summarise_dataset(ds: str, donors: pd.DataFrame, cols: list[str]) -> list[dict]:
    """Rows of `donor_meta` for one dataset: each column that any donor reports, for all donors and per diagnosis."""
    rows = []
    groups = [(ALL, donors)]
    if "disease" in donors:
        groups += [(str(k), g) for k, g in donors.groupby(donors["disease"].astype(str), observed=True)]
    for c in cols:
        if c not in donors or _clean(donors[c]).dropna().empty:
            continue
        kind = kind_of(donors[c])
        for grp, g in groups:
            rows.append(dict(dataset=ds, column=c, grp=grp, **summarise(g[c], kind)))
    return rows


def load(harmonised: Path, root: Path) -> pd.DataFrame:
    """Table `donor_meta` for every harmonised/<dataset>_donors.tsv (empty without harmonised data)."""
    base, extras = columns(spec(root))
    rows = []
    for f in sorted(Path(harmonised).glob("*_donors.tsv")):
        ds = f.name[: -len("_donors.tsv")]
        table = pd.read_csv(f, sep="\t", low_memory=False, dtype=str)
        donors = per_donor(table, obs_columns(Path(harmonised) / f"{ds}.h5ad", extras) if extras else None)
        rows += summarise_dataset(ds, donors, base + extras)
    return pd.DataFrame(rows, columns=COLUMNS)
