"""Group comparisons of each claim's re-tests: does the claim hold in each group of datasets, and do the groups differ?
(oktopy engine; opt-in with [groups] in config/project.toml, off by default.)

A grouping is a dataset attribute: species, tissue or region, assay, ancestry, anything with a column in
inventory/datasets.tsv. For each claim and grouping, the claim's tests (its source dataset, the other datasets, and
with [tests] cross_species the other species' datasets) are split by the attribute's value, and for each group:
  k       datasets with an informative test (z known)
  z, p    combined z (weighted Stouffer, weights sqrt(units)), positive = as claimed; two-sided p
  call    holds (p < 0.05 as claimed), opposite (p < 0.05 against), not shown (p >= 0.05); for a no-difference claim:
          holds (p >= 0.05), effect found (p < 0.05)
  est, se pooled effect (inverse variance; effects positive = as claimed, standard errors from |effect| / |z| or
          the test's own d_native / se_native); with k >= 2 the standard error is widened by the spread between the
          group's datasets (multiplied by sqrt(Q / (k - 1)) when that is above 1)
and between the groups:
  q, df, p_between  Cochran's Q between the groups' pooled effects (chi-square, df = groups - 1); only the claim's
                    most common test template counts, so that effects are on one scale; only when every group has
                    at least 2 datasets with an effect (one dataset gives no estimate of the spread between datasets)
                    and the template has a donor-level effect size (not: state existence, trajectory, communication,
                    state versus state)
  larger_in         with p_between < 0.05: the group with the largest pooled effect in the claimed direction
  pattern           holds in all / holds in <groups> only / opposite between groups / against the claim in <groups> /
                    not shown in any / one group tested
  few               a tested group has fewer than 2 datasets: a missing difference is not evidence of no difference
Group results are context: they never change a claim's rating (oktopy.rating reads only claim_dataset).

Config:
  [groups]
  by = { species = "species", tissue = "region", assay = "modality" }   # name = column of inventory/datasets.tsv,
                                                                         # "region": the regions each test used
  # "contrast": the comparison each test used, labelled by [groups.labels.<name>] (mouse models and human
  # diseases kept apart: model = "contrast" with "bleo" = "bleomycin", "silica" = "silica", "IPF" = "IPF" ...)
  [groups.labels.assay]          # optional, per grouping: regular expression -> label, first match wins
  "Xenium|CosMx" = "imaging panel"
Output: store tables claim_group (one row per claim x grouping x group) and claim_group_diff (claim x grouping).
"""
import math
import re

import numpy as np
import pandas as pd
from scipy import stats

UP, DOWN = {"up", "enriched", "associated_pos", "exists"}, {"down", "depleted", "associated_neg"}
GROUP_COLS = ["claim_id", "grouping", "grp", "k", "datasets", "z", "p", "call", "est", "se", "own"]
DIFF_COLS = ["claim_id", "grouping", "n_groups", "pattern", "q", "df", "p_between", "larger_in", "few"]
# templates without a donor-level effect size on a common scale: no test between groups (existence of a state, order
# along a trajectory, ligand-receptor pairs, one state against another)
NO_EFFECT = {"state_existence", "trajectory_genes", "communication_genes", "state_versus", "communication_within"}


def settings(cfg_dict):
    """[groups] of the project config: (by, labels), or None when off."""
    g = (cfg_dict or {}).get("groups") or {}
    by = g.get("by") or {}
    if not by:
        return None
    return dict(by), {k: list((v or {}).items()) for k, v in (g.get("labels") or {}).items()}


def label(value, rules):
    """A dataset attribute value as its group label (first matching rule), else the value itself."""
    v = "" if value is None or (isinstance(value, float) and math.isnan(value)) else str(value).strip()
    for pat, lab in rules:
        if re.search(pat, v, flags=re.I):
            return lab
    return v or "not reported"


PER_TEST = ("region", "contrast")  # groupings read from each test, not from the dataset


def contrast_labels(contrasts, labels):
    """contrast code -> group label (the grouping's [groups.labels] rules on the code), for a "contrast" grouping."""
    return {c: label(c, labels) for c in sorted({str(x) for x in contrasts if x is not None and str(x) != "nan"})}


def attributes(datasets_tsv, by, labels):
    """dataset -> {grouping: label} from inventory/datasets.tsv (keyed by its dataset, else cohort, column)."""
    t = datasets_tsv.fillna("")
    key = next((k for k in ("dataset", "cohort") if k in t.columns), None)
    out = {}
    if key is None:
        return out
    for _, r in t.iterrows():
        out[str(r[key]).strip()] = {g: label(r.get(col, ""), labels.get(g, [])) for g, col in by.items()
                                    if col not in PER_TEST}
    return out


def oriented(tests, direction, raw_sign_templates):
    """z and effect with positive = as claimed (the convention of oktopy.claim_meta), and a standard error."""
    t = tests.copy()
    sign = t.claim_id.map(direction).map(lambda v: 1 if v in UP else -1 if v in DOWN else 1)
    raw = t.template_used.isin(raw_sign_templates)
    t["zo"] = np.where(raw, t.z * sign, t.z)
    eff = pd.to_numeric(t.effect, errors="coerce").abs() * np.sign(t.zo)
    se = pd.to_numeric(t.effect, errors="coerce").abs() / t.zo.abs()
    if "d_native" in t and "se_native" in t:
        dn, sn = pd.to_numeric(t.d_native, errors="coerce"), pd.to_numeric(t.se_native, errors="coerce")
        have = dn.notna() & sn.notna() & (sn > 0)
        eff = eff.where(~have, dn.abs() * np.sign(t.zo))
        se = se.where(~have, sn)
    ok = np.isfinite(eff) & np.isfinite(se) & (se > 0)
    t["eo"], t["se"] = eff.where(ok), se.where(ok)
    t["units"] = (pd.to_numeric(t.n_case, errors="coerce").fillna(0) +
                  pd.to_numeric(t.n_ref, errors="coerce").fillna(0)).clip(lower=1)
    return t


def pool_group(g, null_claim):
    """One group's combined z, p, call and pooled effect."""
    k = len(g)
    w = np.sqrt(g.units.values)
    z = float((w * g.zo.values).sum() / np.sqrt((w ** 2).sum()))
    p = float(2 * stats.norm.sf(abs(z)))
    if null_claim:
        call = "effect found" if p < 0.05 else "holds"
    else:
        call = "holds" if p < 0.05 and z > 0 else "opposite" if p < 0.05 else "not shown"
    e = g.dropna(subset=["eo", "se"])
    est = se = np.nan
    if len(e):
        wi = 1 / e.se.values ** 2
        est = float((wi * e.eo.values).sum() / wi.sum())
        se = float(math.sqrt(1 / wi.sum()))
        if len(e) >= 2:
            q = float((wi * (e.eo.values - est) ** 2).sum())
            se *= math.sqrt(max(1.0, q / (len(e) - 1)))
    return dict(k=k, datasets=";".join(sorted(g.dataset)), z=z, p=p, call=call, est=est, se=se)


def pattern(rows, null_claim):
    """The pattern of the group calls."""
    tested = [r for r in rows if r["k"] > 0]
    if len(tested) < 2:
        return "one group tested"
    holds = [r["grp"] for r in tested if r["call"] == "holds"]
    against = [r["grp"] for r in tested if r["call"] in ("opposite", "effect found")]
    if len(holds) == len(tested):
        return "holds in all"
    if len(against) == len(tested):
        return "against the claim in all"
    if holds and against:
        return "opposite between groups" if not null_claim else f"holds in {', '.join(holds)} only"
    if holds:
        return f"holds in {', '.join(holds)} only"
    if against:
        return f"against the claim in {', '.join(against)}"
    return "not shown in any"


def compute(tests, direction, null_claims, attrs, by, raw_sign_templates, own_species=None, ds_species=None,
            labels=None):
    """claim_group and claim_group_diff tables.

    tests: rows of claim_dataset (and claim_dataset_species), with claim_id, dataset, role, variant, template_used,
    outcome, effect, z, n_case, n_ref, regions_tested (d_native, se_native when present). direction: claim -> claimed
    direction; null_claims: claim ids of no-difference claims; attrs: dataset -> {grouping: label}; by: the groupings
    ({name: column}). own_species / ds_species (optional): claim -> species and dataset -> species, to mark the
    claim's own species group. labels: the [groups.labels] rules, used by a "contrast" grouping (the comparison
    each test used: bleomycin, silica, a genetic model, IPF, another ILD ... kept apart, not pooled by species)."""
    t = tests[(tests.outcome != "not_testable") & tests.z.notna()].copy()
    if "variant" in t:  # one variant per claim: the main one ("both" or none), else the first that is not "revised"
        v = t.variant.fillna("").replace("both", "")
        t = t.assign(_v=v)
        first = (t[t._v.ne("revised")].sort_values("_v").groupby("claim_id")._v.first())
        t = t[t._v.eq(t.claim_id.map(first))].drop(columns="_v")
    t = oriented(t, direction, raw_sign_templates)
    g_rows, d_rows = [], []
    for cid, c in t.groupby("claim_id"):
        null = cid in null_claims
        modal = c.template_used.mode().iloc[0] if c.template_used.notna().any() else None
        for grouping, col in by.items():
            if col == "region":
                key = c.regions_tested.fillna("").astype(str).replace("", "not reported")
            elif col == "contrast":
                rules = (labels or {}).get(grouping, [])
                key = (c.contrast if "contrast" in c else pd.Series("", index=c.index)).map(
                    lambda v: label(v, rules) if isinstance(v, str) and v else "not reported")
            else:
                key = c.dataset.map(lambda d: attrs.get(d, {}).get(grouping, "not reported"))
            rows = []
            for grp, g in c.groupby(key.values):
                r = dict(claim_id=cid, grouping=grouping, grp=grp, **pool_group(g, null))
                if modal is not None:  # the difference test uses the modal template only (one effect scale)
                    m = pool_group(g[g.template_used.eq(modal)], null) if g.template_used.eq(modal).any() else None
                    r["_est"], r["_se"] = (m["est"], m["se"]) if m else (np.nan, np.nan)
                    r["_k"] = int(g[g.template_used.eq(modal)].dropna(subset=["eo", "se"]).shape[0])
                r["own"] = (int(grp.lower() == str(own_species.get(cid, "")).lower())
                            if own_species is not None and grouping == "species" else None)
                rows.append(r)
            eff = [r for r in rows if np.isfinite(r.get("_est", np.nan)) and np.isfinite(r.get("_se", np.nan))
                   and r["_se"] > 0]
            q = dfree = pb = np.nan
            larger = ""
            if len(eff) >= 2 and modal not in NO_EFFECT and all(r.get("_k", 0) >= 2 for r in eff):
                wi = np.array([1 / r["_se"] ** 2 for r in eff])
                e = np.array([r["_est"] for r in eff])
                mu = (wi * e).sum() / wi.sum()
                q, dfree = float((wi * (e - mu) ** 2).sum()), len(eff) - 1
                pb = float(stats.chi2.sf(q, dfree))
                if pb < 0.05:
                    larger = max(eff, key=lambda r: r["_est"])["grp"]
            d_rows.append(dict(claim_id=cid, grouping=grouping, n_groups=len(rows), pattern=pattern(rows, null),
                               q=q, df=dfree, p_between=pb, larger_in=larger, few=int(any(r["k"] < 2 for r in rows))))
            g_rows += [{k: r.get(k) for k in GROUP_COLS} for r in rows]
    return (pd.DataFrame(g_rows, columns=GROUP_COLS), pd.DataFrame(d_rows, columns=DIFF_COLS))


def from_store(con, root, cfg_dict, raw_sign_templates):
    """Recompute both tables from a store (used by oktopy.release after private datasets are removed)."""
    s = settings(cfg_dict)
    if s is None:
        return None
    by, labels = s
    tests = pd.read_sql("SELECT * FROM claim_dataset", con)
    if con.execute("SELECT 1 FROM sqlite_master WHERE name='claim_dataset_species'").fetchone():
        tests = pd.concat([tests, pd.read_sql("SELECT * FROM claim_dataset_species", con)], ignore_index=True)
    claims = pd.read_sql("SELECT claim_id, direction, null_claim, organisms FROM claim", con)
    f = root / "inventory" / "datasets.tsv"
    attrs = attributes(pd.read_csv(f, sep="\t", dtype=str), by, labels) if f.exists() else {}
    return compute(tests, dict(zip(claims.claim_id, claims.direction)),
                   set(claims.claim_id[claims.null_claim.astype(str).isin(["1", "True", "true"])]), attrs, by,
                   raw_sign_templates, own_species=dict(zip(claims.claim_id, claims.organisms)), labels=labels)
