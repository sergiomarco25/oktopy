"""Evidence rating v2: verdict + certainty (GRADE-style) + scope of validity, for every claim in the store.

Rules: claims/RATING.md (version RATING_VERSION below; keep the two equal; tests/test_rating_doc.py checks it).
Facts about the project's datasets and test templates come from the [claims] and [rating] tables of its config file
(oktopy.config): which templates form each family, datasets of sorted nuclei, datasets that may share donors, papers
whose claims were made on another cohort, and what the rating does not yet assess.

Inputs: results/store/claim_store.sqlite (`oktopy store`: claim, claim_dataset, dataset), claims/signature_coverage.tsv,
        claims/claim_evidence.tsv (old tiers, for comparison only).
Outputs: claims/store/claim_rating.tsv        one row per claim: verdict, certainty, every domain with its reason
         claims/store/rating_vs_tiers.tsv     cross-tabulation old tier x new verdict/certainty
         claims/store/rating_tests.tsv        per test: oriented z, approximate SMD, SE, weight, flags

Evidence families
  effect   group contrasts and correlations (composition, DE genes, gene-set and state-score shifts, trajectories).
           Each test's z is oriented (positive = in the claimed direction, from the engine's outcome) and converted
           to an approximate standardised mean difference: d = z * sqrt(1/n1 + 1/n2) / sqrt(m) for two groups
           (m = regions x classes combined by the engine's Stouffer step), or via r = z / sqrt(n) for correlations.
           Datasets pooled by DerSimonian-Laird random effects.
  pattern  claims that a structure exists or that two contrasts agree (state existence, concordance between two
           diseases, genetic enrichment). Their z comes from permutation or enrichment tests, not donor contrasts, so the
           verdict uses detection across datasets (weighted Stouffer of oriented z and the share detecting it).
Thresholds are initial values and are collected in THRESH for the sensitivity analysis.

Robustness (opt-in, `[rating] robustness = true`; rules 2.1.1): the method multiverse's agreement table
(results/multiverse/agreement.tsv, `oktopy multiverse summary`) lowers certainty, never changes a verdict:
  robustness  -1 when a sensitivity method that asks the primary's question and passed its shuffled-label check
              reproduces the claim in none of the datasets where the primary reproduces it (and where it was checked)
  risk of bias a test is flagged "confounded with age" when its contrast correlates with age (confound_r <= |r| <
              defining_r) and the covariate-adjusted donor score loses its reproduction; > 50% of weight flagged -> -1
Gains (a method reproducing what the primary does not) never raise anything; camera is never counted.
Without the switch the rules are those of 2.0.0 and every row records 2.0.0.

Support score (opt-in, `[rating] scheme = "score"`; rules 3.0.0): the verdict comes from a support score instead of
whether the pooled interval excludes zero, so that no single dataset decides it:
  effect   a Bayesian random-effects model of the datasets' standardised effects (prior mu ~ N(0, 1), tau ~ half-normal
           0.5, on a grid) gives the probability that the effect goes the claimed way (no-difference claims: that
           |mu| < 0.2; claims without a direction: that |mu| >= 0.2). score = 100 x that probability.
  pattern  the probability that most datasets point the claimed way: P(rate > 0.5) under Beta(1 + for, 1 + against),
           each dataset voting with the sign of its oriented z (a test that misses significance still counts for).
  Each score is recomputed leaving out each dataset in turn. Supported: score >= 95, at least two datasets, and >= 80
  whichever single dataset is left out (patterns: two datasets detect it on their own); Contradicted: the mirror
  (<= 5, at least two datasets, at most 20 without any one; patterns: two datasets contradict it on their own).
  Likely supported: score >= 80 otherwise; Likely not: <= 20; No effect (directional claims):
  P(|mu| < 0.2) >= 0.8; else Inconclusive. Certainty is assessed as before. Single-dataset evidence is never more
  than "Likely".

Usage: oktopy rating [--db claim_store.sqlite] [--out folder]
     (defaults: the configured store and claims/store/; the release builder re-rates a public store with --db/--out)
"""
import re
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from oktopy import config as cfg

ROOT = cfg.REPO

DB = cfg.STORE_DB
OUT = ROOT / "claims" / "store"
RATING_VERSION = "2.2.0"  # claims/RATING.md; written to every row of claim_rating.tsv (see main: 2.1.1 / 2.0.0)
THRESH = dict(equiv=0.2, trivial=0.2, important=0.5, large=0.8, i2_serious=0.5, i2_very=0.75, conc_serious=0.7,
              conc_very=0.6, donors_ois=200, donors_min=30, weight_major=0.5, detect_supported=2 / 3, confound_r=0.5,
              defining_r=0.9)
LEVELS = ["Very low", "Low", "Moderate", "High"]
# support score ([rating] scheme = "score", rules SCORE_VERSION; off: the interval rules above decide the verdict)
SCHEME = str(cfg.RATING.get("scheme", "interval"))
SCORE_VERSION = "3.0.0"
SCORE = dict(prior_sd=1.0, tau_sd=0.5, supported=0.95, likely=0.80, equiv=0.2)
MU_GRID, TAU_GRID = np.linspace(-4, 4, 801), np.linspace(0, 2.5, 126)
LOG_PRIOR = (stats.norm.logpdf(MU_GRID, 0, SCORE["prior_sd"])[:, None]
             + stats.halfnorm.logpdf(TAU_GRID, scale=SCORE["tau_sd"])[None, :])


def score_prob(d, se, kind="dir"):
    """Posterior probability from a random-effects model of oriented standardised effects d (positive = as claimed)
    with standard errors se: kind "dir" P(mu > 0), "null" P(|mu| < equiv), "any" P(|mu| >= equiv)."""
    d, se = np.asarray(d, float), np.asarray(se, float)
    v = se[None, None, :] ** 2 + TAU_GRID[None, :, None] ** 2
    ll = -0.5 * ((d[None, None, :] - MU_GRID[:, None, None]) ** 2 / v + np.log(v)).sum(-1) + LOG_PRIOR
    pm = np.exp(ll - ll.max()).sum(1)
    pm /= pm.sum()
    if kind == "null":
        return float(pm[np.abs(MU_GRID) < SCORE["equiv"]].sum())
    if kind == "any":
        return float(pm[np.abs(MU_GRID) >= SCORE["equiv"]].sum())
    return float(pm[MU_GRID > 0].sum())


def beta_prob(hits, n):
    """P(rate > 0.5) for `hits` of `n` datasets under a Beta(1, 1) prior."""
    return float(stats.beta.sf(0.5, 1 + hits, 1 + n - hits))


def score_verdict(out, inf, family, expected, null, d=None, se=None):
    """Rules 3.0.0: verdict from the support score and its leave-one-dataset-out range (see the module docstring)."""
    ds = list(inf.dataset) if family != "effect" else list(d.index.map(inf.dataset))
    if family == "effect":
        kind = "null" if null else "dir" if expected != 0 else "any"
        dv, sv = d.values, se.values
        f = lambda keep: score_prob(dv[keep], sv[keep], kind)
        n = len(dv)
    else:  # direction of each dataset (oriented z; outcome where z is missing); no direction: no vote
        zo = pd.to_numeric(inf.get("zo", pd.Series(np.nan, index=inf.index)), errors="coerce").values
        oc = inf.outcome.values
        sgn = np.where(np.isfinite(zo) & (zo != 0), np.sign(zo),
                       np.where(np.isin(oc, ["reproduced", "direction_only"]), 1,
                                np.where(oc == "contradicted", -1, 0)))
        if null:  # a no-difference pattern: reproduced (no difference found) is for, anything else against
            sgn = np.where(oc == "reproduced", 1, np.where(np.isin(oc, ["contradicted", "not_reproduced"]), -1, 0))
        f = lambda keep: beta_prob(int((sgn[keep] > 0).sum()), int((sgn[keep] != 0).sum()))
        n = len(sgn)
    n_for, against = int(inf.outcome.eq("reproduced").sum()), int(inf.outcome.eq("contradicted").sum())
    allk = np.ones(n, bool)
    P = f(allk)
    loo = [f(np.r_[allk[:i], False, allk[i + 1:]]) for i in range(n)] if n >= 2 else []
    lo, hi = (min(loo), max(loo)) if loo else (P, P)
    out.update(score=round(100 * P, 1), score_loo_min=round(100 * lo, 1), score_loo_max=round(100 * hi, 1),
               score_pivot=(ds[int(np.argmin(loo))] if P >= .5 else ds[int(np.argmax(loo))]) if loo else "",
               n_for=n_for, n_against=against)
    S, L = SCORE["supported"], SCORE["likely"]
    firm_for = family == "effect" or n_for >= 2  # patterns: two datasets must detect it on their own
    if P >= S and n >= 2 and lo >= L and firm_for:
        v = "Supported (no effect)" if null else "Supported"
    elif P >= L:
        v = "Likely supported"
    elif P <= 1 - S and n >= 2 and hi <= 1 - L and (family == "effect" or against >= 2):
        v = "Contradicted"
    elif P <= 1 - L:
        v = "Likely not"
    elif family == "effect" and kind == "dir" and score_prob(d.values, se.values, "null") >= L:
        v = "No effect"
    elif family == "pattern" and float((inf.zo > 0).mean()) >= THRESH["detect_supported"]:
        v = "Partly supported"
    else:
        v = "Inconclusive"
    out["verdict"] = v
# project facts ([rating] and [claims] of the config file)
EFFECT_T = set(cfg.RATING.get("effect_templates", []))
PATTERN_T = set(cfg.RATING.get("pattern_templates", [])) | {"de_landscape"}  # 0.8.0: the DE-landscape test is a pattern
# organisms whose evidence is indirect for the field (indirectness -2 when the claim names one): [rating]
# indirect_organisms, default ["macaque"] as before 0.8.0. A mouse claim tested in mouse data is direct evidence for it;
# how mouse results bear on human disease is shown by the other-species tests and group comparisons, never the rating
INDIRECT_ORG = [str(x).lower() for x in cfg.RATING.get("indirect_organisms", ["macaque"])]
ENRICHED_SORT = set(cfg.RATING.get("enriched_sort", []))  # sorted nuclei: composition is not tissue composition
# datasets that may share donors (not verified); reported as a caveat, not merged
SHARED_BANK = {k: set(v) for k, v in cfg.RATING.get("shared_banks", {}).items()}
SHARED_CAVEAT = cfg.RATING.get("shared_bank_caveat", "{dataset} may share donors with {others} (not verified)")
NOT_ASSESSED = cfg.RATING.get("not_assessed", "")
PAPER_TO_DATASET = cfg.PAPER_TO_DATASET
# robustness domain and age-confounding flag from the method multiverse (off unless the project switches it on)
ROBUSTNESS = bool(cfg.RATING.get("robustness", False))
AGREEMENT_F = cfg.RESULTS / "multiverse" / "agreement.tsv"
SAME_QUESTION = ["limma_voom", "deseq2", "wilcoxon", "donor_score_adjusted", "propeller"]  # = multiverse.SAME_QUESTION
METHOD_NAMES = {"limma_voom": "limma-voom", "deseq2": "DESeq2", "wilcoxon": "Wilcoxon",
                "donor_score_adjusted": "the covariate-adjusted donor score", "propeller": "propeller"}
AGREE = {}  # claim id -> agreement rows that count (filled by load_agreement)
# subpopulation tests ([tests] states = true, oktopy.states): a test on transferred state labels is indirect evidence
STATES = bool(cfg.CONFIG.get("tests", {}).get("states", False))
# [rating] region_scope = "claimed" (opt-in): a claim that names a region is rated on its tests in that region only;
# its tests in other regions (`oktopy tests regions`, and cross tests of datasets without the region) are rated apart,
# one rating per other region, to show whether the claim extends beyond the region it was made for. The default,
# "pooled", keeps every region in the claim's rating, other regions counting as indirect evidence.
REGION_SCOPE = str(cfg.RATING.get("region_scope", "pooled"))
# [rating] region_targets = { label = [dataset regions] }: dataset regions rated together as one other region
REGION_TARGETS = {d: lab for lab, ds in (cfg.RATING.get("region_targets", {}) or {}).items() for d in ds}


def load_agreement(path=None):
    """Rows of the multiverse agreement table that can lower certainty: methods asking the primary's question, run
    and calibrated in that dataset, on test rows the primary reproduced. Fills AGREE (claim id -> rows)."""
    f = Path(path) if path else AGREEMENT_F
    if not f.is_file():
        raise SystemExit(f"[rating] robustness = true needs {f} (run `oktopy multiverse summary` first)")
    a = pd.read_csv(f, sep="\t", dtype={"variant": str})
    need = {"method", "claim_id", "dataset", "variant", "outcome_primary", "outcome_method", "method_calibrated"}
    if need - set(a.columns):
        raise SystemExit(f"{f} lacks {sorted(need - set(a.columns))} (re-run `oktopy multiverse summary`)")
    a["variant"] = a.variant.fillna("")
    if "age_r" not in a:
        a["age_r"] = np.nan
    cal = a.method_calibrated.astype(str).str.lower().eq("true")
    a = a[a.method.isin(SAME_QUESTION) & cal & a.outcome_method.ne("not_testable") & a.outcome_primary.eq("reproduced")]
    AGREE.clear()
    AGREE.update(dict(tuple(a.groupby("claim_id"))))
    return a


def robustness_check(inf, claim_id):
    """Per method: datasets where the primary reproduces the claim and the method was checked, and whether it kept
    any of them. Returns (methods that lost everywhere {method: [datasets]}, datasets confounded with age)."""
    a = AGREE.get(claim_id)
    if a is None or inf.empty:
        return {}, set()
    rated = set(zip(inf.dataset, inf.variant.fillna("").astype(str)))
    a = a[[(d, v) in rated for d, v in zip(a.dataset, a.variant)]]
    lost = {}
    for m, g in a.groupby("method"):
        kept = g.groupby("dataset").outcome_method.agg(lambda o: o.eq("reproduced").any())
        if len(kept) and not kept.any():
            lost[m] = sorted(kept.index)
    adj = a[a.method.eq("donor_score_adjusted")]
    conf = set()
    for d, g in adj.groupby("dataset"):
        r = g.age_r.abs()  # confounded, not defined by age (|r| >= defining_r: an age contrast, age is not adjusted)
        if not g.outcome_method.eq("reproduced").any() and ((r >= THRESH["confound_r"]) & (r < THRESH["defining_r"])).any():
            conf.add(d)
    return lost, conf


def dl_meta(y, se):
    """DerSimonian-Laird random effects: pooled estimate, SE, tau2, I2, 95% prediction interval."""
    y, v = np.asarray(y, float), np.asarray(se, float) ** 2
    w = 1 / v
    fe = (w * y).sum() / w.sum()
    q = (w * (y - fe) ** 2).sum()
    k = len(y)
    c = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (q - (k - 1)) / c) if k > 1 and c > 0 else 0.0
    ws = 1 / (v + tau2)
    est = (ws * y).sum() / ws.sum()
    se_est = np.sqrt(1 / ws.sum())
    i2 = max(0.0, (q - (k - 1)) / q) if k > 1 and q > 0 else 0.0
    if k >= 3:
        t = stats.t.ppf(0.975, k - 2)
        pi = (est - t * np.sqrt(tau2 + se_est ** 2), est + t * np.sqrt(tau2 + se_est ** 2))
    else:
        pi = (np.nan, np.nan)
    return dict(est=est, se=se_est, tau2=tau2, i2=i2, pi_lo=pi[0], pi_hi=pi[1], weights=ws / ws.sum())


def orient(row, expected):
    """Oriented z: positive = in the claimed direction. The engine's outcome already encodes the orientation."""
    z = abs(float(row.z))
    if expected == 0:
        return float(row.z)  # direction-free claims keep the data sign
    return z if row.outcome in ("reproduced", "direction_only") else -z


def to_smd(zo, n1, n2, m):
    m = max(1, int(m) if np.isfinite(m) else 1)
    if n2 and n2 > 0 and n1 and n1 > 0:
        d = zo * np.sqrt(1 / n1 + 1 / n2) / np.sqrt(m)
        d = float(np.clip(d, -3, 3))
        se = np.sqrt(1 / n1 + 1 / n2 + d ** 2 / (2 * (n1 + n2)))
        return d, se, "two-group"
    n = n1 if n1 else np.nan
    if not n or n < 5:
        return np.nan, np.nan, "too few units"
    r = float(np.clip(zo / np.sqrt(n) / np.sqrt(m), -0.95, 0.95))
    d = 2 * r / np.sqrt(1 - r ** 2)
    se = np.sqrt(4 / ((n - 1) * (1 - r ** 2)))
    return d, se, "correlation"


def load():
    con = sqlite3.connect(DB)
    claims = pd.read_sql("SELECT * FROM claim", con)
    tests = pd.read_sql("SELECT * FROM claim_dataset", con)
    ds = pd.read_sql("SELECT dataset, cohort FROM dataset", con)
    con.close()
    for c in ("z", "p", "effect", "n_case", "n_ref", "d_native", "se_native"):
        if c not in tests:
            tests[c] = np.nan
        tests[c] = pd.to_numeric(tests[c], errors="coerce")
    raw = []  # n_tests is not in the store: read it from the engine outputs
    base = cfg.RESULTS / "tests"
    for sub in ("internal", "internal_gwas", "cross", "cross_gwas"):
        for f in sorted((base / sub).glob("*.tsv")):
            t = pd.read_csv(f, sep="\t", usecols=lambda c: c in ("claim_id", "dataset", "variant", "n_tests"))
            raw.append(t)
    nt = (pd.concat(raw).drop_duplicates(["claim_id", "dataset", "variant"]) if raw  # none yet in a new project
          else pd.DataFrame(columns=["claim_id", "dataset", "variant", "n_tests"]))
    nt["variant"] = nt["variant"].astype(object)  # all-empty in a project without claim variants: read as float
    tests = tests.merge(nt, on=["claim_id", "dataset", "variant"], how="left")
    cov_f, old_f = ROOT / "claims" / "signature_coverage.tsv", ROOT / "claims" / "claim_evidence.tsv"
    cov = (pd.read_csv(cov_f, sep="\t").set_index("claim_id").coverage if cov_f.exists()
           else pd.Series(dtype=object, name="coverage"))
    old = (pd.read_csv(old_f, sep="\t", low_memory=False).set_index("claim_id").tier if old_f.exists()
           else pd.Series(dtype=object, name="tier"))
    return claims, tests, ds, cov, old


def pick_variant(t):
    order = {"both": 0, "revised": 1, "preprint": 2}
    t = t.assign(_o=t.variant.map(order).fillna(3))
    return t.sort_values("_o").drop_duplicates(["claim_id", "dataset"]).drop(columns="_o")


def rate_claim(c, t, cohort_of, cov):
    expected = {"up": 1, "enriched": 1, "associated_pos": 1, "exists": 1, "down": -1, "depleted": -1,
                "associated_neg": -1}.get(c.direction, 0)
    source = PAPER_TO_DATASET.get(c.paper, c.source_dataset)
    inf = t[t.outcome.isin(["reproduced", "direction_only", "not_reproduced", "contradicted"]) & t.z.notna()].copy()
    if expected == 0 and len(inf) and inf.template_used.astype(str).str.startswith("design_").all():
        expected = 1  # curated designs (oktopy.designs) report z oriented to what the claim says (positive = as
        #               claimed), so a claim without an up/down direction is judged in the direction its design tests
    out = dict(claim_id=c.claim_id, family="", verdict="Untested", certainty="Very low", start="Very low",
               k_tests=len(inf), k_cohorts=0, est=np.nan, lo=np.nan, hi=np.nan, i2=np.nan, concordance=np.nan,
               z_comb=np.nan, detect=np.nan,
               donors=0, rob=0, inconsistency=0, indirectness=0, imprecision=0, dependence=0, upgrade=0,
               reasons="", not_assessed="", scope_tested="", scope_held="", caveats="")
    if ROBUSTNESS:  # its own domain column, after dependence
        out = {k2: v2 for k, v in out.items() for k2, v2 in ([(k, v), ("robustness", 0)] if k == "dependence" else [(k, v)])}
    if inf.empty:
        out["reasons"] = "no informative test; rests on the paper's own analysis" + (
            " at cell level" if "cell" in str(c.unit_of_analysis).lower() else "")
        return out, []
    inf["zo"] = inf.apply(lambda r: orient(r, expected), axis=1)
    templates = set(inf.template_used)
    family = "pattern" if templates & PATTERN_T and not templates & EFFECT_T else "effect"
    out["family"] = family
    inf["cohort"] = inf.dataset.map(cohort_of)
    out["k_cohorts"] = inf.cohort.nunique()
    out["donors"] = int((inf.n_case.fillna(0) + inf.n_ref.fillna(0)).sum())
    reasons, flags_rows = [], []

    # ---- per-test flags
    claimed_regions = set(str(c.regions).split(";")) if c.regions else set()
    lost, confounded = robustness_check(inf, c.claim_id) if ROBUSTNESS else ({}, set())
    if ROBUSTNESS:  # risk-of-bias flags kept apart from `flag`, which counts towards indirectness
        inf["rob_flag"] = np.where(inf.dataset.isin(confounded), "confounded with age", "")
    for i, r in inf.iterrows():
        f = []
        if r.role != "source" and r.region_match == "other":
            f.append("other region")
        if c.cell_state and str(cov.get(c.claim_id, "")) in ("partial", "text_only", "none") \
                and r.template_used in ("state_genes_shift", "geneset_shift", "state_existence"):
            f.append("partial proxy for the state")
        if r.template_used == "composition_clr" and r.dataset in ENRICHED_SORT:
            f.append("sorted nuclei")
        if str(r.get("bulk_proxy", "")) == "cell type":  # [pipeline] bulk: the whole sample for a named cell type
            f.append("bulk sample for a cell type")
        if str(r.get("state_source", "")) == "transferred":  # [tests] states: labels from another dataset's authors
            f.append("transferred state labels")
        if str(r.get("state_source", "")) == "markers":  # [tests] states, 0.9.0: cells gated on the state's markers
            f.append("marker-gated state labels")
        if str(r.get("state_relation", "")) == "partial":  # other-species rating: the counterpart state overlaps only
            f.append("partial state counterpart")
        inf.at[i, "flag"] = ";".join(f)

    # ---- verdict and pooled estimate
    if family == "effect":
        conv = inf.apply(lambda r: (float(r.d_native) * (1 if expected == 0 or r.zo * np.sign(r.d_native) >= 0 else -1),
                                    float(r.se_native), "native") if pd.notna(r.get("d_native")) else
                         to_smd(r.zo, r.n_case, r.n_ref, r.n_tests if pd.notna(r.n_tests) else 1), axis=1)
        inf["d"], inf["se_d"], inf["conv"] = [x[0] for x in conv], [x[1] for x in conv], [x[2] for x in conv]
        ok = inf[np.isfinite(inf.d) & np.isfinite(inf.se_d)]
        if ok.empty:
            out["reasons"] = "tests too small to estimate an effect"
            return out, []
        m = dl_meta(ok.d, ok.se_d)
        inf.loc[ok.index, "weight"] = m["weights"]
        est, se = m["est"], m["se"]
        lo, hi = est - 1.96 * se, est + 1.96 * se
        out.update(est=est, lo=lo, hi=hi, i2=m["i2"])
        if c.null_claim in (1, True, "True", "1"):
            out["verdict"] = "Supported (no effect)" if -THRESH["equiv"] < lo and hi < THRESH["equiv"] else \
                "Contradicted" if (lo > 0 or hi < 0) else "Inconclusive"
        elif expected == 0:
            out["verdict"] = "Supported" if (lo > 0 or hi < 0) else ("No effect" if -THRESH["equiv"] < lo and hi < THRESH["equiv"] else "Inconclusive")
        else:
            out["verdict"] = "Supported" if lo > 0 else "Contradicted" if hi < 0 else \
                "No effect" if -THRESH["equiv"] < lo and hi < THRESH["equiv"] else "Inconclusive"
        weights = inf.weight.fillna(0)
        pi_cross = m["pi_lo"] < 0 < m["pi_hi"] if np.isfinite(m["pi_lo"]) else False
        if SCHEME == "score":
            score_verdict(out, inf, family, expected, c.null_claim in (1, True, "True", "1"), ok.d, ok.se_d)
    else:
        w = np.sqrt(inf.n_case.fillna(1).clip(lower=1) + inf.n_ref.fillna(0))
        zc = float((w * inf.zo).sum() / np.sqrt((w ** 2).sum()))
        detect = float(inf.outcome.eq("reproduced").mean())
        same_dir = float((inf.zo > 0).mean())
        out.update(z_comb=zc, detect=detect, i2=np.nan)
        if c.null_claim in (1, True, "True", "1"):
            out["verdict"] = "Supported (no effect)" if detect >= THRESH["detect_supported"] else "Contradicted" \
                if inf.outcome.eq("contradicted").mean() > .5 else "Inconclusive"
        elif detect >= THRESH["detect_supported"] or (zc > 1.96 and detect >= .5):
            out["verdict"] = "Supported"
        elif zc < -1.96 or inf.outcome.eq("contradicted").mean() > .5:
            out["verdict"] = "Contradicted"
        elif same_dir >= THRESH["detect_supported"]:
            out["verdict"] = "Partly supported"  # present in the claimed direction, but not meeting the claim's
            #                                      specific criterion (e.g. a programme, not a distinct subpopulation)
        else:
            out["verdict"] = "Inconclusive"
        weights = w / w.sum()
        inf["weight"] = weights
        pi_cross = False
        if SCHEME == "score":
            score_verdict(out, inf, family, expected, c.null_claim in (1, True, "True", "1"))
    conc = float((inf.zo > 0).mean()) if expected != 0 else np.nan  # share in the claimed direction (reported)
    out["concordance"] = conc
    # agreement among datasets is judged against the pooled direction, not the claimed one: a contradicted claim
    # whose datasets agree on the opposite direction is consistent evidence
    pooled_sign = np.sign(out["est"]) if family == "effect" and np.isfinite(out["est"]) else 1
    agree = float((np.sign(inf.zo) == pooled_sign).mean()) if expected != 0 else np.nan

    # ---- starting level
    k = out["k_cohorts"]
    out["start"] = "High" if k >= 3 else "Moderate" if k == 2 else "Low"
    level = LEVELS.index(out["start"])

    # ---- risk of bias
    w_bias = float(weights[inf["flag"].str.contains("sorted nuclei", na=False)].sum())
    if w_bias > THRESH["weight_major"]:
        out["rob"] = -1
        reasons.append(f"risk of bias: {w_bias:.0%} of weight from sorted nuclei")
    if ROBUSTNESS:
        w_conf = float(weights[inf["rob_flag"].ne("")].sum())
        if w_conf > THRESH["weight_major"]:
            out["rob"] = -1
            reasons.append(f"risk of bias: {w_conf:.0%} of weight from datasets whose contrast correlates with age "
                           f"(|r| ≥ {THRESH['confound_r']:g}) and whose reproduction the covariate-adjusted donor "
                           f"score loses ({', '.join(sorted(inf.dataset[inf.rob_flag.ne('')]))})")
    # ---- inconsistency
    if family == "effect" and len(inf) >= 2:
        i2 = out["i2"]
        if i2 > THRESH["i2_very"] and np.isfinite(agree) and agree < THRESH["conc_very"]:
            out["inconsistency"] = -2
            reasons.append(f"inconsistency: I² {i2:.0%}, {agree:.0%} of datasets in the pooled direction")
        elif i2 >= THRESH["i2_serious"] or (np.isfinite(agree) and agree < THRESH["conc_serious"]) or \
                (pi_cross and out["verdict"] in ("Supported", "Contradicted")):
            out["inconsistency"] = -1
            reasons.append(f"inconsistency: I² {i2:.0%}" + (f", {agree:.0%} of datasets in the pooled direction" if np.isfinite(agree) else "")
                           + (", prediction interval crosses 0" if pi_cross else ""))
    elif family == "pattern" and len(inf) >= 2:
        detect = float(inf.outcome.eq("reproduced").mean())
        if detect < .5 and out["verdict"].startswith(("Supported", "Partly", "Likely supported")):
            out["inconsistency"] = -1
            reasons.append(f"inconsistency: detected in {detect:.0%} of datasets")
    # ---- indirectness
    ind = inf["flag"].fillna("")
    w_ind = float(weights[ind.str.len() > 0].sum())
    w_two = float(weights[ind.str.count(";") >= 1].sum())
    nonhuman = c.organisms != "human" and any(o in str(c.organisms).lower() for o in INDIRECT_ORG)
    if nonhuman or w_two > THRESH["weight_major"]:
        out["indirectness"] = -2
        reasons.append("indirectness: " + ("non-human evidence in the claim" if nonhuman else
                                           f"{w_two:.0%} of weight with two mismatches (region, state proxy)"))
    elif w_ind > THRESH["weight_major"]:
        out["indirectness"] = -1
        kinds = sorted({k for f in ind for k in f.split(";") if k})
        reasons.append(f"indirectness: {w_ind:.0%} of weight with " + ", ".join(kinds))
    # ---- imprecision
    donors = out["donors"]
    if len(inf) == 1 or donors < THRESH["donors_min"]:
        out["imprecision"] = -2
        reasons.append(f"imprecision: {len(inf)} test(s), {donors} donor units")
    elif family == "effect":
        lo_a, hi_a = sorted([abs(out["lo"]), abs(out["hi"])]) if (out["lo"] > 0 or out["hi"] < 0) else (0, max(abs(out["lo"]), abs(out["hi"])))
        wide = lo_a < THRESH["trivial"] and hi_a > THRESH["important"]
        if wide or donors < THRESH["donors_ois"]:
            out["imprecision"] = -1
            reasons.append("imprecision: " + (f"CI {out['lo']:.2f} to {out['hi']:.2f} spans trivial and important effects"
                                              if wide else f"{donors} donor units (< {THRESH['donors_ois']})"))
    elif donors < THRESH["donors_ois"]:
        out["imprecision"] = -1
        reasons.append(f"imprecision: {donors} donor units")
    # ---- dependence
    src_cohort = cohort_of.get(source, source)
    w_src = float(weights[inf.cohort.eq(src_cohort)].sum())
    if w_src >= 0.999:
        out["dependence"] = -2
        reasons.append("dependence: all evidence from the source cohort")
    elif w_src > THRESH["weight_major"]:
        out["dependence"] = -1
        reasons.append(f"dependence: {w_src:.0%} of weight from the source cohort")
    # ---- robustness (opt-in): a same-question method that passed its shuffled-label check loses every reproduction
    if lost:
        out["robustness"] = -1
        reasons.append("robustness: " + "; ".join(
            f"{METHOD_NAMES.get(m, m)} reproduces the claim in none of the datasets where the primary test does "
            f"({', '.join(ds)})" for m, ds in sorted(lost.items())))
    caveats = []
    for anchor in sorted(SHARED_BANK):
        shared = sorted(set(inf.dataset) & SHARED_BANK[anchor]) if anchor in set(inf.dataset) else []
        if shared:
            caveats.append(SHARED_CAVEAT.format(dataset=anchor, others=", ".join(shared)))
    if caveats:
        out["caveats"] = "; ".join(caveats)
    # ---- upgrades
    worst = min(out["rob"], out["inconsistency"], out["indirectness"], out["imprecision"], out["dependence"],
                out.get("robustness", 0))
    if family == "effect" and worst > -2 and out["verdict"] == "Supported" and abs(out["est"]) >= THRESH["large"] \
            and min(abs(out["lo"]), abs(out["hi"])) >= THRESH["important"]:
        out["upgrade"] = 1
        reasons.append(f"upgrade: large effect (SMD {out['est']:.2f}, CI {out['lo']:.2f} to {out['hi']:.2f})")
    bg = BACKGROUND.get(c.claim_id)
    if bg and worst > -2 and out["verdict"].startswith("Supported"):
        out["upgrade"] = min(2, out["upgrade"] + 1)
        refs = "; ".join(r["citation"].split(".")[0] + " " + re.search(r"(\d{4})\.?$", r["citation"]).group(1)
                         for r in bg["references"])
        reasons.append(f"upgrade: triangulation with {bg['evidence_type']} ({bg['id']}: {refs})")
    out["not_assessed"] = NOT_ASSESSED
    total = out["rob"] + out["inconsistency"] + out["indirectness"] + out["imprecision"] + out["dependence"] + out["upgrade"] \
        + out.get("robustness", 0)
    out["certainty"] = LEVELS[int(np.clip(level + total, 0, 3))]
    if out["verdict"] == "Untested":
        out["certainty"] = "Very low"
    out["reasons"] = "; ".join(reasons) if reasons else "no serious concerns in the domains assessed"
    # ---- scope of validity
    held = inf[inf.zo > 0] if expected != 0 else inf[inf.outcome.eq("reproduced")]
    out["scope_tested"] = ", ".join(sorted({x for v in inf.regions_tested.dropna() for x in str(v).split(";") if x}))
    out["scope_held"] = ", ".join(sorted({x for v in held.regions_tested.dropna() for x in str(v).split(";") if x}))
    flags_rows = inf.assign(claim_id=c.claim_id)[["claim_id", "dataset", "role", "template_used", "outcome", "z", "zo",
                                                  "n_case", "n_ref", "n_tests", "cohort", "flag", "weight"] +
                                                 (["d", "se_d", "conv"] if family == "effect" else []) +
                                                 (["rob_flag"] if ROBUSTNESS else [])]
    return out, [flags_rows]


BACKGROUND = {}  # claim id -> reference-knowledge record that directly supports it (claims/background.yaml)

SPECIES_COLS = ["claim_id", "target", "family", "verdict", "certainty", "k_tests", "k_cohorts", "score",
                "score_loo_min", "score_loo_max", "score_pivot", "n_for", "n_against", "est", "lo", "hi", "reasons"]
SCOPE_COLS = ["claim_id", "facet"] + SPECIES_COLS[1:]  # claim_rating_scope.tsv: facet "region" or "species"
EXTENDS = ("Supported", "Likely supported", "Supported (no effect)")
NOT_EXTENDS = ("Contradicted", "Likely not", "No effect")


def _merge_n_tests(t, sub, extra=()):
    """n_tests (and extra columns) from the engine outputs results/tests/<sub>/*.tsv, merged on the test's keys."""
    fs = sorted((cfg.RESULTS / "tests" / sub).glob("*.tsv"))
    keys = ["claim_id", "dataset", "variant", "contrast"] + (["target_region"] if sub == "regions" else [])
    cols = set(keys) | {"n_tests", *extra}
    if not fs:
        t["n_tests"] = np.nan
        return t
    raw = pd.concat([pd.read_csv(f, sep="\t", usecols=lambda c: c in cols) for f in fs], ignore_index=True)
    for k in keys:
        if k not in raw:
            raw[k] = np.nan
    raw["variant"] = raw["variant"].astype(object)
    t["variant"] = t["variant"].astype(object)
    raw = raw.drop_duplicates(keys)
    return t.drop(columns=[c for c in ("n_tests", *extra) if c in t]).merge(raw, on=keys, how="left")


def load_region_tests():
    """The other regions' tests of the store (claim_dataset_region, `oktopy tests regions`), or None."""
    con = sqlite3.connect(DB)
    have = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    t = pd.read_sql("SELECT * FROM claim_dataset_region", con) if "claim_dataset_region" in have else None
    con.close()
    if t is None or t.empty:
        return None
    for c in ("z", "p", "effect", "n_case", "n_ref", "d_native", "se_native"):
        t[c] = pd.to_numeric(t[c], errors="coerce") if c in t else np.nan
    return _merge_n_tests(t, "regions")


def region_scope_split(claims, tests):
    """[rating] region_scope = "claimed": the tests a claim's own rating reads (the source dataset's and those in the
    claimed region), and the claims tested only outside it (claim id -> the regions they were tested in)."""
    if REGION_SCOPE != "claimed":
        return tests, {}
    other = tests.role.ne("source") & tests.region_match.astype(str).eq("other")
    inf = tests.outcome.isin(["reproduced", "direction_only", "not_reproduced", "contradicted"]) & tests.z.notna()
    own = tests[~other]
    has_own = set(own[inf[~other]].claim_id)
    elsewhere = {cid: sorted({x for v in g.regions_tested.dropna() for x in str(v).split(";") if x})
                 for cid, g in tests[other & inf].groupby("claim_id") if cid not in has_own}
    return own, elsewhere


def region_ratings(claims, cohort_of, cov, tests):
    """Each claim rated again in every other region it was tested in, one rating per region (or per
    [rating] region_targets label). The tests: `oktopy tests regions` (each region of a multi-region dataset singly)
    and the cross tests of single-region datasets outside the claimed region. Never part of the claim's own rating."""
    if REGION_SCOPE != "claimed":
        return None
    single = tests[tests.role.ne("source") & tests.region_match.astype(str).eq("other")
                   & ~tests.regions_tested.astype(str).str.contains(";") & tests.regions_tested.notna()]
    parts = [single.assign(target_region=single.regions_tested.astype(str))]
    rt = load_region_tests()
    if rt is not None:
        parts.append(rt)
    t = pd.concat(parts, ignore_index=True)
    if t.empty:
        return None
    t["target"] = t.target_region.astype(str).map(lambda r: REGION_TARGETS.get(r, r))
    t["region_match"] = "same"  # direct evidence for the region rated (no other-region flag)
    rows = []
    by = dict(tuple(t.groupby("claim_id")))
    for c in claims.itertuples():
        for target, sub in by.get(c.claim_id, t.iloc[:0]).groupby("target"):
            r, _ = rate_claim(c, pick_variant(sub), cohort_of, cov)
            if r["verdict"] == "Untested":
                continue
            r["target"], r["facet"] = target, "region"
            rows.append({k: r.get(k, np.nan) for k in SCOPE_COLS})
    return pd.DataFrame(rows, columns=SCOPE_COLS)


def load_species_tests():
    """The other species' tests of the store (claim_dataset_species, [tests] cross_species), or None."""
    con = sqlite3.connect(DB)
    have = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    t = pd.read_sql("SELECT * FROM claim_dataset_species", con) if "claim_dataset_species" in have else None
    con.close()
    if t is None or t.empty:
        return None
    for c in ("z", "p", "effect", "n_case", "n_ref", "d_native", "se_native"):
        t[c] = pd.to_numeric(t[c], errors="coerce") if c in t else np.nan
    return _merge_n_tests(t, "species", ("state_relation",))


def species_ratings(claims, cohort_of, cov):
    """Support-score scheme with [tests] cross_species: each claim rated again on its tests in the other species, one
    rating per target (the test's comparison under the [groups] "contrast" grouping's labels, so mouse models stay
    apart; else the comparison code). Kept apart from the claim's own rating, which never reads these tests. A test of
    a state counterpart that only partly matches the claim's state counts as indirect evidence."""
    t = load_species_tests() if SCHEME == "score" else None
    if t is None:
        return None
    from oktopy import groups
    rules, model_of = [], {}
    s = groups.settings(cfg.CONFIG)
    if s is not None:
        key = next((g for g, col in s[0].items() if col == "contrast"), None)
        rules = s[1].get(key, []) if key else []
        f = ROOT / "inventory" / "datasets.tsv"
        grp = "model" if "model" in s[0] else "species" if "species" in s[0] else None
        if grp and f.exists():  # comparisons within cases are labelled by the dataset's model, so models stay apart
            model_of = {d: a.get(grp, "") for d, a in groups.attributes(pd.read_csv(f, sep="\t", dtype=str), *s).items()}
    t["target"] = [(f"{model_of[d]}, {groups.label(c, rules) if rules else c}" if str(c) == "within" and model_of.get(d)
                    else groups.label(c, rules) if rules else str(c)) for c, d in zip(t.contrast, t.dataset)]
    rows = []
    by = dict(tuple(t.groupby("claim_id")))
    for c in claims.itertuples():
        for target, sub in by.get(c.claim_id, t.iloc[:0]).groupby("target"):
            r, _ = rate_claim(c, pick_variant(sub), cohort_of, cov)  # one test per dataset and target
            if r["verdict"] == "Untested":
                continue
            r["target"], r["facet"] = target, "species"
            rows.append({k: r.get(k, np.nan) for k in SCOPE_COLS})
    return pd.DataFrame(rows, columns=SCOPE_COLS)


def main():
    import argparse
    import yaml
    global DB, OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", default=str(DB), help="claim store to rate (default from config/project.toml)")
    ap.add_argument("--out", default=str(OUT), help="folder for claim_rating.tsv and companions")
    a = ap.parse_args()
    DB, OUT = Path(a.db), Path(a.out)
    bgf = ROOT / "claims" / "background.yaml"
    for rec in (yaml.safe_load(bgf.read_text()) or []) if bgf.exists() else []:
        for cid in rec.get("supports_claims", []):
            BACKGROUND[cid] = rec
    claims, tests, ds, cov, old = load()
    if ROBUSTNESS:
        load_agreement()
    cohort_of = ds.set_index("dataset").cohort.to_dict()
    tests_all = tests
    tests, elsewhere = region_scope_split(claims, tests)
    tests = pick_variant(tests)
    by = dict(tuple(tests.groupby("claim_id")))
    rows, per_test = [], []
    for c in claims.itertuples():
        r, ft = rate_claim(c, by.get(c.claim_id, tests.iloc[:0]), cohort_of, cov)
        if r["verdict"] == "Untested" and c.claim_id in elsewhere:
            r["reasons"] = (f"not tested in the claimed region ({str(c.regions).replace(';', ', ')}); tested in "
                            f"{', '.join(elsewhere[c.claim_id])}, rated apart")
        rows.append(r)
        per_test += ft
    rt = pd.DataFrame(rows)
    scope = [x for x in (region_ratings(claims, cohort_of, cov, tests_all), species_ratings(claims, cohort_of, cov))
             if x is not None]
    scope = pd.concat(scope, ignore_index=True) if scope else None
    if scope is not None:  # where the claim holds beyond its own scope (other regions, other species)
        ext = scope[scope.verdict.isin(EXTENDS)].groupby("claim_id").target.agg(lambda v: "; ".join(sorted(v)))
        nxt = scope[scope.verdict.isin(NOT_EXTENDS)].groupby("claim_id").target.agg(lambda v: "; ".join(sorted(v)))
        rt["extends_to"] = rt.claim_id.map(ext).fillna("")
        rt["not_extends_to"] = rt.claim_id.map(nxt).fillna("")
    rt["old_tier"] = rt.claim_id.map(old)
    rt["rating"] = rt.verdict + ", " + rt.certainty.str.lower() + " certainty"
    # the rules a project's rows record: 2.2.0 with subpopulation tests (their transferred-label flag), 2.1.1 with the
    # robustness domain, else 2.0.0 (the rules without either switch)
    rt["rating_version"] = SCORE_VERSION if SCHEME == "score" else RATING_VERSION if STATES else "2.1.1" if ROBUSTNESS \
        else "2.0.0"
    # why each untested claim has no test (oktopy.untested): one category per claim, counts that add up
    from oktopy import untested
    un = untested.classify(rt, claims, tests_all)
    rt["untested_category"] = rt.claim_id.map(un.set_index("claim_id").category).fillna("")
    OUT.mkdir(parents=True, exist_ok=True)
    un.to_csv(OUT / "claim_untested.tsv", sep="\t", index=False)
    untested.counts(un).to_csv(OUT / "untested_counts.tsv", sep="\t", index=False)
    print("untested by category:", un.category.value_counts().to_dict(), "\n")
    rt.round(4).to_csv(OUT / "claim_rating.tsv", sep="\t", index=False)
    (pd.concat(per_test).round(4) if per_test else pd.DataFrame(columns=["claim_id", "dataset"])).to_csv(
        OUT / "rating_tests.tsv", sep="\t", index=False)
    if scope is not None:  # kept apart from claim_rating.tsv; the store loads it as claim_rating_scope
        scope.round(4).to_csv(OUT / "claim_rating_scope.tsv", sep="\t", index=False)
        print("beyond the claim's scope:", scope.groupby(["facet", "target"]).verdict.value_counts().to_string(), "\n")
    xt = pd.crosstab(rt.old_tier, [rt.verdict, rt.certainty])
    xt.to_csv(OUT / "rating_vs_tiers.tsv", sep="\t")
    print(rt.verdict.value_counts().to_string(), "\n")
    print(pd.crosstab(rt.verdict, rt.certainty).reindex(columns=LEVELS[::-1], fill_value=0).to_string(), "\n")
    print(pd.crosstab(rt.old_tier, rt.verdict).to_string(), "\n")
    for d in ("rob", "inconsistency", "indirectness", "imprecision", "dependence") + (
            ("robustness",) if ROBUSTNESS else ()) + ("upgrade",):
        print(d, rt[d].value_counts().sort_index().to_dict())


if __name__ == "__main__":
    main()
