"""Export one dataset's pseudobulk for edgeR: counts per region x cell class, and a unit table with one group column
per contrast (oktopy.contrasts, config/contrasts.toml).

Usage: oktopy pseudobulk DATASET      (analysis environment)
Writes results/de_cache/<dataset>/input/: <region>__<class>.csv.gz (genes x units, raw counts; class "ALL" = all
nuclei of the unit), units.tsv (unit metadata, donor-level extras of config/harmonise.toml, one column per contrast:
"case" / "ref" / empty), manifest.tsv. Datasets mixing sorted and unsorted nuclei (obs `enrichment`): the
`sorted_classes` of config/harmonise.toml use sorted units, every other class unsorted units, and "ALL" sums the
unsorted nuclei only (sorted ones would over-represent the sorted class). A dataset of sorted nuclei only (e.g. a
microglia release) has no "ALL": its nuclei are not the tissue. With `[tests] states = true` the states of
oktopy.states are exported too, as classes "state_<name>" (harmonised/pseudobulk/<dataset>_states.h5ad).
"""
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

from oktopy import config as cfg
from oktopy.contrasts import CONTRASTS, unit_groups
from oktopy.harmonise import DONOR_EXTRAS, OUT as H, SORTED_CLASSES

RES = cfg.RESULTS / "de_cache"
MIN_CELLS = 10


def fname(cls):
    """File-name form of a cell class ("Neurons (other)" -> "Neurons_other")."""
    return cls.replace(" ", "_").replace("(", "").replace(")", "")


def donor_extras(ds):
    """Donor-level columns beyond the schema (config/harmonise.toml donor_extras) from the cell obs."""
    obs = ad.read_h5ad(H / f"{ds}.h5ad", backed="r").obs
    keep = [c for c in DONOR_EXTRAS if c in obs]
    return obs.groupby("donor", observed=True)[keep].first() if keep else pd.DataFrame(index=obs.donor.unique())


def state_blocks(ds, reg, units):
    """[tests] states: one block per state of the region from harmonised/pseudobulk/<ds>_states.h5ad (oktopy.states),
    as the pseudo class "state_<name>", units with >= MIN_CELLS cells; none when the switch is off or nothing exists."""
    if not cfg.CONFIG.get("tests", {}).get("states", False):
        return []
    f = H / "pseudobulk" / f"{ds}_states.h5ad"
    if not f.is_file():
        return []
    from oktopy.states import GROUP_TOTAL, OTHER, state_class
    sp_ = ad.read_h5ad(f)
    o = sp_.obs
    out = []
    for st in sorted(set(o.state.astype(str)) - {GROUP_TOTAL, OTHER}):
        u = (o.donor.astype(str) + "|" + o.region.astype(str)).values
        m = o.state.astype(str).eq(st).values & o.region.astype(str).eq(reg).values & (o.n_cells.values >= MIN_CELLS) \
            & np.isin(u, list(units))
        if m.sum() >= 4:
            out.append((state_class(st), sp_.X[np.where(m)[0]], u[m], o.n_cells.values[m]))
    return out


def export(ds):
    out = RES / ds / "input"
    out.mkdir(parents=True, exist_ok=True)
    pb = ad.read_h5ad(H / "pseudobulk" / f"{ds}.h5ad")
    pb.obs = pb.obs.join(donor_extras(ds), on="donor")
    tissue = True  # whether "ALL" stands for the tissue
    allpb = pb  # the rows "ALL" sums: every row, or the unsorted ones when sorted nuclei are mixed in
    if "enrichment" in pb.obs:
        sorted_ = pb.obs.enrichment.astype(str).str.lower().eq("sorted")
        tissue = not sorted_.all()
        if sorted_.any() and tissue:
            allpb = pb[~sorted_.values].copy()
        keep = np.where(pb.obs.cell_class.astype(str).isin(SORTED_CLASSES), sorted_, ~sorted_)
        pb = pb[keep].copy()
    pb.obs["unit"] = pb.obs.donor.astype(str) + "|" + pb.obs.region.astype(str)
    codes, units = pd.factorize(pb.obs.unit)
    meta = pb.obs.drop_duplicates("unit").set_index("unit").loc[units]
    # ALL = sum over classes per unit (before the per-class n_cells filter)
    acodes = pd.Index(units).get_indexer(allpb.obs.donor.astype(str) + "|" + allpb.obs.region.astype(str))
    ok = acodes >= 0
    ind = sp.csr_matrix((np.ones(ok.sum()), (acodes[ok], np.where(ok)[0])), shape=(len(units), allpb.n_obs))
    allX = ind @ sp.csr_matrix(allpb.X)
    meta["n_cells_ALL"] = np.bincount(acodes[ok], weights=allpb.obs.n_cells.values[ok], minlength=len(units))
    groups = unit_groups(meta)
    units_tab = meta.drop(columns=[c for c in ["cell_class", "n_cells"] if c in meta]).join(groups)
    units_tab.index.name = "unit"
    units_tab.to_csv(out / "units.tsv", sep="\t")

    rows = []
    genes = pb.var_names.values
    for reg in sorted(meta.region.astype(str).unique()):
        sel = meta.region.astype(str).values == reg
        sa = sel & (meta.n_cells_ALL.values > 0)  # units with no unsorted nuclei have no "ALL"
        blocks = [("ALL", allX[sa], units[sa], meta.n_cells_ALL.values[sa])] if tissue else []
        if cfg.is_bulk(ds):  # [pipeline] bulk: the sample is the tissue; no per-class or state blocks exist
            classes_here = []
        else:
            classes_here = sorted(pb.obs.cell_class.astype(str).unique())
        for cls in classes_here:
            m = (pb.obs.region.astype(str).values == reg) & (pb.obs.cell_class.astype(str).values == cls) & \
                (pb.obs.n_cells.values >= MIN_CELLS)
            if m.sum() >= 4:
                blocks.append((cls, pb.X[np.where(m)[0]], pb.obs.unit.values[m], pb.obs.n_cells.values[m]))
        blocks += [] if cfg.is_bulk(ds) else state_blocks(ds, reg, set(units))
        for cls, X, u, n in blocks:
            X = sp.csr_matrix(X)
            expressed = np.asarray((X > 0).sum(0)).ravel() >= 3
            df = pd.DataFrame(X[:, expressed].T.toarray().astype(np.int64), index=genes[expressed], columns=u)
            f = out / f"{reg}__{fname(cls)}.csv.gz"
            df.to_csv(f)
            ncell = pd.Series(n, index=u)
            for con in CONTRASTS:
                g = groups.loc[u, con]
                rows.append({"dataset": ds, "region": reg, "cell_class": cls, "file": f.name, "contrast": con,
                             "n_case": int((g == "case").sum()), "n_ref": int((g == "ref").sum()),
                             "median_cells": float(ncell.median())})
    man = pd.DataFrame(rows)
    man["run"] = (man.n_case >= 3) & (man.n_ref >= 3)
    man.to_csv(out / "manifest.tsv", sep="\t", index=False)
    print(ds, "fits to run:", int(man.run.sum()), "of", len(man))
    print(man[man.run].groupby(["contrast"]).size().to_string())


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1 or argv[0].startswith("-"):
        print("usage: pseudobulk DATASET")
        return 2
    export(argv[0])
    return 0


if __name__ == "__main__":
    sys.exit(main())
