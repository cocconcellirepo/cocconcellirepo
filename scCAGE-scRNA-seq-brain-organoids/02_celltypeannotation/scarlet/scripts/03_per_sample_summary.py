# =============================================================================
# Per-sample summary of the SCARLET transfers: for each sample and identity, the
# Kanton markers against the markers learned on the sample's own stable anchors,
# the transfer check, the calls, and the cells refused that only have a most
# likely identity (top1)
# Author: Gaia Cocconcelli
# Everything is read from SCARLET's own outputs, nothing is recomputed:
#   reference(_<sample>).scarlet  Kanton model (first draw), markers.tsv; a
#                                 reference_<sample>.scarlet is written when
#                                 SCARLET thins the reference for that query
#   refine_<sample>.scarlet       model learned on the sample's stable anchors
#   transfer_record.json          stable anchors per identity, refined or not
#   qc.tsv                        transfer check (share of the Kanton markers
#                                 found again on the sample, doubtful below 0.2)
#   labels.tsv                    final calls, reasons, top1, runner-up
# Markers are ranked by their score in markers.tsv (highest first).
# Run from the project folder, in the scarlet-sc environment.
# Output (results/celltypist/scarlet/summary/): Per_sample_identity.csv,
#   Per_sample_overview.csv
# =============================================================================
import os
import json
import zipfile
import io
import pandas as pd

sc_path = os.path.join("results", "celltypist", "scarlet")
samples = ["CTT0", "PAT0", "CTT1", "PAT1", "CTT2", "PAT2", "CTT3", "PAT3", "CTT4", "PAT4"]
os.makedirs(os.path.join(sc_path, "summary"), exist_ok=True)
def markers(path):
    with zipfile.ZipFile(path) as z:
        m = pd.read_csv(io.BytesIO(z.read("markers.tsv")), sep="\t")
    m = m.sort_values(["cell_type", "score"], ascending=[True, False])
    return {k: list(g.gene.astype(str)) for k, g in m.groupby("cell_type")}


rows, over = [], []
for s in samples:
    d = os.path.join(sc_path, f"{s}_transfer")
    ref_file = os.path.join(d, f"reference_{s}.scarlet")
    thinned_ref = os.path.exists(ref_file)
    if not thinned_ref:
        ref_file = os.path.join(d, "reference.scarlet")
    mA = markers(ref_file)
    ref_name = "pre1M" if s[-1] in "012" else "early1M"
    fB = os.path.join(d, f"refine_{s}.scarlet")
    mB = markers(fB) if os.path.exists(fB) else {}
    rec = json.load(open(os.path.join(d, "transfer_record.json")))
    grp = rec["refine"]["groups"][0]
    assert grp["origin"] == s
    qc = pd.read_csv(os.path.join(d, "qc.tsv"), sep="\t").set_index("identity")
    lab = pd.read_csv(os.path.join(d, "labels.tsv"), sep="\t", index_col="cell")
    n = len(lab)
    bg = lab.scarlet_best_reason.astype(str) == "background"
    und = lab.scarlet_best_reason.astype(str) == "undetermined across draws"
    over.append(dict(sample=s, reference=ref_name, reference_thinned=thinned_ref, cells=n,
                     best_called=int((lab.scarlet_best != "unassigned").sum()),
                     unique_called=int((lab.scarlet_unique != "unassigned").sum()),
                     best_refused_background=int(bg.sum()), best_refused_undetermined=int(und.sum()),
                     stable_anchors=int(grp["n_train"]) if "n_train" in grp else None))
    for k in sorted(mA):
        a = mA[k]
        b = mB.get(k, [])
        common = [g for g in a if g in set(b)]
        q = qc.loc[k] if k in qc.index else None
        top1_bg = (lab.scarlet_best.astype(str) == "unassigned") & (lab.scarlet_top1.astype(str) == k)
        rows.append(dict(
            sample=s, reference=ref_name, identity=k,
            stable_anchors=int(grp["stable_anchors"].get(k, 0)),
            refined=k in grp["refined"],
            kanton_markers=len(a), sample_markers=len(b),
            common=len(common) if b else None, dropped=len(a) - len(common) if b else None,
            added=len([g for g in b if g not in set(a)]) if b else None,
            top_common=", ".join(common[:8]),
            qc_share_conserved=None if q is None else q.share_conserved,
            qc_doubtful=None if q is None else q.doubtful_transfer,
            best_calls=int((lab.scarlet_best == k).sum()),
            unique_calls=int((lab.scarlet_unique == k).sum()),
            top1_only_cells=int(top1_bg.sum()),
            top1_only_runner_up=(lab.loc[top1_bg, "scarlet_runner_up"].astype(str).value_counts().index[0]
                                 if top1_bg.any() else "")))

ident = pd.DataFrame(rows)
ov = pd.DataFrame(over)
ident.to_csv(os.path.join(sc_path, "summary", "Per_sample_identity.csv"), index=False)
ov.to_csv(os.path.join(sc_path, "summary", "Per_sample_overview.csv"), index=False)
pd.set_option("display.width", 250)
print(ov.to_string(index=False))
print(ident.drop(columns=["top_common"]).to_string(index=False))
