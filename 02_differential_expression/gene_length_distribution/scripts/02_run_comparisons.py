"""Step 2: run every comparison in parallel (one process per comparison).

For each comparison in config.COMPARISONS_REGISTRY: groups -> gene-length
table -> statistics -> workbook (glib.run_comparison), then boxplots/ECDFs
drawn from that workbook (glplots). Outputs: comparisons/<id>/.
Input md5s are recorded before and after; the run stops if any input changed.
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

import config as C
import glib
from glplots import ComparisonPlots


def inputs(cid):
    stage, label, folder, full, up, down = C.COMPARISONS_REGISTRY[cid]
    d = C.DE_DIR / folder
    return stage, label, d / full, d / up, d / down


def run(cid):
    stage, label, full, up, down = inputs(cid)
    ann = pd.read_csv(C.INTER / "01_gene_annotation.tsv", sep="\t")
    out = C.COMPDIR / cid
    wb = glib.run_comparison(cid, stage, label, full, up, down, out, ann)
    ComparisonPlots(wb, out / "plots", f"{stage} {label}").all()
    return cid, str(wb)


if __name__ == "__main__":
    ids = sys.argv[1:] or list(C.COMPARISONS_REGISTRY)
    C.COMPDIR.mkdir(parents=True, exist_ok=True)
    files = [p for cid in ids for p in inputs(cid)[2:]]
    before = {str(p): glib.md5(p) for p in files}
    with ProcessPoolExecutor(max_workers=min(C.N_WORKERS, len(ids))) as ex:
        for cid, wb in ex.map(run, ids):
            print("done", cid, wb, flush=True)
    after = {str(p): glib.md5(p) for p in files}
    assert before == after, "an input file changed during the run"
    pd.DataFrame({"file": list(before), "md5": list(before.values())}).to_csv(
        C.INTER / "02_input_md5.tsv", sep="\t", index=False)
    print("inputs unchanged (md5) for", len(files), "files")
