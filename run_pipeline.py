#!/usr/bin/env python
"""Run the full analysis end-to-end with one command:

    python run_pipeline.py                 # all steps
    python run_pipeline.py --from enrichment
    python run_pipeline.py --only figures report
    python run_pipeline.py --skip nasal    # main GSE161731 analysis only

Each step is an independent script in src/ and is executed in its own
process, so a step can also be run on its own, e.g. `python src/qc.py`.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
STEPS = [
    ("download", "src/data_download.py", "Fetch GSE161731 counts + metadata from GEO"),
    ("qc", "src/qc.py", "Sample QC, PCA, correlation heatmap"),
    ("de", "src/differential_expression.py", "PyDESeq2 differential expression"),
    ("enrichment", "src/enrichment.py", "KEGG / Reactome / GO BP over-representation"),
    ("classifier", "src/classifier.py", "Influenza vs Bacterial classifier"),
    ("nasal", "src/nasal_epithelium.py", "Optional: GSE137747 nasal epithelium + cross-tissue comparison"),
    ("figures", "src/figures.py", "Publication figures"),
    ("report", "src/report.py", "Results report (results/REPORT.md)"),
    ("pdf", "src/report_pdf.py", "PDF results report (results/REPORT.pdf)"),
]
NAMES = [s[0] for s in STEPS]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--from", dest="start", choices=NAMES, help="start at this step")
    ap.add_argument("--only", nargs="+", choices=NAMES, help="run only these steps")
    ap.add_argument("--skip", nargs="+", choices=NAMES, default=[], help="skip these steps")
    args = ap.parse_args()

    steps = STEPS
    if args.only:
        steps = [s for s in STEPS if s[0] in args.only]
    elif args.start:
        steps = STEPS[NAMES.index(args.start):]
    steps = [s for s in steps if s[0] not in args.skip]

    t_all = time.time()
    for name, script, desc in steps:
        print(f"\n{'=' * 72}\n[{name}] {desc}\n{'=' * 72}", flush=True)
        t0 = time.time()
        rc = subprocess.call([sys.executable, str(ROOT / script)], cwd=ROOT)
        if rc != 0:
            print(f"\nStep '{name}' failed with exit code {rc}. Stopping.")
            return rc
        print(f"[{name}] finished in {time.time() - t0:.0f} s", flush=True)
    print(f"\nPipeline complete in {(time.time() - t_all) / 60:.1f} min.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
