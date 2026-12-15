"""
Run the NECTIN-4 / CD8 analysis from start to finish.

Usage (from the repository folder, with the ai053-analysis environment):

    python run_pipeline.py                            # primary segmentation (Cellpose-SAM), all steps
    python run_pipeline.py --segmentation stardist    # the StarDist robustness check
    python run_pipeline.py --from 4                   # rerun from step 4 onwards (reuses steps 1-3)
    python run_pipeline.py --only 5                   # rerun just the figures
    python run_pipeline.py --skip 6                   # leave out the (slower) sensitivity analysis

Results go to results/<segmentation>/ : REPORT.md, tables/, figures/, log.txt
"""

from __future__ import annotations

import argparse
import platform
import sys
import time
from datetime import datetime
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from ai053 import __version__                               # noqa: E402
from ai053.config import load_config, results_dir           # noqa: E402

STEPS = {
    1: ("Prepare cells", "steps.step1_prepare_cells"),
    2: ("Tumour-edge analysis (cells)", "steps.step2_edge_analysis"),
    3: ("Pixel analysis (no segmentation)", "steps.step3_pixel_analysis"),
    4: ("Statistics", "steps.step4_statistics"),
    5: ("Figures", "steps.step5_figures"),
    6: ("Sensitivity analysis", "steps.step6_sensitivity"),
    7: ("Report", "steps.step7_report"),
}


class Tee:
    """Print to the screen and to results/<segmentation>/log.txt at the same time."""

    def __init__(self, path: Path):
        self.file = open(path, "a")
        self.screen = sys.stdout

    def write(self, text):
        self.screen.write(text)
        self.file.write(text)
        self.file.flush()

    def flush(self):
        self.screen.flush()
        self.file.flush()


def main() -> None:
    cfg = load_config()
    parser = argparse.ArgumentParser(description="NECTIN-4 / CD8 analysis pipeline")
    parser.add_argument("--segmentation", default=cfg["primary_segmentation"], choices=list(cfg["segmentations"]))
    parser.add_argument("--from", dest="start", type=int, default=1, help="first step to run")
    parser.add_argument("--only", type=int, help="run only this step")
    parser.add_argument("--skip", type=int, nargs="*", default=[], help="steps to leave out")
    args = parser.parse_args()

    out = results_dir(cfg, args.segmentation)
    sys.stdout = Tee(out / "log.txt")
    todo = [args.only] if args.only else [s for s in STEPS if s >= args.start and s not in args.skip]

    print("=" * 78)
    print(f" NECTIN-4 / CD8 analysis   pipeline v{__version__}   {datetime.now():%Y-%m-%d %H:%M}")
    print(f" Segmentation : {cfg['segmentations'][args.segmentation]['label']}")
    print(f" Settings     : {cfg['_config_file']}")
    print(f" Results      : {out}")
    print(f" Python {platform.python_version()} on {platform.platform()}")
    print("=" * 78)

    t_all = time.time()
    for n in todo:
        name, module = STEPS[n]
        print(f"\nSTEP {n}/{len(STEPS)}  {name}")
        print("-" * 78)
        t = time.time()
        import_module(module).run(cfg, args.segmentation, out)
        print(f"  done in {time.time() - t:.0f} s")

    print("\n" + "=" * 78)
    print(f" Finished in {(time.time() - t_all) / 60:.1f} min. Open {out / 'REPORT.md'}")
    print("=" * 78)


if __name__ == "__main__":
    main()
