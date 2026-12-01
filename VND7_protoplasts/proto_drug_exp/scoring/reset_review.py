"""
reset_review.py - start a second review pass over ALL cells, keeping what the model has learned.

    python reset_review.py            (close the review window first!)

What it does
  1. copies labels.csv -> labels_archive_<date-time>.csv   (kept forever, checked byte for byte)
  2. empties labels.csv (header only): every cell is back in the queue / grid
  3. the review app trains the model on the archived labels from the start, so it shows its
     suggestions on every cell at once; each label you give now overrides the archived one for that cell.

What it does NOT do: delete anything. review_order.csv, features.csv and all archives stay.
To undo: delete labels.csv and rename the archive back to labels.csv.
Note: export_results.py reads labels.csv only, so run it after the second pass is complete.
"""
import argparse
import datetime
import filecmp
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vnd7_model as vm  # noqa: E402


def app_running():
    """True if a review_app.py python process is running (a running window would keep the old labels in memory)"""
    # only python processes; the pattern is written 'review_a[p]p' so this very command line does not match itself
    cmd = ("Get-CimInstance Win32_Process | Where-Object { $_.Name -like 'python*' -and $_.CommandLine -match 'review_a[p]p' } "
           "| Measure-Object | Select-Object -ExpandProperty Count")
    try:
        out = subprocess.run(["powershell", "-NoProfile", "-Command", cmd], capture_output=True, text=True, timeout=30)
        return int((out.stdout or "0").strip() or 0) > 0
    except Exception:  # noqa
        return False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", default=HERE)
    ap.add_argument("--yes", action="store_true", help="do not ask for confirmation")
    ap.add_argument("--no-process-check", action="store_true", help="(tests only) skip the running-window check")
    a = ap.parse_args()

    lp = vm.labels_path(a.workdir)
    if not os.path.exists(lp):
        print("no labels.csv here - nothing to reset")
        return 1
    n = len(vm.load_labels(a.workdir))
    if not a.no_process_check and app_running():
        print("The review window is still open. Close it first (it keeps the old labels in memory), then run this again.")
        return 2
    print(f"{n} labelled cells in {lp}")
    if not a.yes:
        if input("Archive them and start a second pass over ALL cells? The model keeps learning from the archive. Type YES: ").strip() != "YES":
            print("cancelled, nothing changed")
            return 1

    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    arch = os.path.join(a.workdir, f"labels_archive_{stamp}.csv")
    shutil.copy2(lp, arch)
    if not filecmp.cmp(lp, arch, shallow=False):
        print("archive copy differs from labels.csv - aborting, nothing changed")
        os.remove(arch)
        return 3
    with open(lp, "w", newline="") as fh:
        import csv
        csv.DictWriter(fh, fieldnames=vm.LABEL_COLS).writeheader()
    print(f"archived {n} labels -> {os.path.basename(arch)}")
    print("labels.csv is now empty. Start run_review.bat: the model trains on the archive and suggests a class for every cell.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
