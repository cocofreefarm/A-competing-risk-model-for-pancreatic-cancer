import argparse
import os
import csv
from importlib.metadata import version
import shutil
import subprocess
import sys
from pathlib import Path

DATA_DIRECTORY = ""
WORK_DIRECTORY = ""
RSCRIPT = ""
STAGES = ("versions", "cohort", "primary", "additional", "update", "decision", "original_figures", "original_tables", "submission_figures", "revision_models", "evaluation", "historical_ci", "audit", "tables", "revision_figures")
SCRIPTS = dict(zip(STAGES, ("versions.R", "cohort.py", "run_primary_models.R", "run_additional_analyses.R", "run_recalibration.R", "run_decision_curve_analysis.R", "create_manuscript_figures.R", "original_tables.py", "submission_figures.py", "revision_models.R", "evaluate.py", "historical_ci.R", "audit.py", "tables.py", "revision_figures.py")))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work", default=WORK_DIRECTORY)
    parser.add_argument("--raw", default=DATA_DIRECTORY)
    parser.add_argument("--plot-python", default=os.environ.get("CKB_PLOT_PYTHON",sys.executable))
    parser.add_argument("--rscript", default=RSCRIPT or shutil.which("Rscript"))
    parser.add_argument("--from-stage", choices=STAGES, default=STAGES[0])
    parser.add_argument("--through", choices=STAGES, default=STAGES[-1])
    parser.add_argument("--reuse-forest", action="store_true")
    args = parser.parse_args()
    if not args.work:
        parser.error("Set WORK_DIRECTORY or pass --work")
    work = Path(args.work).resolve()
    repo = Path(__file__).resolve().parent
    if work == repo or repo in work.parents:
        parser.error("Choose a private work directory outside the repository")
    temp = work / "results" / "tmp"
    control = work / "results" / "control"
    temp.mkdir(parents=True, exist_ok=True)
    control.mkdir(parents=True, exist_ok=True)
    baseline_versions = {"numpy":"1.26.4","pandas":"2.2.2","scipy":"1.13.1","numba":"0.60.0","matplotlib":"3.9.2","Pillow":"10.4.0"}
    with (control / "analysis_versions.csv").open("w",newline="",encoding="utf8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["package","reference","installed"])
        writer.writerow(["Python","3.12.7",sys.version.split()[0]])
        writer.writerows((pkg,ref,version(pkg)) for pkg,ref in baseline_versions.items())
    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "R_DATATABLE_NUM_THREADS", "R_RANGER_NUM_THREADS", "NUMBA_NUM_THREADS", "BLIS_NUM_THREADS"):
        env[key] = "1"
    env.update(MPLBACKEND="Agg", MPLCONFIGDIR=str(temp / "mpl"), PYTHONDONTWRITEBYTECODE="1",
               TMPDIR="results/tmp", TEMP="results/tmp", TMP="results/tmp", CKB_RAW_DIR=str(Path(args.raw).resolve() if args.raw else work / "data" / "raw"))
    if args.from_stage == STAGES[0] and not args.reuse_forest:
        env["CKB_FRESH_FOREST"] = "1"
    if os.name == "nt":
        env["LC_ALL"] = "English_United States.utf8"
    flags = (subprocess.CREATE_NO_WINDOW | subprocess.IDLE_PRIORITY_CLASS) if os.name == "nt" else 0
    stages = STAGES[STAGES.index(args.from_stage):STAGES.index(args.through) + 1]
    for stage in stages:
        script = repo / "analysis" / SCRIPTS[stage]
        if script.suffix == ".R":
            if not args.rscript:
                parser.error("Set RSCRIPT or pass --rscript")
            command = [args.rscript, "--vanilla", "-e",
                       'options(warn=1); invisible(eval(parse(file=Sys.getenv("CKB_ANALYSIS_SCRIPT")),envir=.GlobalEnv))',
                       "--project-root", ".", "--threads", "1"]
        else:
            command = [args.plot_python if stage == "submission_figures" else sys.executable, "-B", str(script), "--project-root", "."]
        child_env = env.copy()
        child_env["CKB_ANALYSIS_SCRIPT"] = str(script)
        if stage == "submission_figures" and os.getenv("CKB_PLOT_PYTHONPATH"):
            child_env["PYTHONPATH"] = os.environ["CKB_PLOT_PYTHONPATH"]
        with (control / (stage + ".log")).open("wb") as log:
            result = subprocess.run(command, env=child_env, cwd=work, stdout=log, stderr=subprocess.STDOUT, creationflags=flags)
        if result.returncode:
            raise SystemExit(f"{stage} failed, see {control / (stage + '.log')}")
        print(stage, "complete", flush=True)


if __name__ == "__main__":
    main()
