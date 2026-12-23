"""============================================================================
                    BATCH RUNNER FOR AtomTracking(Enhanced).py
===============================================================================

DESCRIPTION:
In its default COMPOUND ID MODE, AtomTracking(Enhanced).py processes one
reaction (one row) per run. This script runs it for many rows of the same
reactions CSV, one after another or several at the same time, and collects
every result in one output file.

WHEN TO USE THIS SCRIPT:
  Use it for ATOM TRACKING of MANY CBRdb reactions written with compound IDs,
  i.e. a CSV with 'id' and 'reaction' columns such as
      R00001, C00031 + C00002 <=> C00092 + C00008

  Do NOT use it for:
  - Reaction SMILES (mapped or unmapped), e.g. Problematic_Unmapped_rxns.csv.
    Run AtomTracking(Enhanced).py directly with --smiles instead:
        python "AtomTracking(Enhanced).py" INPUT.csv -o OUTPUT.csv --smiles
    SMILES mode already processes every row in one run and loads the mapping
    models once; through this runner they would be reloaded for every row.
  - A single reaction: run AtomTracking(Enhanced).py with --row_index N.

COMMAND LINE USAGE:
python run_atomtracking.py INPUT.csv -o OUTPUT.csv [--rows SPEC] [--jobs N] [-- OPTIONS]

Required Arguments:
  INPUT.csv              : Reactions CSV ('id' and 'reaction' columns), a name or path
  -o, --output FILE      : Output CSV for the tracking results

Optional Arguments:
  --rows SPEC            : Which rows to run: 'all' (default) or indices and
                           ranges, e.g. 0-99,150,200-210. Rows are counted from 0
                           and do not include the header line.
  --jobs N               : How many rows run at the same time (default 1).
                           Each job loads its own RXNMapper model, so 2-4 is
                           sensible on a laptop.
  -- OPTIONS             : Everything after '--' is passed unchanged to
                           AtomTracking(Enhanced).py, e.g.
                           -- --static_cofactors --dynamic_cofactors
                           -- --highest_CCC --visualize

EXAMPLES (PowerShell):
  # every row, one at a time
  python run_atomtracking.py inputfile.csv -o outputfile.csv

  # rows 0-99 and 250, 4 at a time, removing static cofactors
  python run_atomtracking.py inputfile.csv -o outputfile.csv --rows 0-99,250 --jobs 4 -- --static_cofactors

  # with the crats environment, from the folder that holds CBRdb_C.csv
  cd "d:/(Python_scripts)/Anoxic lists"
  & C:/Users/Reza/miniconda3/envs/crats/python.exe -W ignore "d:/(Python_scripts)/CRATS/run_atomtracking.py" CBRdb_R.csv -o results.csv --jobs 2

Run it with the "crats" conda environment
(C:/Users/Reza/miniconda3/envs/crats/python.exe); the same Python is used to
run AtomTracking(Enhanced).py. See crats_environment.txt.

If '-- --smiles' is passed, the runner prints a warning (see WHEN TO USE
THIS SCRIPT) and then carries on, one row per process.

REQUIREMENTS:
- AtomTracking(Enhanced).py must be in the same folder as this script.
- CBRdb_C.csv must be findable by AtomTracking(Enhanced).py: in the current
  working folder, or in the script folder or up to two folders above it.

OUTPUT FILES (all in the folder of OUTPUT.csv):
- OUTPUT.csv            : Successful tracking results from every row
- Error Reactions.csv   : Reactions where mapping or tracking failed
- logs/row_<index>.log  : Full console output of each row's run
- Reactions Visualizations/ : Only with -- --visualize

PROGRESS AND FAILURES:
One line is printed per finished row. A row that exits with a non-zero code
(a Python error, a missing input file, a reaction without '<=>', ...) is
listed at the end as "crashed"; open its log to see why.
Rows whose mapping or tracking failed are not crashes: they appear in
Error Reactions.csv. Rows with no usable substrate or product SMILES (e.g.
all removed as cofactors) also count as "ok" but are written to NEITHER
output file; their log says "Halting".

============================================================================"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
TRACKER = os.path.join(HERE, "AtomTracking(Enhanced).py")


def parse_rows(spec: str, n_rows: int) -> list[int]:
    if spec == "all":
        return list(range(n_rows))
    rows: set[int] = set()
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-", 1)
            rows.update(range(int(a), int(b) + 1))
        elif part:
            rows.add(int(part))
    bad = [r for r in rows if not 0 <= r < n_rows]
    if bad:
        sys.exit(f"row indices out of range (file has {n_rows} rows): {sorted(bad)[:10]}")
    return sorted(rows)


def count_rows(path: str) -> int:
    csv.field_size_limit(10**9)
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return sum(1 for _ in csv.reader(fh)) - 1  # minus header


def main() -> None:
    argv = sys.argv[1:]
    extra: list[str] = []
    if "--" in argv:
        i = argv.index("--")
        argv, extra = argv[:i], argv[i + 1:]

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reactions_file")
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--rows", default="all", help="'all' (default) or e.g. 0-99,150,200-210")
    ap.add_argument("--jobs", type=int, default=1, help="how many rows to run at once (default 1)")
    args = ap.parse_args(argv)

    input_path = os.path.abspath(args.reactions_file)
    output_path = os.path.abspath(args.output)
    if not os.path.exists(input_path):
        sys.exit(f"input file not found: {input_path}")

    if "--smiles" in extra:
        print("[WARNING] --smiles input does not need this runner. Running it here reloads the\n"
              "          mapping models for every row and is much slower. Instead run:\n"
              f'          python "{TRACKER}" "{input_path}" -o "{output_path}" --smiles\n'
              "          Continuing anyway, one row per process.")

    rows = parse_rows(args.rows, count_rows(input_path))
    log_dir = os.path.join(os.path.dirname(output_path), "logs")
    os.makedirs(log_dir, exist_ok=True)

    def run(row: int) -> tuple[int, int]:
        cmd = [sys.executable, TRACKER, input_path, "-o", output_path, "--row_index", str(row), *extra]
        with open(os.path.join(log_dir, f"row_{row}.log"), "w", encoding="utf-8") as log:
            proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        return row, proc.returncode

    print(f"running {len(rows)} rows with {args.jobs} job(s); logs in {log_dir}")
    failed: list[int] = []
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futures = [pool.submit(run, r) for r in rows]
        for done, fut in enumerate(as_completed(futures), 1):
            row, code = fut.result()
            if code != 0:
                failed.append(row)
            print(f"[{done}/{len(rows)}] row {row} {'ok' if code == 0 else f'exit code {code}'}")

    print(f"finished: {len(rows) - len(failed)} ok, {len(failed)} crashed")
    if failed:
        print("crashed rows (see their logs):", ",".join(map(str, sorted(failed))))


if __name__ == "__main__":
    main()
