"""Regenerate the Fig. 6–8 PDFs from saved production aggregates."""
import argparse
import csv
from pathlib import Path
import tempfile

import plot

ROOT = Path(__file__).resolve().parent
FLOAT_FIELDS = {"p_L", "r_L", "r_av", "delta"}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("figures", nargs="*", type=int, default=[6, 7, 8])
    args = parser.parse_args()
    if any(figure not in (6, 7, 8) for figure in args.figures):
        parser.error("choose figure numbers 6, 7 or 8")
    data = ROOT / "data"
    figures = ROOT / "figures"
    figures.mkdir(exist_ok=True)
    # Plotting may regenerate diagnostic tables. Leave source aggregates intact.
    with tempfile.TemporaryDirectory() as directory:
        stage = Path(directory)
        (stage / "figures").mkdir()
        (stage / "Fig7.arrays.npz").symlink_to(data / "Fig7.arrays.npz")
        for figure in args.figures:
            with (data / f"Fig{figure}.summary.csv").open(newline="") as stream:
                rows = [
                    {key: (value if key == "network" else float(value) if key in FLOAT_FIELDS else int(value))
                     for key, value in row.items()}
                    for row in csv.DictReader(stream)
                ]
            plot.render(figure, rows, stage, "full")
            name = plot.NAMES[figure] + ".pdf"
            (figures / name).write_bytes((stage / "figures" / name).read_bytes())
            print(figures / name)

if __name__ == "__main__":
    main()
