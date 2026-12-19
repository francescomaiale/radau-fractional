"""Run the mathematical certificate checks independently of the Fortran solver."""

from pathlib import Path
import subprocess
import sys

CHECKS = (
    "dissipative_step",
    "dissipative_run",
    "sharp_run",
    "time_averages",
    "memory_propagation",
    "monotone_endpoint",
    "monotone_stage",
    "radau5_endpoint",
    "radau5_transform",
)


def main():
    if not __debug__:
        raise SystemExit("Certificate checks require Python assertions. Run without -O or PYTHONOPTIMIZE.")
    directory = Path(__file__).resolve().parent
    for check in CHECKS:
        print(f"Checking {check} …", flush=True)
        subprocess.run([sys.executable, "-B", str(directory / f"{check}.py")], check=True)
    print(f"All {len(CHECKS)} certificate checks passed.")


if __name__ == "__main__":
    main()
