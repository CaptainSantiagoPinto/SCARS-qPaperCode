#!/usr/bin/env python3
"""Run the main-paper checks and plotting workflow from any directory."""
import argparse
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parents[1]

def run(script):
    print("\n>>>", script, flush=True)
    subprocess.run([sys.executable, str(root / "code" / script)],
                   cwd=root, check=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--high-order", action="store_true",
                        help="also regenerate the 70-digit eighth-order audit")
    args = parser.parse_args()
    (root / "figures").mkdir(exist_ok=True)
    for script in ("fourth_order_engine.py", "check_principal_states.py",
                   "verify_archived.py", "check_sequential_pump_only.py"):
        run(script)
    if args.high_order:
        run("check_principal_high_order.py")
    for script in ("prepare_figures.py", "letter_plot.py",
                   "plot_sequential.py", "plot_diagnostics.py"):
        run(script)
    print("\nReproduction commands completed.")

if __name__ == "__main__":
    main()
