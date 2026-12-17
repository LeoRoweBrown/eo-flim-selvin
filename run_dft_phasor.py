import tkinter as tk
from tkinter import filedialog
import subprocess
import argparse

def main():

    print("-----running dft phasor script-----")
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)

    p.add_argument("--duty-cycle", type=float, default=0.5)
    p.add_argument("--threshold", type=float, default=0.0, help="threshold (excluding bg)")
    p.add_argument("--ignore-last-phase", action="store_true")
    p.add_argument("--tau-ref", type=float, default=0.0, help="lifetime of the IRF dye [ns] (MB ~0.3)")
    args = p.parse_args()

    root = tk.Tk()
    root.withdraw()

    # Open the file explorer and capture the selected file path
    irf_path = filedialog.askopenfilename(
        initialdir="/",
        title="Select an IRF file",
        filetypes=(("TIFF files", "*.tif"), ("All files", "*.*"))
    )

    data_path = filedialog.askdirectory(
        initialdir="/",
        title="Select a data directory"
    )

    out_path = filedialog.askdirectory(
        initialdir="/",
        title="Select an output directory"
    )

    print(f"Reading data: {data_path}")
    print(f"IRF file: {irf_path}")
    print(f"Output directory: {out_path}")

    cmd = ["C:\\Users\\leorb\\.conda\\envs\\image\\python.exe",
        "dft_bowman_method.py", data_path,
        "--irf", irf_path,
        "--out", out_path,
        "--hide-plots",
        "threshold",  f"{args.threshold:0.1f}",
        "duty-cycle", f"{args.duty_cycle:0.2f}",
        "ignore-last-phase", f"{args.ignore_last_phase}",
        "tau-ref", f"{args.tau_ref:0.2f}"]

    cmd = " ".join(cmd)
    print("Command:", cmd)

    subprocess.run(cmd)

if __name__ == "__main__":
    main()
