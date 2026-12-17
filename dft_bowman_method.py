"""
CLI-based code using the discrete Fourier transform method from Adam's phasor FLIM preprint

See run_dft_phasor.py for more user friendly version that calls this
Probably should refactor this to take regular arguments or dataclass etc.
"""

import numpy as np
import argparse
from pathlib import Path
from tifffile import imread
from matplotlib import pyplot as plt

DEFAULT_IRF = "E:\\20261106\\analysis\\registered\\vin_0.12_15,48W_1,7Vrms_MB_100uM_uM_od0,5_z0um_0,5s_laser_settle_3773tirf_25pc_duty_10mW_19.997ms_20261106_105308_registered.tif"
DEFAULT_DATA = "E:\\20261106\\analysis\\registered\\vin_0.12_15,48W_1,7Vrms_atto_az_tween_1,25uM_uM_od0,5_z0um_0,5s_laser_settle_3773tirf_25pc_duty_10mW_40ms_20261106_110850_registered.tif"
DEFAULT_DATA = "E:\\20261106\\analysis\\registered\\vin_0.12_15,48W_1,7Vrms_MB_100uM_uM_od0,5_z0um_0,5s_laser_settle_3773tirf_25pc_duty_10mW_40ms_20261106_110402_registered.tif"

DEFAULT_OUT = "OUT"

def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("data", type=Path, nargs="*", default=[DEFAULT_DATA],
                   help="folder of *_registered.tif and/or individual files")
    p.add_argument("--irf", nargs="*", default=[DEFAULT_IRF], type=Path,
                   help="full path to registered IRF data")
    p.add_argument("--out", type=Path)
    p.add_argument("--freq", type=float, default=40.0, help="RF frequency [MHz] of laser")
    p.add_argument("--phase-step", type=float, default=None, help="RF phase step between frames [deg]")
    p.add_argument("--period", type=float, default=360.0, help="gating period in RF phase [deg]")
    p.add_argument("--harmonics", type=int, default=2, help="max harmonics in the fit (capped by #phases)")
    p.add_argument("--bin", type=int, default=8, help="spatial binning for the maps")
    p.add_argument("--roi", type=int, nargs=2, default=[1000,2000], help="ROI dimensions [Y, X]")
    p.add_argument("--roi-center", type=int, nargs=2, default=None, metavar=("Y", "X"),
                   help="ROI centre [full-res px] (default: centroid of the mask)")
    p.add_argument("--bg", type=float, default=100, help="fixed camera offset (default: from image margins)")
    p.add_argument("--use-u", action="store_true")
    p.add_argument("--hide-plots", action="store_true")
    p.add_argument("--duty-cycle", type=float, default=0.5)
    p.add_argument("--use-average-roi-irf", action="store_true")
    p.add_argument("--threshold", type=float, default=0.0, help="threshold (excluding bg)")
    p.add_argument("--ignore-last-phase", action="store_true")
    p.add_argument("--tau-ref", type=float, default=0.0, help="lifetime of the IRF dye [ns] (MB ~0.3)")
    p.add_argument("--subtract-blank", type=Path, default=None, help="path to the blank image to subtract")
    args = p.parse_args()

    gate_idx = 0 if args.use_u else 1
    # data files: a folder -> every *_registered.tif in it
    files = []
    for d in args.data:
        d = Path(d)
        files += sorted(d.glob("*_registered.tif")) if d.is_dir() else [d]

    # output: <out>/<irf name>/ for the pngs, <out>/<irf name>/data/ for the .npy and args.txt
    save_path = data_dir = None
    if args.out is not None:
        save_path = args.out / args.irf[0].stem
        data_dir = save_path / "data"
        data_dir.mkdir(parents=True, exist_ok=True)
        # save args first, so they are there even if a dataset fails later
        (data_dir / "args.txt").write_text("".join(f"{k}: {v}\n" for k, v in vars(args).items()))

    # IRF: full-image DFT, then cropped to the ROI (or one ROI-averaged phasor)
    print(f"run FT IRF: {args.irf[0].name}")
    irf = imread(args.irf[0]).astype(np.float32) - args.bg   # float first: uint16 - 100 wraps below 0
    if args.roi_center is None:
        args.roi_center = [irf.shape[-2] // 2, irf.shape[-1] // 2]
    y_start, y_end, x_start, x_end = [args.roi_center[0] - args.roi[0] // 2, args.roi_center[0] + args.roi[0] // 2,
                                      args.roi_center[1] - args.roi[1] // 2, args.roi_center[1] + args.roi[1] // 2]
    if args.ignore_last_phase:
        irf = irf[:-1, ...]
    irf = irf[..., y_start:y_end, x_start:x_end]
    if args.use_average_roi_irf:
        irf = irf.mean(axis=(-2, -1))       # (T, 2): one IRF phasor for the whole ROI
    dft_irf = ft_data(irf, args.phase_step, args.period, bg=args.bg, gate_idx=gate_idx)
    del irf

    freq = args.freq #  * 360 / args.period

    # one dataset at a time: DFT -> normalise -> save .npy and png straight away
    failed = []
    for n, path in enumerate(files, 1):
        label = path.name
        print(f"[{n}/{len(files)}] {label}")
        try:
            data = imread(path).astype(np.float32)[..., y_start:y_end, x_start:x_end] - args.bg
            if args.subtract_blank is not None:
                blank = imread(args.subtract_blank).astype(np.float32)[..., y_start:y_end, x_start:x_end]
                data = data - blank
            if args.ignore_last_phase:
                data = data[:-1, ...]
            dft = ft_data(data, args.phase_step, args.period,
                          bg=args.bg, gate_idx=gate_idx, threshold=args.threshold) / dft_irf
            if args.tau_ref > 0.0:
                dft = correct_for_lifetime(dft, args.tau_ref * 1e-9, freq)
            del data
            if data_dir is not None:
                np.save(data_dir / f"{label}.npy", dft)
            plot_phasor(dft, label, freq, save_path=save_path, close=args.hide_plots)
            plot_lifetime_hist(dft, f"{label}_hist", freq, save_path=save_path, close=args.hide_plots)
        except Exception as e:  # keep going; report at the end
            print(f"  FAILED ({type(e).__name__}: {e})")
            failed.append(label)

    if failed:
        print(f"\n{len(failed)} failed: " + ", ".join(failed))
    if save_path is not None:
        print(f"wrote {save_path}")
    if not args.hide_plots:
        plt.show()


def plot_phasor(dft, label, freq, save_path=None, close=True):
    """2D histogram of one dataset's phasors with the universal circle; saved as <label>.png."""
    # calculate point on g,s circle for 1, 2, 3, 5, 10ns single exp
    omega = 2*np.pi*freq*1e6
    tau = np.array([1e-9, 2e-9, 3e-9, 5e-9, 10e-9])
    g_markers = 1/(1 + (omega*tau)**2)
    # s_markers = omega*tau/(1 + (omega*tau)**2)
    s_markers = g_markers * omega*tau
    plt.figure()
    dft = dft[np.isfinite(dft)]  # histogram2d needs 1-D input without NaN/inf
    g = dft.real
    s = dft.imag
    heatmap, edgex, edgey = np.histogram2d(g, s, bins=200, range=[[-0.1, 1.2], [-0.1, 0.6]])
    plt.pcolormesh(edgex, edgey, heatmap.T, cmap="magma")

    # now plot universal circle (centre (0.5, 0), radius 0.5)
    theta = np.linspace(0, np.pi, 100)
    plt.plot(0.5 + 0.5*np.cos(theta), 0.5*np.sin(theta), "w")
    plt.scatter(g_markers, s_markers, c="w")
    for g_marker, s_marker, lifetime in zip(g_markers, s_markers, tau):
        plt.text(g_marker, s_marker, f"{lifetime * 1e9:.0f} ns", color='w')
    plt.xlim(-0.1, 1.2)
    plt.ylim(-0.1, 0.6)
    plt.colorbar()
    plt.title(label, fontsize=8)
    # make aspect 1:1
    plt.gca().set_aspect('equal', adjustable='box')
    if save_path is not None:
        plt.savefig(save_path / f"{label}.png")
    if close:
        plt.close()

def plot_lifetime_hist(dft, label, freq, save_path=None, close=True):
    """Plot histogram of lifetimes using the DFT data to calculate phase and modulation lifetime."""
    
    omega = 2*np.pi*freq*1e6
    dft = dft[np.isfinite(dft)]
    g = dft.real
    s = dft.imag
    # g = 1/(1 + (omega*tau)**2)
    # s = omega*tau/(1 + (omega*tau)**2)

    tau_phi = s/(omega*g)
    tau_mod = 1/omega * np.sqrt(1/(g**2 + s**2) - 1)

    # lifetimes of the mean phasor (average g, s first, then convert; robust to noisy pixels)
    G, S = np.mean(g), np.mean(s)
    mean_tau_phase = S / (omega * G)
    M2 = G**2 + S**2
    mean_tau_mod = np.sqrt(1/M2 - 1) / omega if M2 < 1 else np.nan
    # per-pixel alternative: medians ignore the heavy tails and the NaN (|h| > 1) pixels
    median_tau_phase = np.nanmedian(tau_phi)
    median_tau_mod = np.nanmedian(tau_mod)

    fh, axs = plt.subplots(2, 1, figsize=(6, 8))
    axs[0].hist(tau_phi*1e9, bins=50, alpha=0.7, range=(-1, 10),
                label=f'Phase Lifetime (mean phasor {mean_tau_phase*1e9:.2f} ns, median {median_tau_phase*1e9:.2f} ns)')
    axs[1].hist(tau_mod*1e9, bins=50, alpha=0.7, range=(-1, 10),
                label=f'Modulation Lifetime (mean phasor {mean_tau_mod*1e9:.2f} ns, median {median_tau_mod*1e9:.2f} ns)')
    axs[0].set_xlabel('Lifetime (ns)')
    axs[1].set_xlabel('Lifetime (ns)')
    axs[0].set_ylabel('Frequency')
    axs[1].set_ylabel('Frequency')
    axs[0].legend()
    axs[1].legend()
    plt.title(label, fontsize=8)
    if save_path is not None:
        plt.savefig(save_path / f"{label}.png")
    if close:
        plt.close()

def ft_data(data, phase_step, period, gate_idx=1, bg=100, threshold=0):
    """DFT of the IRF data."""
    
    # 1 = g, 0 = u
    g_over_gplusu = data[:,gate_idx,...] / (data[:,1,...] + data[:,0,...])
    g_and_u_mask = data[:, gate_idx, ...] + data[:, int(not bool(gate_idx)), ...] < threshold
    # OR operation on two masks
    g_over_gplusu[g_and_u_mask] = np.nan

    # get phases
    if phase_step is None:
        phase_step = period / data.shape[0]
    phases = np.array([phase_step*i for i in range(data.shape[0])])
    k = np.exp(1j * 2 * np.pi * phases / period)
    print("phases size", phases.size)
    print(phases)
    # make phases broadcastable to the IRF data shape, match trailing dimensions
    g_over_gplusu = np.moveaxis(g_over_gplusu, 0, -1)
    dft = np.sum(g_over_gplusu * k, axis=-1) # / np.sum(g_over_gplusu, axis=-1)

    # reverse phase list direction
    dft = np.sum(g_over_gplusu * k[::-1], axis=-1)
    print(dft.shape)
    return dft

def correct_for_lifetime(dft, tau, freq, tau_ref=0.0):
    """Correct the phasors for a known lifetime tau (in seconds) at the given frequency (in MHz)."""
    omega = 2*np.pi*freq*1e6
    # multiply by the phasor of the IRF dye's lifetime tau. ft_data's reversed kernel gives the s > 0
    # convention, h(tau) = 1/(1 - i omega tau), so this rotates counter-clockwise (longer lifetimes).
    # (tau_ref here is a pure time delay, default 0, not a lifetime)
    correction = np.exp(-1j * omega * tau_ref) / (1 - 1j * omega * tau)
    return dft * correction

if __name__ == "__main__":
    main()

