"""
Calculate lookup tables (LUTs) for FLIM data processing.

The IRF (a ~zero-lifetime dye, e.g. methylene blue) is measured as a phase sweep: n_phase frames
covering one gate period. Its ratio trace r_k = G/(G+U) (or U/(G+U)) is what a tau = 0 sample gives.
A sample with lifetime tau gives the IRF trace convolved with the decay (1/tau) e^(-t/tau).
The convolution is done per Fourier harmonic: harmonic n is multiplied by
    H_n(tau) = 1 / (1 + i n omega tau),   omega = 2 pi f_gate
which is exact for the harmonics that n_phase samples can hold, and periodic (decay from earlier
gate periods wraps round) automatically.

Output: curves[k, j, y, x] = ratio in frame k for lifetime taus[j] at binned pixel (y, x).

Usage
-----
    python generate_lut_curves.py --irf <irf_registered.tif> --out <dir> [--freq 40] [--bin 8]
"""

import argparse
from pathlib import Path

import numpy as np
from matplotlib import pyplot as plt
from tifffile import imread


def main():
    """From IRF calculate LUTs"""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)

    # many of these are not used and are placeholders!
    p.add_argument("--irf", nargs="*", type=Path,
                   help="full path to registered IRF data")
    p.add_argument("--out", type=Path)
    p.add_argument("--freq", type=float, default=40.0, help="RF frequency [MHz] of laser")
    p.add_argument("--phase-step", type=float, default=None,
                   help="RF phase step between frames [deg] (default: period / n_frames)")
    p.add_argument("--period", type=float, default=180.0, help="gating period in RF phase [deg]")
    p.add_argument("--harmonics", type=int, default=2, help="max harmonics in the fit (capped by #phases)")
    p.add_argument("--bin", type=int, default=8, help="spatial binning for the maps")
    p.add_argument("--bg", type=float, default=100, help="fixed camera offset (default: from image margins)")
    p.add_argument("--use-g", action="store_true")
    p.add_argument("--hide-plots", action="store_true")
    p.add_argument("--duty-cycle", type=float, default=0.5)
    p.add_argument("--use-average-roi-irf", action="store_true")
    # new for the LUT
    p.add_argument("--tau-ref", type=float, default=0.0, help="lifetime of the IRF dye [ns] (MB ~0.3)")
    p.add_argument("--phase-sign", type=int, default=-1, choices=(1, -1),
                   help="+1: a longer lifetime moves the trace to LATER frames; -1: to earlier frames "
                        "(lifetime_lut.py needed -1 for the data since 22 Oct)")
    p.add_argument("--ignore-last-phase", action="store_true",
                   help="ignore the last phase frame")
    args = p.parse_args()

    taus, curves, omega = generate_luts(args)

    # pixel (0, 0) is in the NaN margin: plot the mean over a central 50 x 50 px ROI instead
    cy, cx = curves.shape[-2] // 2, curves.shape[-1] // 2
    roi = curves[..., cy - 25:cy + 25, cx - 25:cx + 25]
    if not np.isfinite(roi).any():
        raise ValueError("central ROI is all NaN (IRF below threshold?)")
    lut = np.nanmean(roi, axis=(-2, -1))                         # (n_phase, n_tau)
    step = args.phase_step if args.phase_step is not None else args.period / curves.shape[0]

    f = plt.figure(figsize=(8, 6))
    for i in range(curves.shape[0]):
        plt.plot(taus * 1e9, lut[i], label=f"phase offset {i * step:.0f} deg")
    plt.xlabel("lifetime (ns)")
    plt.ylabel("U/(G+U)" if not args.use_g else "G/(G+U)")
    plt.title(f"IRF {args.irf[0].name}, f_gate {omega / 2 / np.pi / 1e6:.0f} MHz, {curves.shape[0]} phases, "
              f"central 50x50 px", fontsize=8)
    plt.legend()
    plt.tight_layout()
    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
        plt.savefig(args.out / f"{args.irf[0].name.removesuffix('.tif')}_lut_curves.png", dpi=120)
    if not args.hide_plots:
        plt.show()

    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
        name = args.irf[0].name.removesuffix(".tif")
        np.savez_compressed(args.out / f"{name}_lut_curves.npz", curves=curves, taus_ns=taus * 1e9,
                            f_gate_hz=omega / (2 * np.pi), bin=args.bin, phase_sign=args.phase_sign,
                            tau_ref_ns=args.tau_ref)
        print(f"wrote {args.out / f'{name}_lut_curves.npz'}")



def generate_luts(args, threshold=50):
    # float first: uint16 - 100 wraps below 0
    irf = imread(args.irf[0]).astype(np.float32) - args.bg      # (n_phase, 2, Y, X)
    if args.ignore_last_phase:
        irf = irf[:-1, ...]

    # by default idx=0 is U and idx=1 is G
    # NOTE: default (no --use-g) gives U/(G+U); with --use-g it is G/(G+U).
    # Either works, as long as the data are processed the same way.
    gate_index = 1 if args.use_g else 0
    g_over_gplusu = irf[:, gate_index, ...] / (irf[:, 1, ...] + irf[:, 0, ...])

    # mask pixels that are too dim in either view (threshold is per binned pixel mean, ADU)
    g_mask = irf[:, 1, ...] < threshold
    u_mask = irf[:, 0, ...] < threshold
    # OR: dim in either view
    g_and_u_mask = g_mask | u_mask
    g_over_gplusu[g_and_u_mask] = np.nan

    n_phases = g_over_gplusu.shape[0]                            # phases are axis 0, not -1
    phase_step = args.phase_step if args.phase_step is not None else args.period / n_phases
    if not np.isclose(phase_step * n_phases, args.period):
        raise ValueError(f"{n_phases} frames x {phase_step} deg != one gate period ({args.period} deg)")

    f_gate = args.freq * 1e6 * 360 / args.period                 # Hz
    omega = 2 * np.pi * f_gate                                   # rad/s

    taus = np.linspace(0, 10, 100) * 1e-9      # seconds; tau = 0 is fine (no division)
    curves = calculate_convolution(g_over_gplusu, taus, omega, tau_ref=args.tau_ref * 1e-9,
                                   phase_sign=args.phase_sign)
    print(f"IRF {args.irf[0].name}: {n_phases} phases, f_gate {f_gate / 1e6:.0f} MHz, "
          f"{np.isfinite(g_over_gplusu[0]).sum()} valid binned pixels, curves {curves.shape}")
    return taus, curves, omega


def calculate_convolution(r, taus, omega, tau_ref=0.0, phase_sign=1):
    """Convolve the IRF trace r (n_phase, ...) with normalised exponential decays.

    Returns (n_phase, n_tau, ...): the trace a sample of each lifetime would give.

    Same idea as Bowman's traceConv.m: repeat the trace over many gate periods (repmat, so decay
    from earlier periods wraps round), convolve with exp(-t/tau), keep one period from the middle.
    Unlike traceConv, the trace is first linearly interpolated onto a fine time grid (up x finer):
    with only 6 frames the frame spacing (4 ns at 40 MHz) is longer than the lifetimes, and
    convolving at the frame times alone gets tau_phase wrong by a factor ~3.

    Every pixel gets the same operation, so it is done once on unit traces (one per frame) and
    the result applied to all pixels as an (n, n) matrix: curves = conv @ r.
    """
    n = r.shape[0]
    up, reps = 100, 10
    m = n * up                                                  # fine samples per gate period
    t = np.arange(reps * m) * (2 * np.pi / omega) / m           # fine time axis over reps periods [s]

    # phase_sign -1: frames run backwards in time, so flip, convolve, flip back (Bowman's fliplr)
    if phase_sign == -1:
        r = r[::-1]

    # the IRF dye has its own lifetime tau_ref: remove it first (only needed if tau_ref > 0)
    if tau_ref > 0:
        k = np.arange(n // 2 + 1).reshape((-1,) + (1,) * (r.ndim - 1))
        r = np.fft.irfft(np.fft.rfft(r, axis=0) * (1 + 1j * k * omega * tau_ref), n=n, axis=0)

    # unit traces (column p = 1 in frame p, 0 elsewhere), interpolated onto the fine grid, repmat'ed
    fine = np.arange(m) / up                                    # fine grid in units of frames
    unit = np.stack([np.interp(fine, np.arange(n), np.eye(n)[p], period=n) for p in range(n)], 1)
    long = np.tile(unit, (reps, 1))                             # (reps * m, n)
    frames = (reps // 2) * m + np.arange(n) * up                # fine index of each frame, middle period

    curves = np.empty((n, len(taus)) + r.shape[1:], np.float32)
    for j, tau in enumerate(taus):
        decay = np.exp(-t / tau) if tau > 0 else (t == 0).astype(float)
        decay /= decay.sum()                                    # normalised: keeps the ratio's mean
        # convolution at the frame times: out[i] = sum_s decay[s] * long[i - s]
        conv = np.stack([decay[:i + 1] @ long[i::-1] for i in frames])     # (n, n)
        curves[:, j] = np.tensordot(conv, r, axes=(1, 0))

    if phase_sign == -1:
        curves = curves[::-1]
    return curves                                               # (n_phase, n_tau, ...)


if __name__ == "__main__":
    main()
