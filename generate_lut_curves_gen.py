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
    p.add_argument("--tau-max", type=float, default=10.0, help="largest lifetime in the LUT [ns]")
    p.add_argument("--n-tau", type=int, default=101, help="number of lifetimes in the LUT")
    p.add_argument("--phase-sign", type=int, default=-1, choices=(1, -1),
                   help="+1: a longer lifetime moves the trace to LATER frames; -1: to earlier frames "
                        "(lifetime_lut.py needed -1 for the data since 22 Oct)")
    args = p.parse_args()

    taus, curves, omega = generate_luts(args)

    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
        name = args.irf[0].name.removesuffix(".tif")
        np.savez_compressed(args.out / f"{name}_lut_curves.npz", curves=curves, taus_ns=taus * 1e9,
                            f_gate_hz=omega / (2 * np.pi), bin=args.bin, phase_sign=args.phase_sign,
                            tau_ref_ns=args.tau_ref)
        print(f"wrote {args.out / f'{name}_lut_curves.npz'}")
    plot_curves(taus, curves, args)


def generate_luts(args, threshold=50):
    # float first: uint16 - 100 wraps below 0
    irf = imread(args.irf[0]).astype(np.float32) - args.bg      # (n_phase, 2, Y, X)

    # bin the INTENSITIES first, then form the ratio: less noisy than binning the ratio
    irf = bin_stack(irf, args.bin)                               # (n_phase, 2, Y/bin, X/bin)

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

    # the frames must cover exactly one gate period, else the FFT harmonics are not the gate harmonics
    n_phases = g_over_gplusu.shape[0]                            # phases are axis 0, not -1
    phase_step = args.phase_step if args.phase_step is not None else args.period / n_phases
    if not np.isclose(phase_step * n_phases, args.period):
        raise ValueError(f"{n_phases} frames x {phase_step} deg != one gate period ({args.period} deg)")

    # angular frequency of the GATE (the fundamental of the 6-frame sweep), not of the RF:
    # one gate period = args.period degrees of RF, so f_gate = f_RF * 360 / period (2 x f_RF for 180 deg)
    f_gate = args.freq * 1e6 * 360 / args.period                 # Hz
    omega = 2 * np.pi * f_gate                                   # rad/s

    taus = np.linspace(0, args.tau_max, args.n_tau) * 1e-9      # seconds; tau = 0 is fine (no division)
    curves = calculate_convolution(g_over_gplusu, taus, omega, tau_ref=args.tau_ref * 1e-9,
                                   phase_sign=args.phase_sign)
    print(f"IRF {args.irf[0].name}: {n_phases} phases, f_gate {f_gate / 1e6:.0f} MHz, "
          f"{np.isfinite(g_over_gplusu[0]).sum()} valid binned pixels, curves {curves.shape}")
    return taus, curves, omega


def calculate_convolution(r, taus, omega, tau_ref=0.0, phase_sign=1):
    """Convolve the IRF trace r (n_phase, ...) with normalised exponential decays.

    Returns (n_phase, n_tau, ...): the trace a sample of each lifetime would give.
    """
    # get fourier series coefficients: r_k = (1/N) sum_n R[n] e^(+2 pi i n k / N)
    # R[0] is DC, R[1] is the gate fundamental (40 MHz for 20 MHz RF), R[2] its 2nd harmonic,
    # R[3] the Nyquist term (for 6 frames). rfft keeps only n >= 0 (the rest are complex conjugates)
    R = np.fft.rfft(r, axis=0)                                   # (n_harm, ...)
    n = np.arange(R.shape[0])[:, None]                          # (n_harm, 1) for broadcasting

    # response of harmonic n to a decay of lifetime tau: |H| = demodulation, arg H = phase delay
    H = 1 / (1 + 1j * n * omega * taus[None, :])                # (n_harm, n_tau)

    # the IRF dye has its own lifetime: its trace already carries H(tau_ref), so divide it out
    H = H / (1 / (1 + 1j * n * omega * tau_ref))                # (n_harm, n_tau)

    # direction of the delay along the frames: with numpy's convention H delays the trace to later
    # frames; if increasing frame index moves the gate the other way, the delay is the conjugate
    if phase_sign == -1:
        H = np.conj(H)

    # add singleton axes so H (n_harm, n_tau, 1, 1) broadcasts against R (n_harm, 1, Y, X)
    H = H.reshape(H.shape + (1,) * (r.ndim - 1))
    # multiply each harmonic by its response (= convolution in time), then back to frames.
    # n=r.shape[0] is needed: from 4 harmonics irfft can't tell 6 frames from 7
    curves = np.fft.irfft(R[:, None, ...] * H, n=r.shape[0], axis=0)
    return curves.astype(np.float32)                            # (n_phase, n_tau, ...)


def bin_stack(a, b):
    """Mean over b x b blocks of the last two axes (NaN propagates, so edge/unregistered bins drop out)."""
    if b <= 1:
        return a
    *lead, Y, X = a.shape
    Y, X = Y // b * b, X // b * b
    return a[..., :Y, :X].reshape(*lead, Y // b, b, X // b, b).mean(axis=(-3, -1))


def plot_curves(taus, curves, args):
    """LUT curves of the central valid binned pixel: ratio vs frame for a few lifetimes."""
    valid = np.isfinite(curves[0, 0])
    yy, xx = np.nonzero(valid)
    if len(yy) == 0:
        print("no valid pixels to plot")
        return
    cy, cx = np.array(valid.shape) // 2
    i = np.argmin((yy - cy) ** 2 + (xx - cx) ** 2)              # valid pixel closest to the centre
    y, x = yy[i], xx[i]

    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    frames = np.arange(curves.shape[0])
    phase_step = args.phase_step if args.phase_step is not None else args.period / curves.shape[0]
    for t_ns in (0, 0.5, 1, 2, 3.5, 5, 10):
        j = np.argmin(abs(taus * 1e9 - t_ns))
        ax[0].plot(frames, curves[:, j, y, x], "o-", label=f"{taus[j] * 1e9:.1f} ns")
    ax[0].set_xlabel("frame (phase step)")
    ax[0].set_ylabel("G/(G+U)" if args.use_g else "U/(G+U)")
    ax[0].set_title(f"LUT curves at binned pixel ({y}, {x})")
    ax[0].legend(fontsize=8)
    # the LUT the other way round: ratio in each frame vs lifetime
    for k in frames:
        ax[1].plot(taus * 1e9, curves[k, :, y, x], label=f"phase {phase_step*k:.1f}")
    ax[1].set_xlabel("tau [ns]")
    ax[1].set_ylabel("ratio")
    ax[1].set_title("ratio vs lifetime per frame")
    ax[1].legend(fontsize=8)
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout()
    if args.out is not None:
        fig.savefig(args.out / f"{args.irf[0].name.removesuffix('.tif')}_lut_curves.png", dpi=80)
    if not args.hide_plots:
        plt.show()


if __name__ == "__main__":
    main()
