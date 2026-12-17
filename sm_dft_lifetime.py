"""
Per-molecule DFT phasor lifetimes from the localised (integrated) counts of sm_lifetime.py.

The same calculation as dft_bowman_method.py (its ft_data is called as is: r_k = G/(G+U) per frame,
sum_k r_k exp(i 2 pi phi_k / period) in its reversed-kernel convention, divided by the IRF's), except that
U and G are not pixel values but each molecule's background-subtracted integrated counts per frame and
view (NU_<phase>, NG_<phase> in <name>_molecules.csv, from the joint Gaussian fit with per-frame
amplitude and background).

IRF phasor for each molecule:
  local  (default) the smoothed IRF (e.g. analysis\\irf_smooth8) offset-subtracted, its DFT averaged over a
         (2 box + 1)^2 px box at the molecule position (U / registered coordinates)
  raw    the raw registered IRF summed over the same box (closest to "integrating" the IRF like the molecule)
  global one IRF phasor from the IRF summed over the whole illuminated field (like --use-average-roi-irf)
All three are written to the csv; --irf-mode picks the one that is plotted.

tau_phase = s / (omega g), tau_mod = sqrt(1 / (g^2 + s^2) - 1) / omega as in dft_bowman_method.py. Standard
errors from 300 Monte-Carlo draws of r_k within its fit error sr_k (sm_lifetime's propagated shot + background).

Usage:
  python sm_dft_lifetime.py <name>_molecules.csv ... --irf <smoothed irf_registered.tif> [--raw-irf <raw>]
         --out <dir> --phase-step 60 [--period 360 --freq 40 --box 2 --all]
"""
import argparse
import contextlib
import io
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from matplotlib import pyplot as plt

from dft_bowman_method import ft_data as _ft_data
import modulation as md


def ft_data(data, phase_step, period):
    """dft_bowman_method.ft_data unchanged (gate G, threshold 0), without its prints."""
    with contextlib.redirect_stdout(io.StringIO()):
        return _ft_data(data, phase_step, period)


def irf_dft_image(path, phase_step, period, margin=250):
    """dft_bowman ft_data of an offset-subtracted registered IRF stack (T, 2, Y, X) -> complex (Y, X)."""
    a = tifffile.imread(path).astype(np.float32)
    off = md.background(a[:, 0], margin)                   # per-frame camera offset from the margins
    a -= off[:, None, None, None]
    return ft_data(a, phase_step, period), a


def box_mean(img, y, x, b):
    Y, X = img.shape
    out = np.full(len(y), np.nan, complex)
    for i, (yy, xx) in enumerate(zip(np.round(y).astype(int), np.round(x).astype(int))):
        if b <= yy < Y - b and b <= xx < X - b:
            out[i] = np.nanmean(img[yy - b:yy + b + 1, xx - b:xx + b + 1])
    return out


def raw_box_dft(a, y, x, b, phase_step, period):
    """Sum U and G of the raw IRF over each molecule's box, then ft_data of those integrated counts."""
    T, _, Y, X = a.shape
    sums = np.full((T, 2, len(y)), np.nan, np.float32)
    for i, (yy, xx) in enumerate(zip(np.round(y).astype(int), np.round(x).astype(int))):
        if b <= yy < Y - b and b <= xx < X - b:
            sums[:, :, i] = a[:, :, yy - b:yy + b + 1, xx - b:xx + b + 1].sum((-2, -1))
    return ft_data(sums, phase_step, period)


def global_dft(a, phase_step, period, frac=0.2):
    s = a.sum(1).mean(0)                                   # U + G mean image
    m = s > frac * np.nanpercentile(s, 99)                 # illuminated field
    return ft_data(a[:, :, m].sum(-1)[..., None], phase_step, period)[0]


def taus(h, omega):
    g, s = h.real, h.imag
    with np.errstate(divide="ignore", invalid="ignore"):
        return s / (omega * g), np.sqrt(1 / (g ** 2 + s ** 2) - 1) / omega


def circle(ax, freq):
    th = np.linspace(0, np.pi, 200)
    ax.plot(0.5 + 0.5 * np.cos(th), 0.5 * np.sin(th), "k", lw=1)
    w = 2 * np.pi * freq * 1e6
    for t in (0.5, 1, 2, 3, 5, 10):
        g = 1 / (1 + (w * t * 1e-9) ** 2)
        ax.plot(g, g * w * t * 1e-9, "k.", ms=4)
        ax.annotate(f"{t:g}", (g, g * w * t * 1e-9), fontsize=7, xytext=(3, 3), textcoords="offset points")


def robust_sd(v):
    v = v[np.isfinite(v)]
    return 1.4826 * np.median(np.abs(v - np.median(v))) if v.size else np.nan


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("csv", type=Path, nargs="+", help="sm_lifetime <name>_molecules.csv")
    p.add_argument("--irf", type=Path, required=True, help="smoothed registered IRF (local + global IRF phasor)")
    p.add_argument("--raw-irf", type=Path, help="raw registered IRF for the 'raw' box-sum IRF phasor")
    p.add_argument("--irf-mode", choices=["local", "raw", "global"], default="local")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--freq", type=float, default=40.0, help="gating frequency [MHz]")
    p.add_argument("--phase-step", type=float, default=None, help="phase step [deg of --period]")
    p.add_argument("--period", type=float, default=360.0)
    p.add_argument("--box", type=int, default=2, help="IRF box half-width [px]")
    p.add_argument("--all", action="store_true", help="use all fitted molecules, not only sm_lifetime's 'good'")
    p.add_argument("--n-mc", type=int, default=300)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    omega = 2 * np.pi * args.freq * 1e6
    rng = np.random.default_rng(0)

    print(f"IRF {args.irf.name}")
    irf_img, irf_a = irf_dft_image(args.irf, args.phase_step, args.period)
    h_glob = global_dft(irf_a, args.phase_step, args.period)
    del irf_a
    raw_a = None
    if args.raw_irf is not None:
        raw_a = tifffile.imread(args.raw_irf).astype(np.float32)
        raw_a -= md.background(raw_a[:, 0], 250)[:, None, None, None]

    rows = []
    for f in args.csv:
        name = f.name.removesuffix("_molecules.csv")
        df = pd.read_csv(f)
        if not args.all:
            df = df[df.good.astype(bool)].reset_index(drop=True)
        ph = sorted({float(c[3:]) for c in df.columns if c.startswith("NU_")})
        NU = df[[f"NU_{v:g}" for v in ph]].to_numpy(np.float64).T     # (T, n_mol) integrated counts [ADU]
        NG = df[[f"NG_{v:g}" for v in ph]].to_numpy(np.float64).T
        sr = df[[f"sr_{v:g}" for v in ph]].to_numpy(np.float64).T
        on = np.isfinite(sr).all(0)                                     # molecule on in every phase frame
        data = np.stack([NU, NG], 1)                                    # (T, 2, n_mol) as ft_data expects
        h_mol = ft_data(data, args.phase_step, args.period)

        y, x = df.y.to_numpy(), df.x.to_numpy()
        irf = {"local": box_mean(irf_img, y, x, args.box), "global": np.full(len(df), h_glob)}
        if raw_a is not None:
            irf["raw"] = raw_box_dft(raw_a, y, x, args.box, args.phase_step, args.period)
        out = df[["y", "x", "counts", "frames_on", "good", "tau", "chi2"]].rename(columns={"tau": "tau_lut"})
        for k, hi in irf.items():
            h = np.where(on, h_mol / hi, np.nan)
            sfx = "" if k == args.irf_mode else f"_{k}irf"
            tp, tm = taus(h, omega)
            out[f"g{sfx}"], out[f"s{sfx}"] = h.real, h.imag
            out[f"tau_phase{sfx}"], out[f"tau_mod{sfx}"] = tp * 1e9, tm * 1e9

        # Monte-Carlo errors of the plotted IRF mode: r_k -> r_k + sr_k N(0,1), i.e. G' = r' S, U' = (1 - r') S
        S = NU + NG
        r = NG / S
        hi = irf[args.irf_mode]
        tps, tms = [], []
        for _ in range(args.n_mc):
            rr = r + np.nan_to_num(sr) * rng.standard_normal(r.shape)
            d = np.stack([(1 - rr) * S, rr * S], 1)
            a, b = taus(ft_data(d, args.phase_step, args.period) / hi, omega)
            tps.append(a), tms.append(b)
        with np.errstate(invalid="ignore"):
            out["tau_phase_se"] = np.nanstd(np.array(tps), 0) * 1e9
            q = np.nanpercentile(np.array(tms), [16, 84], 0) * 1e9
        out["tau_mod_se"] = (q[1] - q[0]) / 2
        out.loc[~on, ["tau_phase_se", "tau_mod_se"]] = np.nan
        out.to_csv(args.out / f"{name}_smdft.csv", index=False)

        v = out[on]
        tp, tm = v.tau_phase.to_numpy(), v.tau_mod.to_numpy()
        row = dict(name=name, irf=args.irf.name, irf_mode=args.irf_mode, n=len(v),
                   tau_phase_median=np.nanmedian(tp), tau_phase_iqr=np.subtract(*np.nanpercentile(tp, [75, 25])),
                   tau_phase_se_median=np.nanmedian(v.tau_phase_se),
                   tau_phase_intrinsic_sd=np.sqrt(max(robust_sd(tp) ** 2 - np.nanmedian(v.tau_phase_se) ** 2, 0)),
                   tau_mod_median=np.nanmedian(tm), tau_mod_iqr=np.subtract(*np.nanpercentile(tm, [75, 25])),
                   tau_mod_finite=np.isfinite(tm).mean(), tau_lut_median=np.nanmedian(v.tau_lut),
                   mean_phasor_tau_phase=taus(np.nanmean(v.g + 1j * v.s), omega)[0] * 1e9,
                   mean_phasor_tau_mod=taus(np.nanmean(v.g + 1j * v.s), omega)[1] * 1e9)
        for k in irf:
            if k != args.irf_mode:
                row[f"tau_phase_median_{k}irf"] = np.nanmedian(v[f"tau_phase_{k}irf"])
                row[f"tau_mod_median_{k}irf"] = np.nanmedian(v[f"tau_mod_{k}irf"])
        rows.append(row)
        print(f"{name}: {len(v)} molecules (all phases on), tau_phase {row['tau_phase_median']:.2f} "
              f"(IQR {row['tau_phase_iqr']:.2f}, median SE {row['tau_phase_se_median']:.2f}), tau_mod "
              f"{row['tau_mod_median']:.2f} ns ({100 * row['tau_mod_finite']:.0f} % finite), LUT {row['tau_lut_median']:.2f}, "
              + ", ".join(f"{k} IRF: phase {row[f'tau_phase_median_{k}irf']:.2f} mod {row[f'tau_mod_median_{k}irf']:.2f}"
                          for k in irf if k != args.irf_mode))
        plot(v, name, args, args.out / f"{name}_smdft.png")

    pd.DataFrame(rows).to_csv(args.out / "smdft_summary.csv", index=False)
    print(f"wrote {args.out}")


def plot(v, name, args, path):
    c = v.counts.to_numpy()
    fig, ax = plt.subplots(2, 3, figsize=(17, 10))
    a = ax[0, 0]
    sc = a.scatter(v.g, v.s, c=np.log10(c), s=4, cmap="viridis", alpha=0.6)
    circle(a, args.freq)
    m = np.nanmean(v.g + 1j * v.s)
    a.plot(m.real, m.imag, "r+", ms=14, mew=2)
    a.set(xlim=(-0.1, 1.2), ylim=(-0.1, 0.7), aspect="equal", xlabel="g", ylabel="s",
          title=f"molecule phasors ({len(v)}), + mean phasor")
    fig.colorbar(sc, ax=a, label="log10 integrated counts [ADU]")

    a = ax[0, 1]
    bins = np.linspace(-1, 8, 61)
    for col, lab, cl in (("tau_phase", "DFT tau_phase", "C0"), ("tau_mod", "DFT tau_mod", "C2"), ("tau_lut", "LUT joint fit (sm_lifetime)", "k")):
        x = v[col].to_numpy()
        extra = f" ({100 * np.mean(~np.isfinite(x)):.0f} % |h| > 1, undefined)" if col == "tau_mod" else ""
        a.hist(np.clip(x[np.isfinite(x)], -1, 8), bins, histtype="step", lw=1.6, color=cl,
               label=f"{lab}: median {np.nanmedian(x):.2f} ns, n={np.isfinite(x).sum()}{extra}")
    a.set(xlabel="tau [ns]", ylabel="molecules", title="per-molecule lifetimes (clipped to [-1, 8])")
    a.legend(fontsize=8)

    a = ax[0, 2]
    a.plot(v.tau_lut, v.tau_phase, ".", ms=2, alpha=0.4, label="DFT tau_phase")
    a.plot(v.tau_lut, v.tau_mod, ".", ms=2, alpha=0.4, color="C2", label="DFT tau_mod")
    a.plot([0, 8], [0, 8], "k--", lw=1)
    a.set(xlim=(-1, 8), ylim=(-1, 8), xlabel="LUT tau (sm_lifetime) [ns]", ylabel="DFT tau [ns]", title="DFT vs LUT")
    a.legend(fontsize=8, markerscale=5)

    for a, col, cl in ((ax[1, 0], "tau_phase", "C0"), (ax[1, 1], "tau_mod", "C2")):
        x, e = v[col].to_numpy(), v[f"{col}_se"].to_numpy()
        a.errorbar(x, c, xerr=e, fmt=".", ms=3, color=cl, ecolor=cl, alpha=0.35, elinewidth=0.6)
        a.axvline(np.nanmedian(x), color="k", lw=1)
        a.set(yscale="log", xlim=(-1, 8), xlabel=f"DFT {col} [ns] (+- MC SE)", ylabel="integrated counts [ADU, U+G, all frames]",
              title=f"{col}: median {np.nanmedian(x):.2f} ns, median SE {np.nanmedian(e):.2f} ns")

    a = ax[1, 2]
    a.scatter(v.x, v.y, c=np.clip(v.tau_phase, 0, 5), s=6, cmap="turbo", vmin=0, vmax=5)
    a.invert_yaxis()
    a.set(aspect="equal", title="DFT tau_phase at molecule position [0-5 ns]", xlabel="x [px]", ylabel="y [px]")
    fig.suptitle(f"{name}: DFT (dft_bowman ft_data) of integrated molecule counts, {args.freq:g} MHz; "
                 f"IRF: {args.irf_mode} ({args.irf.name})", fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    main()
