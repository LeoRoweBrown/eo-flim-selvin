"""
Per-pixel lifetime maps, phasors and lifetime histograms at full resolution (no binning) for bulk or
single-molecule fields, relative to the IRF calibration in a lifetime_lut.py LUT.

Per pixel, from r_k = G_k / (G_k + U_k) (offset from the image margins, as modulation.py):
  phase, mod   first-harmonic phasor h = h1(r) / h1(r_irf), r_irf = the LUT's tau = 0 curve at the measured
               phases (as superpixel_lifetime.py); tau_phase = -sign tan(arg h) / Omega,
               tau_mod = sqrt(1/|h|^2 - 1) / Omega (0 where |h| > 1)
  lut          weighted joint fit of all r_k to the pixel's LUT curves R_k(tau) (as sm_lifetime.py),
               weights (U_k + G_k) / (r_k (1 - r_k)) (shot noise)
  lut_<ph>     single-shot: one frame's r_k inverted on its LUT curve (monotonic branch from tau = 0,
               NaN outside it)
Phasor coordinates are (Re h, -sign Im h), so positive lifetimes plot on the upper semicircle.

Thresholds: a pixel passes threshold T if its mean counts per view per frame, mean_k (U_k + G_k) / 2
[ADU above offset], are above T.

Outputs (in --out)
------------------
<name>_maps.png      intensity, tau_phase, tau_mod, LUT joint fit, single-shot LUT at --map-phases; top: full
                     resolution, bottom: the same maps Gaussian-smoothed for display only (--smooth px)
<name>_phasors.png   2D phasor histograms of all pixels above each threshold (log colour)
<name>_hist.png      lifetime histograms per method, one curve per threshold
<name>_maps.tif      (optional, --save-tif) float32 (C, Y, X) cropped to the calibrated area:
                     intensity, tau_phase, tau_mod, lut, lut_<ph>...
pixel_summary.csv    per sample, threshold and method: n, median, IQR, fraction finite

Usage
-----
    python pixel_lifetime_maps.py <sample_registered.tif ...> --lut <irf_lut.npz> --out <dir> --phase-step 60
"""
import argparse
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import tifffile
from matplotlib.colors import LogNorm
from scipy import ndimage as ndi

import lifetime_lut as ll
import modulation as md
import sm_lifetime as sm

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def fast_invert(r, R, taus):
    """Same result as lifetime_lut.invert (monotonic branch from tau = 0, else NaN), without the inf-padded copy."""
    d = np.diff(R, axis=0)
    s0 = np.sign(d[0])
    n_ok = np.logical_and.accumulate(np.sign(d) == s0, axis=0).sum(0) + 1     # points on the branch
    Rinc, rinc = R * s0, r * s0
    on = np.arange(len(taus))[:, None] < n_ok
    idx = ((Rinc < rinc) & on).sum(0)
    good = (idx >= 1) & (idx < n_ok) & np.isfinite(rinc) & (s0 != 0)
    i0 = np.clip(idx - 1, 0, len(taus) - 2)
    cols = np.arange(R.shape[1])
    y0, y1 = Rinc[i0, cols], Rinc[i0 + 1, cols]
    with np.errstate(invalid="ignore", divide="ignore"):
        t = taus[i0] + (rinc - y0) / (y1 - y0) * (taus[i0 + 1] - taus[i0])
    return np.where(good, t, np.nan)


def nan_smooth(a, s):
    w = np.isfinite(a).astype(np.float32)
    num = ndi.gaussian_filter(np.nan_to_num(a) * w, s)
    den = ndi.gaussian_filter(w, s)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((den > 0.3) & (w > 0), num / den, np.nan)


def compute(path, L, args, taus):
    """Per-pixel estimators on the calibrated pixels: dict of 2D maps and the phasor h (complex 2D)."""
    reg = tifffile.imread(path).astype(np.float32)
    U, G = reg[:, 0], reg[:, 1]
    del reg
    off = md.background(U, args.bg_margin) if args.bg is None else np.full(len(U), args.bg)
    U -= off[:, None, None]
    G -= off[:, None, None]
    T, Y, X = U.shape
    if L["mask"].shape != (Y, X):
        raise SystemExit(f"LUT is {L['mask'].shape} (bin {L['bin']}), data {(Y, X)}: needs a --bin 1 LUT")
    phases = np.arange(T) * args.phase_step
    xs = 2 * np.pi * phases / L["period"]
    valid = L["mask"] & np.isfinite(U).all(0) & np.isfinite(G).all(0)
    valid[:, :args.bg_margin] = valid[:, -args.bg_margin:] = False
    idx = np.flatnonzero(valid)
    u, g = U.reshape(T, -1)[:, idx].astype(np.float64), G.reshape(T, -1)[:, idx].astype(np.float64)
    del U, G
    S = u + g
    with np.errstate(invalid="ignore", divide="ignore"):
        r = g / S
        w = S / np.clip(r * (1 - r), 1e-3, None)
    w = np.where(S > 0, w, 0.0)
    P = np.linalg.pinv(md.design(phases, L["period"], 2))
    cr = P @ r

    keys = ["tau_phase", "tau_mod", "lut"] + [f"lut_{ph:g}" for ph in phases]
    out = {k: np.full(len(idx), np.nan, np.float32) for k in keys}
    h = np.full(len(idx), np.nan, np.complex64)
    cU, cG = L["cU"].reshape(len(L["cU"]), -1), L["cG"].reshape(len(L["cG"]), -1)
    sign, omega = L["model"]["sign"], L["model"]["omega"]
    for s in range(0, len(idx), args.chunk):
        j = slice(s, s + args.chunk)
        CU, CG = ll.harmonic_coef(cU[:, idx[j]]), ll.harmonic_coef(cG[:, idx[j]])
        Rs = np.stack([ll.lut(CU, CG, x, taus, L["model"]) for x in xs])        # (T, n_tau, n)
        ci = P @ Rs[:, 0]                                                       # IRF (tau = 0) r trace
        with np.errstate(invalid="ignore", divide="ignore"):
            hh = ((cr[1, j] - 1j * cr[2, j]) / cr[0, j]) / ((ci[1] - 1j * ci[2]) / ci[0])
            out["tau_phase"][j] = -sign * np.tan(np.angle(hh)) / omega
            out["tau_mod"][j] = np.sqrt(np.clip(1 / np.abs(hh) ** 2 - 1, 0, None)) / omega
        h[j] = hh
        out["lut"][j] = ll.joint_fit(r[:, j], Rs, taus, w[:, j])[0]
        for k, ph in enumerate(phases):
            out[f"lut_{ph:g}"][j] = fast_invert(r[k, j], Rs[k], taus)

    def to_map(v, fill=np.nan):
        m = np.full(Y * X, fill, v.dtype)
        m[idx] = v
        return m.reshape(Y, X)

    maps = {k: to_map(v) for k, v in out.items()}
    maps["intensity"] = to_map((S.mean(0) / 2).astype(np.float32))
    return maps, to_map(h), valid, phases, sign, off


def bbox(valid):
    ys, xs = np.flatnonzero(valid.any(1)), np.flatnonzero(valid.any(0))
    return slice(ys[0], ys[-1] + 1), slice(xs[0], xs[-1] + 1)


def plot_maps(name, maps, h, valid, sign, omega, args, map_keys, out):
    """Grid of maps, 4 per row: full resolution first, then the display-smoothed copies. tau_phase and tau_mod
    are smoothed as phasors (h averaged, then converted), the LUT maps as values."""
    cy, cx = bbox(valid)
    bright = maps["intensity"] > np.nanmedian(maps["intensity"][valid])
    hs = nan_smooth(h.real[cy, cx], args.smooth) + 1j * nan_smooth(h.imag[cy, cx], args.smooth)
    with np.errstate(invalid="ignore", divide="ignore"):
        smooth = dict(tau_phase=-sign * np.tan(np.angle(hs)) / omega,
                      tau_mod=np.sqrt(np.clip(1 / np.abs(hs) ** 2 - 1, 0, None)) / omega)
    nc = 4
    nrow = int(np.ceil(len(map_keys) / nc))
    fig, ax = plt.subplots(2 * nrow, nc, figsize=(5.2 * nc, 2.9 * 2 * nrow), squeeze=False)
    for blk in range(2):
        for n, k in enumerate(map_keys):
            a = ax[blk * nrow + n // nc, n % nc]
            v = maps[k][cy, cx]
            if blk:
                v = smooth[k] if k in smooth else nan_smooth(v, args.smooth)
            if k == "intensity":
                lo, hi = np.nanpercentile(maps[k][valid], [1, 99.5])
                cmap, lab = "gray", "ADU/view/frame"
            else:
                sel = v[bright[cy, cx] & np.isfinite(v)]
                lo, hi = np.percentile(sel, [2, 98]) if len(sel) > 10 else (0, 10)
                cmap, lab = "turbo", "ns"
            im = a.imshow(v, cmap=cmap, vmin=lo, vmax=hi, interpolation="nearest")
            fig.colorbar(im, ax=a, fraction=0.025, label=lab)
            a.set_xticks([])
            a.set_yticks([])
            fin = np.isfinite(maps[k][valid]).mean()
            a.set_title(f"{k}" + (f" smoothed {args.smooth:g} px (display)" if blk else f" full res ({fin:.0%} finite)"),
                        fontsize=8)
        for n in range(len(map_keys), nrow * nc):
            ax[blk * nrow + n // nc, n % nc].axis("off")
    fig.suptitle(f"{name}: per-pixel maps; colour range 2-98 % of the pixels brighter than the median. Smoothed "
                 "tau_phase/tau_mod: phasor averaged first. White: not invertible / not calibrated", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / f"{name}_maps.png", dpi=args.dpi)
    plt.close(fig)


def plot_phasors(name, h, maps, valid, thresholds, sign, omega, out):
    gg, ss = h.real, -sign * h.imag
    inten = maps["intensity"]
    nc = min(4, len(thresholds))
    nr = int(np.ceil(len(thresholds) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(5.2 * nc, 3.6 * nr), squeeze=False)
    tau_m = np.array([0.5, 1, 2, 3, 5, 10])
    gm, sm_ = 1 / (1 + (omega * tau_m) ** 2), omega * tau_m / (1 + (omega * tau_m) ** 2)
    th = np.linspace(0, np.pi, 200)
    for a, t in zip(axs.flat, thresholds):
        sel = valid & (inten > t) & np.isfinite(gg)
        n = int(sel.sum())
        if n:
            a.hist2d(gg[sel], ss[sel], bins=250, range=[[-0.3, 1.4], [-0.4, 0.9]], cmap="magma", norm=LogNorm(),
                     cmin=1)
            mg, ms = np.mean(gg[sel]), np.mean(ss[sel])
            a.plot(mg, ms, "c+", ms=14, mew=2)
            tp, tm = np.nanmedian(maps["tau_phase"][sel]), np.nanmedian(maps["tau_mod"][sel])
            a.set_title(f"> {t:g} ADU: n={n}, median tau_phase {tp:.2f}, tau_mod {tm:.2f} ns", fontsize=8)
        a.plot(0.5 + 0.5 * np.cos(th), 0.5 * np.sin(th), "k-", lw=0.8)
        a.plot(gm, sm_, "ko", ms=3)
        for x, y, tt in zip(gm, sm_, tau_m):
            a.annotate(f"{tt:g}", (x, y), xytext=(3, 3), textcoords="offset points", fontsize=7)
        a.set_xlim(-0.3, 1.4)
        a.set_ylim(-0.4, 0.9)
        a.set_aspect("equal")
        a.set_facecolor("0.92")
        a.grid(alpha=0.3)
    for a in list(axs.flat)[len(thresholds):]:
        a.axis("off")
    fig.suptitle(f"{name}: per-pixel r phasors vs IRF (cross: mean phasor; markers: single exp. [ns]), "
                 f"threshold on mean counts per view per frame", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / f"{name}_phasors.png", dpi=80)
    plt.close(fig)


def plot_hist(name, maps, valid, thresholds, keys, out):
    nc = 3
    nr = int(np.ceil(len(keys) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(6.2 * nc, 3.6 * nr), squeeze=False)
    bins = np.arange(-2, 15.01, 0.1)
    cols = plt.cm.viridis(np.linspace(0, 0.9, len(thresholds)))
    rows = []
    for a, k in zip(axs.flat, keys):
        for t, c in zip(thresholds, cols):
            sel = valid & (maps["intensity"] > t)
            v = maps[k][sel]
            n = int(sel.sum())
            fin = v[np.isfinite(v)]
            if n == 0:
                continue
            med = float(np.median(fin)) if len(fin) else np.nan
            iqr_ = float(np.subtract(*np.percentile(fin, [75, 25]))) if len(fin) else np.nan
            rows.append(dict(name=name, threshold=t, method=k, n=n, finite=len(fin) / n, median=med, iqr=iqr_,
                             p5=np.percentile(fin, 5) if len(fin) else np.nan,
                             p95=np.percentile(fin, 95) if len(fin) else np.nan))
            if len(fin) >= 50:
                a.hist(np.clip(fin, bins[0], bins[-1]), bins, histtype="step", density=True, color=c, lw=1.2,
                       label=f">{t:g}: {med:.2f} (IQR {iqr_:.2f}), {len(fin) / n:.0%} fin, n={n}")
        a.set_title(k, fontsize=9)
        a.set_xlabel("tau [ns]")
        a.legend(fontsize=6)
        a.grid(alpha=0.3)
    for a in list(axs.flat)[len(keys):]:
        a.axis("off")
    fig.suptitle(f"{name}: per-pixel lifetime histograms per method and intensity threshold [ADU/view/frame] "
                 "(legend: median, IQR, fraction finite, pixels)", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / f"{name}_hist.png", dpi=75)
    plt.close(fig)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("data", type=Path, nargs="+", help="*_registered.tif (T, C, Y, X)")
    p.add_argument("--lut", type=Path, required=True, help="<cal>_lut.npz from lifetime_lut.py, made with --bin 1")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--phase-step", type=float, required=True, help="phase step between frames, same units as the LUT period")
    p.add_argument("--thresholds", type=float, nargs="+", default=[0, 10, 20, 50, 100, 200, 500, 1000])
    p.add_argument("--map-phases", type=float, nargs="+", default=[0, 60], help="single-shot LUT maps to draw")
    p.add_argument("--tau-max", type=float, default=12.0)
    p.add_argument("--dtau", type=float, default=0.04)
    p.add_argument("--chunk", type=int, default=20000)
    p.add_argument("--smooth", type=float, default=10.0, help="display smoothing of the lower map row [px]")
    p.add_argument("--bg", type=float, default=None, help="fixed camera offset (default: from image margins)")
    p.add_argument("--bg-margin", type=int, default=250)
    p.add_argument("--save-tif", action="store_true")
    p.add_argument("--dpi", type=int, default=80)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    L = sm.load_lut(args.lut)
    taus = np.arange(0, args.tau_max + args.dtau / 2, args.dtau)
    summary_csv = args.out / "pixel_summary.csv"
    for path in args.data:
        name = path.name.removesuffix(".tif").removesuffix("_registered")
        maps, h, valid, phases, sign, off = compute(path, L, args, taus)
        thr = [t for t in args.thresholds if (valid & (maps["intensity"] > t)).sum() >= 200]
        keys = ["tau_phase", "tau_mod", "lut"] + [f"lut_{ph:g}" for ph in phases]
        map_keys = ["intensity", "tau_phase", "tau_mod", "lut"] + [f"lut_{ph:g}" for ph in args.map_phases]
        plot_maps(name, maps, h, valid, sign, L["model"]["omega"], args, map_keys, args.out)
        plot_phasors(name, h, maps, valid, thr, sign, L["model"]["omega"], args.out)
        rows = plot_hist(name, maps, valid, thr, keys, args.out)
        df = pd.DataFrame(rows).assign(lut=args.lut.name, offset=float(off.mean()))
        df.to_csv(summary_csv, mode="a", header=not summary_csv.exists(), index=False)
        if args.save_tif:
            cy, cx = bbox(valid)
            stack = np.stack([maps[k][cy, cx] for k in ["intensity"] + keys]).astype(np.float32)
            tifffile.imwrite(args.out / f"{name}_maps.tif", stack, imagej=True, metadata=dict(
                axes="CYX", Labels=["intensity"] + keys,
                Info=f"crop y {cy.start}:{cy.stop}, x {cx.start}:{cx.stop}; LUT {args.lut}"))
        t0 = df[(df.threshold == thr[0])].set_index("method")
        tb = df[(df.threshold == thr[-1])].set_index("method")
        print(f"{name}: offset {off.mean():.1f}, {int(valid.sum())} px; median tau [ns] all px / > {thr[-1]:g} ADU: "
              + ", ".join(f"{k} {t0.loc[k, 'median']:.2f}/{tb.loc[k, 'median']:.2f}"
                          for k in ["tau_phase", "tau_mod", "lut", f"lut_{phases[0]:g}", f"lut_{phases[1]:g}"]),
              flush=True)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
