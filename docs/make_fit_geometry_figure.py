"""Explanatory figure of the mirrordisk fit geometry (circular region, mirror axis, channel pairing).

Run from a pipeline folder that has a config.py with make_configs() (e.g. tests/) after the
`mirror` step. The manual figure (docs/figures/mirror_fit_geometry.pdf) was made with the exoALMA
J1615 12CO fiducial cube:  --dataset J1615_12CO_fiducial --for-doc --field 6.39
(--field draws panel (c) for a smaller field than the actual one, where the square region fails).

    python /path/to/mirrordisk/docs/make_fit_geometry_figure.py [--dataset NAME] [--dv 0.6] [--field W] [--for-doc]

Uses the fitted parameters in output/result/mirror/<stem>_mirrorparams.npy.
Writes output/explain/mirror_fit_geometry_<dataset>.{pdf,png}.

Coordinates: the code works in x = +column direction (= -dRA, west), y = dDec, both in arcsec
from the geometric center of the image array (not CRPIX). Plots follow the channel-map convention
(dRA increasing to the left), so a code point (x, y) is drawn at (dRA, dDec) = (-x, y).
"""

import argparse
from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Polygon, Rectangle

import os
import sys

sys.path.insert(0, os.getcwd())   # config.py of the pipeline folder this is run from
from config import make_configs  # noqa: E402
from mirrordisk import mirrordisk_make as mm

# Reference categorical palette (first three slots validate all-pairs) + text inks.
C_CIRCLE = "#257de0"   # blue: evaluation circle
C_SQUARE = "#f47230"   # orange: old square region and its mirror
C_AXIS = "#00b894"     # aqua: mirror axis (disk minor axis)
INK = "#191919"
INK2 = "#666666"
HALO = [pe.withStroke(linewidth=4, foreground="white")]   # keeps point labels readable over emission


def mirror_xy(x, y, x_cen, pa_rad):
    return mm.return_line_symmetry(np.asarray(x, float), np.asarray(y, float), x_cen, pa_rad)


def to_plot(x, y):
    return -np.asarray(x), np.asarray(y)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", default="J1615_12CO_fiducial")
    ap.add_argument("--dv", type=float, default=0.6, help="channel offset |v - vsys| to show [km/s]")
    ap.add_argument("--for-doc", action="store_true",
                    help="layout for the manual: larger fonts, no overall title (the caption explains it)")
    ap.add_argument("--field", type=float, default=None,
                    help="half-width [arcsec] of the field drawn in panel (c) (default: the actual image); "
                         "use a small value to illustrate how a square region leaves a small field")
    args = ap.parse_args()

    cfg = make_configs(args.dataset)
    mc = cfg["mirror_config"]
    vsys, x_cen, pa_rad = np.load(cfg["mirror_paths"].params_npy)
    data, x, y, vel = mm.load_image_coordinate_velocity_from_fits(cfg["source_fits"])
    half = min(np.abs(x).max(), np.abs(y).max())
    edge_margin = 0.3
    r_eval = min(mc.inp_max, half - edge_margin)

    iv1 = int(np.argmin(np.abs(vel - (vsys - args.dv))))
    v1 = vel[iv1]
    v2 = 2 * vsys - v1   # generally between two channels: interpolate, as the fit does
    interp = mm.make_interpolator_for_v_x_y_channel(vel, x, data)

    # Sample point P: among bright pixels (> 50% of the channel peak) of channel v1 at 1.2"-4" from the
    # center, the one farthest from the mirror axis (so that P and P' are well separated); P' = its mirror.
    xx, yy = np.meshgrid(x, y)
    img2 = interp(np.column_stack([np.full(xx.size, v2), yy.ravel(), xx.ravel()])).reshape(xx.shape)
    r = np.hypot(xx, yy)
    ring = (r > 1.2) & (r < 4.0)
    bright = ring & (data[iv1] > 0.5 * np.nanmax(np.where(ring, data[iv1], -np.inf)))
    dist_axis = np.abs(-(xx - x_cen) * np.sin(pa_rad) + yy * np.cos(pa_rad))
    j, i = np.unravel_index(np.argmax(np.where(bright, dist_axis, -np.inf)), xx.shape)
    px, py = x[i], y[j]
    qx, qy = mirror_xy(px, py, x_cen, pa_rad)

    # Mirror axis: line through (x_cen, 0) with angle pa_rad in code coordinates.
    t = np.linspace(-12, 12, 2)
    ax_x, ax_y = x_cen + t * np.cos(pa_rad), t * np.sin(pa_rad)

    vmax = np.nanpercentile(np.concatenate([data[iv1].ravel(), img2.ravel()]), 99.8)
    extent = (x.max(), x.min(), y.min(), y.max())   # same as the channel-map step
    lim_ab = min(half, r_eval + 1.5)                 # panels (a), (b): zoom on the fit region
    edge_ab = half if half < lim_ab + 0.2 else None  # draw the image edge only if it is in view
    lim_ab = (half if edge_ab else lim_ab) + 0.9
    field_c = half if args.field is None else args.field
    r_eval_c = min(mc.inp_max, field_c - edge_margin)

    fs = 15 if args.for_doc else 11          # base font size
    plt.rcParams.update({"font.size": fs, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                         "xtick.color": INK2, "ytick.color": INK2})
    figsize = (13.5, 5.6) if args.for_doc else (16.5, 6.0)
    fig, axes = plt.subplots(1, 3, figsize=figsize, constrained_layout=True)

    def common(ax, title, edge, r_circ, lim):
        if edge is not None:
            ax.add_patch(Rectangle((-edge, -edge), 2 * edge, 2 * edge, fill=False, ec=INK, lw=1.2))
        ax.add_patch(Circle((0, 0), r_circ, fill=False, ec=C_CIRCLE, lw=2))
        ax.plot(*to_plot(ax_x, ax_y), color=C_AXIS, lw=2)
        ax.plot(0, 0, marker="+", color=INK, ms=10, mew=1.2)
        ax.set_xlim(lim, -lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        ax.set_xlabel(r"$\Delta$RA [arcsec]")
        ax.set_ylabel(r"$\Delta$Dec [arcsec]")
        ax.set_title(title, color=INK, fontsize=fs, loc="left")

    # (a) channel v
    ax = axes[0]
    ax.imshow(data[iv1], origin="lower", extent=extent, cmap="Greys", vmin=0, vmax=vmax)
    common(ax, f"(a) channel $v = v_{{\\rm sys}} {v1 - vsys:+.2f}$ km/s", edge_ab, r_eval, lim_ab)
    ax.plot(*to_plot(px, py), "o", ms=9, mfc=INK, mec="white", mew=1.5)
    ax.annotate("P", to_plot(px, py), xytext=(10, -16), textcoords="offset points", color=INK, fontsize=fs + 2,
                path_effects=HALO)
    ax.annotate("", xy=to_plot(qx, qy), xytext=to_plot(px, py),
                arrowprops=dict(arrowstyle="->", color=INK2, lw=1.2, ls="--"))
    ax.plot(*to_plot(qx, qy), "o", ms=9, mfc="none", mec=INK, mew=1.5)
    ax.annotate("P′", to_plot(qx, qy), xytext=(10, 4), textcoords="offset points", color=INK, fontsize=fs + 2,
                path_effects=HALO)
    ax.text(0.02, 0.02, "compare  I(v, P)", transform=ax.transAxes, color=INK, fontsize=fs,
            bbox=dict(fc="white", ec="none", alpha=0.85))

    # (b) channel 2 vsys - v
    ax = axes[1]
    ax.imshow(img2, origin="lower", extent=extent, cmap="Greys", vmin=0, vmax=vmax)
    common(ax, f"(b) channel $2v_{{\\rm sys}} - v = v_{{\\rm sys}} {v2 - vsys:+.2f}$ km/s", edge_ab, r_eval, lim_ab)
    ax.plot(*to_plot(qx, qy), "o", ms=9, mfc=INK, mec="white", mew=1.5)
    ax.annotate("P′", to_plot(qx, qy), xytext=(10, 4), textcoords="offset points", color=INK, fontsize=fs + 2,
                path_effects=HALO)
    ax.text(0.02, 0.02, "with  I(2v$_{\\rm sys}$ − v, P′)", transform=ax.transAxes, color=INK,
            fontsize=fs, bbox=dict(fc="white", ec="none", alpha=0.85))

    # (c) why a circle: square region vs its mirror
    ax = axes[2]
    sq = np.array([[-mc.inp_max, -mc.inp_max], [mc.inp_max, -mc.inp_max],
                   [mc.inp_max, mc.inp_max], [-mc.inp_max, mc.inp_max]])
    msq = np.column_stack(mirror_xy(sq[:, 0], sq[:, 1], x_cen, pa_rad))
    ax.add_patch(Polygon(np.column_stack(to_plot(*sq.T)), closed=True, fill=False,
                         ec=C_SQUARE, lw=1.6, ls="--"))
    ax.add_patch(Polygon(np.column_stack(to_plot(*msq.T)), closed=True, fc=C_SQUARE, alpha=0.15,
                         ec=C_SQUARE, lw=1.6))
    common(ax, "(c) why a circle" + ("" if args.field is None else f" (field ±{field_c:g}\")"),
           field_c, r_eval_c, field_c + 1.6)
    k = int(np.argmax(np.abs(msq).max(axis=1)))   # mirrored corner farthest outside
    ax.plot(*to_plot(*sq[k]), "s", ms=8, mfc="none", mec=C_SQUARE, mew=1.6)
    ax.plot(*to_plot(*msq[k]), "s", ms=8, mfc=C_SQUARE, mec="white", mew=1.2)
    ax.annotate("", xy=to_plot(*msq[k]), xytext=to_plot(*sq[k]),
                arrowprops=dict(arrowstyle="->", color=C_SQUARE, lw=1.4))
    outside = np.abs(msq[k]).max() > field_c
    ax.text(0.98, 0.02, f"a corner is mirrored to\n({-msq[k][0]:+.1f}\", {msq[k][1]:+.1f}\")"
            + (": outside the field" if outside else ""),
            transform=ax.transAxes, color=INK, fontsize=fs - 2, ha="right", va="bottom",
            bbox=dict(fc="white", ec="none", alpha=0.85))

    # Shared legend
    handles = [
        plt.Line2D([], [], color=INK, lw=1.2,
                   label=f"image edge (±{half:.2f}\")" if args.field is None else f"field edge in (c): ±{field_c:g}\" (schematic)"),
        plt.Line2D([], [], color=C_CIRCLE, lw=2, label="fit region r ≤ r$_{\\rm eval}$ (mirrors onto itself)"),
        plt.Line2D([], [], color=C_AXIS, lw=2, label=f"mirror axis = disk minor axis (disk PA = {np.rad2deg(pa_rad) % 360:.1f}°)"),
        plt.Line2D([], [], color=C_SQUARE, lw=1.6, ls="--", label=f"old square region ±{mc.inp_max:g}\""),
        plt.Polygon([[0, 0]], fc=C_SQUARE, alpha=0.3, ec=C_SQUARE, label="its mirror image"),
        plt.Line2D([], [], marker="+", color=INK, ls="none", ms=10, label="image array center (origin)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=fs - 0.5,
               bbox_to_anchor=(0.5, -0.12))
    if not args.for_doc:
        fig.suptitle(
          f"{args.dataset}: each point P in channel v is compared with its mirror P′ (across the minor axis) "
          f"in channel 2v$_{{\\rm sys}}$ − v   [v$_{{\\rm sys}}$ = {vsys:.3f} km/s, x$_{{\\rm cen}}$ = {x_cen:+.3f}\"]",
          color=INK, fontsize=fs + 1.5)

    out = Path(cfg["output_root"]) / "explain"
    out.mkdir(parents=True, exist_ok=True)
    stem = f"mirror_fit_geometry_{args.dataset}" + ("_doc" if args.for_doc else "")
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{stem}.{ext}", dpi=200, bbox_inches="tight")
    print(f"P = ({-px:+.2f}, {py:+.2f})  P' = ({-qx:+.2f}, {qy:+.2f})  [dRA, dDec]; "
          f"I(v,P) = {data[iv1, j, i]:.4f}, I(2vsys-v,P') = {float(interp([[v2, qy, qx]])[0]):.4f}")
    print("wrote", out / f"{stem}.png")


if __name__ == "__main__":
    main()
