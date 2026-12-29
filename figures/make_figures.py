#!/usr/bin/env python3
"""Reproducible figure generator for the 1D Hou-Luo B3-B8 hierarchy,
B8 complex-conjugate unstable eigenpair, and 2D half-plane IPM obstruction.

Reads certified enclosures and compressed raw panel polynomials directly from
certificates/ and certificates/panels/. Enforces strict outward rounding on
all printed interval endpoints and keeps each output PNG <= 150,000 bytes.

Usage:
  python3 figures/make_figures.py
"""

import gzip
import hashlib
import json
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parent.parent
CERT_DIR = REPO_ROOT / "certificates"
PANEL_DIR = CERT_DIR / "panels"
OUT_DIR = REPO_ROOT / "figures"

BRANCHES = ["b3", "b4", "b5", "b6", "b7", "b8"]

# Piecewise-affine hat screening baseline (companion hat formulation, b=0.5)
HAT_INVERSE_NORMS = [273.48, 1192.68, 5431.54, 23331.77, 98936.94, 413196.23]
HAT_FORECAST_DIMS = [1446, 3897, 10456, 26464, 64977, 155238]

# Certified continuum upper bounds on ||A|| for physical cubic Legendre panels
CUBIC_A_BOUNDS = [
    1310.648781,
    3920.061254,
    20626.133303,
    109157.641863,
    535329.252606,
    1580927.090803,
]

# 2D half-plane IPM interior-window numerical diagnostic (256 cells, 1 < y < 2)
IPM_WINDOW_TABLE = [
    {"cutoff": 4, "original": 0.013766725000356687, "absorbed": 0.002706519093984399, "reversed_sign": 0.027263702607221735, "absorbed_rate": None},
    {"cutoff": 8, "original": 0.013766725000356687, "absorbed": 0.0015124112257403272, "reversed_sign": 0.027263702607221735, "absorbed_rate": 0.8395881032757302},
    {"cutoff": 16, "original": 0.013766725000356687, "absorbed": 0.000853502915657042, "reversed_sign": 0.027263702607221735, "absorbed_rate": 0.8253824759812686},
    {"cutoff": 32, "original": 0.0137419647485869, "absorbed": 0.00046634058825370794, "reversed_sign": 0.027247040248329673, "absorbed_rate": 0.8720120806263063},
    {"cutoff": 64, "original": 0.013729543469902369, "absorbed": 0.0002476546694405974, "reversed_sign": 0.027236988152058682, "absorbed_rate": 0.9130541783053524},
]

# Unconverged half-plane trial Jacobian condition numbers
IPM_TRIAL_COND = [
    (151, 19430.936212596465),
    (521, 4596164.841752063),
    (1165, 80437968.29453652),
    (1933, 678353390.4408005),
]

INK = "#132e42"
MUTED = "#4b6071"
GRID = "#dce5e8"
NAVY = "#1d4f83"
SEA = "#00817b"
RUST = "#c54d30"
GOLD = "#cb8725"
PALETTE = ["#354887", "#256db0", "#139a9a", "#82a949", "#e69b26", "#c24232"]

mpl.rcParams.update(
    {
        "font.size": 10.2,
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#96a9b5",
        "axes.labelcolor": INK,
        "axes.labelsize": 10.5,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "text.color": INK,
        "axes.titlecolor": INK,
        "axes.titleweight": "bold",
        "axes.titlesize": 11.8,
        "axes.titlepad": 10,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "axes.axisbelow": True,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.7,
        "lines.linewidth": 2.0,
        "legend.frameon": False,
        "legend.fontsize": 8.8,
        "mathtext.fontset": "dejavusans",
        "axes.formatter.use_mathtext": True,
        "axes.unicode_minus": False,
        "savefig.dpi": 180,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    }
)


def load_json_maybe_gz(path: Path) -> dict:
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    return json.loads(raw.decode("utf-8"))


def mid_float(v: str) -> float:
    if v.startswith("[+/-"):
        return 0.0
    return float(v.strip("[]").split()[0])


def outward_floor(val: Decimal, places: int = 16) -> str:
    scale = 10**places
    q = Fraction(val) * scale
    n = q.numerator // q.denominator
    return f"{n // scale}.{n % scale:0{places}d}"


def outward_ceil(val: Decimal, places: int = 16) -> str:
    scale = 10**places
    q = Fraction(val) * scale
    n = (q.numerator + q.denominator - 1) // q.denominator
    return f"{n // scale}.{n % scale:0{places}d}"


def header(fig, num: str, title: str, sub: str):
    fig.text(0.045, 0.966, num, weight="bold", color=SEA, size=11, va="top")
    fig.text(0.088, 0.970, title, weight="bold", size=17.5, va="top")
    fig.text(0.088, 0.970 - 0.42 / fig.get_figheight(), sub, size=10.2, color=MUTED, va="top")


def panel(ax, key: str, title: str):
    ax.set_title(f"({key})  {title}", loc="left")


def notes(fig, note: str):
    fig.text(0.045, 0.022, note, color=MUTED, fontsize=9.0, va="bottom")


def save_compact_png(fig, filename: str, max_bytes: int = 150000):
    out_path = OUT_DIR / filename
    tmp_path = OUT_DIR / (filename + ".tmp.png")
    fig.savefig(tmp_path, dpi=180)
    plt.close(fig)

    with Image.open(tmp_path) as im:
        rgb = im.convert("RGB")
        # Palette quantization preserves crisp matplotlib lines/text while keeping size well <= 150 KB
        pal = rgb.quantize(colors=128, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
        pal.save(out_path, format="PNG", optimize=True)
    tmp_path.unlink()

    sz = out_path.stat().st_size
    if sz > max_bytes:
        with Image.open(out_path) as im:
            im.quantize(colors=64, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE).save(
                out_path, format="PNG", optimize=True
            )
        sz = out_path.stat().st_size
    assert sz <= max_bytes, f"{filename} is {sz} bytes > {max_bytes} limit"
    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    with Image.open(out_path) as im:
        print(f"{filename}: {im.size[0]}x{im.size[1]}, {sz:,} bytes, sha256={sha}")


def sample_panels(branch: str, lo: float, hi: float, fields: list[int]) -> np.ndarray:
    is_eig = branch == "eigen"
    center_name = "b8_center.json" if is_eig else f"{branch}_center.json"
    panel_name = "b8_complex_eigen_pair.json.gz" if is_eig else f"{branch}_panels.json.gz"
    edges = np.array(load_json_maybe_gz(PANEL_DIR / center_name)["edges"]) / 12800.0
    pp = load_json_maybe_gz(PANEL_DIR / panel_name)["data"]
    assert len(pp) + 1 == len(edges)
    out = []
    for j, (l_edge, r_edge) in enumerate(zip(edges, edges[1:])):
        if r_edge < lo or l_edge > hi:
            continue
        t = np.linspace(-1.0, 1.0, 8, endpoint=False)
        s = l_edge + np.log1p(np.expm1(r_edge - l_edge) * (t + 1.0) / 2.0)

        def eval_field(poly_coeffs):
            co = [complex(mid_float(v[0]), mid_float(v[1])) if is_eig else mid_float(v) for v in poly_coeffs]
            return np.polynomial.polynomial.polyval(t, co)

        out.append([s] + [eval_field(pp[j][k]) for k in fields])
    ans = np.concatenate(out, axis=1)
    assert np.isfinite(ans).all()
    return ans


def set_branch_xticks(ax):
    ax.set_xticks(range(3, 9), [b.upper() for b in BRANCHES])
    ax.set_xlim(2.68, 8.32)


def make_fig1():
    certs = [load_json_maybe_gz(CERT_DIR / f"{b}_cap.json") for b in BRANCHES]
    dims = [c["projection_scheme"]["total_dim"] for c in certs]
    x = np.arange(3, 9)

    fig, axes = plt.subplots(3, 2, figsize=(13.2, 11.8))
    fig.subplots_adjust(left=0.09, right=0.968, top=0.860, bottom=0.095, hspace=0.58, wspace=0.24)
    header(
        fig,
        "01",
        "Hou-Luo backward self-similar blow-up profiles (B3 to B8)",
        "Physical cubic Legendre panels with second-primitive adjoint   /   Whole-line proof on a weighted sup space",
    )

    (w_ax, v_ax), (n_ax, a_ax), (y_ax, z_ax) = axes
    for b, col in zip(BRANCHES, PALETTE):
        s, ww, vv = sample_panels(b, -3.5, 4.0, [0, 2])
        w_ax.plot(s, ww, color=col, label=b.upper(), lw=1.8)
        v_ax.plot(s, vv, color=col, lw=1.9)

    panel(w_ax, "a", "Profile centers")
    panel(v_ax, "b", "Velocity near the minimum")
    w_ax.set(xlim=(-3.5, 4.0), ylim=(0, 3.8), ylabel=r"$W_k(s)$", xlabel=r"$s = \log X$")
    v_ax.set(xlim=(-1.05, -0.425), ylim=(0.01, 0.119), ylabel=r"$V_k(s)$", xlabel=r"$s = \log X$")
    fig.legend(
        *w_ax.get_legend_handles_labels(),
        loc="center",
        bbox_to_anchor=(0.52, 0.898),
        ncol=6,
        handlelength=2.8,
        columnspacing=3.4,
    )

    panel(n_ax, "c", "Projection dimension")
    panel(a_ax, "d", "Inverse norms in each formulation")
    for ax, old, new, labels in [
        (n_ax, HAT_FORECAST_DIMS, dims, ["Affine hats, forecast", "Physical cubics, certified"]),
        (a_ax, HAT_INVERSE_NORMS, CUBIC_A_BOUNDS, ["Hats, sampled matrix", "Cubics, continuum upper bound"]),
    ]:
        ax.semilogy(x, old, "o--", color=RUST, ms=5, label=labels[0])
        ax.semilogy(x, new, "s-", color=NAVY, ms=5, label=labels[1])
        set_branch_xticks(ax)
        ax.legend(loc="upper left", fontsize=8.5)
    n_ax.set(ylabel="Coordinates", ylim=(1e3, 3.4e5))
    a_ax.set(ylabel=r"$\|A\|$", ylim=(120, 4e6))
    for v0, lab, col in [(HAT_FORECAST_DIMS[-1], "155,238", RUST), (dims[-1], "4,609", NAVY)]:
        n_ax.annotate(lab, (8, v0), xytext=(-6, 7), textcoords="offset points", ha="right", color=col, weight="bold", fontsize=9)

    panel(y_ax, "e", "Residual bound and validation radius")
    panel(z_ax, "f", "Contributions to the derivative bound")
    y_ax.semilogy(x, [float(c["Y0"]) for c in certs], "o-", color=SEA, label=r"$Y_0$")
    y_ax.semilogy(x, [float(c["r0"]) for c in certs], "s--", color=NAVY, label=r"$r_0$")
    y_ax.set(ylabel="Weighted sup norm", ylim=(5e-29, 1.2e-26))
    y_ax.legend(loc="upper left", ncols=2)
    set_branch_xticks(y_ax)

    bottom = np.zeros(6)
    for key, col, label in [
        ("truncation_tail", NAVY, "Smooth"),
        ("nonlocal_hilbert", SEA, "Log"),
        ("finite", GOLD, "Finite"),
        ("exterior_or_weight_tail", RUST, "Exterior"),
    ]:
        vec = np.array([float(c["Z1_components"]["Z1_" + key]) for c in certs])
        z_ax.bar(x, vec, 0.66, bottom=bottom, color=col, label=label)
        bottom += vec
    z_ax.set_xticks(x, [b.upper() for b in BRANCHES])
    z_ax.set(ylabel=r"$Z_1$", ylim=(0, 0.375))
    z_ax.legend(loc="upper left", ncol=2, columnspacing=1, handlelength=1.4)
    for j, val in zip(x, bottom):
        z_ax.text(j, val + 0.009, f"{val:.3f}", ha="center", size=8.6)

    notes(
        fig,
        "Curves show certified center polynomials on selected windows. Hat forecasts come from the piecewise-affine baseline; inverse norms use different spaces.",
    )
    save_compact_png(fig, "fig1_hou_luo_hierarchy_b3_b8.png")


def make_fig2():
    d = load_json_maybe_gz(CERT_DIR / "b8_complex_eigen_cap.json")
    re = [Decimal(s) for s in d["lambda_real_enclosure"]]
    im = [Decimal(s) for s in d["lambda_imag_enclosure"]]
    re_lo_out = outward_floor(re[0], 16)
    re_hi_out = outward_ceil(re[1], 16)
    im_lo_out = outward_floor(im[0], 16)
    im_hi_out = outward_ceil(im[1], 16)

    # Strict outward-rounding assertion (never inward-rounded)
    assert re_lo_out == "0.5871924599921775", f"Unexpected outward Re lower bound: {re_lo_out}"
    assert re_hi_out == "0.5871924599921808", f"Unexpected outward Re upper bound: {re_hi_out}"
    assert im_lo_out == "0.0222821035804152", f"Unexpected outward Im lower bound: {im_lo_out}"
    assert im_hi_out == "0.0222821035804184", f"Unexpected outward Im upper bound: {im_hi_out}"

    a = (re[0] + re[1]) / 2
    b = (im[0] + im[1]) / 2
    x_mid, y_mid = float(a), float(b)
    speed = float(d["c_enclosure"][0])
    gap = min(Decimal(s) for s in d["estimates"]["symmetry_gaps_lower"])
    assert gap > Decimal("0.41340846") and im[0] > Decimal("0.02228210358")

    fig = plt.figure(figsize=(13.6, 9.8))
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.967, top=0.845, bottom=0.112, wspace=0.24, hspace=0.58, height_ratios=(1.08, 1))
    p_ax = fig.add_subplot(gs[0, 0])
    q_ax = fig.add_subplot(gs[0, 1])
    r_ax = fig.add_subplot(gs[1, 0])
    t_ax = fig.add_subplot(gs[1, 1])

    header(
        fig,
        "02",
        r"Complex-conjugate unstable eigenpair around true $W^*_8$",
        r"Acb eigenvalue enclosure   /   $\mathrm{Im}\,\lambda_8 > 0.02228210358 > 0$   /   Five real symmetry modes excluded",
    )

    panel(p_ax, "a", "Eigenvalues and symmetry modes")
    p_ax.axhline(0, color="#91a8b4", lw=1)
    p_ax.axvline(0, color=INK, ls="--", lw=1.2)
    modes = [0.0, speed / 2 - 1, speed - 2, 1.0, speed]
    p_ax.plot(modes, [0] * 5, "o", color=INK, ms=5)
    for u, label, xy in zip(
        modes,
        ["0", r"$c_8/2-1$", r"$c_8-2$", "1", r"$c_8$"],
        [(-0.074, 0.009), (0.14, -0.012), (0.24, 0.009), (1.0, 0.009), (speed, 0.009)],
    ):
        p_ax.annotate(label, (u, 0), xytext=xy, ha="center", va="center", fontsize=9.3, arrowprops=dict(arrowstyle="-", lw=0.75, color=MUTED))
    p_ax.plot([x_mid, 1.0], [y_mid, 0.0], color=GOLD, lw=1.5, ls=":")
    p_ax.scatter([x_mid, x_mid], [y_mid, -y_mid], s=60, c=RUST, marker="D", zorder=5)
    for sgn_y, label in [(1, r"$\lambda_8$"), (-1, r"$\overline{\lambda}_8$")]:
        p_ax.annotate(label, (x_mid, sgn_y * y_mid), xytext=(-11, -3), textcoords="offset points", ha="right", color=RUST, fontsize=12)
    p_ax.text(1.07, 0.021, "Minimum gap\n$>0.41340846$", ha="left", va="center", fontsize=9.8, color=INK)
    p_ax.text(1.07, -0.021, "Distance to imaginary axis\n$>0.58719$", ha="left", va="center", fontsize=9.3, color=MUTED)
    p_ax.set(xlim=(-0.18, 2.26), ylim=(-0.035, 0.035), xlabel=r"$\mathrm{Re}\,\lambda$", ylabel=r"$\mathrm{Im}\,\lambda$")
    p_ax.set_xticks([0, 0.5, 1, 1.5, 2])
    p_ax.set_yticks([-0.03, -0.015, 0, 0.015, 0.03])

    panel(q_ax, "b", "Certified rectangle in local coordinates")
    left, right = [float((v - a) * Decimal("1e15")) for v in re]
    lo_y, hi_y = [float((v - b) * Decimal("1e15")) for v in im]
    q_ax.add_patch(Rectangle((left, lo_y), right - left, hi_y - lo_y, facecolor="#d4f0e9", edgecolor=SEA, lw=2))
    q_ax.plot(0, 0, "+", ms=10, mew=1.6, color=SEA)
    q_ax.text(0, 0.78, r"$\mathrm{Im}\,\lambda_8 > 0.02228210358$", ha="center", color=SEA, size=9.8)
    q_ax.set(xlim=(-2.1, 2.1), ylim=(-2.1, 2.1), xlabel=r"$10^{15}(\mathrm{Re}\,\lambda - x_0)$", ylabel=r"$10^{15}(\mathrm{Im}\,\lambda - y_0)$")
    q_ax.set_yticks(range(-2, 3))
    q_ax.set_xticks(range(-2, 3))
    q_ax.text(0, -0.84, f"$x_0$ = {a:.18f}\n$y_0$ = {b:.18f}", ha="center", va="center", linespacing=1.6, color=INK, size=9.3)

    fig.text(
        0.51,
        0.473,
        f"Real endpoints (outward)  [{re_lo_out}, {re_hi_out}]     /     Imaginary endpoints (outward)  [{im_lo_out}, {im_hi_out}]",
        ha="center",
        size=9.5,
        color=INK,
    )

    s, f = sample_panels("eigen", -3.8, 2.0, [0])
    s = s.real
    omega = np.exp(s) / (1.0 + 4.0 * np.exp(2.0 * s)) ** 0.625

    panel(r_ax, "c", "Complex eigenfunction near the trough")
    r_ax.axhline(0, color="#91a8b4", lw=1)
    r_ax.plot(s, f.real, color=NAVY, label=r"$\mathrm{Re}\,f_8$")
    r_ax.plot(s, f.imag, color=RUST, label=r"$\mathrm{Im}\,f_8$")
    r_ax.set(xlim=(-0.83, -0.275), xlabel=r"$s = \log X$", ylabel="Amplitude")
    r_ax.legend(loc="upper right")

    panel(t_ax, "d", "Weighted magnitude")
    t_ax.fill_between(s, np.abs(f) / omega, color="#d4f0e9")
    t_ax.plot(s, np.abs(f) / omega, color=SEA)
    t_ax.set(xlim=(-3.8, 2.0), xlabel=r"$s = \log X$", ylabel=r"$|f_8(s)|/\omega(s)$", ylim=(0, 18))
    t_ax.text(0.96, 0.92, r"$\omega=X/(1+4X^2)^{5/8}$", ha="right", va="top", transform=t_ax.transAxes, color=SEA)

    notes(
        fig,
        "Local offsets use the exact decimal midpoint before conversion to float. Endpoints are rounded strictly outward. Curves show the certified center.",
    )
    save_compact_png(fig, "fig2_b8_complex_eigenpair.png")


def make_fig3():
    rows = IPM_WINDOW_TABLE
    fig = plt.figure(figsize=(13.6, 8.3))
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.96, bottom=0.145, top=0.822, wspace=0.27, hspace=0.70, width_ratios=(1.26, 1))
    p_ax = fig.add_subplot(gs[:, 0])
    q_ax = fig.add_subplot(gs[0, 1])
    r_ax = fig.add_subplot(gs[1, 1])

    header(
        fig,
        "03",
        "2D half-plane IPM non-compactness obstruction diagnostics",
        "Manufactured Darcy strain flow   /   Interior window 1 < y < 2   /   Numerical diagnostics only (no IPM CAP)",
    )

    panel(p_ax, "a", "Projection residual norm")
    J = np.array([t["cutoff"] for t in rows])
    curves = [
        ("reversed_sign", RUST, "s", r"Wrong sign of $m_0$"),
        ("original", NAVY, "o", r"Original $T_0$"),
        ("absorbed", SEA, "D", r"Absorbed $\widetilde T$"),
    ]
    p_ax.set(
        xscale="log",
        yscale="log",
        xlim=(3.45, 84),
        ylim=(0.00016, 0.053),
        xlabel=r"Fourier and vertical cutoff $J$",
        ylabel=r"Discrete $L^2$ norm of $(I-\Pi_J)T$",
    )
    p_ax.set_xticks(J, [str(v) for v in J])
    p_ax.minorticks_off()
    p_ax.set_yticks(
        [0.0002, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05],
        ["0.0002", "0.0005", "0.001", "0.002", "0.005", "0.01", "0.02", "0.05"],
    )
    for key, col, marker, label in curves:
        y = [t[key] for t in rows]
        p_ax.plot(J, y, lw=2.3, color=col, marker=marker, ms=6)
        p_ax.annotate(label, (J[0], y[0]), xytext=(0, 10), textcoords="offset points", color=col, fontsize=10.3, weight="bold")
        fmt = f"{y[-1]:.6f}" if key == "absorbed" else f"{y[-1]:.5f}"
        p_ax.annotate(fmt, (64, y[-1]), xytext=(0, 28 if key == "absorbed" else 10), ha="right", color=col, fontsize=10.0, textcoords="offset points")

    ratio = rows[0]["absorbed"] / rows[-1]["absorbed"]
    p_ax.text(
        0.51,
        0.48,
        f"{ratio:.2f}x reduction\nFinal rate {rows[-1]['absorbed_rate']:.2f}",
        color=SEA,
        transform=p_ax.transAxes,
        ha="center",
        va="center",
        fontsize=11.3,
        linespacing=1.55,
        bbox=dict(boxstyle="round,pad=0.55", edgecolor="none", facecolor="#e6f4f0"),
    )

    panel(q_ax, "b", "Conditioning of a separate trial Jacobian")
    n_vals = [x[0] for x in IPM_TRIAL_COND]
    c_vals = [x[1] for x in IPM_TRIAL_COND]
    q_ax.semilogy(n_vals, c_vals, "o-", color=NAVY, ms=6)
    q_ax.set(ylim=(8e3, 4e9), ylabel=r"$\kappa_\infty$", xlabel="Dimension $N$", xlim=(0, 2080))
    q_ax.set_xticks(n_vals, [f"{v:,}" for v in n_vals])
    q_ax.text(0.025, 0.90, "Unconverged proxy\nResidual at last point 0.561", transform=q_ax.transAxes, va="top", fontsize=9.1, color=MUTED)
    q_ax.annotate(r"$6.78\times 10^8$", (n_vals[-1], c_vals[-1]), xytext=(0, 8), ha="right", textcoords="offset points", color=NAVY)

    panel(r_ax, "c", "Memory for one dense float64 matrix")
    x_grid = np.linspace(0, 70000, 300)
    N_ref = 65601
    r_ax.plot(x_grid, 8.0 * x_grid * x_grid / 1e9, color=NAVY)
    r_ax.axhspan(24, 42, color="#faeae5", zorder=-2)
    r_ax.axhline(24, color=RUST, lw=1.45, ls="--")
    r_ax.text(1000, 26, "24 GB installed RAM", color=RUST, size=9.4)
    r_ax.scatter([N_ref], [8.0 * N_ref * N_ref / 1e9], color=RUST, s=45, zorder=4)
    r_ax.annotate(
        f"{N_ref:,}  /  {8.0 * N_ref * N_ref / 1e9:.2f} GB",
        (N_ref, 8.0 * N_ref * N_ref / 1e9),
        xytext=(-10, 2),
        textcoords="offset points",
        ha="right",
        color=RUST,
        weight="bold",
        size=9.7,
    )
    r_ax.set(xlim=(0, 70000), ylim=(0, 42), ylabel="Storage (GB)", xlabel="Dimension $N$")
    r_ax.xaxis.set_major_formatter(FuncFormatter(lambda n, _: f"{int(n):,}"))

    notes(
        fig,
        "(a) 256 reference cells illustrating Proposition 3 and conjectural Claim 6.2 on an interior window.  (b) The proxy is far from a zero.\n(c) Storage is 8 * N^2 bytes, excluding factorization, interval data, and workspace.",
    )
    save_compact_png(fig, "fig3_2d_ipm_obstruction.png")


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1()
    make_fig2()
    make_fig3()
    return 0


if __name__ == "__main__":
    sys.exit(main())
