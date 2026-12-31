"""Generates the two script-made figures used in the VQE report.

Run: python generate_figures.py
 -> h_and_h2_orbitals.{pdf,png}  H atom 1s, and H2 sigma and sigma*, on one shared scale
 -> hea_ansatz.{pdf,png}         hardware-efficient ansatz circuit (4 qubits, repeated layer)
PNGs are 300 dpi. Arbitrary units: no physical scale is shown.
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch

# ---- pastel palette (blue / coral pair is colourblind-safe) ----
BLUE_FILLS = ["#E6F1FB", "#B5D4F4", "#85B7EB"]   # light -> darker cloud bands
BLUE_LINE = "#185FA5"
RED_FILL, RED_LINE, RED_TEXT = "#F7C1C1", "#A32D2D", "#791F1F"
CORAL_FILL, CORAL_LINE = "#F5C4B3", "#D85A30"
GREY = "#888780"
INK = "#2C2C2A"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 12,
    "mathtext.fontset": "dejavusans",
    "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.edgecolor": INK,
})

# ---- geometry (arbitrary units) ----
R = 1.4
zeta = 1.0
xA, xB = -R / 2, R / 2
X_GRID = np.linspace(-3.2, 3.2, 800)
Y_GRID = np.linspace(-2.4, 2.4, 600)

# shared colour scale (densities without the constant 1/pi)
S_AB = np.exp(-zeta * R) * (1 + zeta * R + (zeta * R) ** 2 / 3)   # 1s overlap
SHADE_MAX = (1 - np.exp(-zeta * R)) ** 2 / (2 * (1 - S_AB))       # peak density of sigma*
CLOUD_EDGE = 0.06 * SHADE_MAX                                     # cloud has faded to white


def draw_cloud(ax, rho):
    """Smooth pastel cloud for density rho on (X_GRID, Y_GRID), fading to white (no outline)."""
    cloud = LinearSegmentedColormap.from_list(
        "cloud", ["#FFFFFF", BLUE_FILLS[0], BLUE_FILLS[1], BLUE_FILLS[2], "#5A9BD8"])
    cloud.set_bad("white")
    # fades smoothly to white at the edge: no hard border
    shade = np.clip((rho - CLOUD_EDGE) / (SHADE_MAX - CLOUD_EDGE), 0, 1) ** 0.6
    ax.imshow(shade, extent=(X_GRID[0], X_GRID[-1], Y_GRID[0], Y_GRID[-1]), origin="lower",
              cmap=cloud, vmin=0, vmax=1, interpolation="bilinear", zorder=1)


def draw_nucleus(ax, xn):
    ax.add_patch(plt.Circle((xn, 0), 0.25, facecolor=RED_FILL, edgecolor=RED_LINE,
                            linewidth=1.2, zorder=5))
    ax.text(xn, 0, "H⁺", ha="center", va="center", color=RED_TEXT, fontsize=10, zorder=6)


def draw_atom(ax):
    """Single H atom: 1s density e^{-2r} around one proton."""
    X, Y = np.meshgrid(X_GRID, Y_GRID)
    draw_cloud(ax, np.exp(-2 * zeta * np.hypot(X, Y)))
    draw_nucleus(ax, 0.0)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_xlim(-1.45, 1.45)     # crop tightly around the cloud 
    ax.set_ylim(-1.35, 1.35)


def draw_sigma_pair(ax_s, ax_p):
    """sigma (top) and sigma* (bottom) as |psi|^2 clouds on one shared colour scale.
    Colour shows the sign of psi: blue = +, coral = -. sigma* has a node plane at the midpoint.
    """
    X, Y = np.meshgrid(X_GRID, Y_GRID)
    S = np.exp(-zeta * R) * (1 + zeta * R + (zeta * R) ** 2 / 3)
    a = np.exp(-zeta * np.hypot(X - xA, Y))
    b = np.exp(-zeta * np.hypot(X - xB, Y))
    psi_s = (a + b) / np.sqrt(2 * (1 + S))
    psi_p = (a - b) / np.sqrt(2 * (1 - S))
    vmax = max((psi_s ** 2).max(), (psi_p ** 2).max())
    edge = 0.06 * vmax

    blue = LinearSegmentedColormap.from_list("b", ["#FFFFFF", BLUE_FILLS[0], BLUE_FILLS[1], BLUE_FILLS[2], "#5A9BD8"])
    coral = LinearSegmentedColormap.from_list("c", ["#FFFFFF", "#FAECE7", CORAL_FILL, "#F0997B", "#E07A55"])
    for cm in (blue, coral):
        cm.set_bad((1, 1, 1, 0))
    ext = (X_GRID[0], X_GRID[-1], Y_GRID[0], Y_GRID[-1])

    def cloud(ax, psi):
        rho = psi ** 2
        for sign, cm, line in ((1, blue, BLUE_LINE), (-1, coral, CORAL_LINE)):
            part = np.where(np.sign(psi) == sign, np.clip((rho - edge) / (vmax - edge), 0, 1) ** 0.6, np.nan)
            if np.all(np.isnan(part)):
                continue
            ax.imshow(part, extent=ext, origin="lower", cmap=cm, vmin=0, vmax=1,
                      interpolation="bilinear", zorder=1)
        for xn in (xA, xB):
            draw_nucleus(ax, xn)
        ax.set_xlim(-2.5, 2.5)
        ax.set_ylim(-1.35, 1.35)
        ax.set_aspect("equal")
        ax.axis("off")

    cloud(ax_s, psi_s)
    ax_s.set_title("σ  bonding", fontsize=14, color=BLUE_LINE, pad=4)
    ax_s.text(0, 0.55, "+", fontsize=14, ha="center", va="center", color=BLUE_LINE)

    cloud(ax_p, psi_p)
    ax_p.plot([0, 0], [-1.3, 1.3], color=INK, lw=0.9, ls=(0, (3, 3)), zorder=3)   # node plane
    ax_p.set_title("σ*  antibonding", fontsize=14, color=CORAL_LINE, pad=4)
    ax_p.text(xA - 0.55, 0.55, "+", fontsize=14, ha="center", va="center", color=BLUE_LINE)
    ax_p.text(xB + 0.55, 0.55, "−", fontsize=14, ha="center", va="center", color=CORAL_LINE)


def draw_hea(ax):
    """Hardware-efficient ansatz: |0000>, then d layers of RX, RZ and a CNOT chain, then <H>.
    theta / phi are the RX / RZ angles; first index = layer, second index = qubit.
    """
    ys = [3, 2, 1, 0]                      # qubit 0 on top
    x_rx, x_rz, x_cnot = 1.55, 2.95, [4.1, 4.65, 5.2]
    x_meas = 7.0
    w, h = 1.15, 0.62

    def box(x, y, bw, bh, fill, line, z=4):
        ax.add_patch(FancyBboxPatch((x - bw / 2, y - bh / 2), bw, bh,
                                    boxstyle="round,pad=0,rounding_size=0.09",
                                    facecolor=fill, edgecolor=line, linewidth=1.2, zorder=z))

    # repeated layer
    ax.add_patch(FancyBboxPatch((0.7, -0.55), 4.95, 4.1,
                                boxstyle="round,pad=0,rounding_size=0.18",
                                facecolor="#F6F5F1", edgecolor=GREY, linewidth=1.0,
                                linestyle=(0, (4, 3)), zorder=0))
    ax.text(3.175, 3.68, r"layer $\ell$,  repeated for $\ell = 1, \ldots, d$",
            ha="center", va="bottom", fontsize=12)

    for q, y in enumerate(ys):
        ax.plot([0.3, x_meas], [y, y], color=INK, lw=1.0, zorder=1)
        ax.text(0.22, y, "|0⟩", ha="right", va="center", fontsize=14)
        ax.text(-0.45, y, rf"$q_{q}$", ha="right", va="center", fontsize=12, color=GREY)
        box(x_rx, y, w, h, CORAL_FILL, CORAL_LINE)
        ax.text(x_rx, y, rf"$R_X(\theta_{{\ell,{q}}})$", ha="center", va="center",
                fontsize=11, zorder=5)
        box(x_rz, y, w, h, BLUE_FILLS[1], BLUE_LINE)
        ax.text(x_rz, y, rf"$R_Z(\varphi_{{\ell,{q}}})$", ha="center", va="center",
                fontsize=11, zorder=5)

    # entangling chain: CNOT 0->1, 1->2, 2->3
    r = 0.15
    for q, x in enumerate(x_cnot):
        yc, yt = ys[q], ys[q + 1]
        ax.plot([x, x], [yc, yt - r], color=INK, lw=1.2, zorder=3)
        ax.add_patch(plt.Circle((x, yc), 0.075, color=INK, zorder=4))
        ax.add_patch(plt.Circle((x, yt), r, facecolor="white", edgecolor=INK, lw=1.2, zorder=2))
        ax.plot([x - r, x + r], [yt, yt], color=INK, lw=1.2, zorder=3)

    # energy measurement
    box(x_meas, 1.5, 0.85, 3.62, RED_FILL, RED_LINE)
    ax.text(x_meas, 1.5, "⟨H⟩", ha="center", va="center", fontsize=15, color=RED_TEXT, zorder=5)

    for x, label in [(0.0, "start state"), ((x_rx + x_rz) / 2, "rotations"),
                     (x_cnot[1], "entangling\nCNOTs"), (x_meas, "energy")]:
        ax.text(x, -0.72, label, ha="center", va="top", fontsize=11, color=GREY)
    ax.set_xlim(-0.72, 7.46)
    ax.set_ylim(-1.27, 3.98)
    ax.set_aspect("equal")
    ax.axis("off")


def save(fig, name):
    fig.savefig(f"{name}.pdf", bbox_inches="tight")
    fig.savefig(f"{name}.png", dpi=300, bbox_inches="tight")


fig, (ax_h, ax_s, ax_p) = plt.subplots(1, 3, figsize=(9.6, 2.5),
                                       gridspec_kw={"width_ratios": [2.9, 4.4, 5.0]})
draw_atom(ax_h)
ax_h.set_title("H atom  1s", fontsize=14, color=BLUE_LINE, pad=4)
draw_sigma_pair(ax_s, ax_p)
ax_s.set_xlim(-2.2, 2.2)
fig.subplots_adjust(wspace=0.03, left=0, right=1, top=0.88, bottom=0)
save(fig, "h_and_h2_orbitals")

fig, ax = plt.subplots(figsize=(8.0, 5.1))
draw_hea(ax)
save(fig, "hea_ansatz")
