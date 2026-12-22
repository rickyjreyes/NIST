"""One visual language for all six figures: colour means epistemic status or model."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from fe2 import FIGURES

BG, PANEL = "#080b14", "#0d1220"
INK, INK2, INK3, RULE = "#f1ede2", "#a9adb8", "#6d7382", "#262c3b"

OBSERVED = INK          # measured lines and statistics computed from them
FIT = "#c98f0c"         # retrospectively fitted harmonic (gold); dashed = extrapolated, untested
POISSON = "#338ced"     # frozen statistical model
COX = "#e76624"         # alternative background: correlated intensity
COMPLETE = "#00a888"    # alternative background: catalogue completeness
HYPOTHESIS = "#9887ef"  # WCT statements, never data
FT, GRATING = "#22a6c9", "#e24d8b"  # measurement method (Figure 6 only)

plt.rcParams.update({
    "font.family": ["Inter", "DejaVu Sans"], "font.size": 10.5, "text.color": INK,
    "mathtext.fontset": "custom", "mathtext.rm": "Inter", "mathtext.it": "Inter:italic", "mathtext.bf": "Inter:bold",
    "figure.facecolor": BG, "savefig.facecolor": BG, "axes.facecolor": "none",
    "axes.edgecolor": INK3, "axes.linewidth": 0.7, "axes.labelcolor": INK2, "axes.labelsize": 10.5,
    "xtick.color": INK3, "ytick.color": INK3, "xtick.labelcolor": INK2, "ytick.labelcolor": INK2,
    "xtick.labelsize": 9.5, "ytick.labelsize": 9.5, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "pdf.fonttype": 3, "svg.fonttype": "none", "lines.solid_capstyle": "round",
})


def canvas(title, subtitle, w=16.0, h=10.0):
    fig = plt.figure(figsize=(w, h))
    fig.text(0.6 / w, 1 - 0.52 / h, title, fontsize=22, fontweight="semibold", va="center")
    fig.text(0.6 / w, 1 - 0.93 / h, subtitle, fontsize=12, color=INK2, va="center")
    return fig


def axes(fig, x, y, w, h, **kw):
    """Axes placed in inches from the lower left corner."""
    W, H = fig.get_size_inches()
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)


def bare(ax):
    ax.set_xticks([]), ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    return ax


KEY = {
    "observed": ("Observed", OBSERVED, "solid"), "fit": ("Fitted afterwards to these data", FIT, "solid"),
    "poisson": ("Frozen Poisson model", POISSON, "solid"), "cox": ("Alternative: correlated (Cox)", COX, "solid"),
    "complete": ("Alternative: completeness field", COMPLETE, "solid"),
    "hypothesis": ("Hypothesis (WCT), not data", HYPOTHESIS, "hatch"),
    "prediction": ("Untested prediction", FIT, "dash"),
    "ft": ("Fourier-transform lines", FT, "solid"), "grating": ("Grating lines", GRATING, "solid"),
}


def key(fig, names, x=0.6, y=0.32, gap=0.42):
    """Legend strip along the bottom: what kind of statement each colour is."""
    W, H = fig.get_size_inches()
    ren = fig.canvas.get_renderer()
    for n in names:
        label, colour, kind = KEY[n]
        if kind == "dash":
            fig.add_artist(Line2D([x / W, (x + 0.34) / W], [y / H] * 2, color=colour, lw=2, ls=(0, (2.2, 1.6)), solid_capstyle="butt"))
        else:
            fig.add_artist(Rectangle((x / W, (y - 0.055) / H), 0.34 / W, 0.11 / H, fc=colour if kind == "solid" else "none",
                                     ec=colour, lw=0.9, hatch="//////" if kind == "hatch" else None))
        t = fig.text((x + 0.44) / W, y / H, label, fontsize=9.8, color=INK2, va="center")
        x += 0.44 + t.get_window_extent(ren).width / fig.dpi + gap


def note(ax, x, y, s, **kw):
    kw = {"fontsize": 10, "color": INK2, "linespacing": 1.4, **kw}
    return ax.text(x, y, s, **kw)


def halo(width=3.0, colour=BG):
    from matplotlib import patheffects as pe
    return [pe.withStroke(linewidth=width, foreground=colour)]


def glow(ax, x, y, colour, size=60, layers=7, **kw):
    """A point of light: concentric translucent discs, with a solid centre."""
    for i in range(layers, 0, -1):
        ax.scatter(x, y, s=size * (1 + 0.9 * i) ** 2 / 4, color=colour, alpha=0.055, lw=0, **kw)
    ax.scatter(x, y, s=size, color=colour, lw=0, **kw)


def save(fig, name):
    FIGURES.mkdir(exist_ok=True)
    fig.savefig(FIGURES / f"{name}.png", dpi=300)
    fig.savefig(FIGURES / f"{name}.pdf", dpi=250, metadata={"CreationDate": None})
    plt.close(fig)
    print("wrote", name)


def ramp(*stops):
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("r", stops)


class Light:
    """Additive light buffer: accumulate soft points in inches, then tone-map to an image."""

    def __init__(self, w, h, dpi=300):
        self.w, self.h, self.dpi = w, h, dpi
        self.nx, self.ny = int(w * dpi), int(h * dpi)
        self.buf = np.zeros(self.ny * self.nx)

    def points(self, x, y, weight=1.0):
        """Bilinear splat; x, y in inches from the lower left corner."""
        x, y = np.asarray(x).ravel() * self.dpi - 0.5, np.asarray(y).ravel() * self.dpi - 0.5
        i, j = np.floor(x).astype(np.int64), np.floor(y).astype(np.int64)
        fx, fy = x - i, y - j
        w = np.broadcast_to(np.asarray(weight, float), x.shape) if np.ndim(weight) == 0 else np.asarray(weight).ravel()
        for di, dj, c in ((0, 0, (1 - fx) * (1 - fy)), (1, 0, fx * (1 - fy)), (0, 1, (1 - fx) * fy), (1, 1, fx * fy)):
            ii, jj = i + di, j + dj
            ok = (ii >= 0) & (ii < self.nx) & (jj >= 0) & (jj < self.ny)
            self.buf += np.bincount(jj[ok] * self.nx + ii[ok], weights=(c * w)[ok], minlength=self.buf.size)

    def image(self):
        return self.buf.reshape(self.ny, self.nx)


def rgb(colour):
    from matplotlib.colors import to_rgb
    return np.array(to_rgb(colour))


def light_rgba(layers):
    """Combine [(intensity 0..1, colour)] additively into an RGBA image over the page."""
    total = sum(i for i, _ in layers)
    col = sum(i[..., None] * rgb(c) for i, c in layers) / np.maximum(total, 1e-9)[..., None]
    return np.dstack([np.clip(col, 0, 1), np.clip(total, 0, 1)])


def glow_image(buf, stops, gain, bloom=0.0, sigma=5):
    """Tone-map one light buffer through a dark-to-bright colour ramp (log response)."""
    from scipy.ndimage import gaussian_filter
    a = buf.image()
    if bloom:
        a = a + bloom * gaussian_filter(a, sigma)
    v = np.log1p(gain * a) / np.log1p(gain * np.quantile(a[a > 0], 0.9995))
    return ramp(*stops)(np.clip(v, 0, 1))[..., :3]


def screen(*images):
    out = np.ones_like(images[0])
    for im in images:
        out = out * (1 - np.clip(im, 0, 1))
    return 1 - out
