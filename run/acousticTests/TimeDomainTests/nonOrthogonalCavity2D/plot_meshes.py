#!/usr/bin/env python3
"""Figure of the distorted cavity meshes: the point displacement of
prepare_cavity2d.py on an N x N mesh, cells coloured by the largest
non-orthogonality of their internal faces.

Usage: plot_meshes.py OUT.pdf [N]
"""
import math
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
import numpy as np  # noqa: E402

LENGTH = 0.343
RAMP = 0.15
# (distortion, wall layers, title)
PANELS = ((0.15, 1, r"$\varepsilon=0.15$"), (0.3, 1, r"$\varepsilon=0.3$"),
          (0.6, 1, r"$\varepsilon=0.6$"), (0.6, 0, r"$\varepsilon=0.6$, no wall layer"))


def points(n, eps, layers):
    """Displaced mesh points as in prepare_cavity2d.distort."""
    h = LENGTH / n
    a = eps * LENGTH / (2 * math.pi)
    ramp = RAMP * LENGTH if layers else 0.0

    def weight(c):
        d = np.minimum(c, LENGTH - c) - layers * h
        r = np.clip(d / ramp, 0.0, 1.0) if ramp else np.ones_like(c)
        return np.where(d <= 1e-12 * LENGTH, 0.0, r * r * (3 - 2 * r))

    x, y = np.meshgrid(np.linspace(0, LENGTH, n + 1), np.linspace(0, LENGTH, n + 1))
    w = np.minimum(weight(x), weight(y)) if layers else np.ones_like(x)
    xn = x + w * a * np.sin(np.pi * x / LENGTH) * np.sin(2 * np.pi * y / LENGTH)
    yn = y + w * a * np.sin(np.pi * y / LENGTH) * np.sin(2 * np.pi * x / LENGTH)
    return xn, yn


def cells(xn, yn):
    """Quadrilaterals and their area centroids, indexed [j, i]."""
    quad = np.stack([np.stack([xn[:-1, :-1], yn[:-1, :-1]], -1),
                     np.stack([xn[:-1, 1:], yn[:-1, 1:]], -1),
                     np.stack([xn[1:, 1:], yn[1:, 1:]], -1),
                     np.stack([xn[1:, :-1], yn[1:, :-1]], -1)], axis=2)
    px, py = quad[..., 0], quad[..., 1]
    qx, qy = np.roll(px, -1, axis=2), np.roll(py, -1, axis=2)
    cross = px * qy - qx * py
    area = cross.sum(axis=2) / 2
    cx = ((px + qx) * cross).sum(axis=2) / (6 * area)
    cy = ((py + qy) * cross).sum(axis=2) / (6 * area)
    return quad, np.stack([cx, cy], -1)


def angle(a, b, c):
    """Angle between the normal of face a-b and the centroid difference c."""
    t = b - a
    nrm = np.stack([t[..., 1], -t[..., 0]], -1)
    cos = np.abs((nrm * c).sum(-1)) / (np.linalg.norm(nrm, axis=-1) * np.linalg.norm(c, axis=-1))
    return np.degrees(np.arccos(np.clip(cos, 0, 1)))


def non_orthogonality(xn, yn, centre):
    """Largest internal-face non-orthogonality of each cell (degrees)."""
    p = np.stack([xn, yn], -1)
    n = centre.shape[0]
    worst = np.zeros((n, n))
    # Faces between columns i and i+1 run from p[j, i+1] to p[j+1, i+1].
    ax = angle(p[:-1, 1:-1], p[1:, 1:-1], centre[:, 1:] - centre[:, :-1])
    worst[:, :-1] = np.maximum(worst[:, :-1], ax)
    worst[:, 1:] = np.maximum(worst[:, 1:], ax)
    # Faces between rows j and j+1 run from p[j+1, i] to p[j+1, i+1].
    ay = angle(p[1:-1, :-1], p[1:-1, 1:], centre[1:, :] - centre[:-1, :])
    worst[:-1, :] = np.maximum(worst[:-1, :], ay)
    worst[1:, :] = np.maximum(worst[1:, :], ay)
    return worst


def figure(path, n):
    plt.rcParams.update({
        "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9,
        "axes.linewidth": 0.6, "axes.edgecolor": "#555555",
    })
    fig, axes = plt.subplots(1, 4, figsize=(6.3, 1.95))
    norm = matplotlib.colors.Normalize(0, 65)
    cmap = matplotlib.colormaps["Blues"]
    for ax, (eps, layers, title) in zip(axes, PANELS):
        xn, yn = points(n, eps, layers)
        quad, centre = cells(xn, yn)
        worst = non_orthogonality(xn, yn, centre)
        poly = PolyCollection(quad.reshape(-1, 4, 2) / LENGTH, array=worst.ravel(),
                              cmap=cmap, norm=norm, edgecolors="#333333", linewidths=0.3)
        ax.add_collection(poly)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.add_patch(plt.Rectangle((0, 0), 1, 1, fill=False, ec="#222222", lw=1.0))
        ax.set_title(title, fontsize=8)
        print(f"eps {eps}, wall layers {layers}: max {worst.max():.1f} deg, "
              f"mean {worst.mean():.1f} deg (cell maxima, N={n})")
    bar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes,
                       fraction=0.025, pad=0.02)
    bar.set_label("non-orthogonality ($^\\circ$)", fontsize=8)
    bar.ax.tick_params(labelsize=7)
    fig.savefig(path, bbox_inches="tight")


if __name__ == "__main__":
    figure(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 20)
