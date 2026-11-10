# SPDX-License-Identifier: MPL-2.0
"""Exportable static figures; matplotlib is an optional dependency."""

import numpy as np


def plot_packing(packing, path, profile=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(12 if profile is not None else 7, 6))
    ax = fig.add_subplot(121 if profile is not None else 111, projection="3d")
    theta = np.linspace(0, 2*np.pi, 17)
    phi = np.linspace(0, np.pi, 11)
    sphere = (np.outer(np.cos(theta), np.sin(phi)), np.outer(np.sin(theta), np.sin(phi)),
              np.outer(np.ones_like(theta), np.cos(phi)))
    low = np.min(packing.position-packing.radius[:, None], axis=0)*1e6
    high = np.max(packing.position+packing.radius[:, None], axis=0)*1e6
    for center, radius in zip(packing.position, packing.radius):
        color = plt.cm.viridis((center[2]*1e6-low[2])/max(high[2]-low[2], 1e-30))
        ax.plot_surface(*(center[k]*1e6+radius*1e6*sphere[k] for k in range(3)), color=color,
                        linewidth=0, antialiased=True, shade=True)
    ax.set(xlabel="x [µm]", ylabel="y [µm]", zlabel="z [µm]")
    ax.set_box_aspect(high-low)
    if profile is not None:
        ax2 = fig.add_subplot(122)
        z = (profile["z_low"]+profile["z_high"])*0.5e6
        ax2.plot(profile["solid_fraction"], z, "o-")
        ax2.set(xlabel="Solid volume fraction", ylabel="Height z [µm]")
        ax2.grid(alpha=0.25)
    fig.tight_layout(w_pad=5)
    fig.savefig(path, dpi=180)
    plt.close(fig)
