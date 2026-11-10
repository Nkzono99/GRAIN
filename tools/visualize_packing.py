#!/usr/bin/env python3
# SPDX-License-Identifier: MPL-2.0
"""Render a replay from replay_for_visualization.py as figures, HTML and video.

Run on a compute node with GRAIN's visualization extra installed. Spheres retain
their DEM radii and wrapped centers; no trajectory interpolation or radius
shrink is used. Each particle's color follows its initial center height.
"""

import argparse
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path

from grain_dem.io import run_file
import re
import subprocess
import tomllib

import numpy as np

from grain_dem.analysis import domain_from_config, statistics
from grain_dem.io import read_contacts, read_particles, read_snapshot


@dataclass
class Trajectory:
    ids: np.ndarray
    radius: np.ndarray
    steps: np.ndarray
    times: np.ndarray
    positions: np.ndarray
    diagnostics: np.ndarray
    config: dict
    summary: dict
    statistics: dict
    switch_time: float
    orientations: np.ndarray | None = None


def read_trajectory(directory):
    directory = Path(directory)
    config = tomllib.loads(run_file(directory, "grain.toml").read_text())
    summary = json.loads((directory / "summary.json").read_text())
    initial = read_particles(directory / "initial.csv")
    final = read_particles(directory / "particles.csv")
    frames = [(initial, 0, 0.0)]
    for path in sorted((directory / "snapshots").glob("snapshot-*.bin")):
        frames.append(read_snapshot(path))
    end_step, end_time = summary["steps"], summary["time_s"]
    if frames[-1][1] == end_step:
        if not np.array_equal(frames[-1][0].position, final.position):
            raise ValueError("Final snapshot differs from final CSV")
        if not np.array_equal(frames[-1][0].orientation, final.orientation):
            raise ValueError("Final snapshot orientation differs from final CSV")
    else:
        frames.append((final, end_step, end_time))
    for i, (packing, step, time) in enumerate(frames):
        if not np.array_equal(packing.ids, initial.ids) or not np.array_equal(packing.radius, initial.radius):
            raise ValueError("Animation requires fixed particle IDs and radii in every frame")
        if abs(time - step * config["run"]["dt"]) > max(1e-15, abs(time) * 1e-12):
            raise ValueError("Snapshot time and configured timestep disagree")
        if i and (step <= frames[i-1][1] or time <= frames[i-1][2]):
            raise ValueError("Snapshot times and steps must strictly increase")
    if not np.array_equal(final.ids, initial.ids) or not np.array_equal(final.radius, initial.radius):
        raise ValueError("Final particle IDs/radii differ from initial state")
    recorded = [f[0].orientation is not None for f in frames]
    if any(recorded) and not all(recorded):
        raise ValueError("Mixed orientation availability; do not combine legacy and oriented frames")
    orientations = np.array([f[0].orientation for f in frames]) if all(recorded) else None
    diagnostic = np.atleast_1d(np.genfromtxt(directory / "diagnostics.csv", names=True, delimiter=","))
    if len(diagnostic) == 0 or not np.all(np.diff(diagnostic["time_s"]) > 0):
        raise ValueError("Expected increasing diagnostic times")
    if abs(diagnostic["time_s"][-1] - end_time) > 1e-12:
        raise ValueError("Last diagnostic does not match the final time")
    log = run_file(directory, "grain.log").read_text()
    switch = re.search(r"Adhesion enabled after settling at step (\d+)", log)
    switch_time = int(switch.group(1)) * config["run"]["dt"] if switch else 0.0
    if config["deposition"]["mode"] == "settle_then_adhere" and switch is None:
        raise ValueError("No adhesion-switch event was recorded")
    measured, _ = statistics(final, *domain_from_config(config), read_contacts(directory / "contacts.csv"))
    return Trajectory(initial.ids, initial.radius, np.array([f[1] for f in frames]),
                      np.array([f[2] for f in frames]), np.array([f[0].position for f in frames]),
                      diagnostic, config, summary, measured, switch_time, orientations)


def rotate_body_vectors(vectors, orientations):
    """Apply scalar-first body-to-world quaternions to shared body vectors."""
    v = np.asarray(vectors)[None, :, :]
    q = np.asarray(orientations)[:, None, :]
    twice_cross = 2*np.cross(q[..., 1:], v)
    return v + q[..., :1]*twice_cross + np.cross(q[..., 1:], twice_cross)


def sphere_mesh(n_lat=10, n_lon=18):
    """Closed unit sphere with outward triangle winding and no duplicate poles."""
    if n_lat < 3 or n_lon < 3:
        raise ValueError("Sphere resolution must be at least 3 by 3")
    vertices = [[0., 0., 1.]]
    for phi in np.linspace(0, np.pi, n_lat + 1)[1:-1]:
        for theta in np.arange(n_lon) * 2*np.pi/n_lon:
            vertices.append([np.sin(phi)*np.cos(theta), np.sin(phi)*np.sin(theta), np.cos(phi)])
    south = len(vertices)
    vertices.append([0., 0., -1.])
    faces = [(0, 1+j, 1+(j+1) % n_lon) for j in range(n_lon)]
    for ring in range(n_lat - 2):
        top, bottom = 1+ring*n_lon, 1+(ring+1)*n_lon
        for j in range(n_lon):
            k = (j+1) % n_lon
            faces.extend([(top+j, bottom+j, bottom+k), (top+j, bottom+k, top+k)])
    last = 1+(n_lat-2)*n_lon
    faces.extend((last+j, south, last+(j+1) % n_lon) for j in range(n_lon))
    return np.asarray(vertices), np.asarray(faces)


def phase(trajectory, time):
    if time >= trajectory.times[-1]:
        return {"converged": "Converged", "geometry_converged": "Geometry converged (spin retained)"}.get(
            trajectory.summary["status"], "Step limit")
    vibration = trajectory.config.get("vibration")
    if vibration:
        start = vibration.get("start_time", 0.0)
        end = start + vibration.get("cycles", 10) / vibration["frequency_hz"]
        if start <= time < end:
            return ("Vibration" if any(vibration["amplitude"]) else "Waiting control") + " | adhesion OFF"
    return "Settling | adhesion OFF" if time < trajectory.switch_time else "Relaxation | adhesion ON"


def radius_label(trajectory):
    radius = trajectory.radius*1e6
    return f"{radius[0]:g}" if np.all(radius == radius[0]) else f"{min(radius):g}–{max(radius):g}"


def diagnostic_at(trajectory, time):
    if time == 0:
        return (0., 1., 0.)
    row = trajectory.diagnostics[np.argmin(abs(trajectory.diagnostics["time_s"]-time))]
    energy = ("translational_kinetic_energy_j" if trajectory.config["deposition"].get("kinetic_scope") == "translation"
              else "kinetic_energy_j")
    return tuple(float(row[key]) for key in (energy, "force_ratio", "max_overlap_ratio"))


def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "font.family": "DejaVu Sans", "axes.titleweight": "bold",
                         "axes.labelcolor": "#334155", "text.color": "#172b42", "axes.edgecolor": "#9aabbc",
                         "figure.facecolor": "#f7f9fc", "axes.facecolor": "#f7f9fc", "savefig.facecolor": "#f7f9fc"})
    return plt


def add_balls(ax, trajectory, index, *, full_height=False):
    from matplotlib import colormaps, colors
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    unit, faces = sphere_mesh()
    radius = trajectory.radius * 1e6
    start_z = trajectory.positions[0, :, 2] * 1e6
    normalizer = colors.Normalize(float(min(start_z)), float(max(start_z)))
    particle_colors = colormaps["viridis"](normalizer(start_z))[:, :3]
    normals = unit[faces].mean(axis=1)
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    light = np.array([-0.4, -0.6, 1.0])
    light /= np.linalg.norm(light)
    body_colors = np.broadcast_to(particle_colors[:, None, :], (len(radius), len(faces), 3)).copy()
    if trajectory.orientations is not None:
        body_colors[:, normals[:, 2] > .85] = [.96, .97, .98]  # +body-z cap
        body_colors[:, normals[:, 0] > .9] = [.07, .10, .15]    # +body-x spot
    all_faces = (faces[None, :, :] + np.arange(len(radius))[:, None, None]*len(unit)).reshape(-1, 3)

    def polygons(frame):
        if trajectory.orientations is None:
            rotated, world_normals = unit[None, :, :], normals[None, :, :]
        else:
            q = trajectory.orientations[frame]
            rotated = rotate_body_vectors(unit, q)
            world_normals = rotate_body_vectors(normals, q)
        shade = .55 + .45*np.maximum(0, world_normals @ light)
        balls.set_facecolor((body_colors * shade[..., None]).reshape(-1, 3))
        vertices = (trajectory.positions[frame, :, None, :]*1e6 + radius[:, None, None]*rotated).reshape(-1, 3)
        return vertices[all_faces]

    balls = Poly3DCollection([], edgecolors="none", antialiaseds=False)
    balls.set_verts(polygons(index))
    ax.add_collection3d(balls)
    lengths, _, floor = domain_from_config(trajectory.config)
    lx, ly, z0 = lengths[0]*1e6, lengths[1]*1e6, floor*1e6
    floor_vertices = [[0, 0, z0], [lx, 0, z0], [lx, ly, z0], [0, ly, z0]]
    ax.add_collection3d(Poly3DCollection([floor_vertices], facecolor="#dbe3ed", edgecolor="#a3b3c3", alpha=0.7))
    ax.plot([0, lx, lx, 0, 0], [0, 0, ly, ly, 0], [z0]*5, color="#6b8298", lw=1, ls="--")
    top = np.max(trajectory.positions[:, :, 2] + trajectory.radius) if full_height else np.max(
        trajectory.positions[index, :, 2] + trajectory.radius)
    margin = max(radius)*1.15
    ax.set(xlim=(-margin, lx+margin), ylim=(-margin, ly+margin), zlim=(z0, top*1e6+margin*.4),
           xlabel="x [µm]", ylabel="y [µm]", zlabel="z [µm]")
    ax.set_box_aspect((lx+2*margin, ly+2*margin, top*1e6+margin*.4-z0))
    ax.view_init(elev=25, azim=-55)
    ax.set_proj_type("ortho")
    ax.tick_params(labelsize=9, pad=1)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.fill = False
        axis._axinfo["grid"].update(color="#dbe3ed", linewidth=.5)
    return balls, polygons, normalizer


def render_static(trajectory, output):
    plt = style()
    from matplotlib import cm, patches
    final = len(trajectory.times) - 1
    fig = plt.figure(figsize=(12, 7))
    ax = fig.add_axes([0.01, 0.14, 0.62, 0.72], projection="3d")
    _, _, normalizer = add_balls(ax, trajectory, final)
    ax.set_title("3D view · original DEM radii", pad=8)
    top = fig.add_axes([0.68, 0.40, 0.28, 0.47])
    lengths, _, _ = domain_from_config(trajectory.config)
    centers, radius = trajectory.positions[-1]*1e6, trajectory.radius*1e6
    colors = plt.cm.viridis(normalizer(trajectory.positions[0, :, 2]*1e6))
    for i in np.argsort(centers[:, 2]):
        top.add_patch(patches.Circle(centers[i, :2], radius[i], facecolor=colors[i],
                                    edgecolor="#ffffff", linewidth=.45))
    top.add_patch(patches.Rectangle((0, 0), lengths[0]*1e6, lengths[1]*1e6, fill=False,
                                   edgecolor="#52677d", linestyle="--", linewidth=1))
    margin = max(radius)*1.15
    top.set(xlim=(-margin, lengths[0]*1e6+margin), ylim=(-margin, lengths[1]*1e6+margin),
            xlabel="x [µm]", ylabel="y [µm]", title="Top view · x/y periodic")
    top.set_aspect("equal")
    top.grid(alpha=.15)
    color_axis = fig.add_axes([.16, .095, .32, .016])
    cb = fig.colorbar(cm.ScalarMappable(norm=normalizer, cmap="viridis"), cax=color_axis, orientation="horizontal")
    cb.set_label("Initial center height [µm]", fontsize=9, labelpad=2)
    cb.ax.tick_params(labelsize=8, pad=2)
    stats, summary = trajectory.statistics, trajectory.summary
    info = (f"N = {len(radius)}     R = {radius_label(trajectory)} µm\n"
            f"Bed height: {stats['bed_height_m']*1e6:.2f} µm\n"
            f"Bulk solid fraction: {stats['bulk_solid_fraction']:.4f}\n"
            f"Bulk coordination: {stats['bulk_coordination']:.3f}\n"
            f"Contacts, including floor: {summary['contacts']}\n"
            f"Total kinetic energy: {summary['kinetic_energy_j']:.2e} J")
    fig.text(.68, .30, info, va="top", fontsize=11, linespacing=1.55)
    fig.suptitle(f"{len(radius)}-sphere packing · {phase(trajectory, trajectory.times[-1]).lower()} "
                 f"at {trajectory.times[-1]*1e3:.1f} ms", fontsize=18, y=.97)
    orientation_note = ("White cap: body +z; dark spot: body +x" if trajectory.orientations is not None
                        else "Legacy data: orientation was not recorded")
    fig.text(.05, .025, "Color: initial height · " + orientation_note, fontsize=10)
    fig.savefig(output / "packing-3d.png", dpi=180)
    plt.close(fig)

    fig = plt.figure(figsize=(16, 5.4))
    requested = [0, .02, max(0, trajectory.switch_time-.0005), trajectory.times[-1]]
    for panel, time in enumerate(requested):
        frame = int(np.argmin(abs(trajectory.times-time)))
        ax = fig.add_subplot(1, 4, panel+1, projection="3d")
        add_balls(ax, trajectory, frame, full_height=True)
        ax.set_xticks(np.linspace(0, lengths[0]*1e6, 3))
        ax.set_yticks(np.linspace(0, lengths[1]*1e6, 3))
        if panel:
            ax.set_zlabel("")
        ax.set_title(f"t = {trajectory.times[frame]*1e3:.1f} ms\n{phase(trajectory, trajectory.times[frame])}", fontsize=11)
    fig.suptitle("From the loose initial arrangement to the final bed", fontsize=17, y=.97)
    fig.subplots_adjust(left=.01, right=.99, bottom=.11, top=.81, wspace=.03)
    fig.text(.03, .025, "Same camera, spatial scale, radii and particle colors in every panel. Snapshot coordinates; no interpolation.", fontsize=11)
    fig.savefig(output / "settling-stages.png", dpi=160)
    plt.close(fig)


def diagnostic_axes(fig, trajectory, bounds, *, movie=False):
    keys = ["kinetic_energy_j", "force_ratio", "max_overlap_ratio"]
    labels = ["Kinetic energy [J]", "Max force / torque\nresidual", "Max overlap / radius"]
    if trajectory.config["deposition"].get("kinetic_scope") == "translation":
        keys[0] = "translational_kinetic_energy_j"
        labels[0] = "Translational energy [J]"
    limits = [(1e-27, 1e-9), (1e-6, 1e5), (1e-7, .1)]
    cfg = trajectory.config["deposition"]
    before = [cfg["pre_adhesion_kinetic_tolerance"], cfg["pre_adhesion_force_tolerance"], cfg["overlap_tolerance"]]
    after = [cfg["kinetic_tolerance"], cfg["force_tolerance"], cfg["overlap_tolerance"]]
    time = trajectory.diagnostics["time_s"]*1e3
    switch, end = trajectory.switch_time*1e3, trajectory.times[-1]*1e3
    axes, cursors, markers = [], [], []
    for i, key in enumerate(keys):
        ax = fig.add_axes(bounds[i])
        values = trajectory.diagnostics[key]
        ax.axvspan(0, switch, color="#4b91c9", alpha=.08)
        ax.axvspan(switch, end, color="#e8a63a", alpha=.13)
        ax.semilogy(time, np.where(values > 0, values, np.nan), color="#246581", lw=1.1)
        ax.plot([0, switch, switch, end], [before[i], before[i], after[i], after[i]],
                "--", color="#b65e29", lw=1.1, label="Stopping threshold")
        ax.axvline(switch, color="#b65e29", lw=.9, ls=":")
        cursor = ax.axvline(0, color="#172b42", lw=1.2, alpha=.8)
        marker, = ax.plot([], [], "o", color="#172b42", markersize=4)
        ax.set(xlim=(0, end), ylim=limits[i], ylabel=labels[i])
        ax.tick_params(labelsize=8 if movie else 10)
        ax.grid(alpha=.18, which="major")
        if i < 2:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("Physical time [ms]")
        axes.append(ax)
        cursors.append(cursor)
        markers.append(marker)
    return axes, cursors, markers


def render_diagnostics(trajectory, output):
    plt = style()
    fig = plt.figure(figsize=(10, 8))
    bounds = [[.15, .68, .78, .22], [.15, .39, .78, .22], [.15, .10, .78, .22]]
    axes, cursors, markers = diagnostic_axes(fig, trajectory, bounds)
    for cursor in cursors:
        cursor.set_visible(False)
    for ax, marker, value in zip(axes, markers, diagnostic_at(trajectory, trajectory.times[-1])):
        marker.set_data([trajectory.times[-1]*1e3], [value])
        ax.annotate(f"  {value:.3e}", (trajectory.times[-1]*1e3, value), xytext=(-5, 10),
                    textcoords="offset points", ha="right", fontsize=10)
    axes[0].legend(loc="upper right", frameon=False, fontsize=9)
    fig.suptitle(f"Convergence · adhesion enabled at {trajectory.switch_time*1e3:.1f} ms", fontsize=17, y=.98)
    fig.text(.15, .94, "Blue: preliminary settling    Amber: adhesive relaxation    Dashed: active stopping thresholds", fontsize=10)
    fig.savefig(output / "convergence.png", dpi=170)
    plt.close(fig)


def render_movie(trajectory, output, fps):
    plt = style()
    from matplotlib.animation import FFMpegWriter
    import imageio_ffmpeg
    ffmpeg = imageio_ffmpeg.get_ffmpeg_exe()
    plt.rcParams["animation.ffmpeg_path"] = ffmpeg
    fig = plt.figure(figsize=(12, 7.2))
    ax = fig.add_axes([.015, .10, .61, .76], projection="3d")
    balls, polygons, _ = add_balls(ax, trajectory, 0, full_height=True)
    bounds = [[.74, .66, .23, .19], [.74, .40, .23, .19], [.74, .14, .23, .19]]
    _, cursors, markers = diagnostic_axes(fig, trajectory, bounds, movie=True)
    fig.suptitle(f"GRAIN · {len(trajectory.ids)} spheres settling under gravity", fontsize=18, y=.97)
    title = fig.text(.04, .89, "", fontsize=13, weight="bold")
    lengths, _, _ = domain_from_config(trajectory.config)
    slowdown = 1/(fps*np.median(np.diff(trajectory.times)))
    fig.text(.04, .05, f"R = {radius_label(trajectory)} µm · {lengths[0]*1e6:g} × {lengths[1]*1e6:g} µm "
             "periodic cell · same physical radii in every frame", fontsize=10)
    orientation_note = ("White: body +z; dark: body +x. " if trajectory.orientations is not None
                        else "Orientation not recorded. ")
    fig.text(.04, .02, orientation_note + f"Saved frames, no interpolation. Playback: {slowdown:g}× slower.", fontsize=9)
    writer = FFMpegWriter(fps=fps, codec="libx264", bitrate=2400,
                         extra_args=["-pix_fmt", "yuv420p", "-threads", "2", "-movflags", "+faststart"])
    with writer.saving(fig, str(output / "settling.mp4"), dpi=100):
        for i, time in enumerate(trajectory.times):
            balls.set_verts(polygons(i))
            title.set_text(f"t = {time*1e3:6.1f} ms / {trajectory.times[-1]*1e3:.1f} ms    {phase(trajectory, time)}")
            for cursor, marker, value in zip(cursors, markers, diagnostic_at(trajectory, time)):
                cursor.set_xdata([time*1e3, time*1e3])
                marker.set_data([time*1e3], [value if value > 0 else np.nan])
            writer.grab_frame()
            if i % 50 == 0:
                print(f"Rendered video frame {i+1}/{len(trajectory.times)}", flush=True)
        for _ in range(2*fps):
            writer.grab_frame()
    plt.close(fig)
    # A smaller, lower-rate preview of the same video; no new physical states.
    subprocess.run([ffmpeg, "-y", "-v", "error", "-threads", "2", "-i", str(output / "settling.mp4"),
                    "-filter_complex_threads", "1", "-filter_complex",
                    "fps=12.5,scale=800:-1:flags=lanczos,split[a][b];[a]palettegen[p];[b][p]paletteuse",
                    "-loop", "0", str(output / "settling.gif")], check=True)


def render_html(trajectory, output):
    from plotly.offline import get_plotlyjs
    unit, faces = sphere_mesh(12, 24)
    lengths, _, floor = domain_from_config(trajectory.config)
    payload = {
        "times": (trajectory.times*1e3).round(8).tolist(), "steps": trajectory.steps.tolist(),
        "positions": (trajectory.positions*1e6).round(6).tolist(), "ids": trajectory.ids.tolist(),
        "orientations": trajectory.orientations.tolist() if trajectory.orientations is not None else None,
        "radii": (trajectory.radius*1e6).tolist(), "unit": unit.tolist(), "faces": faces.tolist(),
        "lengths": (lengths*1e6).tolist(), "floor": floor*1e6,
        "switch": trajectory.switch_time*1e3, "values": [diagnostic_at(trajectory, t) for t in trajectory.times],
        "summary": trajectory.summary, "statistics": trajectory.statistics, "config": trajectory.config,
    }
    template = Path(__file__).with_name("packing_viewer.html").read_text()
    html = template.replace("__PLOTLY_JS__", get_plotlyjs()).replace("__TRAJECTORY_JSON__",
            json.dumps(payload, separators=(",", ":"), allow_nan=False).replace("</", "<\\/"))
    (output / "packing-interactive.html").write_text(html)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trajectory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fps", type=int, default=25)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--skip-animation", action="store_true")
    mode.add_argument("--only-animation", action="store_true")
    args = parser.parse_args()
    if args.fps < 1:
        parser.error("fps must be positive")
    trajectory = read_trajectory(args.trajectory)
    args.output.mkdir(parents=True, exist_ok=True)
    if not args.only_animation:
        render_static(trajectory, args.output)
        render_diagnostics(trajectory, args.output)
        render_html(trajectory, args.output)
    if not args.skip_animation:
        render_movie(trajectory, args.output, args.fps)
    inputs = [run_file(args.trajectory, "grain.toml").name, "initial.csv", "particles.csv", "contacts.csv", "summary.json", "diagnostics.csv"]
    receipt = {
        "source": str(args.trajectory.resolve()), "frames": len(trajectory.times),
        "first_time_s": float(trajectory.times[0]), "last_time_s": float(trajectory.times[-1]),
        "adhesion_enabled_time_s": trajectory.switch_time, "video_fps": args.fps, "final_hold_s": 2,
        "nominal_snapshot_interval_s": float(np.median(np.diff(trajectory.times))),
        "nominal_slowdown": 1/(args.fps*float(np.median(np.diff(trajectory.times)))),
        "positions_interpolated": False, "sphere_radii": "original DEM, not shrunk",
        "orientation": "body-to-world [qw,qx,qy,qz]" if trajectory.orientations is not None else None,
        "orientation_markers": "white +body-z cap, dark +body-x spot" if trajectory.orientations is not None else None,
        "cell": f"{len(trajectory.ids)} primary particles, wrapped x/y; no periodic replicas or side walls drawn",
        "color": "initial center height in micrometres, constant for each particle",
        "sources_sha256": {name: hashlib.sha256((args.trajectory / name).read_bytes()).hexdigest() for name in inputs},
    }
    (args.output / "visualization.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == "__main__":
    main()
