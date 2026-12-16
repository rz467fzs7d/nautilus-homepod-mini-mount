"""Measure the assembled crown on the exported triangulation, not its design spline."""

import json
from pathlib import Path

import matplotlib
import numpy as np
import trimesh as tm

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SEAM = 73.895005
X = 68.33285
OFF = [X - 146.087374, -48, 0.244995115]
LIMITS = {"step_mm": 0.15, "tangent_deg": 2.0, "turn_deg": 3.0, "curvature_jump": 0.025}
Y = np.arange(30.0, 95.01, 0.25)


def profile(mesh, dx, Y=Y):
    seg = tm.intersections.mesh_plane(mesh, [1, 0, 0], [X + dx, 0, 0])
    a, b = seg[:, :, 1:].transpose(1, 0, 2)
    valid = np.abs(b[:, 0] - a[:, 0]) > 1e-9
    a, b = a[valid], b[valid]
    t = (Y[:, None] - a[:, 0]) / (b[:, 0] - a[:, 0])
    z = np.where(
        (t >= -1e-8) & (t <= 1 + 1e-8), a[:, 1] + t * (b[:, 1] - a[:, 1]), -np.inf
    ).max(axis=1)
    missing = z < 110
    if np.any(missing & (np.abs(Y - SEAM) > 0.55)):
        raise ValueError(f"Missing crown at X offset {dx}: {Y[missing]}")
    return np.interp(Y, Y[~missing], z[~missing])


def metrics(z):
    # Extrapolate both sides across the intentional gap, never smooth across it.
    u = Y - SEAM
    ends = []
    for sign in [-1, 1]:
        mask = (sign * u >= 0.6) & (sign * u <= 4.6)
        _, s, h = np.polyfit(u[mask], z[mask], 2)
        ends.append([h, np.degrees(np.arctan(s))])
    step, tangent = np.abs(np.diff(ends, axis=0)[0])
    angle = np.arctan(z[4:] - z[:-4])  # one mm chords
    # Estimate curvature on a local quadratic fit; raw chord angles still gate turn_deg.
    from scipy.signal import savgol_filter

    angle_fit = savgol_filter(angle, 11, 2)
    bend = (
        2
        * np.sin((angle_fit[4:] - angle_fit[:-4]) / 2)
        * np.cos((angle[4:] + angle[:-4]) / 2)
    )
    return (
        {
            "step_mm": step,
            "tangent_deg": tangent,
            "turn_deg": np.max(abs(np.degrees(angle[4:] - angle[:-4]))),
            "curvature_jump": np.max(abs(bend[4:] - bend[:-4])),
        },
        angle,
        bend,
    )


def failures(values):
    return [k for k, v in values.items() if not np.isfinite(v) or v > LIMITS[k]]


def audit(path, expected_parts=None):
    path = Path(path)
    raw = tm.load(path)
    if (
        not raw.is_volume
        or raw.body_count not in (1, 2)
        or (expected_parts and raw.body_count != expected_parts)
        or np.any(raw.extents > 180)
    ):
        raise ValueError("Expected the correct closed part count within 180 mm")
    mesh = raw
    if raw.body_count == 2:
        body, cover = sorted(raw.split(), key=lambda m: m.bounds[0, 0])
        mesh = tm.util.concatenate([body, cover.apply_translation(OFF)])
    fig, axes = plt.subplots(3, 1, figsize=(11, 8), sharex=True)
    data = {}
    for dx in (-26, -22, -18, -16, -14, 14, 16, 18, 22, 26):
        z = profile(mesh, dx)
        values, angle, bend = metrics(z)
        bad = failures(values)
        data[str(dx)] = {**values, "failed": bad}
        color = "#ce392a" if bad else ("#086563" if abs(dx) < 20 else "#5374b4")
        for ax, y, v in zip(axes, [Y, Y[2:-2], Y[4:-4]], [z, np.degrees(angle), bend]):
            ax.plot(y, v, color=color, lw=1.6, alpha=0.8)
    for ax, title in zip(
        axes, ["Height / mm", "Tangent / degrees", "Curvature / mm^-1"]
    ):
        ax.set_ylabel(title)
        ax.axvline(SEAM, ls="--", color="#c7791f")
        ax.grid(alpha=0.18)
    axes[0].text(
        SEAM - 1,
        141,
        "Cover seam" if raw.body_count == 2 else "Reference plane",
        ha="right",
        color="#985200",
    )
    axes[-1].set_xlabel(
        "Rear to front / mm   |   Teal: inner shoulders    Blue: outer shoulders    Red: failed section"
    )
    bad = [k for k, d in data.items() if d["failed"]]
    worst = {k: float(max(d[k] for d in data.values())) for k in LIMITS}
    fig.suptitle(
        ("FAIL" if bad else "PASS")
        + f"   /   {path.stem}    +    10 longitudinal sections",
        weight="bold",
        fontsize=17,
        color="#ce392a" if bad else "#086563",
    )
    fig.text(
        0.5,
        0.925,
        "     ".join(f"{k}: {worst[k]:.4f} / {v}" for k, v in LIMITS.items()),
        ha="center",
        fontsize=10,
    )
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(path.with_suffix(".png"), dpi=145)
    plt.close(fig)
    path.with_suffix(".json").write_text(
        json.dumps({"limits": LIMITS, "worst": worst, "profiles": data}, indent=2)
    )
    print(worst)
    if bad:
        raise ValueError(f"Continuity failed at offsets {bad} mm")


if __name__ == "__main__":
    import sys

    audit(sys.argv[1])
