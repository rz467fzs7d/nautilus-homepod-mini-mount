"""Fair only the exterior crest. Keep the S45 fit, column and underside intact."""

from pathlib import Path

import numpy as np
import trimesh as tm
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter1d

from continuity import OFF, X, profile


def ramp(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def refine(part, unmounted):
    # Split shared long crest edges on both adjacent triangles to avoid T-junctions.
    for _ in range(6):
        edges = part.edges_unique
        pts = part.vertices[edges]
        x, y, z = pts.mean(axis=1).T
        keep = (
            (abs(x - X) < 34)
            & (y > (36 if unmounted else 75))
            & (y < 102)
            & (z > (138 if unmounted else 151))
            & (np.linalg.norm(pts[:, 0] - pts[:, 1], axis=1) > 0.55)
        )
        ids = part.edges_unique_inverse.reshape(-1, 3)
        length = np.linalg.norm(pts[:, 0] - pts[:, 1], axis=1)
        selected = ids[
            np.arange(len(ids)), np.where(keep[ids], length[ids], -1).argmax(axis=1)
        ]
        keep[ids[(ids != selected[:, None]) & keep[ids]]] = False
        faces, j = np.where(keep[ids])
        if not len(faces):
            return part
        new, ind = np.unique(ids[faces, j], return_inverse=True)
        m = ind + len(part.vertices)
        a, b, c = [part.faces[faces, (j + i) % 3] for i in range(3)]
        part = tm.Trimesh(
            np.vstack([part.vertices, pts[new].mean(axis=1)]),
            np.vstack(
                [np.delete(part.faces, faces, axis=0), np.c_[a, m, c], np.c_[m, b, c]]
            ),
            process=False,
        )
    return part


def fair(path, dest):
    path = Path(path)
    whole = tm.load(path)
    cap = None
    if whole.body_count == 2:
        body, cap = sorted(whole.split(), key=lambda m: m.bounds[0, 0])
        cap.apply_translation(OFF)
        whole = tm.util.concatenate([body, cap])
    else:
        body = whole
    # Sample the crest past the end of the inspection interval to avoid end bias.
    ys = np.arange(30.0, 100.01, 0.25)
    xs = np.arange(13, 28.1, 1.0)
    z = np.array([profile(whole, x, ys) for x in xs])
    # Smooth in the longitudinal direction and taper displacement at the edges.
    target = gaussian_filter1d(z, 16, axis=1, mode="nearest")
    src = RectBivariateSpline(xs, ys, z)
    dst = RectBivariateSpline(xs, ys, target)
    body = refine(body, cap is None)
    for part in [body]:
        x, y, h = part.vertices.T
        dx = abs(x - X)
        mask = (
            ramp((dx - 9) / 5)
            * ramp((32 - dx) / 6)
            * ramp((y - 78) / 8)
            * ramp((100 - y) / 4)
        )
        weight = mask * ramp((h - src.ev(dx, y) + 1.4) / 0.95)
        delta = (
            dst.ev(dx, y)
            - src.ev(dx, y)
            + np.clip(src.ev(dx, y) - h, -0.18, 0.18)
            * ramp(dx - 12)
            * ramp(28 - dx)
            * ramp(1 - abs(src.ev(dx, y) - h))
        )
        if cap is None:
            # Without a cover joint, fair the continuous rear shoulder as well.
            rear = (
                ramp((y - 38) / 8)
                * ramp((68 - y) / 8)
                * ramp((dx - 13) / 3)
                * ramp((28 - dx) / 4)
            )
            error = dst.ev(dx, y) - h
            h += rear * ramp((1 - abs(error)) / 0.6) * error
        h += weight * delta
        print("max crest correction", abs(weight * delta).max())
    if cap is not None:
        cap.apply_translation(-np.array(OFF))
        body = tm.util.concatenate([body, cap])
    body.export(dest)
