"""Render the exact two release meshes. Requires optional vtk."""

import sys
from pathlib import Path

import numpy as np
import trimesh as tm
import vtk
from vtk.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray

from continuity import OFF

ROOT = Path(__file__).resolve().parent


def render(name, version):
    mesh = tm.load(ROOT / "build" / f"Nautilus-{name}.stl")
    if name == "symfonisk":
        body, cap = sorted(mesh.split(), key=lambda m: m.bounds[0, 0])
        parts = [body, cap.apply_translation(OFF)]
    else:
        parts = [mesh]
    w = vtk.vtkRenderWindow()
    w.SetOffScreenRendering(True)
    w.SetSize(2160, 770)
    for idx, direction in enumerate([(1, 0, 0), (-0.72, 1, 0.42), (-0.67, -1, 0.78)]):
        r = vtk.vtkRenderer()
        r.SetViewport(idx / 3, 0, (idx + 1) / 3, 1)
        r.SetBackground(0.94, 0.94, 0.94)
        w.AddRenderer(r)
        for part in parts:
            p = vtk.vtkPolyData()
            pts = vtk.vtkPoints()
            pts.SetData(numpy_to_vtk(np.ascontiguousarray(part.vertices), deep=True))
            p.SetPoints(pts)
            cells = vtk.vtkCellArray()
            cells.SetData(
                3,
                numpy_to_vtkIdTypeArray(
                    np.ascontiguousarray(part.faces, dtype="int64").ravel(), deep=True
                ),
            )
            p.SetPolys(cells)
            p.GetPointData().SetNormals(
                numpy_to_vtk(np.ascontiguousarray(part.vertex_normals), deep=True)
            )
            mapper = vtk.vtkPolyDataMapper()
            mapper.SetInputData(p)
            actor = vtk.vtkActor()
            actor.SetMapper(mapper)
            prop = actor.GetProperty()
            prop.SetColor(0.50, 0.51, 0.53)

            prop.SetSpecular(0.21)
            prop.SetSpecularPower(21)
            prop.SetAmbient(0.22)
            r.AddActor(actor)
        cam = r.GetActiveCamera()
        normal = np.array(direction) / np.linalg.norm(direction)
        right = np.cross([0, 0, 1], normal)
        right /= np.linalg.norm(right)
        basis = np.array([right, np.cross(normal, right), normal])
        projected = np.vstack([part.vertices for part in parts]) @ basis.T
        focus = (projected.min(0) + projected.max(0)) @ basis / 2
        cam.SetFocalPoint(*focus)
        cam.SetPosition(*(focus + np.array(direction) * 620))
        cam.SetViewUp(0, 0, 1)
        cam.ParallelProjectionOn()
        cam.SetParallelScale(116)
        r.ResetCameraClippingRange()
    w.Render()
    img = vtk.vtkWindowToImageFilter()
    img.SetInput(w)
    img.Update()
    writer = vtk.vtkPNGWriter()
    writer.SetInputConnection(img.GetOutputPort())
    writer.SetFileName(str(ROOT / "docs" / f"{name}-{version}.png"))
    writer.Write()


if __name__ == "__main__":
    for variant in ("unmounted", "symfonisk"):
        render(variant, sys.argv[1])
