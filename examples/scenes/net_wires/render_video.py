"""Video of the net_wires drop test from its VTK output (ParaView pvbatch, offscreen).

Every output frame of the simulation becomes one video frame (output every 1 ms at 30 fps: 33x slow
motion), framed by a short hold at the start and the end. The camera orbits the net once, comes down and
closer while the block is caught (keyframes relative to the block's deepest point, read from the tracked
CSV) and follows the sag of the net.

Usage (from the repository root):
  pvbatch --force-offscreen-rendering examples/scenes/net_wires/render_video.py vtk_out <frames dir> [first last]
  ffmpeg -framerate 30 -i <frames dir>/frame_%04d.png -vf scale=1920:1080:flags=lanczos -c:v libx264 -preset slow -crf 18 -pix_fmt yuv420p net_wires.mp4

Frames are rendered at SUPERSAMPLE (environment, default 2) times the video resolution for smooth thin wires.

The optional [first last] renders only these video frames (for tests); existing non-empty frames are skipped.
"""

import csv
import math
import os
import sys
import time
import xml.etree.ElementTree as ET

import numpy as np
from paraview.simple import (ColorBy, CreateView, GetColorTransferFunction, GetScalarBar, SaveScreenshot, Show, Text, Threshold,
                             XMLPolyDataReader)
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOXML import vtkXMLPolyDataReader

PREFIX = "net_wires"
FPS = 30
HOLD_START = 1.0  # s of video before the simulation starts to play
HOLD_END = 1.0
RESOLUTION = [1920, 1080]
SUPERSAMPLE = int(os.environ.get("SUPERSAMPLE", "2"))  # render at this multiple of RESOLUTION (ffmpeg scales down)
PANEL_OPACITY = 0.75  # light panels behind the text and the colour bar
SPEED_MAX = 10.0  # m/s, top of the colour scale (impact speed 7.7 m/s)

# Colours: sequential blue ramp (light = slow, dark = fast) on a light background; text in neutral ink.
SPEED_RAMP = ["#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
FRAME_COLOUR = "#7d8590"
ROCK_COLOUR = "#8f8173"
INK = "#1f2328"
INK_MUTED = "#57606a"
BACKGROUND_TOP = "#f7f8fa"
BACKGROUND_BOTTOM = "#d9dee5"


def rgb(hex_colour):
    return [int(hex_colour[i:i + 2], 16) / 255.0 for i in (1, 3, 5)]


def pvd_frames(path):
    """(time, file) of every data set of a .pvd collection."""
    folder = os.path.dirname(path)
    return [(float(d.get("timestep")), os.path.join(folder, d.get("file"))) for d in ET.parse(path).getroot().iter("DataSet")]


def part_ids(path):
    """Entity id ranges (first, last) of net, frame, shackles and rocks from the first frame. NetWiresScene
    creates the rings, the frame (4 profiles, the outermost bodies), the shackles, then the block and the
    boulders (the bodies above the net at the start)."""
    reader = vtkXMLPolyDataReader()
    reader.SetFileName(path)
    reader.Update()
    data = reader.GetOutput()
    ids = vtk_to_numpy(data.GetPointData().GetArray("entity_id"))
    points = vtk_to_numpy(data.GetPoints().GetData())
    order = np.argsort(ids, kind="stable")
    ids, points = ids[order], points[order]
    entities, start = np.unique(ids, return_index=True)
    mean_z = np.add.reduceat(points[:, 2], start) / np.diff(np.append(start, len(ids)))
    reach = np.maximum.reduceat(np.abs(points[:, :2]).max(axis=1), start)
    first_rock = int(entities[mean_z > 0.1].min())
    below = entities < first_rock
    frame = np.sort(entities[below][np.argsort(reach[below])[-4:]])
    if frame[-1] - frame[0] != 3:
        raise RuntimeError("frame profiles not found in %s" % path)
    return (0, int(frame[0]) - 1), (int(frame[0]), int(frame[-1])), (int(frame[-1]) + 1, first_rock - 1), (first_rock, int(entities.max()))


def block_height(csv_path):
    """Times and z of the block from the tracked CSV."""
    t, z = [], []
    with open(csv_path) as f:
        for row in csv.DictReader(f):
            if row["name"] == "block":
                t.append(float(row["t"]))
                z.append(float(row["pz"]))
    return t, z


def interpolate(t, ts, zs):
    if t <= ts[0]:
        return zs[0]
    if t >= ts[-1]:
        return zs[-1]
    lo, hi = 0, len(ts) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ts[mid] <= t:
            lo = mid
        else:
            hi = mid
    w = (t - ts[lo]) / (ts[hi] - ts[lo])
    return (1 - w) * zs[lo] + w * zs[hi]


def pchip(x, xs, ys):
    """Monotone cubic interpolation through the keyframes (xs, ys): smooth, no overshoot, no stops."""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    n = len(xs)
    h = [xs[i + 1] - xs[i] for i in range(n - 1)]
    d = [(ys[i + 1] - ys[i]) / h[i] for i in range(n - 1)]
    m = [d[0]] + [0.0] * (n - 2) + [d[-1]]
    for i in range(1, n - 1):
        if d[i - 1] * d[i] > 0:
            w1, w2 = 2 * h[i] + h[i - 1], h[i] + 2 * h[i - 1]
            m[i] = (w1 + w2) / (w1 / d[i - 1] + w2 / d[i])
    k = max(i for i in range(n - 1) if xs[i] <= x)
    s = (x - xs[k]) / h[k]
    h00, h10, h01, h11 = 2 * s**3 - 3 * s**2 + 1, s**3 - 2 * s**2 + s, -2 * s**3 + 3 * s**2, s**3 - s**2
    return h00 * ys[k] + h10 * h[k] * m[k] + h01 * ys[k + 1] + h11 * h[k] * m[k + 1]


def main():
    vtk_dir, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    geo = pvd_frames(os.path.join(vtk_dir, PREFIX + "_geo.pvd"))
    springs = pvd_frames(os.path.join(vtk_dir, PREFIX + "_springs.pvd"))
    tb, zb = block_height(os.path.join(vtk_dir, PREFIX + "_tracked.csv"))
    net_ids, frame_ids, shackle_ids, rock_ids = part_ids(geo[0][1])
    print("entity ids: net %s, frame %s, shackles %s, rocks %s" % (net_ids, frame_ids, shackle_ids, rock_ids), flush=True)

    # Timeline: video frame -> simulation frame; video time of the block's deepest point.
    n_start, n_end = round(HOLD_START * FPS), round(HOLD_END * FPS)
    n_video = n_start + len(geo) + n_end
    video_end = (n_video - 1) / FPS
    t_peak = tb[min(range(len(zb)), key=lambda i: zb[i])]
    peak = HOLD_START + min(range(len(geo)), key=lambda i: abs(geo[i][0] - t_peak)) / FPS
    slow_motion = 1.0 / (FPS * (geo[1][0] - geo[0][0]))

    # Camera keyframes over video time: azimuth (deg, one orbit), elevation (deg), distance (m). Around
    # the deepest point the camera is just below the plane of the frame and looks at the bag from the side.
    key_t = [0.0, peak - 6.0, peak - 1.5, peak + 1.5, peak + 5.0, video_end]
    key_azimuth = [-60.0, 40.0, 95.0, 140.0, 205.0, 300.0]
    key_elevation = [34.0, 22.0, -4.0, -8.0, 8.0, 24.0]
    key_distance = [9.5, 7.8, 6.6, 6.4, 7.0, 8.2]
    z_focal = 0.45  # focal height above the undeformed net, lowered with 65 % of the block's descent
    z_block0 = zb[0]

    def camera(video_time, sim_time):
        azimuth = math.radians(pchip(video_time, key_t, key_azimuth))
        elevation = math.radians(pchip(video_time, key_t, key_elevation))
        distance = pchip(video_time, key_t, key_distance)
        focal = [0.0, 0.0, z_focal + 0.65 * (interpolate(sim_time, tb, zb) - z_block0)]
        position = [focal[0] + distance * math.cos(elevation) * math.cos(azimuth), focal[1] + distance * math.cos(elevation) * math.sin(azimuth),
                    focal[2] + distance * math.sin(elevation)]
        return focal, position

    # ---- Scene
    view = CreateView("RenderView")
    view.ViewSize = RESOLUTION
    view.OrientationAxesVisibility = 0
    view.UseColorPaletteForBackground = 0
    view.BackgroundColorMode = "Gradient"
    view.Background = rgb(BACKGROUND_BOTTOM)
    view.Background2 = rgb(BACKGROUND_TOP)
    view.UseFXAA = 1
    view.CameraViewAngle = 30

    reader = XMLPolyDataReader(FileName=[geo[0][1]])
    spring_reader = XMLPolyDataReader(FileName=[springs[0][1]])

    def part(ids):
        return Threshold(Input=reader, Scalars=["POINTS", "entity_id"], LowerThreshold=ids[0], UpperThreshold=ids[1], ThresholdMethod="Between")

    for ids in (net_ids, shackle_ids):
        d = Show(part(ids), view)
        ColorBy(d, ("POINTS", "velocity", "Magnitude"))
        d.Specular = 0.3
        d.SpecularPower = 40.0
    # Fixed colour scale, set after ColorBy (which rescales to the data of the first frame).
    lut = GetColorTransferFunction("velocity")
    lut.VectorMode = "Magnitude"
    lut.AutomaticRescaleRangeMode = "Never"
    lut.ColorSpace = "Lab"
    lut.RGBPoints = [v for i, c in enumerate(SPEED_RAMP) for v in [SPEED_MAX * i / (len(SPEED_RAMP) - 1)] + rgb(c)]
    lut.RescaleTransferFunction(0.0, SPEED_MAX)
    d = Show(part(frame_ids), view)
    d.ColorArrayName = ["POINTS", ""]
    d.AmbientColor = d.DiffuseColor = rgb(FRAME_COLOUR)
    d = Show(part(rock_ids), view)
    d.ColorArrayName = ["POINTS", ""]
    d.AmbientColor = d.DiffuseColor = rgb(ROCK_COLOUR)
    d = Show(spring_reader, view)
    d.ColorArrayName = ["POINTS", ""]
    d.AmbientColor = d.DiffuseColor = rgb(FRAME_COLOUR)
    d.LineWidth = 2.0

    bar = GetScalarBar(lut, view)
    bar.Title = "Speed (m/s)"
    bar.ComponentTitle = ""
    bar.Orientation = "Horizontal"
    bar.WindowLocation = "Any Location"
    bar.Position = [0.75, 0.04]
    bar.ScalarBarLength = 0.2
    bar.TitleColor = rgb(INK)
    bar.LabelColor = rgb(INK_MUTED)
    bar.TitleFontSize = 18
    bar.LabelFontSize = 16
    bar.UseCustomLabels = 1
    bar.CustomLabels = [2.0, 4.0, 6.0, 8.0]
    bar.LabelFormat = "%.0f"
    bar.AddRangeLabels = 1
    bar.RangeLabelFormat = "%.0f"
    bar.DrawBackground = 1
    bar.BackgroundColor = rgb(BACKGROUND_TOP) + [PANEL_OPACITY]
    bar.BackgroundPadding = 8
    bar.Visibility = 1

    def label(text, location, size, colour, bold=False, position=None):
        source = Text(Text=text)
        d = Show(source, view)
        d.WindowLocation = location
        if position:
            d.Position = position
        d.FontSize = size
        d.Color = rgb(colour)
        d.Bold = int(bold)
        d.ShowBorder = "Always"
        d.BorderThickness = 0
        d.BackgroundColor = rgb(BACKGROUND_TOP) + [PANEL_OPACITY]
        return source

    label("Rockfall ring net: 850 kg block and 25 boulders dropped from 3 m", "Upper Left Corner", 26, INK, bold=True)
    label("181 rings, each a 3 mm steel wire wound 9 times; 104 256 Cosserat rod elements with frictional contact", "Any Location", 18, INK_MUTED, position=[0.0026, 0.918])
    clock = label("", "Lower Left Corner", 22, INK)

    # ---- Frames
    first = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    last = int(sys.argv[4]) if len(sys.argv) > 4 else n_video - 1
    loaded = None
    for j in range(first, last + 1):
        path = os.path.join(out_dir, "frame_%04d.png" % j)
        if os.path.exists(path) and os.path.getsize(path) > 0:
            continue
        start = time.time()
        k = min(max(j - n_start, 0), len(geo) - 1)
        if k != loaded:
            reader.FileName = [geo[k][1]]
            spring_reader.FileName = [springs[k][1]]
            loaded = k
        sim_time = geo[k][0]
        clock.Text = "t = %.3f s    (%.0f× slow motion)" % (sim_time, slow_motion)
        focal, position = camera(j / FPS, sim_time)
        view.CameraFocalPoint = focal
        view.CameraPosition = position
        view.CameraViewUp = [0, 0, 1]
        SaveScreenshot(path, view, ImageResolution=[SUPERSAMPLE * r for r in RESOLUTION])
        if os.path.getsize(path) == 0:
            raise RuntimeError("empty frame %s (disk full?)" % path)
        print("frame %4d/%d  t = %.3f s  %.1f s" % (j, n_video - 1, sim_time, time.time() - start), flush=True)


if __name__ == "__main__":
    main()
