"""Linked Matplotlib views for the centered periodic cell in example_particle_apb."""
from itertools import product

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Circle, Patch
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np

from pyexadis_base import ExaDisNet


def particle_surface():
    """Project unit sphere directions onto x^4 + y^4 + z^4 = 1."""
    u, v = np.meshgrid(np.linspace(0, 2*np.pi, 49), np.linspace(0, np.pi, 25))
    xyz = np.array([np.cos(u)*np.sin(v), np.sin(u)*np.sin(v), np.cos(v)])
    return xyz / np.sum(xyz**4, axis=0)**0.25


def visible_segments(cell, net, shifts, half):
    """Split periodic segments at the faces so both views show the same line."""
    nodes = net.get_positions()
    ends = net.get_segs_data()["nodeids"]
    if not len(ends):
        return np.empty((0, 2, 3))
    first = np.asarray(cell.closest_image([0., 0., 0.], nodes[ends[:, 0]]))
    second = np.asarray(cell.closest_image(first, nodes[ends[:, 1]]))
    segments = np.stack((first, second), axis=1)
    # Only retain images whose bounding boxes intersect the primary cell.
    low, high = segments.min(axis=1), segments.max(axis=1)
    pieces = []
    for shift in shifts:
        keep = np.all((low + shift <= half) & (high + shift >= -half), axis=1)
        if keep.any():
            pieces.append(segments[keep] + shift)
    # Clip each straight segment at its entry and exit along the three axes.
    p, q = np.concatenate(pieces).transpose(1, 0, 2)
    d = q - p
    t = np.zeros((2, len(p), 3))
    np.divide(np.stack((-half, half))[:, None, :] - p, d, out=t, where=d != 0)
    enter = np.maximum(0, t.min(axis=0).max(axis=1))
    leave = np.minimum(1, np.where(d == 0, 1, t.max(axis=0)).min(axis=1))
    return np.stack((p + enter[:, None]*d, p + leave[:, None]*d), axis=1)[enter < leave]


# Unit vectors in the (1 -1 1) plane, with positive glide upward.
NORMAL = np.array([1., -1., 1.]) / np.sqrt(3)
GLIDE = np.array([1., 1., 0.]) / np.sqrt(2)
BASIS = np.stack((np.cross(GLIDE, NORMAL), GLIDE), axis=1)


def plane_segments(segments, shifts, bounds):
    """Unfold periodic copies onto the plane through the origin.

    The cube clips the line into pieces on x-y+z = kL. Translate both ends
    together by a cell vector that places the piece on the central plane.
    """
    if not len(segments):
        return np.empty((0, 2, 2))
    heights = segments[:, 0] @ NORMAL
    copies, pieces = np.nonzero(np.abs((shifts @ NORMAL)[:, None] + heights) < 1e-6)
    xy = (segments[pieces] + shifts[copies, None, :]) @ BASIS
    # Keep one full period along the edge line and one row of glide images.
    return xy[np.all((xy.min(axis=1) <= bounds) & (xy.max(axis=1) >= -bounds), axis=1)]


class ParticlePlot:
    """Draw static particle surfaces once, then update both lines on each frame."""

    def __init__(self, cell, particles, network, animate):
        self.animate = animate
        self.half = half = np.diag(cell.h)/2
        self.shifts = 2*half * np.array(list(product(*[
            (-1, 0, 1) if periodic else (0,) for periodic in cell.is_periodic()
        ])))
        self.fig = plt.figure(figsize=(14, 6.6))
        panels = self.fig.add_gridspec(1, 2, width_ratios=(1, 2.15), left=0.025,
                                       right=0.98, top=0.84, bottom=0.19, wspace=0.17)
        volume = self.fig.add_subplot(panels[0], projection="3d", computed_zorder=False)
        plane = self.fig.add_subplot(panels[1])
        self.title = self.fig.suptitle("", fontsize=15, weight="bold", y=0.96)
        limits = np.stack((-half, half), axis=1)
        volume.set(xlim=limits[0], ylim=limits[1], zlim=limits[2], xlabel="x [100] / b",
                   ylabel="y [010] / b", zlabel="z [001] / b", title="Periodic simulation cell")
        volume.set_box_aspect(half.copy())
        volume.view_init(elev=24, azim=-67)
        for axis, h in zip((volume.xaxis, volume.yaxis, volume.zaxis), half):
            axis.set_ticks([-h/2, 0, h/2])
            axis.pane.set_alpha(0.08)
        # Show a full line period L[1 -1 -2] and one row of periodic images.
        along = half[0] * np.sqrt(6)
        across = half[2] / np.sqrt(2)
        self.bounds = np.array([along, across])
        plane.set(xlim=(-along, along), ylim=(-across, across), aspect="equal",
                  xlabel=r"Along the initial line $[1\bar{1}\bar{2}]$  /  b",
                  ylabel="Glide [110]  /  b", title=r"Glide-plane section $(1\bar{1}1)$")
        surface = particle_surface()
        params = particles.make_params()
        edges = np.broadcast_to(params.edge_length, (params.num_particles,))
        for center, edge in zip(params.positions, edges):
            center = cell.closest_image([0., 0., 0.], center)
            for x, y, z in self.shifts + center:
                image = np.array([x, y, z])
                if np.all(abs(image) < half + edge/2):
                    xyz = surface * (edge/2) + image[:, None, None]
                    xyz[:, np.any(np.abs(xyz) > half[:, None, None], axis=0)] = np.nan
                    volume.plot_surface(*xyz, color="#efac55", linewidth=0, antialiased=False)
                # Both example sites are centered on periodic glide planes.
                # On x-y+z=0, x^4+y^4+z^4 = (x^2+y^2+z^2)^2 / 2.
                if abs(image @ NORMAL) < 1e-6:
                    plane.add_patch(Circle(image @ BASIS, 2**0.25 * edge/2,
                                           facecolor="#efb96b", edgecolor="#995517"))

        initial = visible_segments(cell, network.get_disnet(ExaDisNet), self.shifts, half)
        volume.add_collection(Line3DCollection(initial, colors="0.6", linewidths=1))
        start = plane_segments(initial, self.shifts, self.bounds)[0, 0, 1]
        plane.axhline(start, ls="--", color="0.6", label="Initial line")
        self.line3d = Line3DCollection([], colors="teal", linewidths=2.5, zorder=5)
        volume.add_collection(self.line3d)
        self.line = LineCollection([], colors="teal", linewidths=2.5, capstyle="round",
                                   label="Dislocation")
        plane.add_collection(self.line)
        section_key = Patch(facecolor="#efb96b", edgecolor="#995517", label="Particle section")
        self.fig.legend(handles=[section_key, plane.lines[0], self.line], loc="lower center",
                        ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.01))

    def plot_disnet(self, N, state=None, pause_seconds=None, **kwargs):
        if not plt.fignum_exists(self.fig.number):
            return
        net = N.get_disnet(ExaDisNet)
        segments = visible_segments(net.cell, net, self.shifts, self.half)
        self.line3d.set_segments(segments)
        self.line.set_segments(plane_segments(segments, self.shifts, self.bounds))
        if state is not None:
            self.title.set_text(f"FCC edge dislocation   |   Step {state['istep']}   |   "
                                f"{state.get('time', 0.) * 1e12:.1f} ps")
        if self.animate:
            plt.pause(pause_seconds or 0.01)
