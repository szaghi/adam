"""The render stage of album3d_volume.py (pyvista + VTK, ffmpeg): stills, the orbit, the transients (revolved slices).

The volume (album3d_volume.py's docstring): |grad rho| of a quarter domain, the immersed boundary's skin removed, blurred
by 0.65 cells, normalised by the 99.8th percentile of the reference (the last checkpoint, or the last slice frame), log
scaled, 8 bits, faded out over the box's last 0.6 calibre, mirrored to the full revolution. The bow shock's band: in the
meridian plane of the reference, for each x the outermost radius where |grad rho| exceeds 12 % of the reference's scale
(never closer than 0.15 to the body), median-filtered along x; the band +-0.3 around it. The view: magma on white,
opacity ramp 0.42 .. 1 (0 .. 0.08 .. 0.5) plus five bands of 0.75 at 0.5 .. 0.9 (width 0.012), soft shading, the STL
body opaque, the bow band opened by a 90 deg wedge centred on the camera's azimuth about the axis.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

import album3d_geometry as geo
from album3d_volume import VOL

K_LOG = 20.0
BANDS = (0.50, 0.60, 0.70, 0.80, 0.90)
FADE = 0.6
WHITE = dict(bg="white", body="#5a5a5a")
VIDEO = (1280, 720)  # the videos' frame: ~60 % of 1600 x 900 in bytes, the Album's MP4s stay a few MB


def blur(a, sigma):
    """Separable Gaussian blur (numpy), edge padding."""
    rad = int(3 * sigma) + 1
    k = np.exp(-0.5 * (np.arange(-rad, rad + 1) / sigma) ** 2)
    k /= k.sum()
    for ax in range(3):
        pad = [(0, 0)] * 3
        pad[ax] = (rad, rad)
        q = np.pad(a, pad, mode="edge")
        a = sum(k[j] * np.take(q, range(j, j + a.shape[ax]), axis=ax) for j in range(2 * rad + 1))
    return a.astype(np.float32)


class Field:
    """The grid of a case's box and the volume of one state."""

    def __init__(self, case: str, lo, s: float, shape):
        self.case, self.lo, self.s = case, np.asarray(lo, float), float(s)
        self.nx, self.ny, self.nz = shape
        self.x = self.lo[0] + (np.arange(self.nx) + 0.5) * s
        self.y = (np.arange(self.ny) + 0.5) * s
        self.yy = np.concatenate([-self.y[::-1], self.y])
        self.rb = geo.radius(case, VOL[case]["base"], self.x)
        self.R = np.hypot(self.y[:, None], self.y[None, :])  # quarter (y, z)
        self.R2 = np.hypot(self.yy[:, None], self.yy[None, :])  # full (y, z)
        self.TH = np.arctan2(self.yy[None, :], self.yy[:, None])  # full [j(y), k(z)] -> atan2(z, y)
        x1 = VOL[case]["x"][1]
        self.fade = np.where(self.x > x1 - FADE, 0.5 * (1 + np.cos(np.pi * np.clip((self.x - x1 + FADE) / FADE, 0, 1))),
                             1.0)

    def clean(self, g):
        """The immersed boundary's stair-stepped skin removed (2.5 cells around the body), then the blur."""
        g = g.astype(np.float32)
        for i in np.nonzero(self.rb > 0)[0]:
            g[i][self.R < self.rb[i] + 2.5 * self.s] = 0.0
        return blur(g, 0.65)

    def u8(self, g, gmax):
        """The 8-bit full volume of a cleaned quarter field."""
        v = np.log1p(K_LOG * np.clip(g / gmax, 0, 1)) / np.log1p(K_LOG) * self.fade[:, None, None]
        v = np.round(255.0 * v).astype(np.uint8)
        v = np.concatenate([v[:, ::-1, :], v], axis=1)
        return np.concatenate([v[:, :, ::-1], v], axis=2)

    def bow_band(self, g, gmax, width=0.3):
        """The bow shock's band (full volume, flattened x fastest): around the outermost strong sheet of the meridian
        plane."""
        col = g[:, :, 0]
        rout = np.full(self.nx, np.nan)
        for i in range(self.nx):
            ok = np.nonzero((col[i] > 0.12 * gmax) & (self.y > self.rb[i] + 0.15))[0]
            if ok.size:
                rout[i] = self.y[ok[-1]]
        good = np.isfinite(rout)
        med = rout.copy()
        for i in np.nonzero(good)[0]:  # a 7-column median along x: a stray blob does not move the band
            w = rout[max(0, i - 3): i + 4]
            med[i] = np.nanmedian(w)
        band = np.abs(self.R2[None, :, :] - med[:, None, None]) < width
        band[~good] = False
        return band.ravel(order="F")


class Scene:
    """One plotter, the volume updated in place, the wedge cut on the bow band towards each camera."""

    def __init__(self, field: Field, body: Path, win, samples, style=WHITE):
        import pyvista as pv
        import vtk

        pv.OFF_SCREEN = True
        self.f = field
        shape = (field.nx, 2 * field.ny, 2 * field.nz)
        self.grid = pv.ImageData(dimensions=shape, spacing=(field.s,) * 3,
                                 origin=(field.x[0], field.yy[0], field.yy[0]))
        self.grid.point_data["s"] = np.zeros(int(np.prod(shape)), np.uint8)
        self.arr = self.grid.point_data["s"]
        self.base = None
        self.band = None
        self.th = field.TH.T.ravel()  # j + ny k order of the (y, z) plane, x fastest overall
        self.pl = pv.Plotter(off_screen=True, window_size=win)
        self.pl.set_background(style["bg"])
        vol = self.pl.add_volume(self.grid, scalars="s", cmap="magma", clim=(0, 255), opacity="linear", shade=False,
                                 mapper="smart", show_scalar_bar=False)
        pwf = vtk.vtkPiecewiseFunction()  # pyvista's array opacity draws nothing in this VTK build: VTK's directly
        xs = np.linspace(0.0, 1.0, 1024)
        op = np.interp(xs, [0.0, 0.42, 0.72, 1.0], [0.0, 0.0, 0.08, 0.5])
        for c in BANDS:
            op = np.maximum(op, 0.75 * np.exp(-0.5 * ((xs - c) / 0.012) ** 2))
        for a, b in zip(xs, op):
            pwf.AddPoint(255.0 * a, float(b))
        p = vol.prop
        p.SetScalarOpacity(pwf)
        p.SetScalarOpacityUnitDistance(0.06)
        p.SetInterpolationTypeToLinear()
        p.ShadeOn()
        p.SetAmbient(0.5)
        p.SetDiffuse(0.55)
        p.SetSpecular(0.12)
        p.SetSpecularPower(20.0)
        vol.mapper.SetAutoAdjustSampleDistances(False)
        vol.mapper.SetSampleDistance(samples * field.s)
        vol.mapper.SetUseJittering(True)
        self.pl.add_mesh(pv.read(body), color=style["body"], specular=0.4)
        self.first = True

    def state(self, u8, band):
        """A new state: its volume and its bow band."""
        self.base = u8.ravel(order="F")
        self.band = band

    def shot(self, out: Path, cam, focal, view):
        """One image from a camera: the wedge cut on the bow band, centred on the camera's azimuth about the axis."""
        cam = np.asarray(cam, float)
        psi = np.arctan2(cam[2], cam[1])
        wedge = np.abs(np.angle(np.exp(1j * (self.th - psi)))) < np.radians(45.0)
        self.arr[:] = self.base
        self.arr[np.repeat(wedge, self.f.nx) & self.band] = 0
        self.grid.Modified()
        for _ in range(2 if self.first else 1):  # the first render resets the camera: render, then set it again
            self.pl.camera_position = [tuple(cam), tuple(focal), (0, 0, 1)]
            self.pl.camera.view_angle = view
            self.pl.render()
        self.first = False
        self.pl.screenshot(str(out))

    def close(self):
        self.pl.close()


def cameras(case: str):
    """The front and rear cameras (position, focal point, view angle), scaled with the box (fig. 259's set)."""
    x0, x1 = VOL[case]["x"]
    L = x1 - x0
    c = np.array([x0 + 0.47 * L, 0.0, 0.0])
    k = L / 6.8
    return {"front": (c + k * np.array([-9.0, -8.5, 3.6]), c, 30.0),
            "rear": (c + k * np.array([8.3, -7.5, 4.0]) + np.array([0.2 * k, 0, 0]), c + np.array([0.2 * k, 0, 0]),
                     26.0)}


def encode(frames: Path, out: Path, rate_in: float, crf: int = 28):
    """frames/f%04d.png -> an H.264 MP4 at 24 fps (rate_in < 24 holds each image)."""
    subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-framerate", f"{rate_in}", "-i", str(frames / "f%04d.png"),
                    "-r", "24", "-c:v", "libx264", "-preset", "slow", "-pix_fmt", "yuv420p", "-crf", str(crf),
                    "-movflags", "+faststart", str(out)], check=True)
    print(f"{out.name}: {out.stat().st_size / 1e6:.1f} MB", flush=True)


def render(a) -> int:
    """The render command."""
    case, num = a.case, a.case[3:]
    body = a.body or Path(__file__).resolve().parents[1] / "figures" / f"fig-{num}" / "inputs" / "body.stl"
    a.outdir.mkdir(parents=True, exist_ok=True)
    cams = cameras(case)
    files = sorted(a.data.glob(f"{case}-g-*.npz"))
    if a.stills or a.orbit:
        last = np.load(files[-1])
        f = Field(case, last["lo"], float(last["s"]), last["g"].shape)
        gl = f.clean(last["g"])
        gmax = float(np.percentile(gl[gl > 0], 99.8))
        band = f.bow_band(gl, gmax)
        u8 = f.u8(gl, gmax)
        print(f"{case}: grid {last['g'].shape}, step {int(last['step'])}, t {float(last['time']):.4f}, "
              f"gmax {gmax:.3f}", flush=True)
    if a.stills:
        win, smp = ((2700, 1560), 0.25) if a.hq else ((1900, 1100), 0.5)
        sc = Scene(f, body, win, smp)
        sc.state(u8, band)
        for v in ("front", "rear"):
            cam, foc, ang = cams[v]
            sc.shot(a.outdir / f"fig-{num}-3d-{v}.png", cam, foc, ang)
            print(f"fig-{num}-3d-{v}.png", flush=True)
        sc.close()
    if a.orbit:
        fr = Path(tempfile.mkdtemp(prefix=f"orbit-{num}-"))  # the frames: a temporary directory, not the outputs
        sc = Scene(f, body, VIDEO, 0.5)
        sc.state(u8, band)
        cam0, foc, ang = cams["rear"]
        rel = cam0 - foc
        rad, phi0 = float(np.hypot(rel[0], rel[1])), float(np.arctan2(rel[1], rel[0]))
        for k in range(240):
            phi = phi0 + 2 * np.pi * k / 240
            sc.shot(fr / f"f{k:04d}.png", foc + np.array([rad * np.cos(phi), rad * np.sin(phi), rel[2]]), foc, ang)
        sc.close()
        encode(fr, a.outdir / f"fig-{num}-3d-orbit.mp4", 24)
        shutil.rmtree(fr)
    views = ("front", "rear")
    if a.transient_axi:  # the slices revolved: cleaned in the meridian plane (cheap), then revolved, both views
        d = np.load(a.data / f"{case}-slices.npz")
        g2 = d["g"]
        nxa, nra = g2.shape[1], g2.shape[2]
        fa = Field(case, d["lo"], float(d["s"]), (nxa, nra, nra))
        rq = np.clip(fa.R / fa.s - 0.5, 0.0, nra - 1.0)  # linear in r: nearest-index rings would stripe the sheets
        r0 = np.floor(rq).astype(int)
        r1 = np.minimum(r0 + 1, nra - 1)
        wr = (rq - r0).astype(np.float32)
        rr = fa.y[None, :]

        def revolve(m2):
            return m2[:, r0] * (1.0 - wr) + m2[:, r1] * wr

        def clean2(m):
            m = m.astype(np.float32)
            m[(rr < fa.rb[:, None] + 2.5 * fa.s) & (fa.rb[:, None] > 0)] = 0.0  # the skin, in (x, r)
            return blur(m[:, :, None], 0.65)[:, :, 0]

        ga = revolve(clean2(g2[-1]))
        gmax_a = float(np.percentile(ga[ga > 0], 99.8))
        band_a = fa.bow_band(ga, gmax_a)
        frs = {v: Path(tempfile.mkdtemp(prefix=f"axi-{num}-{v}-")) for v in views}
        scs = {v: Scene(fa, body, VIDEO, 0.5) for v in views}
        for k in range(g2.shape[0]):
            u = fa.u8(revolve(clean2(g2[k])), gmax_a)
            for v in views:
                scs[v].state(u, band_a)
                scs[v].shot(frs[v] / f"f{k:04d}.png", *cams[v])
            if k % 20 == 0:
                print(f"transient axi: {k + 1} / {g2.shape[0]}", flush=True)
        for v in views:
            scs[v].close()
            encode(frs[v], a.outdir / f"fig-{num}-3d-axi-{v}.mp4", 24)
            shutil.rmtree(frs[v])
    return 0
