# IRIS: a numerical album of fluid motion

IRIS collects the computations that reproduce, figure by figure, the flows of Van Dyke's *An Album of Fluid Motion*
(1982) with ADAM's FLUME solver: the inputs, the scripts that turn a run into plates and animations, and the plates
themselves. No photograph of the book is reproduced: a figure's window and its missing data are measured on the
llm-wiki's traces (the `fluid-motion-album` bundle), and the plates are the computation's own images.

## Layout

```
iris/
  scripts/            every script that makes an input or an output
  figures/fig-NNN/    one Album figure
    fig-NNN.md        the companion: the case, its decisions, the runs, the checks, how to reproduce it
    inputs/           FLUME inputs (and bodies) as run
    outputs/          plates, flow figures (JPEG) and animations; fig-NNN-plate.md the details of the plate
```

The images here are JPEG: the renderers write PNG, and `scripts/publish_outputs.py` converts them and moves the PNG
masters, with a copy of every other output, to the IRIS magazine's sources (IRIS-src, `cases/fig-NNN/`).
The run data (checkpoints, slices) are not kept here: each companion says where they are and how to regenerate them.
The FLUME documentation shows the same figures (`docs/applications/flume/album/`); its images in `docs/public/flume/`
are links into `figures/`.

## Scripts

| Script | Makes |
|---|---|
| `shadowgraph.py` | numerical shadowgraphs and schlieren from FLUME checkpoints (2-D or line of sight in 3-D), frames, GIFs |
| `make_fig241.py`, `fig241_oracle.py`, `fig241_check.sh` | fig. 241: the inputs, the checks, the runs |
| `make_album3d.py` | figs. 257–261: the inputs and the bodies (through `src/tests/flume/geometry/make_bodies.py`) |
| `album3d_oracle.py` | figs. 257–261: the checks against Taylor–Maccoll and the photographs' features |
| `album3d_extract.py` | figs. 257–261: the meridian fields and the line-of-sight images (shadowgraph, schlieren) of a checkpoint (runs where the data are) |
| `album3d_frames.py` | figs. 257–261: the animation's frames from the meridian slices (numpy only; runs where the slices are), `--check` against a checkpoint |
| `album3d_geometry.py` | figs. 257–261: the bodies' profiles, with or without their bases, and the photographs' windows |
| `album3d_render.py` | figs. 257–261: the plate, the flow figure, the split view (`--panels`: the field panels too) |
| `album3d_volume.py` | figs. 257–261: the 3-D views: $|\nabla\rho|$ of the last checkpoint and of the meridian slices pooled on a uniform grid (`extract`, `slices`: where the data are), rendered as volumes (`render`, with `album3d_volume_render.py`: pyvista, ffmpeg): the front and rear stills, the orbit, the transient of the revolved slices |
| `sphere_reference.py` | fig. 266: the body-fitted axisymmetric Euler solution of a sphere (`run`, a grid; `check`, the grids' convergence and the trace) the runs are checked against |
| `publish_outputs.py` | after a renderer: every PNG of a figure's outputs as a JPEG (quality 92), the PNG masters and the other outputs copied to IRIS-src's `cases/fig-NNN/` (a different file there is kept unless `--force`), the companion, the documentation page and its links naming the JPEG; `--check` (Pillow) |
| `make_fig256.py`, `fig256_oracle.py`, `fig256_render.py` | fig. 256: the inputs; the checks (`--history`: the standoff against time); the plate, the flow figure, the frames (`--dump` where the run is, numpy only) |
| `measure_trace.py` | a body's shape or its bow wave measured on a raster of the llm-wiki's trace (figs. 256, 261, 266) |

The Python scripts need numpy; the readers h5py; the renderers matplotlib (`exe/.regression-venv` has all three).

## Figures

| Figure | Flow | Status |
|---|---|---|
| [241](figures/fig-241/fig-241.md) | a plane shock diffracted by a wedge (2-D), Ms 1.3, 1.5, 2.0 | plates and an animation |
| [256](figures/fig-256/fig-256.md) | a 10° wedge-plate printed at Mach 1.32 (2-D, interferogram): computed at Mach 1.36, the Mach bracket's match | oracle passed but the mirror symmetry; plate, flow figure and a 75-frame animation |
| [257](figures/fig-257/fig-257.md) | a 22.5° cone on a sting at Mach 1.96, attached conical wave (3-D, schlieren) | oracle passed; plate and a 240-frame animation |
| [258](figures/fig-258/fig-258.md) | a 60° cone on a sting at Mach 1.96, detached bow wave (3-D, schlieren) | oracle passed; plate and a 240-frame animation |
| [259](figures/fig-259/fig-259.md) | a cone-cylinder at Mach 1.84 (3-D) | with its base and wake; oracle passed; plate and a 240-frame animation |
| [260](figures/fig-260/fig-260.md) | a concave-nosed body (shock-free forebody) at Mach 2.1 (3-D) | contour measured; oracle passed; plate and a 240-frame animation |
| [261](figures/fig-261/fig-261.md) | an ogive-cylinder at Mach 1.7 (3-D) | with its base and wake; oracle passed; plate and a 240-frame animation |
| [266](figures/fig-266/fig-266.md) | a sphere at Mach 1.53 (3-D, shadowgraph) | in preparation: the trace measured, the inviscid reference computed, no FLUME run yet |
