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
    outputs/          plates, flow figures and animations; fig-NNN-plate.md the details of the plate
```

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
| `measure_trace.py` | a body's shape measured on a raster of the llm-wiki's trace (fig. 261, decision D7) |

The Python scripts need numpy; the readers h5py; the renderers matplotlib (`exe/.regression-venv` has all three).

## Figures

| Figure | Flow | Status |
|---|---|---|
| [241](figures/fig-241/fig-241.md) | a plane shock diffracted by a wedge (2-D), Ms 1.3, 1.5, 2.0 | plates and an animation |
| [257](figures/fig-257/fig-257.md) | a 22.5° cone on a sting at Mach 1.96, attached conical wave (3-D, schlieren) | prepared: body, inputs, oracle; level-3 smoke run (oracle passed), temporary figures of it; production not run |
| [258](figures/fig-258/fig-258.md) | a 60° cone on a sting at Mach 1.96, detached bow wave (3-D, schlieren) | prepared: body, inputs, oracle; level-5 start-up checked; production not run |
| [259](figures/fig-259/fig-259.md) | a cone-cylinder at Mach 1.84 (3-D) | with its base and wake; oracle passed; plate and a 240-frame animation |
| [260](figures/fig-260/fig-260.md) | a concave-nosed body (shock-free forebody) at Mach 2.1 (3-D) | contour measured; oracle written; production run in progress (SpaceHPC, 4 H100); temporary figures of its checkpoint 8000 ($t$ = 4.59) |
| [261](figures/fig-261/fig-261.md) | an ogive-cylinder at Mach 1.7 (3-D) | with its base and wake; oracle passed; plate and a 240-frame animation |
