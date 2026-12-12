#!/usr/bin/env python3
"""Publish an IRIS figure's outputs: JPEG for ADAM's documentation, the PNG masters (and every other output) to IRIS-src.

For each figure (iris/figures/fig-NNN/outputs/):

  - every PNG becomes a JPEG next to it (quality --quality, 4:4:4 chroma, greyscale images as greyscale), the PNG is
    copied to IRIS-src's case folder (cases/fig-NNN/) and removed from ADAM;
  - every other output (MP4, GIF, frames.txt, plate.md) is copied to the same folder; in the text files the figure's
    JPEG names become PNG names, since IRIS-src holds the masters;
  - in ADAM, the figure's companion and notes (iris/figures/fig-NNN/), its documentation page
    (docs/applications/flume/album/fig-NNN.md) and iris/README.md name the JPEG, and the documentation's links
    (docs/public/flume/album-figNNN*) point to it.

A file IRIS-src already holds is never replaced by a different one without --force (the magazine's own README.md
is never touched): the conflict is reported and the run fails. Run it after a renderer has written new PNGs.

Usage: publish_outputs.py [FIG ...] [--iris-src DIR] [--quality Q] [--glob PATTERN] [--force] [--dry-run]
       publish_outputs.py [FIG ...] --check       (nothing written; exit 1 on a PNG left in ADAM, a missing or different
                                                    IRIS-src copy, a reference or link to a missing file)
FIG is 241 or fig-241 (default every figure with outputs). IRIS-src defaults to $IRIS_SRC, else ~/IRIS-src.
Needs Pillow (exe/.regression-venv has it).
"""

from __future__ import annotations

import argparse
import fnmatch
import os
import re
import sys
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
FIGURES = ROOT / "iris" / "figures"
DOCS_PAGES = ROOT / "docs" / "applications" / "flume" / "album"
DOCS_LINKS = ROOT / "docs" / "public" / "flume"
TEXT = {".md", ".txt"}


def figure_dirs(names: list[str]) -> list[Path]:
    """The figures' folders, from 241 / fig-241, or every one with outputs."""
    if not names:
        return sorted(d for d in FIGURES.glob("fig-*") if (d / "outputs").is_dir())
    out = []
    for n in names:
        d = FIGURES / (n if n.startswith("fig-") else f"fig-{n}")
        if not (d / "outputs").is_dir():
            sys.exit(f"publish_outputs: {d / 'outputs'} not found")
        out.append(d)
    return out


def to_jpeg(png: Path, jpg: Path, quality: int) -> None:
    """A PNG as a JPEG: alpha flattened on white, greyscale kept greyscale, no chroma subsampling."""
    im = Image.open(png)
    im.load()
    if im.mode in ("RGBA", "LA", "P"):
        im = im.convert("RGBA")
        bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
        im = Image.alpha_composite(bg, im)
    im = im.convert("RGB")
    r, g, b = im.split()
    if r.tobytes() == g.tobytes() == b.tobytes():
        im = r
    im.save(jpg, "JPEG", quality=quality, subsampling=0, optimize=True, progressive=True)


def as_master(data: bytes, fig: str) -> bytes:
    """A text output as IRIS-src keeps it: the figure's JPEG names as PNG names."""
    data = re.sub(rf"({fig}[A-Za-z0-9.\-]*)\.jpg".encode(), rb"\1.png", data)
    return re.sub(rb"`(-[A-Za-z0-9.\-]*)\.jpg`", rb"`\1.png`", data)


class Publisher:
    """One run over the figures; counts the problems."""

    def __init__(self, iris_src: Path, quality: int, pattern: str, force: bool, dry: bool):
        self.cases = iris_src / "cases"
        self.quality, self.pattern, self.force, self.dry = quality, pattern, force, dry
        self.problems = 0

    def say(self, msg: str) -> None:
        print(("(dry run) " if self.dry else "") + msg)

    def fail(self, msg: str) -> None:
        self.problems += 1
        print(f"PROBLEM: {msg}")

    def sync(self, data: bytes, dst: Path) -> None:
        """Copy to IRIS-src: a new file, or the same; a different one only with --force."""
        if dst.name == "README.md":
            return
        if dst.is_file():
            if dst.read_bytes() == data:
                return
            if not self.force:
                self.fail(f"{dst} differs from ADAM's (kept; --force replaces it)")
                return
        self.say(f"  -> {dst}")
        if not self.dry:
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(data)

    def publish(self, fig_dir: Path) -> None:
        fig = fig_dir.name
        out = fig_dir / "outputs"
        dst = self.cases / fig
        print(f"{fig}: {out.relative_to(ROOT)} -> {dst}")
        for f in sorted(p for p in out.iterdir() if p.is_file() and fnmatch.fnmatch(p.name, self.pattern)):
            if f.suffix.lower() == ".png":
                jpg = f.with_suffix(".jpg")
                self.say(f"  {f.name} -> {jpg.name}")
                if not self.dry:
                    to_jpeg(f, jpg, self.quality)
                before = self.problems
                self.sync(f.read_bytes(), dst / f.name)
                if self.problems == before and not self.dry:
                    f.unlink()
            elif f.suffix.lower() == ".jpg":
                continue
            else:
                data = f.read_bytes()
                self.sync(as_master(data, fig) if f.suffix in TEXT else data, dst / f.name)
        self.references(fig_dir, write=True)

    def texts(self, fig_dir: Path) -> list[Path]:
        """ADAM's text files that may name the figure's outputs."""
        fig = fig_dir.name
        files = sorted(fig_dir.glob("*.md")) + sorted((fig_dir / "outputs").glob("*.md"))
        files += [p for p in (DOCS_PAGES / f"{fig}.md", ROOT / "iris" / "README.md") if p.is_file()]
        return files

    def references(self, fig_dir: Path, write: bool) -> None:
        """Name the JPEGs in ADAM's texts and point the documentation's links to them; report what is left dangling."""
        fig = fig_dir.name
        out = fig_dir / "outputs"
        jpgs = {p.stem for p in out.glob("*.jpg")}
        tag = "album-" + fig.replace("-", "")
        for link in sorted(DOCS_LINKS.glob(f"{tag}*")):
            if not link.is_symlink():
                continue
            target = Path(os.readlink(link))
            if target.suffix == ".png" and target.stem in jpgs:
                new = link.with_suffix(".jpg")
                if write:
                    self.say(f"  link {link.name} -> {new.name}")
                    if not self.dry:
                        link.unlink()
                        new.symlink_to(target.with_suffix(".jpg"))
                    self.rename_refs(link.name, new.name)
                else:
                    self.fail(f"{link.relative_to(ROOT)} still points to the PNG")
            elif not (link.parent / target).exists():
                self.fail(f"{link.relative_to(ROOT)} -> {target}: missing")
        for t in self.texts(fig_dir):
            s = t.read_text()
            new = re.sub(rf"\b({fig}[A-Za-z0-9.\-]*)\.png\b", lambda m: m.group(1) + (".jpg" if m.group(1) in jpgs else ".png"),
                         s)
            # the companions' shorthand for a sibling: `outputs/fig-NNN-a.png`, `-b.png` (a JPEG whose name ends so)
            new = re.sub(r"`(-[A-Za-z0-9.\-]*)\.png`", lambda m: f"`{m.group(1)}{'.jpg' if any(j.endswith(m.group(1)) for j in jpgs) else '.png'}`",
                         new)
            if new != s:
                if write:
                    self.say(f"  {t.relative_to(ROOT)}: PNG names -> JPEG")
                    if not self.dry:
                        t.write_text(new)
                else:
                    self.fail(f"{t.relative_to(ROOT)} names a PNG that is now a JPEG")
            for m in re.finditer(rf"/flume/({tag}[A-Za-z0-9.\-]*\.(?:png|jpg|gif|mp4))", new):
                if not (DOCS_LINKS / m.group(1)).exists() and not self.dry:
                    self.fail(f"{t.relative_to(ROOT)}: /flume/{m.group(1)} missing")

    def rename_refs(self, old: str, new: str) -> None:
        """A documentation link's new name in the album pages."""
        for page in sorted(DOCS_PAGES.glob("*.md")):
            s = page.read_text()
            if f"/flume/{old}" in s:
                self.say(f"  {page.relative_to(ROOT)}: /flume/{old} -> /flume/{new}")
                if not self.dry:
                    page.write_text(s.replace(f"/flume/{old}", f"/flume/{new}"))

    def check(self, fig_dir: Path) -> None:
        fig = fig_dir.name
        out = fig_dir / "outputs"
        dst = self.cases / fig
        n = 0
        for f in sorted(p for p in out.iterdir() if p.is_file() and fnmatch.fnmatch(p.name, self.pattern)):
            n += 1
            if f.suffix.lower() == ".png":
                self.fail(f"{f.relative_to(ROOT)}: a PNG left in ADAM")
            elif f.suffix.lower() == ".jpg":
                master = dst / f.with_suffix(".png").name
                if not master.is_file():
                    self.fail(f"{master}: the PNG master is missing")
                elif Image.open(master).size != Image.open(f).size:
                    self.fail(f"{master}: size {Image.open(master).size} against the JPEG's {Image.open(f).size}")
            else:
                data = f.read_bytes()
                want = as_master(data, fig) if f.suffix in TEXT else data
                if not (dst / f.name).is_file() or (dst / f.name).read_bytes() != want:
                    self.fail(f"{dst / f.name}: missing or different from ADAM's")
        self.references(fig_dir, write=False)
        print(f"{fig}: {n} outputs checked")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("figures", nargs="*", help="241 or fig-241 (default every figure with outputs)")
    ap.add_argument("--iris-src", type=Path, default=Path(os.environ.get("IRIS_SRC", Path.home() / "IRIS-src")))
    ap.add_argument("--quality", type=int, default=92, help="JPEG quality (default 92)")
    ap.add_argument("--glob", default="*", help="only the outputs matching this pattern (default all)")
    ap.add_argument("--force", action="store_true", help="replace IRIS-src files that differ from ADAM's")
    ap.add_argument("--dry-run", action="store_true", help="say what would be done, write nothing")
    ap.add_argument("--check", action="store_true", help="write nothing; fail on anything not published")
    a = ap.parse_args()
    if not (a.iris_src / "cases").is_dir():
        sys.exit(f"publish_outputs: {a.iris_src / 'cases'} not found (--iris-src, $IRIS_SRC)")
    pub = Publisher(a.iris_src, a.quality, a.glob, a.force, a.dry_run or a.check)
    for d in figure_dirs(a.figures):
        pub.check(d) if a.check else pub.publish(d)
    print(f"publish_outputs: {pub.problems} problem(s)")
    return 1 if pub.problems else 0


if __name__ == "__main__":
    sys.exit(main())
