#!/usr/bin/env python3
"""Check that no Runge-Kutta combination is written in ADAM's sources: the time integrators are SELAH's (#132, 6.2).

Why this script exists: M7 (#132) moved every time integrator ADAM ran onto SELAH and deleted ADAM's own (rk_object,
rk_fnl_object and its kernels, the NVF and GMP twins, PRISM's boundary clone). A Runge-Kutta stage or update written
again in src/app or src/lib would be a second source of truth beside SELAH's tableaux, drifting from them as the old
ones did (#128). This check stops one from coming back unnoticed, as SELAH's scripts/check_separation.py does for the
space operators in GIDEON and SETH. A finding is an assignment that

- multiplies the time step by a stage coefficient: dt * alph(...), beta(s) * dt, ... (alph, beta, gamm, the Butcher
  arrays; ark, brk, crk, the low-storage ones; ssa, ssb, the splitting ones; any of them as a device copy, *_gpu),
- multiplies the time step by any array element indexed first by a stage (dt * c(r), b(s) * dt, dt*s_coeffs(s,ss):
  a tableau row under another name, #134 D3),
- applies a literal fraction or multiple to the time step (0.5 * dt, dt / 2, 2 * dt: a half kick, a Strang
  sub-step, a leapfrog step),
- reads the stepper's tableau directly (%st%bt) outside the adapter (adam_stepper_object), or
- writes an SSP-RK3 stage or the classic RK4 sum with literal coefficients (0.75 u + 0.25 ..., u/3 + 2/3 ...,
  k1 + 2 k2 + 2 k3 + k4).

The patterns are regular expressions, not a Fortran parser: a statement is the joined continuation lines, comments
cut; the sources are the .F90 and .INC files of src/app and src/lib (the archived apps excluded).

Two tables can keep a matching statement from being a finding, and they mean different things (#134 D7):
- EXEMPT: a statement that is not time integration although it matches (a physics expression with a dt in it), by file
  name and a pattern, with the reason. An exemption must keep matching a statement of its file: one that matches
  nothing is stale and fails the check, so an exemption cannot outlive the code it describes.
- WAIVERS: time integration still written in ADAM, pending the issue that moves it to SELAH. It must stay empty since
  #134 (every update rule is SELAH's): a non-empty WAIVERS fails the check.
`--self-test` plants each kind in a scratch file and checks that the rule catches it, that a plain dt product (a
CFL, a flux) does not, that an exemption hides only what it matches and fails when stale, and that a waiver fails.

`--docs` checks the documentation instead (#134 2.3): a line of docs/**/*.md (docs/api/ and node_modules/ apart) that
names one of ADAM's deleted integrators (DELETED) is a finding unless that line or the next one says the name is gone
(GONE: "deleted", "former", "removed", "moved to SELAH", ...), so no page describes a deleted integrator as present.
With --self-test it plants a stale line (caught) and a historical one (passed).

Usage: python3 scripts/check_time_separation.py [--root DIR] [--docs] [--self-test]     (exit status 1 on a finding)
"""

from __future__ import annotations

import argparse
import re
import sys
import tempfile
from pathlib import Path

COEFF = r'(?:\w+%)?(?:alph|beta|gamm|ark|brk|crk|ssa|ssb)(?:_gpu)?\s*\('
STAGE = re.compile(r'\bdt\w*\s*\*\s*' + COEFF + r'|' + COEFF + r'[^()]*\)\s*\*\s*dt\b', re.IGNORECASE)
DT = r'(?:\w+%)*dt\b'
STAGE_INDEXED = r'[\w%]+\s*\(\s*(?:s|ss|r|stage|istage)\s*[,)]'
STAGE_ROW = re.compile(DT + r'\s*\*\s*' + STAGE_INDEXED + r'|' + STAGE_INDEXED + r'[^=]*?\*\s*' + DT, re.IGNORECASE)
SPLIT = re.compile(r'\b(?:0\.5|2\.?|2\.0)\w*\s*\*\s*' + DT + r'|' + DT + r'\s*\*\s*0\.5\w*\b|' + DT + r'\s*/\s*2(?:\.\w*)?\b', re.IGNORECASE)
TABLEAU = re.compile(r'%st%bt\b', re.IGNORECASE)
ADAPTER = 'adam_stepper_object.F90'  # the one file that may read the stepper's tableau
RK3 = re.compile(r'0\.75_R\w*\s*\*.*0\.25_R\w*|/\s*3\._R\w*\s*\+\s*2\._R\w*\s*/\s*3\._R\w*', re.IGNORECASE)
RK4 = re.compile(r'\bk1\b\s*\+\s*2\w*\s*\*\s*k2\b', re.IGNORECASE)

# file name -> [(pattern an exempt statement matches, why it is not time integration)]; each must keep matching
_LIM = ("the positivity limiter's gravity work rho g . (u + g h/2) of one forward-Euler step h, the stage's "
        "(SELAH's stage_euler_fraction, #134 D4): the exact work of a constant-g kick over h, not a split")
_T0 = 'the PIC t0 centring drift x -+ dt/2 v builds J(t0) from the initial particles; it advances no state'
_MON = ("the conservation monitors of the solids (#178 5.1) sum a stage's wall and domain-face mass fluxes with the "
        "stepper's own weight (stage_weight, SELAH's) times dt, the mass the flux difference applies: a diagnostic, "
        "it advances no state")
EXEMPT: dict[str, list[tuple[str, str]]] = {
    'adam_prism_cpu_object.F90': [(r'q_pic_(minus|plus)|0\.5_R8P\s*\*\s*self%time%dt\s*\*\s*self%q_pic', _T0)],
    'adam_prism_fnl_pic_conserving_object.F90': [(r'half_dt|0\.5_R8P\s*\*\s*dt', _T0)],
    'adam_flume_cpu_positivity_kernels_agnostic.INC': [(r'0\.5_R8P\s*\*\s*dt\s*\*\s*q', _LIM)],
    'adam_flume_fnl_positivity_kernels_agnostic.INC': [(r'0\.5_R8P\s*\*\s*dt\s*\*\s*q', _LIM)],
    'adam_flume_cpu_object.F90': [(r'w\s*=\s*self%ts%stage_weight\(s\)\s*\*\s*self%time%dt', _MON)],
    'adam_flume_fnl_object.F90': [(r'w\s*=\s*self%ts%stage_weight\(s\)\s*\*\s*self%time%dt', _MON)],
}
# file name -> [(pattern, the issue that moves the statement to SELAH)]: must stay empty (#134 D7)
WAIVERS: dict[str, list[tuple[str, str]]] = {}


def statements(path: Path):
    """(line number, statement) of a Fortran source, continuation lines joined, comments cut."""
    buf, start = '', 0
    for n, raw in enumerate(path.read_text(errors='replace').splitlines(), 1):
        code = raw.split('!')[0].rstrip()
        if not buf:
            start = n
        if code.endswith('&'):
            buf += code[:-1] + ' '
            continue
        stmt = (buf + code.lstrip('& ')).strip()
        buf = ''
        for part in stmt.split(';'):
            if part.strip():
                yield start, part.strip()


def matching(table: dict[str, list[tuple[str, str]]], path: Path, stmt: str) -> list[str]:
    """The patterns of `table` for this file that the statement matches."""
    return [p for p, _ in table.get(path.name, []) if re.search(p, stmt)]


def combinations(path: Path, exempt: dict | None = None, used: set | None = None) -> list[str]:
    """The findings of one file; the (file name, pattern) of each exemption that hid one are added to `used`."""
    exempt = EXEMPT if exempt is None else exempt
    out = []
    for n, s in statements(path):
        tableau = TABLEAU.search(s) and path.name != ADAPTER
        if not tableau and ('=' not in s or re.match(r'(?i)(do|if|call|where)\b', s)):
            continue
        rhs = s.split('=', 1)[1] if '=' in s else s
        kind = ('tableau read' if tableau else
                'Runge-Kutta combination' if STAGE.search(rhs) or RK3.search(rhs) or RK4.search(rhs) else
                'stage-row combination' if STAGE_ROW.search(rhs) else
                'splitting fraction' if SPLIT.search(rhs) else '')
        if not kind:
            continue
        hits = matching(exempt, path, s)
        if hits:
            if used is not None:
                used.update((path.name, p) for p in hits)
            continue
        out.append(f'{path}:{n}: {kind}: {s[:110]}')
    return out


def stale(exempt: dict, used: set) -> list[str]:
    """The exemptions that hid no statement: their code moved or changed, so they no longer describe it."""
    return [f'stale exemption: {name}: {p}' for name, pats in exempt.items() for p, _ in pats if (name, p) not in used]


def waivers(table: dict) -> list[str]:
    """Every waiver is an error since #134 D7: time integration is SELAH's, an exemption needs a non-integration reason."""
    return [f'waiver not allowed (#134 D7): {name}: {p} ({why})' for name, pats in table.items() for p, why in pats]


ARCHIVED = ('nasto', 'chase', 'ascot')  # archived apps, not maintained

# ADAM's deleted integrators and their storage (#132 phase 6, #134 1.1): a page may name them only as gone
DELETED = re.compile(r'\b(?:adam_rk_object|adam_fnl_rk_object|rk%q_rk|q_rk|integrate_rk_\w*_dev|adam_leapfrog_object|'
                     r'adam_blanes_moan_object|adam_cfm_object|rk_pic_object|rk_pml_object|masked_copy)\b')
GONE = re.compile(r'delet|former|removed|moved to SELAH|no longer|was ADAM|were ADAM|retired', re.IGNORECASE)


def doc_findings(path: Path) -> list[str]:
    """Lines of one page that name a deleted integrator without saying, on that line or the next, that it is gone."""
    lines = path.read_text(errors='replace').splitlines()
    out = []
    for n, line in enumerate(lines):
        if DELETED.search(line) and not GONE.search(line + ' ' + (lines[n + 1] if n + 1 < len(lines) else '')):
            out.append(f'{path}:{n + 1}: deleted integrator named as present: {line.strip()[:110]}')
    return out


def doc_pages(root: Path) -> list[Path]:
    return sorted(p for p in (root / 'docs').rglob('*.md')
                  if not {'api', 'node_modules', '.vitepress'} & set(p.relative_to(root / 'docs').parts))


def docs_self_test() -> int:
    """A stale line is caught; a historical line (same line or the next says it is gone) and a plain line pass."""
    cases = {
        'stale.md': ('The seam fill reads `rk%q_rk(:,...,k)` of the active stage.\n', 1),
        'gone.md': ('ADAM\'s `adam_rk_object` was deleted in phase 6 of #132.\n', 0),
        'next.md': ('ADAM\'s own integrators (`adam_leapfrog_object`, `adam_cfm_object`)\nwere deleted (#134).\n', 0),
        'plain.md': ('The stage state is SELAH\'s `stage_state()`; `q_rk_gpu` is not a deleted name.\n', 0),
    }
    bad = 0
    with tempfile.TemporaryDirectory() as d:
        for name, (text, expect) in cases.items():
            p = Path(d) / name
            p.write_text(text)
            got = len(doc_findings(p))
            bad += got != expect
            print(f'docs self-test {name:10s} {got} (expected {expect}): {"ok" if got == expect else "FAIL"}')
    return 1 if bad else 0


def sources(root: Path) -> list[Path]:
    return sorted(p for d in ('src/app', 'src/lib') for p in (root / d).rglob('*')
                  if p.suffix in ('.F90', '.f90', '.INC') and not set(ARCHIVED) & set(p.parts))


def self_test() -> int:
    """Plant each kind of combination in scratch files: each must be caught, a plain dt product must not."""
    planted = {
        'stage.F90': ('      q_rk(v,i,j,k,b,s) = q_rk(v,i,j,k,b,s) + dt * alph(s,ss) * q_rk(v,i,j,k,b,ss)\n', 1),
        'update.F90': ('      q(v,i,j,k,b) = q(v,i,j,k,b) + &\n                     beta_gpu(s) * dt * dq(v,i,j,k,b)\n', 1),
        'lowstorage.F90': ('      q = self%ark(s) * q0 + self%brk(s) * q + self%crk(s) * dt * dq\n', 1),
        'rk3.F90': ('      u2 = 0.75_R8P*u + 0.25_R8P*(u1 + dt*r)\n', 1),
        'rk4.F90': ('      u = u + dt*(k1 + 2*k2 + 2*k3 + k4)/6\n', 1),
        'row.F90': ('      q_next(v,p) = q_next(v,p) + self%time%dt * coeff(r) * k_stages(v,p,r)\n', 1),
        'kick.F90': ('      v = v + 0.5_R8P * dt * a\n', 1),
        'leapfrog.F90': ('      q_new(v,i) = q_old(v,i) + 2._R8P * dt * dq(v,i)\n', 1),
        'tableau.F90': ('      alph = ts%st%bt%a\n', 1),
        'cfl.F90': ('      dt = cfl * dx / (abs(u) + c)\n      flux = dt * f(v,i) / dx\n      x(i) = x0 + dt * v(i)\n', 0),
    }
    bad = 0

    def report(label: str, got: int, expect: int) -> None:
        nonlocal bad
        ok = got == expect
        bad += not ok
        print(f'self-test {label:28s} {got} (expected {expect}): {"ok" if ok else "FAIL"}')

    with tempfile.TemporaryDirectory() as d:
        for name, (src, expect) in planted.items():
            p = Path(d) / name
            p.write_text('program p\n' + src + 'endprogram p\n')
            report(f'{name} findings', len(combinations(p, exempt={})), expect)
        # a formerly waived statement (the t0 drift) with no exemption for its file is a finding
        p = Path(d) / 'drift.F90'
        p.write_text('program p\n      x_minus(:) = x(:) - 0.5_R8P * dt * v(:)\n      y = 2 * z\nendprogram p\n')
        report('drift.F90 unexempted', len(combinations(p, exempt={})), 1)
        # an exemption hides what it matches, and only that
        ex = {'drift.F90': [(r'x_minus', 'the drift')]}
        used: set = set()
        report('drift.F90 exempted', len(combinations(p, exempt=ex, used=used)), 0)
        report('drift.F90 exemption stale', len(stale(ex, used)), 0)
        # an exemption that matches no statement is stale
        ex = {'drift.F90': [(r'x_plus', 'moved away')]}
        used = set()
        report('drift.F90 stale findings', len(combinations(p, exempt=ex, used=used)), 1)
        report('drift.F90 stale exemption', len(stale(ex, used)), 1)
        # any waiver fails
        report('waiver table', len(waivers({'drift.F90': [(r'x_minus', '#999')]})), 1)
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--root', default=str(Path(__file__).resolve().parent.parent))
    ap.add_argument('--self-test', action='store_true')
    ap.add_argument('--docs', action='store_true', help='check docs/**/*.md for deleted integrators named as present')
    args = ap.parse_args()
    if args.self_test:
        return docs_self_test() if args.docs else self_test()
    root = Path(args.root)
    if args.docs:
        pages = doc_pages(root)
        found = [f for p in pages for f in doc_findings(p)]
        for f in found:
            print(f)
        print(f'check_time_separation --docs: {len(pages)} pages, {len(found)} finding(s)')
        if not pages:
            print(f'check_time_separation --docs: no page under {root / "docs"}: nothing was checked')
        return 1 if found or not pages else 0
    files = sources(root)
    if not files:
        print(f'check_time_separation: no source under {root}: nothing was checked')
        return 1
    used: set = set()
    findings = [f for p in files for f in combinations(p, used=used)]
    errors = findings + stale(EXEMPT, used) + waivers(WAIVERS)
    for f in errors:
        print(f)
    print(f'check_time_separation: {len(files)} sources, {len(findings)} finding(s), '
          f'{sum(len(w) for w in WAIVERS.values())} waiver(s), {sum(len(e) for e in EXEMPT.values())} exemption(s) '
          f'in {len(EXEMPT)} file(s), {len(stale(EXEMPT, used))} stale')
    return 1 if errors else 0


if __name__ == '__main__':
    sys.exit(main())
