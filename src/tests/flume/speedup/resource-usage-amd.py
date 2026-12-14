#!/usr/bin/env python3
"""Resource usage of every OpenMP-offload kernel of an amdflang executable, GPU-free: the AMD twin of
`resource-usage.sh` (szaghi/adam#175, 2.1; cuobjdump --dump-resource-usage on the NVIDIA builds).

The AMDGPU code objects are embedded in the host executable (`.llvm.offloading`); each is carved out at its ELF header
(e_machine EM_AMDGPU) and its AMDGPU metadata note is read with `llvm-readelf --notes`, which lists per kernel the
VGPR, AGPR and SGPR counts, the private segment (the stack, bytes per thread: every private array and callee frame that
did not fit in registers, the scratch traffic of the kernel), the LDS and the spill counts. `llvm-readelf` is taken from
$LLVM_READELF, else from PATH, else from the LLVM of the `amdflang` on PATH (<prefix>/lib/llvm/bin).

Usage: resource-usage-amd.py <executable> [name-filter] [--all]
   the kernels sorted by stack, the 40 largest unless --all; the filter is a case-insensitive substring of the kernel
   name (the `__omp_offloading_<id>_` prefix is dropped, the `_l<line>` suffix is the line of the directive).
Example (the FLUME face kernels of the gfx950 build):
   src/tests/flume/speedup/resource-usage-amd.py exe/adam_flume_fnl compute_face_fluxes
"""
import sys, re, struct, subprocess, tempfile, os, shutil

def readelf():
   r = os.environ.get("LLVM_READELF") or shutil.which("llvm-readelf")
   if r: return r
   f = shutil.which("amdflang")
   if f:
      cand = os.path.join(os.path.dirname(os.path.realpath(f)), "..", "lib", "llvm", "bin", "llvm-readelf")
      if os.path.exists(cand): return cand
   sys.exit("resource-usage-amd.py: no llvm-readelf (set LLVM_READELF or put the ROCm/AFAR llvm bin on PATH)")

def images(exe):
   b = open(exe, "rb").read(); pos = 0; out = []
   while True:
      i = b.find(b"\x7fELF", pos)
      if i < 0: break
      pos = i + 4
      if i + 64 > len(b) or b[i+4] != 2: continue                        # ELF64 only
      if struct.unpack_from("<H", b, i+18)[0] != 0xE0: continue          # EM_AMDGPU
      shoff = struct.unpack_from("<Q", b, i+40)[0]
      shentsize, shnum = struct.unpack_from("<H", b, i+58)[0], struct.unpack_from("<H", b, i+60)[0]
      end = i + shoff + shentsize * shnum
      if end <= len(b): out.append(b[i:end])
   return out

def kernels(img, tool):
   with tempfile.NamedTemporaryFile(suffix=".co", delete=False) as f:
      f.write(img); path = f.name
   notes = subprocess.run([tool, "--notes", path], capture_output=True, text=True).stdout
   os.unlink(path)
   m = re.search(r"amdgcn-amd-amdhsa--(gfx[0-9a-z:+-]*)", notes); arch = m.group(1) if m else "?"
   rows = []; cur = {}
   for line in notes.splitlines():
      s = line.strip()
      if s.startswith("- "):
         if cur.get(".name"): rows.append(cur)
         cur = {}
      m = re.match(r"^\.?(\.?[a-z_]+):\s*(.*)$", s.lstrip("- "))
      if m:
         k = m.group(1); k = k if k.startswith(".") else "." + k
         cur[k] = m.group(2).strip().strip("'")
   if cur.get(".name"): rows.append(cur)
   return arch, rows

def main():
   args = [a for a in sys.argv[1:] if not a.startswith("--")]
   if not args: sys.exit(__doc__)
   exe = args[0]; flt = args[1].lower() if len(args) > 1 else ""; show_all = "--all" in sys.argv
   tool = readelf(); imgs = images(exe)
   print(f"{len(imgs)} AMDGPU image(s) in {exe}")
   table = []; seen = set()
   for img in imgs:
      arch, rows = kernels(img, tool)
      for c in rows:
         name = c[".name"]
         if name in seen: continue
         seen.add(name)
         if flt and flt not in name.lower(): continue
         short = re.sub(r"^__omp_offloading_[0-9a-f_]+_", "", name)
         table.append((arch, short, c.get(".vgpr_count", "?"), c.get(".agpr_count", "?"), c.get(".sgpr_count", "?"),
                       c.get(".private_segment_fixed_size", "?"), c.get(".group_segment_fixed_size", "?"),
                       c.get(".max_flat_workgroup_size", "?"), c.get(".vgpr_spill_count", "?"), c.get(".sgpr_spill_count", "?")))
   def stack(t):
      try: return -int(t[5])
      except ValueError: return 0
   table.sort(key=stack)
   print(f"{'arch':8s} {'kernel':96s} {'vgpr':>5s} {'agpr':>5s} {'sgpr':>5s} {'stack B':>8s} {'lds':>6s} {'wg':>5s} {'vspill':>6s} {'sspill':>6s}")
   for t in (table if show_all else table[:40]):
      print(f"{t[0]:8s} {t[1][:96]:96s} {t[2]:>5s} {t[3]:>5s} {t[4]:>5s} {t[5]:>8s} {t[6]:>6s} {t[7]:>5s} {t[8]:>6s} {t[9]:>6s}")
   print(f"{len(table)} kernels" + ("" if show_all or len(table) <= 40 else " (the 40 largest stacks; --all for every kernel)"))

if __name__ == "__main__":
   main()
