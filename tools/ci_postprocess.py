#!/usr/bin/env python3
"""Standard post-processing of a finished (or short CI) run: tables, CSV files, front speed, a profile and GIFs.

    python3 tools/ci_postprocess.py examples/step2d            # the case folder (holding foam/) ...
    python3 tools/ci_postprocess.py examples/step2d/foam       # ... or the foam folder itself

Everything goes to <foam>/post/: one text file per command, CSV tables, the GIFs and SUMMARY.md (also appended to
$GITHUB_STEP_SUMMARY when that is set, so that the result shows on the workflow run page).

Core steps (post info, post history, GIF of p) decide the exit code; the extras (integrals, cell CSV, front,
centre-line profile, thrust of a PDE case with a `head` patch, GIFs of T, rho, Umag, Mach and the density gradient) are reported but never fail the run, because
some of them do not apply to every case (a front in a case without a shock, ...).
Used by .github/workflows/tests.yml.  Standard library only.
"""
import glob
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
NATIVEFOAM = os.path.join(os.path.dirname(HERE), "bin", "nativefoam")
TIMEOUT = 600


def locate(arg):
    """-> (case folder or None, foam folder)"""
    arg = os.path.abspath(arg)
    if os.path.isdir(os.path.join(arg, "constant", "polyMesh")):
        return None, arg
    foam = os.path.join(arg, "foam")
    if os.path.isdir(os.path.join(foam, "constant", "polyMesh")):
        return arg, foam
    raise SystemExit("no constant/polyMesh in %s or %s" % (arg, foam))


def output_times(foam):
    ts = []
    for d in os.listdir(foam):
        if os.path.isdir(os.path.join(foam, d)):
            try:
                ts.append(float(d))
            except ValueError:
                pass
    return sorted(ts)


def case_text(case):
    path = os.path.join(case, "case.py") if case else None
    return open(path).read() if path and os.path.isfile(path) else ""


def bbox_centre_line(foam):
    """x-direction centre line of the mesh bounding box: ((x0,yc,zc), (x1,yc,zc)), or None."""
    path = os.path.join(foam, "constant", "polyMesh", "points")
    try:
        txt = open(path).read()
    except OSError:
        return None
    pts = re.findall(r"\(([-0-9.e+]+) ([-0-9.e+]+) ([-0-9.e+]+)\)", txt)
    if not pts:
        return None
    xs, ys, zs = ([float(p[i]) for p in pts] for i in range(3))
    yc, zc = 0.5 * (min(ys) + max(ys)), 0.5 * (min(zs) + max(zs))
    inset = 1e-3 * (max(xs) - min(xs))
    return ((min(xs) + inset, yc, zc), (max(xs) - inset, yc, zc))


def boundary_patches(foam):
    """Names of the patches in constant/polyMesh/boundary."""
    try:
        with open(os.path.join(foam, "constant", "polyMesh", "boundary")) as f:
            txt = f.read()
    except OSError:
        return []
    return re.findall(r"^\s+(\w+)\s*\n\s*\{", txt, re.M)


def main(argv):
    if len(argv) != 1:
        raise SystemExit(__doc__)
    case, foam = locate(argv[0])
    name = os.path.basename(case or os.path.dirname(foam))
    post = os.path.join(foam, "post")
    os.makedirs(post, exist_ok=True)
    times = output_times(foam)
    ctext = case_text(case)
    reacting = not re.search(r"^chemistry\s*=\s*[\"']off[\"']", ctext, re.M)
    line = bbox_centre_line(foam)
    p = lambda f: os.path.join(post, f)

    steps = []          # (name, core?, argv, output file or None)
    steps.append(("post info", True, ["post", "info", foam], None))
    steps.append(("post history", True, ["post", "history", foam, "--csv", p("history.csv")], p("history.csv")))
    steps.append(("gif p", True, ["gif", foam, "p", "-o", p("p.gif"), "--max-frames", "60", "--size", "640"], p("p.gif")))
    steps.append(("post integrals", False, ["post", "integrals", foam, "--species", "--csv", p("integrals.csv")], p("integrals.csv")))
    steps.append(("post csv (last time)", False,
                  ["post", "csv", foam, "--fields", "p,T,rho", "-o", p("cells_last.csv")], p("cells_last.csv")))
    front = ["post", "front", foam, "--window", "0", "--csv", p("front.csv")]
    if reacting:
        front.append("--cj")
    steps.append(("post front", False, front, p("front.csv")))
    if line:
        steps.append(("post profile (centre line)", False,
                      ["post", "profile", foam, "--from", ",".join("%g" % v for v in line[0]),
                       "--to", ",".join("%g" % v for v in line[1]), "-n", "100", "--fields", "p,T,Umag",
                       "--csv", p("profile.csv")], p("profile.csv")))
    patches = boundary_patches(foam)
    if "head" in patches:           # a pulse-detonation engine: wall forces on the thrust surfaces
        wall = [n for n in ("head", "chamberWall", "convWall", "ductWall", "bellWall") if n in patches]
        scale = "2" if "symAxis" in patches else "1"
        steps.append(("post thrust", False,
                      ["post", "thrust", foam, "--patches", ",".join(wall), "--scale", scale, "--csv", p("thrust.csv")], p("thrust.csv")))
    for fld, cmap in (("T", "inferno"), ("rho", "viridis"), ("Umag", "jet"), ("Mach", "jet"), ("magGradrho", "gray")):
        steps.append(("gif " + fld, False,
                      ["gif", foam, fld, "-o", p(fld + ".gif"), "--cmap", cmap, "--max-frames", "60", "--size", "640"],
                      p(fld + ".gif")))

    rows, core_failed = [], False
    for title, core, args, outfile in steps:
        t0 = time.time()
        try:
            r = subprocess.run([sys.executable, NATIVEFOAM] + args, capture_output=True, text=True, timeout=TIMEOUT)
            rc, out = r.returncode, (r.stdout or "") + (r.stderr or "")
        except subprocess.TimeoutExpired:
            rc, out = 124, "timeout after %d s" % TIMEOUT
        dt = time.time() - t0
        fname = re.sub(r"[^a-z0-9]+", "_", title.lower()).strip("_") + ".txt"
        with open(p(fname), "w") as f:
            f.write("$ nativefoam %s\n(exit %d, %.1f s)\n\n%s" % (" ".join(os.path.relpath(a) if a.startswith("/") else a for a in args), rc, dt, out))
        size = os.path.getsize(outfile) if outfile and os.path.isfile(outfile) else None
        status = "ok" if rc == 0 else ("FAILED" if core else "skipped (%s)" % (out.strip().splitlines() or ["error"])[-1][:80])
        if rc != 0 and core:
            core_failed = True
        rows.append((title, "core" if core else "extra", status, dt, size))
        print("%-28s %-6s %s" % (title, "core" if core else "extra", status))

    info_txt = open(p("post_info.txt")).read() if os.path.isfile(p("post_info.txt")) else ""
    md = ["### %s: post-processing" % name, "",
          "%d output times (%s ... %s), %s" % (len(times), "%g" % times[0] if times else "-", "%g" % times[-1] if times else "-",
                                               "reacting: front compared with D_CJ" if reacting else "non-reacting"),
          "", "| step | kind | result | time [s] | file [kB] |", "|---|---|---|---|---|"]
    for title, kind, status, dt, size in rows:
        md.append("| %s | %s | %s | %.1f | %s |" % (title, kind, status, dt, "%.0f" % (size / 1024.0) if size else ""))
    md += ["", "<details><summary>post info</summary>", "", "```", info_txt.split("\n\n", 1)[-1].strip()[:3000], "```", "</details>", ""]
    with open(p("SUMMARY.md"), "w") as f:
        f.write("\n".join(md))
    gh = os.environ.get("GITHUB_STEP_SUMMARY")
    if gh:
        with open(gh, "a") as f:
            f.write("\n".join(md) + "\n")
    return 1 if core_failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
