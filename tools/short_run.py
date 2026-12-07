#!/usr/bin/env python3
"""Shorten an example's case.py for a smoke test: end_time = N * write_every (default N = 2).

    python3 tools/short_run.py examples/step2d/case.py          # end_time = 2 * write_every
    python3 tools/short_run.py examples/step2d/case.py 5

Used by .github/workflows/tests.yml so that the newer examples run only a few solver steps in CI.  Only the
`end_time = ...` line is rewritten, in place.  Standard library only.
"""
import re
import sys


def shorten(text, n=2.0):
    m = re.search(r"^write_every\s*=\s*([^\s#]+)", text, re.M)
    if not m:
        raise SystemExit("no 'write_every = <number>' line found")
    end = n * float(m.group(1))
    out, k = re.subn(r"^end_time\s*=.*$", "end_time = %g" % end, text, flags=re.M)
    if k != 1:
        raise SystemExit("expected exactly one 'end_time = ...' line, found %d" % k)
    return out


def main(argv):
    if not argv or len(argv) > 2:
        raise SystemExit(__doc__)
    path = argv[0]
    n = float(argv[1]) if len(argv) == 2 else 2.0
    with open(path) as f:
        text = f.read()
    with open(path, "w") as f:
        f.write(shorten(text, n))


if __name__ == "__main__":
    main(sys.argv[1:])
