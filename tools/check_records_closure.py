#!/usr/bin/env python3
"""Closure check: is every record file that the paper's numbers are read from contained in this package?

usage: check_records_closure.py [RECORDS_DIR] [--list]

RECORDS_DIR  directory of the record files of the paper (default: ../logs/records relative to the package root);
             every regular file below it is checked, except files named MANIFEST.sha256.
--list       also print, for every record, the file of the package that contains it.

A record is FOUND if some file of the package (build/ and out/ excepted) is
  (1) byte-identical to it, or
  (2) identical to it after the substitution of local directory prefixes by "<root>" that is described in
      expected/PATH_SCRUB.md; in that case the sha256 of the record must be the "sha256 of the original" listed
      there for that file of the package.
The two counts are printed separately.  Exit status 0 if every record is found, 1 otherwise (the records that are
missing are listed).
"""
import hashlib
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Substitution of local directory prefixes (the same rules produced the cleaned copies listed in
# expected/PATH_SCRUB.md).  The character classes "[o]" only keep this file free of the strings it removes.
_HOME = rb"/h[o]me/[^/\s\"']+"
_SEG = rb"(?:/[^/\s\"']+)*?"
RULES = [
    (re.compile(_HOME + _SEG + rb"/exp_\d{3}(?=/)"), b"<root>"),      # working directory of the computations
    (re.compile(_HOME + _SEG + rb"(?=/\.venv/)"), b"<root>"),         # directory holding the interpreter environment
]
FORBIDDEN = re.compile(rb"/h[o]me/|/t[m]p/[a-z]+-\d{3,}|exp_0\d\d|paper_0\d\d")


def scrub(data):
    for rx, repl in RULES:
        data = rx.sub(repl, data)
    return data


def sha(data):
    return hashlib.sha256(data).hexdigest()


def package_files():
    for dp, dn, fn in os.walk(ROOT):
        dn[:] = sorted(d for d in dn if not (dp == ROOT and d in ("build", "out")) and d != "__pycache__")
        for f in sorted(fn):
            yield os.path.relpath(os.path.join(dp, f), ROOT)


def scrub_table():
    """{package file: sha256 of the original} read from expected/PATH_SCRUB.md"""
    tab = {}
    p = os.path.join(ROOT, "expected", "PATH_SCRUB.md")
    if os.path.exists(p):
        for ln in open(p, encoding="utf-8"):
            m = re.match(r"\|\s*`([^`]+)`\s*\|\s*`([0-9a-f]{64})`\s*\|\s*`([0-9a-f]{64})`\s*\|", ln)
            if m:
                tab[m.group(1)] = (m.group(2), m.group(3))
    return tab


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    if "-h" in sys.argv or "--help" in sys.argv or len(args) > 1:
        sys.stdout.write(__doc__)
        return 0 if len(args) <= 1 else 2
    verbose = "--list" in sys.argv
    rec_dir = os.path.abspath(args[0]) if args else os.path.normpath(os.path.join(ROOT, "..", "logs", "records"))
    if not os.path.isdir(rec_dir):
        sys.stderr.write("record directory not found: %s\n" % (args[0] if args else "../logs/records"))
        return 2
    by_sha = {}
    for rel in package_files():
        with open(os.path.join(ROOT, rel), "rb") as fh:
            by_sha.setdefault(sha(fh.read()), []).append(rel)
    table = scrub_table()
    exact, scrubbed, missing = [], [], []
    for dp, dn, fn in os.walk(rec_dir):
        dn.sort()
        for f in sorted(fn):
            if f == "MANIFEST.sha256":
                continue
            rel = os.path.relpath(os.path.join(dp, f), rec_dir)
            with open(os.path.join(dp, f), "rb") as fh:
                data = fh.read()
            h = sha(data)
            if h in by_sha:
                exact.append((rel, by_sha[h][0]))
                continue
            hs = sha(scrub(data))
            hit = [p for p in by_sha.get(hs, []) if table.get(p, (None, None)) == (h, hs)]
            if hs != h and hit and not FORBIDDEN.search(scrub(data)):
                scrubbed.append((rel, hit[0]))
            else:
                missing.append(rel)
    total = len(exact) + len(scrubbed) + len(missing)
    if verbose:
        for rel, p in exact:
            print("byte-identical         %-48s = %s" % (rel, p))
        for rel, p in scrubbed:
            print("identical after scrub  %-48s = %s" % (rel, p))
    for rel in missing:
        print("MISSING                %s" % rel)
    print("records: %d   found in the package: %d   (byte-identical: %d; identical after the prefix substitution of "
          "expected/PATH_SCRUB.md: %d)   missing: %d" % (total, len(exact) + len(scrubbed), len(exact), len(scrubbed),
                                                         len(missing)))
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
