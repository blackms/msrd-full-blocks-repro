#!/usr/bin/env python3
"""Run selected cells of a script whose list of cells is hard-coded in its __main__ block, without editing the script.

usage: run_cells.py path/to/script.py function cell [cell ...]
       cell = comma-separated integers, e.g. 3,3,4;  "-" calls the function once without arguments

The script is imported as a module (so its __main__ block is not executed; its own directory is put first on the
module search path, exactly as when it is run directly) and function(*cell) is called once per cell, in the order
given.  No line of the script is changed; the printed lines are the ones the script prints for those cells."""
import importlib.util
import os
import sys


def main():
    if len(sys.argv) < 4:
        sys.stderr.write(__doc__)
        return 2
    path, func = os.path.abspath(sys.argv[1]), sys.argv[2]
    sys.path.insert(0, os.path.dirname(path))
    spec = importlib.util.spec_from_file_location(os.path.splitext(os.path.basename(path))[0], path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    f = getattr(mod, func)
    for cell in sys.argv[3:]:
        f(*([] if cell == "-" else [int(x) for x in cell.split(",")]))
        sys.stdout.flush()
    return 0


if __name__ == "__main__":
    sys.exit(main())
