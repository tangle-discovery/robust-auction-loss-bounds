"""Runs every linear-program case quoted in answer.md and proof.md and prints
their output lines.  EVIDENCE ONLY (see the docstrings of lp_grid.py,
lp_sym.py, lp_cone.py for what each value means).

Run: python3 src/lp_evidence.py > out/lp.txt      (about 10 minutes on 4 cores)
"""
import os
import subprocess
import sys

here = os.path.dirname(os.path.abspath(__file__))


def run(title, args):
    print(f"## {title}", flush=True)
    for a in args:
        out = subprocess.run([sys.executable, os.path.join(here, a[0])] + a[1:],
                             capture_output=True, text=True)
        print(out.stdout.rstrip(), flush=True)
        if out.returncode != 0:
            print("FAILED:", a, out.stderr[-500:], flush=True)
    print(flush=True)


run("A. Full (non-symmetrised) grid LP; a relaxation, so each value must be <= the proved upper bound",
    [["lp_grid.py"]])
run("B. Anonymous grid LP: same value with fewer variables (cross-check against A: N=2 mixed 16, N=3 geo 12)",
    [["lp_sym.py", "2", "mixed", "16", "4.0"],
     ["lp_sym.py", "3", "geo", "12", "5.0"]])
run("C. Anonymous grid LP on finer grids (each value is a numerical lower bound on eps*_N)",
    [["lp_sym.py", "2", "mixed", "40", "6.0"],
     ["lp_sym.py", "2", "mixed", "80", "7.0"],
     ["lp_sym.py", "3", "mixed", "14", "5.0"],
     ["lp_sym.py", "3", "short", "20", "1.25"],
     ["lp_sym.py", "3", "short", "26", "1.18", "highs-ipm"],
     ["lp_sym.py", "3", "short", "34", "1.13", "highs-ipm"],
     ["lp_sym.py", "4", "geo", "16", "7.0"],
     ["lp_sym.py", "4", "short", "16", "1.3", "highs-ipm"]])
run("D. Standard mechanisms only (Proposition 3: values below 1/(N-1), approaching it as the grid refines near 1)",
    [["lp_sym.py", "2", "short", "30", "1.3", "highs", "standard"],
     ["lp_sym.py", "3", "short", "20", "1.25", "highs", "standard"],
     ["lp_sym.py", "3", "short", "30", "1.12", "highs-ipm", "standard"],
     ["lp_sym.py", "3", "short", "44", "1.07", "highs-ipm", "standard"],
     ["lp_sym.py", "4", "short", "14", "1.25", "highs-ipm", "standard"]])
run("E. Scaling-limit (cone) LP near (1,...,1); heuristic lower bounds; for N=2 the value is 1/ratio -> 1 = eps*_2",
    [["lp_cone.py", "2", "30", "1.3"],
     ["lp_cone.py", "2", "80", "1.1"],
     ["lp_cone.py", "3", "16", "1.4"],
     ["lp_cone.py", "3", "20", "1.25"],
     ["lp_cone.py", "3", "26", "1.18", "highs-ipm"],
     ["lp_cone.py", "3", "34", "1.13", "highs-ipm"]])
print("END OF LP EVIDENCE")
