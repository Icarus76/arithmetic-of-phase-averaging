"""Verify a complete local copy. Run python -I -B -S -X utf8 verify.py.
No output file is written. No network or third-party package is used.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
CASES = {'0': ('check_inverse', 'check_divisors'),
 'I': ('check_endpoint', 'check_grid', 'check_boundary'),
 'II': ('check_graphs', 'check_roots', 'check_capacity'),
 'III': ('audit_sieve',
         'check_critical_sieve',
         'check_positive_sieve',
         'check_sieve_limits',
         'check_pd',
         'check_signed_refinement',
         'check_pair_sieve'),
 'IV': ('audit_rounding',
        'check_budget_windows',
        'check_finite_frontier',
        'check_period',
        'check_terminal',
        'check_tower',
        'dual_52_independent',
        'verify_minimum_4096',
        'check_sieve_depth')}

PAPERS = {
    '0': ('Arithmetic of Phase Averaging', 'Arithmetic of Phase Averaging - Spectral Triples, Arithmetic Rate-Distortion and Inverse Geometry'),
    'I': ('Least Common Multiple Tensors', 'Arithmetic Rate-Distortion and Critical Scaling of Least Common Multiple Tensors'),
    'II': ('Lossy Spectral Geometry', 'Lossy Spectral Geometry and Arithmetic Distinguishability of Isospectral Spaces'),
    'III': ('Critical Integer Sieves', 'Limiting Constants and Poisson-Dirichlet Representations for Critical Integer Sieves'),
    'IV': ('Successive Rounding', 'The Cost of Successive Rounding - Conditional Expectations and Arithmetic Realizations'),
}
COLLECTION = ('Arithmetic of Phase Averaging (Chinese Collection).pdf', 'Arithmetic of Phase Averaging (English Collection).pdf')
GUIDES = ('Revision Notes.md', 'Notation and Writing Conventions.md', 'Computational Checks.md', 'Critical Integer Sieve Constant.md', 'Rights.md', 'Bibliography and Page Index.html', 'CITATION.cff', 'Citations.bib', 'How to Cite.md', '.zenodo.json')

def check_manifest():
    manifest = ROOT / "SHA256SUMS.txt"
    lines = manifest.read_text("utf-8").splitlines()
    seen = set()
    for line in lines:
        value, name = line.split("  ", 1)
        path = (ROOT / name).resolve(strict=True)
        if path in seen or not path.is_relative_to(ROOT) or path == manifest:
            raise ValueError(f"Unexpected manifest entry {name}")
        seen.add(path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != value:
            raise ValueError(f"SHA-256 mismatch for {name}")
    required = {Path(__file__).resolve(), ROOT / "README.md", ROOT / "index.html"}
    for paper, cases in CASES.items():
        folder = ROOT / PAPERS[paper][0]
        for name in cases:
            for ext in (".py", ".json"):
                required.add(folder / "checks" / (name + ext))
        _, english = PAPERS[paper]
        required.update(folder / fn for fn in (english + " (Chinese).pdf", english + ".pdf", english + ".tex"))
    required.update(ROOT / name for name in COLLECTION + GUIDES)
    if required - seen:
        raise ValueError(f"Incomplete manifest: {required - seen}")
    print(f"OK   SHA-256 for {len(seen)} files", flush=True)

def replay(paper, stem):
    folder = ROOT / PAPERS[paper][0] / "checks"
    script = folder / (stem + ".py")
    expected = json.loads(script.with_suffix(".json").read_bytes())
    command = [sys.executable, "-I", "-B", "-S", "-X", "utf8", str(script)]
    print(f"RUN  {PAPERS[paper][0]} / {stem}", flush=True)
    start = time.monotonic()
    result = subprocess.run(command, cwd=folder, check=True, stdout=subprocess.PIPE)
    actual = json.loads(result.stdout)
    if actual != expected:
        raise ValueError(f"Output differs from {stem}.json")
    print(f"OK   {stem}  {time.monotonic()-start:.1f} s", flush=True)

def main():
    if not __debug__ or sys.version_info < (3,10):
        raise SystemExit("Use Python 3.10+ without -O or -OO.")
    parser = argparse.ArgumentParser(description="Verify the five manuscripts and replay exact calculations.")
    parser.add_argument("--paper", choices=tuple(CASES), help="limit calculations to one paper")
    parser.add_argument("--quick", action="store_true", help="skip only the long second test of the 52-step cutoff")
    parser.add_argument("--integrity", action="store_true", help="check file hashes only")
    args = parser.parse_args()
    check_manifest()
    if args.integrity:
        return
    jobs = []
    for paper, cases in CASES.items():
        if args.paper and paper != args.paper:
            continue
        for name in cases:
            if args.quick and name == "dual_52_independent":
                print("SKIP independent 52-step supporting-line test (--quick)")
                continue
            jobs.append((paper, name))
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=3) as pool:
        tasks = [pool.submit(replay, *case) for case in sorted(jobs, key=lambda t: t[1] != "dual_52_independent")]
        for task in tasks:
            task.result()
    total = len(jobs)
    print(f"PASS {total} exact output comparisons")

if __name__ == "__main__":
    main()
