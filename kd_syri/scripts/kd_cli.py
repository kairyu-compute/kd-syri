#!/usr/bin/env python3
"""Kairyu-DNA kd-syri (AiredaleSyn 0.1.0rc1) CLI entrypoint.

Wraps kd_syri with --doctor diagnostics, advisory --memory-budget <SIZE>
worker/BLAS capping, automatic kd-show-snps discovery, and optional direct
PAF/BAM/delta alignment integration with kd-minimap2/whippetmap and kd-mummer4.
"""

from __future__ import annotations

import argparse
import importlib
import math
import os
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path

import psutil

from kd_syri import __upstream_version__, __version__


_BUDGET_RE = re.compile(r"^\s*([0-9]+(?:\.[0-9]+)?)\s*([a-zA-Z]*)\s*$")
_UNIT_MULT = {
    "": 1,
    "b": 1,
    "k": 1024,
    "kb": 1024,
    "kib": 1024,
    "m": 1024 ** 2,
    "mb": 1024 ** 2,
    "mib": 1024 ** 2,
    "g": 1024 ** 3,
    "gb": 1024 ** 3,
    "gib": 1024 ** 3,
    "t": 1024 ** 4,
    "tb": 1024 ** 4,
    "tib": 1024 ** 4,
}


def parse_memory_budget(spec: str) -> int:
    m = _BUDGET_RE.match(spec)
    if not m:
        raise ValueError(f"invalid --memory-budget value '{spec}'")
    val = float(m.group(1))
    unit = m.group(2).lower()
    if not math.isfinite(val) or val <= 0.0 or unit not in _UNIT_MULT:
        raise ValueError(f"invalid --memory-budget value '{spec}'")
    total = int(val * _UNIT_MULT[unit] + 0.5)
    if total < 1:
        raise ValueError(f"invalid --memory-budget value '{spec}'")
    return total


def find_tool(*names: str) -> str | None:
    for name in names:
        hit = shutil.which(name)
        if hit:
            return hit
    return None


def print_doctor() -> int:
    ext_names = [
        "synsearchFunctions",
        "inversions",
        "tdfunc",
        "findshv",
        "findsv",
        "writeout",
    ]
    ext_ok = True
    ext_status: list[str] = []
    for mod in ext_names:
        try:
            importlib.import_module(f"kd_syri.{mod}")
            ext_status.append(f"{mod}=ok")
        except Exception as exc:
            ext_ok = False
            ext_status.append(f"{mod}=ERR({exc})")

    deps = ["numpy", "pandas", "scipy", "igraph", "pysam", "psutil", "longestrunsubsequence"]
    dep_versions: list[str] = []
    deps_ok = True
    for pkg in deps:
        try:
            m = importlib.import_module(pkg)
            ver = getattr(m, "__version__", "installed")
            dep_versions.append(f"{pkg}=={ver}")
        except Exception as exc:
            deps_ok = False
            dep_versions.append(f"{pkg}=MISSING({exc})")

    mem = psutil.virtual_memory()
    print("tool: kd-syri")
    print("codename: AiredaleSyn")
    print(f"version: {__version__}")
    print(f"upstream: schneebergerlab/syri {__upstream_version__}")
    print(f"python: {platform.python_version()}")
    print(f"platform: {platform.system().lower()}-{platform.machine().lower()}")
    print(f"cpu_cores: {os.cpu_count() or 1}")
    print(f"total_ram_mib: {mem.total / (1024.0 * 1024.0):.1f}")
    print(f"cython_extensions_ok: {'yes' if ext_ok else 'no'}")
    print(f"cython_extensions: {', '.join(ext_status)}")
    print(f"dependencies_ok: {'yes' if deps_ok else 'no'}")
    print(f"dependencies: {', '.join(dep_versions)}")
    print(f"aligner_minimap2: {find_tool('kd-minimap2', 'whippetmap', 'minimap2') or 'not_found'}")
    print(f"aligner_nucmer: {find_tool('kd-nucmer', 'nucmer') or 'not_found'}")
    print(f"tool_show_snps: {find_tool('kd-show-snps', 'show-snps') or 'not_found'}")
    return 0 if (ext_ok and deps_ok) else 1


def run_integrated_aligner(
    aligner: str,
    ref_path: Path,
    qry_path: Path,
    work_dir: Path,
    prefix: str,
    threads: int,
    memory_budget: str | None,
) -> tuple[Path, str, Path | None, str | None]:
    """Run companion Kairyu-DNA or upstream aligner to produce PAF or MUMmer coords+delta."""
    work_dir.mkdir(parents=True, exist_ok=True)

    if aligner in ("kd-minimap2", "whippetmap", "minimap2"):
        if aligner == "kd-minimap2":
            exe = find_tool("kd-minimap2", "whippetmap", "minimap2")
        elif aligner == "whippetmap":
            exe = find_tool("whippetmap", "kd-minimap2", "minimap2")
        else:
            exe = find_tool("minimap2", "kd-minimap2", "whippetmap")
        if not exe:
            raise RuntimeError(f"Requested aligner '{aligner}' not found on PATH.")
        paf_path = work_dir / f"{prefix}kd_syri_align.paf"
        cmd = [exe, "-x", "asm5", "--eqx", "-c", "-t", str(threads)]
        if memory_budget and Path(exe).name in ("kd-minimap2", "whippetmap"):
            cmd.extend(["--memory-budget", memory_budget])
        cmd.extend([str(ref_path), str(qry_path)])
        with paf_path.open("wb") as out_fh:
            proc = subprocess.run(cmd, stdout=out_fh, stderr=subprocess.PIPE, check=False)
        if proc.returncode != 0:
            raise RuntimeError(
                f"{exe} failed (rc={proc.returncode}): {proc.stderr.decode('utf-8', 'replace')}"
            )
        return paf_path, "P", None, None

    if aligner in ("kd-mummer4", "mummer4"):
        if aligner == "kd-mummer4":
            nucmer = find_tool("kd-nucmer", "nucmer")
            dfilter = find_tool("kd-delta-filter", "delta-filter")
            scoords = find_tool("kd-show-coords", "show-coords")
            ssnps = find_tool("kd-show-snps", "show-snps")
        else:
            nucmer = find_tool("nucmer", "kd-nucmer")
            dfilter = find_tool("delta-filter", "kd-delta-filter")
            scoords = find_tool("show-coords", "kd-show-coords")
            ssnps = find_tool("show-snps", "kd-show-snps")
        if not all([nucmer, dfilter, scoords, ssnps]):
            raise RuntimeError(
                f"Requested aligner '{aligner}' requires nucmer, delta-filter, show-coords, and show-snps on PATH."
            )
        raw_delta = work_dir / f"{prefix}kd_syri_align.delta"
        flt_delta = work_dir / f"{prefix}kd_syri_align.fdelta"
        coords_path = work_dir / f"{prefix}kd_syri_align.coords"
        ncmd = [str(nucmer), "--maxmatch", "-c", "100", "-b", "500", "-l", "50", "-t", str(threads)]
        if memory_budget and Path(str(nucmer)).name == "kd-nucmer":
            ncmd.extend(["--memory-budget", memory_budget])
        ncmd.extend(["--delta", str(raw_delta), str(ref_path), str(qry_path)])
        p1 = subprocess.run(ncmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
        if p1.returncode != 0:
            raise RuntimeError(f"nucmer failed: {p1.stderr.decode('utf-8', 'replace')}")

        with flt_delta.open("wb") as fh:
            p2 = subprocess.run(
                [str(dfilter), "-m", "-i", "90", "-l", "100", str(raw_delta)],
                stdout=fh,
                stderr=subprocess.PIPE,
                check=False,
            )
        if p2.returncode != 0:
            raise RuntimeError(f"delta-filter failed: {p2.stderr.decode('utf-8', 'replace')}")

        with coords_path.open("wb") as fh:
            p3 = subprocess.run(
                [str(scoords), "-THrd", str(flt_delta)],
                stdout=fh,
                stderr=subprocess.PIPE,
                check=False,
            )
        if p3.returncode != 0:
            raise RuntimeError(f"show-coords failed: {p3.stderr.decode('utf-8', 'replace')}")

        return coords_path, "T", flt_delta, str(ssnps)

    raise ValueError(f"Unsupported aligner: {aligner}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="kd-syri",
        description="Kairyu-DNA AiredaleSyn: Apple Silicon and RAM-aware synteny and structural rearrangement caller (SyRI 1.8.2 derivative).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    optional = parser._action_groups.pop()

    kd_group = parser.add_argument_group("Kairyu-DNA options")
    kd_group.add_argument("--doctor", action="store_true", default=False, help="Print build, Cython extension, dependency, and aligner diagnostics and exit")
    kd_group.add_argument("--memory-budget", dest="memory_budget", type=str, default=None, help="Advisory RAM budget (e.g. 512M, 4G) capping --nc workers and BLAS threads")
    kd_group.add_argument(
        "--aligner",
        dest="aligner",
        type=str,
        default="none",
        choices=["none", "kd-minimap2", "whippetmap", "minimap2", "kd-mummer4", "mummer4"],
        help="Optional integrated aligner when -c is omitted (produces PAF or MUMmer coords+delta automatically)",
    )

    required = parser.add_argument_group("Input Files")
    required.add_argument("-c", dest="infile", help="File containing alignment coordinates (or PAF/BAM/SAM)", type=argparse.FileType("r"), default=None)
    required.add_argument("-r", dest="ref", help="Genome A (reference assembly FASTA)", type=argparse.FileType("r"), default=None)
    required.add_argument("-q", dest="qry", help="Genome B (query assembly FASTA)", type=argparse.FileType("r"), default=None)
    required.add_argument("-d", dest="delta", help=".delta file from mummer/kd-mummer4 (when CIGAR is not available)", type=argparse.FileType("r"), default=None)

    other = parser.add_argument_group("Additional arguments")
    other.add_argument("-F", dest="ftype", help="Input file type. T: Table, S: SAM, B: BAM, P: PAF", default="T", choices=["T", "S", "B", "P"])
    other.add_argument("-f", dest="f", help="Disable default filtering of low quality and small alignments", default=True, action="store_false")
    other.add_argument("-k", dest="keep", help="Keep intermediate output files", default=False, action="store_true")
    other.add_argument("--dir", dest="dir", help="Path to output/working directory", action="store", default=None)
    other.add_argument("--prefix", dest="prefix", help="Prefix to add before output file names", type=str, default="")
    other.add_argument("--seed", dest="seed", help="Seed for random number generation", type=int, default=1)
    other.add_argument("--nc", dest="nCores", help="Number of cores to use in parallel (max is number of chromosomes)", type=int, default=None)
    other.add_argument("--novcf", dest="novcf", help="Do not combine outputs into syri.out/syri.vcf", default=False, action="store_true")
    other.add_argument("--samplename", dest="sname", help="Sample name in output VCF", type=str, default="sample")

    srargs = parser.add_argument_group("SR identification")
    srargs.add_argument("--nosr", dest="nosr", help="Skip structural rearrangement identification", action="store_true", default=False)
    srargs.add_argument("--invgaplen", dest="invgl", help="Maximum allowed gap length in multi-alignment inversions", type=int, default=1000000000)
    srargs.add_argument("--tdgaplen", dest="tdgl", help="Maximum allowed gap length in multi-alignment TDs", type=int, default=500000)
    srargs.add_argument("--tdmaxolp", dest="tdolp", help="Maximum allowed overlap between translocations (0,1]", type=float, default=0.8)
    srargs.add_argument("-b", dest="bruteRunTime", help="Cutoff time (s) for brute-force cluster search", type=int, default=60)
    srargs.add_argument("--unic", dest="TransUniCount", help="Minimum unique bp for selecting translocation", type=int, default=1000)
    srargs.add_argument("--unip", dest="TransUniPercent", help="Minimum unique fraction for selecting translocation (0,1]", type=float, default=0.5)
    srargs.add_argument("--inc", dest="increaseBy", help="Minimum score increase for translocation cluster addition", type=int, default=1000)
    srargs.add_argument("--no-chrmatch", dest="chrmatch", help="Disable automatic chromosome ID matching", default=False, action="store_true")

    shvargs = parser.add_argument_group("ShV identification")
    shvargs.add_argument("--nosv", dest="nosv", help="Skip local SV identification", action="store_true", default=False)
    shvargs.add_argument("--nosnp", dest="nosnp", help="Skip SNP/small-indel identification", action="store_true", default=False)
    shvargs.add_argument("--all", help="Include duplications in variant identification", action="store_true", default=False)
    shvargs.add_argument("--allow-offset", dest="offset", help="BPs allowed to overlap", default=5, type=int, action="store")
    shvargs.add_argument("--cigar", dest="cigar", help="Find SNPs/indels using CIGAR string", default=False, action="store_true")
    shvargs.add_argument("-s", dest="sspath", help="Path to show-snps / kd-show-snps", default=None)
    shvargs.add_argument("--hdrseq", dest="hdrseq", help="Output HDR sequences", action="store_true", default=False)
    shvargs.add_argument("--maxsize", dest="maxs", help="Max SV length for sequence printing (-1 for unlimited)", type=int, default=-1)

    optional.add_argument("--log", dest="log", help="Log level", type=str, default="INFO", choices=["DEBUG", "INFO", "WARN"])
    optional.add_argument("--lf", dest="log_fin", help="Log file name", type=str, default="syri.log")
    optional.add_argument("--version", action="version", version=f"kd-syri {__version__} (syri {__upstream_version__})")
    parser._action_groups.append(optional)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.doctor:
        return print_doctor()

    user_set_nc = args.nCores is not None
    if args.nCores is None:
        args.nCores = 1

    if args.memory_budget is not None:
        try:
            budget_bytes = parse_memory_budget(args.memory_budget)
        except ValueError as exc:
            print(f"[ERROR] {exc}", file=sys.stderr)
            return 1
        cpu_cores = os.cpu_count() or 1
        max_nc = max(1, min(cpu_cores, 8, int(budget_bytes // (512 * 1024 * 1024)) or 1))
        if not user_set_nc:
            args.nCores = min(args.nCores, max_nc)
        blas_threads = str(max(1, min(2, max_nc)))
        os.environ.setdefault("OMP_NUM_THREADS", blas_threads)
        os.environ.setdefault("OPENBLAS_NUM_THREADS", blas_threads)
        os.environ.setdefault("VECLIB_MAXIMUM_THREADS", blas_threads)
        print(
            f"[M::kd_syri_budget] advisory budget={budget_bytes / (1024.0 * 1024.0):.1f} MiB: "
            f"--nc {args.nCores}{' (user)' if user_set_nc else ''}, blas_threads={blas_threads}",
            file=sys.stderr,
        )

    # Optional integrated aligner mode when -c is omitted
    opened_handles: list = []
    try:
        if args.infile is None:
            if args.aligner == "none":
                print("[ERROR] -c alignment file is required unless --aligner is specified.", file=sys.stderr)
                return 1
            if args.ref is None or args.qry is None:
                print("[ERROR] -r and -q FASTA files are required when using --aligner.", file=sys.stderr)
                return 1
            work_dir = Path(args.dir) if args.dir else Path.cwd()
            aln_path, ftype, delta_path, ssnps = run_integrated_aligner(
                args.aligner,
                Path(args.ref.name),
                Path(args.qry.name),
                work_dir,
                args.prefix,
                args.nCores,
                args.memory_budget,
            )
            fh_in = aln_path.open("r", encoding="utf-8")
            opened_handles.append(fh_in)
            args.infile = fh_in
            args.ftype = ftype
            if delta_path is not None:
                fh_d = delta_path.open("r", encoding="utf-8")
                opened_handles.append(fh_d)
                args.delta = fh_d
            if ssnps and args.sspath is None:
                args.sspath = ssnps

        if args.sspath is None:
            args.sspath = find_tool("kd-show-snps", "show-snps") or "show-snps"

        from kd_syri.scripts.syri import syri as run_syri

        run_syri(args)
        return 0
    finally:
        for fh in opened_handles:
            try:
                fh.close()
            except Exception:
                pass


if __name__ == "__main__":
    raise SystemExit(main())
