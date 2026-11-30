#!/usr/bin/env python3
"""Differential parity and integration suite for kd-syri (AiredaleSyn) vs stock SyRI 1.8.2."""

from __future__ import annotations

import argparse
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def mutate_snps(seq: str, rng: random.Random, rate: float = 0.004) -> str:
    bases = "ACGT"
    arr = list(seq)
    for i in range(len(arr)):
        if rng.random() < rate:
            arr[i] = rng.choice([b for b in bases if b != arr[i]])
    return "".join(arr)


def generate_diverged_two_genome_fixture(tmp: Path) -> tuple[Path, Path]:
    """Generate a 2-chromosome pair with planted synteny, inversion, intra/inter-chr translocation, indels, and SNPs."""
    rng = random.Random(20260403)
    bases = "ACGT"
    chr1 = "".join(rng.choice(bases) for _ in range(180000))
    chr2 = "".join(rng.choice(bases) for _ in range(180000))

    # Chr1: 30kb SYN + 30kb INV + 20kb SYN + 1.2kb DEL + 20kb SYN + 900bp INS + 30kb SYN + 30kb CTX from Chr2 + 48.8kb SYN
    ins = "".join(rng.choice(bases) for _ in range(900))
    ctx_block = mutate_snps(chr2[120000:150000], rng, 0.004)
    q_chr1 = (
        mutate_snps(chr1[:30000], rng, 0.004)
        + revcomp(mutate_snps(chr1[30000:60000], rng, 0.004))
        + mutate_snps(chr1[60000:80000], rng, 0.004)
        + mutate_snps(chr1[81200:100000], rng, 0.004)
        + ins
        + mutate_snps(chr1[100000:130000], rng, 0.004)
        + ctx_block
        + mutate_snps(chr1[130000:], rng, 0.004)
    )

    # Chr2: 30kb SYN + 60kb SYN + 30kb intra-chromosomal TRANS (from 30-60kb) + 30kb SYN (120-150kb moved to Chr1)
    q_chr2 = (
        mutate_snps(chr2[:30000], rng, 0.004)
        + mutate_snps(chr2[60000:120000], rng, 0.004)
        + mutate_snps(chr2[30000:60000], rng, 0.004)
        + mutate_snps(chr2[150000:], rng, 0.004)
    )

    ref_fa = tmp / "syn_ref.fa"
    qry_fa = tmp / "syn_qry.fa"
    ref_fa.write_text(f">Chr1\n{chr1}\n>Chr2\n{chr2}\n", encoding="utf-8")
    qry_fa.write_text(f">Chr1\n{q_chr1}\n>Chr2\n{q_chr2}\n", encoding="utf-8")
    return ref_fa, qry_fa


def run_cmd(cmd: list[str], cwd: Path | None = None, env: dict[str, str] | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)


def compare_syri_outputs(label: str, dir_stock: Path, pref_stock: str, dir_kd: Path, pref_kd: str) -> dict[str, int]:
    s_out = (dir_stock / f"{pref_stock}syri.out").read_text(encoding="utf-8")
    k_out = (dir_kd / f"{pref_kd}syri.out").read_text(encoding="utf-8")
    assert s_out == k_out and len(k_out) > 0, f"[{label}] syri.out MISMATCH!"

    s_vcf = (dir_stock / f"{pref_stock}syri.vcf").read_text(encoding="utf-8")
    k_vcf = (dir_kd / f"{pref_kd}syri.vcf").read_text(encoding="utf-8")
    assert s_vcf == k_vcf and len(k_vcf) > 0, f"[{label}] syri.vcf MISMATCH!"

    s_sum = (dir_stock / f"{pref_stock}syri.summary").read_text(encoding="utf-8")
    k_sum = (dir_kd / f"{pref_kd}syri.summary").read_text(encoding="utf-8")
    assert s_sum == k_sum and len(k_sum) > 0, f"[{label}] syri.summary MISMATCH!"

    counts: dict[str, int] = {}
    for line in k_out.splitlines():
        cols = line.split("\t")
        if len(cols) >= 11:
            ann = cols[10]
            counts[ann] = counts.get(ann, 0) + 1
    n_lines = len(k_out.splitlines())
    print(f"PASS  {label:46s}  ({n_lines} syri.out rows, 0 diffs; types={sorted(counts.keys())})")
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential parity suite for kd-syri vs stock SyRI 1.8.2")
    parser.add_argument("--stock-syri", type=Path, required=True)
    parser.add_argument("--kd-syri", type=Path, required=True)
    parser.add_argument("--minimap2", type=str, default=None, help="Path to minimap2/whippetmap binary")
    parser.add_argument("--mummer-bin", type=Path, default=None, help="Optional kd-mummer4 dist/ directory")
    parser.add_argument(
        "--upstream-test-data",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "test" / "test_data",
    )
    args = parser.parse_args()

    stock_syri = args.stock_syri.resolve()
    kd_syri = args.kd_syri.resolve()
    mm2 = args.minimap2 or shutil.which("whippetmap") or shutil.which("kd-minimap2") or shutil.which("minimap2")

    checks = 0

    # 1. CLI diagnostics and budget validation
    p_ver = run_cmd([str(kd_syri), "--version"])
    assert p_ver.returncode == 0 and b"kd-syri 0.1.0rc1" in p_ver.stdout, f"Unexpected --version: {p_ver.stdout!r}"
    print(f"PASS  {'version_string':46s}  ({p_ver.stdout.decode().strip()})")
    checks += 1

    p_doc = run_cmd([str(kd_syri), "--doctor"])
    assert p_doc.returncode == 0 and b"codename: AiredaleSyn" in p_doc.stdout and b"cython_extensions_ok: yes" in p_doc.stdout
    print(f"PASS  {'doctor_diagnostics':46s}  (rc=0)")
    checks += 1

    p_bad = run_cmd([str(kd_syri), "--memory-budget", "invalid-size"])
    assert p_bad.returncode == 1 and b"invalid --memory-budget" in p_bad.stderr
    print(f"PASS  {'invalid_memory_budget_rejected':46s}  (rc=1)")
    checks += 1

    with tempfile.TemporaryDirectory(prefix="kd_syri_parity_") as td:
        tmp = Path(td)

        # 2. Upstream test_data BAM and PAF parity (tair10_chr4 vs ler_chr4)
        if args.upstream_test_data.is_dir():
            td_ref = args.upstream_test_data / "tair10_chr4.fa.gz"
            td_qry = args.upstream_test_data / "ler_chr4.fa.gz"
            for ftype, fname, tag in [("P", "out.paf", "upstream_chr4_paf"), ("B", "out.bam", "upstream_chr4_bam")]:
                aln = args.upstream_test_data / fname
                ds = tmp / f"{tag}_stock"
                dk = tmp / f"{tag}_kd"
                ds.mkdir()
                dk.mkdir()
                ps = run_cmd([str(stock_syri), "-c", str(aln), "-r", str(td_ref), "-q", str(td_qry), "-F", ftype, "--dir", str(ds), "--prefix", "s_"], cwd=ds)
                pk = run_cmd([str(kd_syri), "-c", str(aln), "-r", str(td_ref), "-q", str(td_qry), "-F", ftype, "--dir", str(dk), "--prefix", "k_"], cwd=dk)
                assert ps.returncode == 0, f"[{tag}] stock failed: {ps.stderr.decode()}"
                assert pk.returncode == 0, f"[{tag}] kd-syri failed: {pk.stderr.decode()}"
                compare_syri_outputs(tag, ds, "s_", dk, "k_")
                checks += 1

        # 3. Synthetic diverged 2-genome fixture (planted SYN, INV, TRANS, DEL, INS, SNP)
        ref_fa, qry_fa = generate_diverged_two_genome_fixture(tmp)

        if mm2:
            paf_file = tmp / "syn_asm5.paf"
            with paf_file.open("wb") as fh:
                pm = subprocess.run(
                    [mm2, "-x", "asm5", "--eqx", "-c", "-r", "2000,5000", "-t", "2", str(ref_fa), str(qry_fa)],
                    stdout=fh,
                    stderr=subprocess.PIPE,
                    check=False,
                )
            assert pm.returncode == 0, f"minimap2 failed: {pm.stderr.decode()}"

            ds = tmp / "syn_paf_stock"
            dk = tmp / "syn_paf_kd"
            dk_b = tmp / "syn_paf_budget"
            dk_nc2 = tmp / "syn_paf_nc2"
            for d in (ds, dk, dk_b, dk_nc2):
                d.mkdir()

            ps = run_cmd([str(stock_syri), "-c", str(paf_file), "-r", str(ref_fa), "-q", str(qry_fa), "-F", "P", "--dir", str(ds), "--prefix", "s_"], cwd=ds)
            pk = run_cmd([str(kd_syri), "-c", str(paf_file), "-r", str(ref_fa), "-q", str(qry_fa), "-F", "P", "--dir", str(dk), "--prefix", "k_"], cwd=dk)
            assert ps.returncode == 0, f"stock syn PAF failed: {ps.stderr.decode()}"
            assert pk.returncode == 0, f"kd-syri syn PAF failed: {pk.stderr.decode()}"
            counts = compare_syri_outputs("syn_2chr_paf_parity", ds, "s_", dk, "k_")
            # Confirm planted rearrangements (synteny, inversion, intra/inter-chr translocation, indels, SNPs) were called
            assert counts.get("SYN", 0) >= 2, f"Expected SYN calls: {counts}"
            assert counts.get("INV", 0) >= 1, f"Expected INV calls: {counts}"
            assert (counts.get("TRANS", 0) + counts.get("INVTR", 0)) >= 2, f"Expected >=2 TRANS calls (intra+inter): {counts}"
            assert counts.get("DEL", 0) >= 1 and counts.get("INS", 0) >= 1 and counts.get("SNP", 0) >= 10, f"Expected DEL/INS/SNP calls: {counts}"
            checks += 1

            # --memory-budget 512M parity + stderr advisory log check
            pkb = run_cmd([str(kd_syri), "--memory-budget", "512M", "-c", str(paf_file), "-r", str(ref_fa), "-q", str(qry_fa), "-F", "P", "--dir", str(dk_b), "--prefix", "b_"], cwd=dk_b)
            assert pkb.returncode == 0, f"kd-syri budget failed: {pkb.stderr.decode()}"
            assert b"[M::kd_syri_budget]" in pkb.stderr
            compare_syri_outputs("syn_2chr_paf_memory_budget_512M", ds, "s_", dk_b, "b_")
            checks += 1

            # --nc 2 multi-chromosome parity
            pk2 = run_cmd([str(kd_syri), "--nc", "2", "-c", str(paf_file), "-r", str(ref_fa), "-q", str(qry_fa), "-F", "P", "--dir", str(dk_nc2), "--prefix", "n2_"], cwd=dk_nc2)
            assert pk2.returncode == 0, f"kd-syri --nc 2 failed: {pk2.stderr.decode()}"
            compare_syri_outputs("syn_2chr_paf_nc2", ds, "s_", dk_nc2, "n2_")
            checks += 1

            # Integrated --aligner minimap2/whippetmap end-to-end check vs stock syri on default asm5 PAF
            paf_def = tmp / "syn_asm5_default.paf"
            with paf_def.open("wb") as fh:
                subprocess.run([mm2, "-x", "asm5", "--eqx", "-c", "-t", "1", str(ref_fa), str(qry_fa)], stdout=fh, stderr=subprocess.PIPE, check=True)
            ds_def = tmp / "syn_def_stock"
            dk_int = tmp / "syn_aligner_mm2"
            ds_def.mkdir()
            dk_int.mkdir()
            ps_def = run_cmd([str(stock_syri), "-c", str(paf_def), "-r", str(ref_fa), "-q", str(qry_fa), "-F", "P", "--dir", str(ds_def), "--prefix", "sd_"], cwd=ds_def)
            assert ps_def.returncode == 0
            env_mm2 = os.environ.copy()
            env_mm2["PATH"] = str(Path(mm2).resolve().parent) + os.pathsep + env_mm2.get("PATH", "")
            aligner_flag = "whippetmap" if Path(mm2).name == "whippetmap" else "minimap2"
            pi = run_cmd([str(kd_syri), "--aligner", aligner_flag, "-r", str(ref_fa), "-q", str(qry_fa), "--dir", str(dk_int), "--prefix", "i_"], cwd=dk_int, env=env_mm2)
            assert pi.returncode == 0, f"kd-syri --aligner {aligner_flag} failed: {pi.stderr.decode()}"
            compare_syri_outputs(f"syn_integrated_aligner_{aligner_flag}", ds_def, "sd_", dk_int, "i_")
            checks += 1

        # 4. Optional kd-mummer4 delta + show-coords + show-snps integration (tests macOS spawn fix under --nc 1 and --nc 2!)
        if args.mummer_bin is not None:
            mbin = args.mummer_bin.resolve()
            env_m4 = os.environ.copy()
            env_m4["PATH"] = str(mbin) + os.pathsep + env_m4.get("PATH", "")
            dm1 = tmp / "syn_m4_nc1"
            dm2 = tmp / "syn_m4_nc2"
            dm1.mkdir()
            dm2.mkdir()
            pm1 = run_cmd([str(kd_syri), "--aligner", "kd-mummer4", "--nc", "1", "-r", str(ref_fa), "-q", str(qry_fa), "--dir", str(dm1), "--prefix", "m1_"], cwd=dm1, env=env_m4)
            assert pm1.returncode == 0, f"kd-syri --aligner kd-mummer4 --nc 1 failed: {pm1.stderr.decode()}"
            pm2 = run_cmd([str(kd_syri), "--aligner", "kd-mummer4", "--nc", "2", "-r", str(ref_fa), "-q", str(qry_fa), "--dir", str(dm2), "--prefix", "m2_"], cwd=dm2, env=env_m4)
            assert pm2.returncode == 0, f"kd-syri --aligner kd-mummer4 --nc 2 failed: {pm2.stderr.decode()}"
            compare_syri_outputs("syn_kd_mummer4_nc1_vs_nc2_spawn_fix", dm1, "m1_", dm2, "m2_")
            checks += 1

    print(f"\nAll {checks} / {checks} kd-syri differential parity checks PASSED with 0 diffs.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
