#!/usr/bin/env python3
"""
on_target_coverage.py

Compute on-target coverage for adaptive sampling runs on the PromethION.
Run from the cluster.  Requires SSH key access to the PromethION.

For each run found under DATA_ROOT on the PromethION:
  1. Merges all bam_pass/*.bam files
  2. Runs mosdepth (preferred) or samtools bedcov (fallback)
  3. Rsyncs results back to OUT_DIR on the cluster

Usage:
    python on_target_coverage.py [--force]

    --force   re-run even if output already exists for a run
"""

import argparse
import glob
import os
import subprocess
import sys

PROM_HOST  = "prom@10.13.3.129"
SSH_KEY    = os.path.expanduser("~/.ssh/id_ont_prom")
DATA_ROOT  = "/data"
BED_SRC    = "/.mounts/labs/simpsonlab/users/pzuzarte/adaptiveBED"
PROM_BED   = "/tmp/ont_adaptive_target.bed"
OUT_DIR    = "/.mounts/labs/simpsonlab/users/pzuzarte/coverage"
THREADS    = 8


# ---------------------------------------------------------------------------
# SSH / rsync helpers

def _ssh(cmd, timeout=3600):
    r = subprocess.run(
        ["ssh", "-i", SSH_KEY, "-o", "ConnectTimeout=30",
         "-o", "BatchMode=yes", PROM_HOST, "bash", "-c", cmd],
        capture_output=True, text=True, timeout=timeout,
    )
    return r.stdout.strip(), r.stderr.strip(), r.returncode


def _rsync_to_prom(local_path, remote_path):
    r = subprocess.run(
        ["rsync", "-az", "-e", f"ssh -i {SSH_KEY}", local_path,
         f"{PROM_HOST}:{remote_path}"],
        capture_output=True, text=True,
    )
    return r.returncode, r.stderr


def _rsync_from_prom(remote_glob, local_dir):
    r = subprocess.run(
        ["rsync", "-az", "-e", f"ssh -i {SSH_KEY}",
         f"{PROM_HOST}:{remote_glob}", local_dir + "/"],
        capture_output=True, text=True,
    )
    return r.returncode, r.stderr


# ---------------------------------------------------------------------------
# Run discovery

def find_bam_pass_dirs():
    """Return list of bam_pass directories found under DATA_ROOT."""
    stdout, _, _ = _ssh(
        f"find {DATA_ROOT} -maxdepth 5 -type d -name 'bam_pass' 2>/dev/null"
    )
    return [d for d in stdout.splitlines() if d.strip()]


# ---------------------------------------------------------------------------
# BED sync

def sync_bed():
    beds = sorted(glob.glob(os.path.join(BED_SRC, "*.bed")))
    if not beds:
        print(f"[coverage] ERROR: no BED file found in {BED_SRC}", flush=True)
        sys.exit(1)
    bed = beds[0]
    print(f"[coverage] Uploading BED: {os.path.basename(bed)}", flush=True)
    rc, err = _rsync_to_prom(bed, PROM_BED)
    if rc != 0:
        print(f"[coverage] ERROR uploading BED: {err}", flush=True)
        sys.exit(1)


# ---------------------------------------------------------------------------
# Coverage calculation

def _has_mosdepth():
    _, _, rc = _ssh("which mosdepth 2>/dev/null")
    return rc == 0


def _count_bams(bam_pass_dir):
    stdout, _, _ = _ssh(f"ls {bam_pass_dir}/*.bam 2>/dev/null | wc -l")
    try:
        return int(stdout.strip())
    except ValueError:
        return 0


def run_coverage(bam_pass_dir, force=False):
    run_id    = os.path.basename(os.path.dirname(bam_pass_dir))
    local_out = os.path.join(OUT_DIR, run_id)
    merged    = f"/tmp/cov_{run_id}.bam"
    prefix    = f"/tmp/cov_{run_id}"

    # Skip if already done
    if not force and os.path.isdir(local_out) and os.listdir(local_out):
        print(f"[coverage] {run_id} -- output exists, skipping (--force to rerun)",
              flush=True)
        _print_summary(run_id, local_out)
        return

    n_bams = _count_bams(bam_pass_dir)
    if n_bams == 0:
        print(f"[coverage] {run_id} -- no BAMs in {bam_pass_dir}", flush=True)
        return

    print(f"[coverage] {run_id} -- {n_bams} BAMs found", flush=True)

    # Write a filelist on the PromethION to avoid ARG_MAX limits
    filelist = f"/tmp/cov_{run_id}_bams.txt"
    _ssh(f"ls {bam_pass_dir}/*.bam > {filelist}")

    use_mosdepth = _has_mosdepth()
    tool = "mosdepth" if use_mosdepth else "samtools bedcov"
    print(f"[coverage] {run_id} -- merging + {tool} (this may take a while)...",
          flush=True)

    if use_mosdepth:
        # mosdepth summary.txt contains both a "total" (genome-wide) row and a
        # "total_region" (on-target) row, giving us on-target, off-target, and
        # actual enrichment from a single run.
        cmd = (
            f"samtools merge -f -@ {THREADS} -b {filelist} {merged} && "
            f"samtools index {merged} && "
            f"mosdepth --by {PROM_BED} --no-abbrev -t {THREADS} {prefix} {merged} ; "
            f"rc=$? ; rm -f {merged} {merged}.bai {filelist} ; exit $rc"
        )
    else:
        # Fallback: bedcov for on-target, samtools coverage for genome-wide mean.
        cmd = (
            f"samtools merge -f -@ {THREADS} -b {filelist} {merged} && "
            f"samtools index {merged} && "
            f"samtools bedcov {PROM_BED} {merged} > {prefix}.bedcov.txt && "
            f"samtools coverage {merged} > {prefix}.coverage.txt ; "
            f"rc=$? ; rm -f {merged} {merged}.bai {filelist} ; exit $rc"
        )

    _, stderr, rc = _ssh(cmd, timeout=7200)
    if rc != 0:
        print(f"[coverage] {run_id} -- ERROR: {stderr[:500]}", flush=True)
        return

    # Fetch results
    os.makedirs(local_out, exist_ok=True)
    rc2, err2 = _rsync_from_prom(f"{prefix}.*", local_out)
    if rc2 != 0:
        print(f"[coverage] {run_id} -- rsync results failed: {err2}", flush=True)
        return

    # Clean up remote temp files
    _ssh(f"rm -f {prefix}.*")

    _print_summary(run_id, local_out)


# ---------------------------------------------------------------------------
# Summary printing

def _parse_mosdepth_summary(summary_path):
    """
    Parse mosdepth summary.txt.
    Returns dict with keys: on_target_mean, on_target_len,
    genome_mean, genome_len, off_target_mean, enrichment.
    """
    rows = {}
    with open(summary_path) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 4 or parts[0] == 'chrom':
                continue
            name = parts[0]
            rows[name] = {
                'length': int(parts[1]),
                'bases':  int(parts[2]),
                'mean':   float(parts[3]),
            }

    result = {}
    if 'total_region' in rows and 'total' in rows:
        on  = rows['total_region']
        tot = rows['total']
        result['on_target_mean'] = on['mean']
        result['on_target_len']  = on['length']
        result['genome_mean']    = tot['mean']
        result['genome_len']     = tot['length']
        off_len   = tot['length'] - on['length']
        off_bases = tot['bases']  - on['bases']
        result['off_target_mean'] = off_bases / off_len if off_len > 0 else 0.0
        result['enrichment'] = (
            on['mean'] / result['off_target_mean']
            if result['off_target_mean'] > 0 else None
        )
    return result


def _parse_bedcov_coverage(bedcov_path, coverage_path):
    """
    Parse samtools bedcov (on-target) and samtools coverage (genome-wide).
    Returns same keys as _parse_mosdepth_summary.
    """
    result = {}

    # On-target from bedcov
    total_cov_sum = 0.0
    total_len     = 0
    n_regions     = 0
    with open(bedcov_path) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 4:
                length = int(parts[2]) - int(parts[1])
                total_cov_sum += float(parts[3])
                total_len     += length
                n_regions     += 1
    result['on_target_mean'] = total_cov_sum / total_len if total_len > 0 else 0.0
    result['on_target_len']  = total_len
    result['n_regions']      = n_regions

    # Genome-wide from samtools coverage
    # columns: rname startpos endpos numreads covbases coverage meandepth ...
    if os.path.exists(coverage_path):
        genome_bases = 0.0
        genome_len   = 0
        with open(coverage_path) as f:
            for line in f:
                if line.startswith('#'):
                    continue
                parts = line.strip().split('\t')
                if len(parts) >= 7:
                    chrom_len  = int(parts[2])
                    mean_depth = float(parts[6])
                    genome_bases += mean_depth * chrom_len
                    genome_len   += chrom_len
        if genome_len > 0:
            result['genome_len']  = genome_len
            result['genome_mean'] = genome_bases / genome_len
            off_len   = genome_len - total_len
            off_bases = genome_bases - total_cov_sum
            result['off_target_mean'] = off_bases / off_len if off_len > 0 else 0.0
            result['enrichment'] = (
                result['on_target_mean'] / result['off_target_mean']
                if result['off_target_mean'] > 0 else None
            )
    return result


def _print_summary(run_id, local_out):
    print(f"\n--- {run_id} ---", flush=True)

    # mosdepth path
    summary = os.path.join(local_out, f"cov_{run_id}.mosdepth.summary.txt")
    if os.path.exists(summary):
        stats = _parse_mosdepth_summary(summary)
        if stats:
            print(f"  Mean on-target coverage:  {stats['on_target_mean']:.1f}x")
            print(f"  Mean off-target coverage: {stats['off_target_mean']:.2f}x")
            if stats.get('enrichment') is not None:
                print(f"  Actual enrichment:        {stats['enrichment']:.1f}x")
            print(f"  Genome-wide mean depth:   {stats['genome_mean']:.2f}x")
            print(f"  Target region length:     {stats['on_target_len']:,} bp")
        return

    # samtools bedcov + coverage fallback
    bedcov   = os.path.join(local_out, f"cov_{run_id}.bedcov.txt")
    coverage = os.path.join(local_out, f"cov_{run_id}.coverage.txt")
    if os.path.exists(bedcov):
        stats = _parse_bedcov_coverage(bedcov, coverage)
        print(f"  Regions assessed:         {stats.get('n_regions', 'N/A'):,}")
        print(f"  Target region length:     {stats['on_target_len']:,} bp")
        print(f"  Mean on-target coverage:  {stats['on_target_mean']:.1f}x")
        if 'off_target_mean' in stats:
            print(f"  Mean off-target coverage: {stats['off_target_mean']:.2f}x")
        if stats.get('enrichment') is not None:
            print(f"  Actual enrichment:        {stats['enrichment']:.1f}x")
        if 'genome_mean' in stats:
            print(f"  Genome-wide mean depth:   {stats['genome_mean']:.2f}x")


# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="On-target coverage for adaptive sampling runs")
    parser.add_argument("--force", action="store_true",
                        help="Re-run even if output already exists")
    args = parser.parse_args()

    print("[coverage] Searching for runs on PromethION...", flush=True)
    bam_dirs = find_bam_pass_dirs()
    if not bam_dirs:
        print("[coverage] No bam_pass directories found under /data", flush=True)
        sys.exit(1)

    print(f"[coverage] Found {len(bam_dirs)} run(s):", flush=True)
    for d in bam_dirs:
        print(f"  {d}", flush=True)

    sync_bed()
    os.makedirs(OUT_DIR, exist_ok=True)

    for bam_dir in bam_dirs:
        run_coverage(bam_dir, force=args.force)

    print(f"\n[coverage] Done. Results in {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
