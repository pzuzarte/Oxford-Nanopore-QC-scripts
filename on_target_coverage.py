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

PROM_HOST  = "prom@PC24B242"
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
        cmd = (
            f"samtools merge -f -@ {THREADS} -b {filelist} {merged} && "
            f"samtools index {merged} && "
            f"mosdepth --by {PROM_BED} --no-abbrev -t {THREADS} {prefix} {merged} ; "
            f"rc=$? ; rm -f {merged} {merged}.bai {filelist} ; exit $rc"
        )
    else:
        cmd = (
            f"samtools merge -f -@ {THREADS} -b {filelist} {merged} && "
            f"samtools index {merged} && "
            f"samtools bedcov {PROM_BED} {merged} > {prefix}.bedcov.txt && "
            f"samtools flagstat {merged} > {prefix}.flagstat.txt ; "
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

def _print_summary(run_id, local_out):
    print(f"\n--- {run_id} ---", flush=True)

    # mosdepth summary
    summary = os.path.join(local_out, f"cov_{run_id}.mosdepth.summary.txt")
    if os.path.exists(summary):
        with open(summary) as f:
            lines = f.readlines()
        # Print the total_region row which summarises all target bases
        print(f"  {'chrom':<20} {'length':>12} {'bases':>12} {'mean':>8} {'min':>6} {'max':>6}")
        for line in lines[1:]:  # skip header
            parts = line.strip().split('\t')
            if len(parts) >= 6:
                print(f"  {parts[0]:<20} {parts[1]:>12} {parts[2]:>12} "
                      f"{float(parts[3]):>8.1f} {parts[4]:>6} {parts[5]:>6}")
        return

    # samtools bedcov fallback
    bedcov = os.path.join(local_out, f"cov_{run_id}.bedcov.txt")
    if os.path.exists(bedcov):
        total_cov_sum = 0.0
        total_len     = 0
        n_regions     = 0
        with open(bedcov) as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 4:
                    length = int(parts[2]) - int(parts[1])
                    cov_sum = float(parts[3])
                    total_cov_sum += cov_sum
                    total_len     += length
                    n_regions     += 1
        mean_cov = total_cov_sum / total_len if total_len > 0 else 0.0
        print(f"  Regions assessed:        {n_regions:,}")
        print(f"  Target bases assessed:   {total_len:,} bp")
        print(f"  Mean on-target coverage: {mean_cov:.1f}x")

    flagstat = os.path.join(local_out, f"cov_{run_id}.flagstat.txt")
    if os.path.exists(flagstat):
        with open(flagstat) as f:
            print(f"\n  flagstat:")
            for line in f:
                print(f"    {line.rstrip()}")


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
