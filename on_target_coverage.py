#!/usr/bin/env python3
"""
on_target_coverage.py

Compute on-target coverage for adaptive sampling runs.

Two modes:

  Local mode (BAMs already on cluster NFS -- preferred for completed runs):
    python on_target_coverage.py --localBamDir /path/to/bam_pass [--force]

  SSH mode (BAMs on PromethION -- for active runs):
    python on_target_coverage.py /data/run1 /data/run2 ... [--force]
    Each positional argument is the run directory on the PromethION
    (the parent of bam_pass/).

  --force   re-run even if output already exists for a run
"""

import argparse
import glob
import os
import shlex
import subprocess
import sys

PROM_HOST       = "prom@10.13.3.129"
SSH_KEY         = os.path.expanduser("~/.ssh/id_ont_prom")
BED_SRC         = "/.mounts/labs/simpsonlab/users/pzuzarte/adaptiveBED"
PROM_BED        = "/tmp/ont_adaptive_target.bed"
OUT_DIR         = "/.mounts/labs/simpsonlab/users/pzuzarte/coverage"
THREADS         = 8
SAMTOOLS        = "/home/linuxbrew/.linuxbrew/Cellar/samtools/1.21/bin/samtools"
LOCAL_SAMTOOLS  = "samtools"   # used in local mode; must be on PATH (conda env)


# ---------------------------------------------------------------------------
# SSH / rsync helpers

def _ssh(cmd, timeout=3600):
    # Pass the entire "bash -lc 'CMD'" as one SSH argument so bash receives
    # the full command string as its -c argument, not just the first word.
    r = subprocess.run(
        ["ssh", "-i", SSH_KEY, "-o", "ConnectTimeout=30",
         "-o", "BatchMode=yes", PROM_HOST, f"bash -lc {shlex.quote(cmd)}"],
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
# Local runner (cluster NFS mode)

def _local(cmd, timeout=7200):
    r = subprocess.run(
        ["bash", "-c", cmd],
        capture_output=True, text=True, timeout=timeout,
    )
    return r.stdout.strip(), r.stderr.strip(), r.returncode


def run_coverage_local(bam_pass_dir, force=False, bed_ncols=3):
    """Run samtools directly on a local NFS bam_pass directory."""
    bam_pass_dir = bam_pass_dir.rstrip("/")
    run_id    = os.path.basename(os.path.dirname(bam_pass_dir))
    local_out = os.path.join(OUT_DIR, run_id)
    prefix    = os.path.join(local_out, f"cov_{run_id}")

    if not force and os.path.isdir(local_out) and os.listdir(local_out):
        print(f"[coverage] {run_id} -- output exists, skipping (--force to rerun)",
              flush=True)
        _print_summary(run_id, local_out, bed_ncols=bed_ncols)
        return

    bams = sorted(glob.glob(os.path.join(bam_pass_dir, "*.bam")))
    if not bams:
        print(f"[coverage] {run_id} -- no BAMs in {bam_pass_dir}", flush=True)
        return

    print(f"[coverage] {run_id} -- {len(bams)} BAMs found (local NFS)", flush=True)
    os.makedirs(local_out, exist_ok=True)

    beds = sorted(glob.glob(os.path.join(BED_SRC, "*.bed")))
    if not beds:
        print(f"[coverage] ERROR: no BED file in {BED_SRC}", flush=True)
        return
    bed = beds[0]
    print(f"[coverage] BED: {os.path.basename(bed)}", flush=True)

    ST = LOCAL_SAMTOOLS
    print(f"[coverage] {run_id} -- running samtools bedcov (this may take a while)...",
          flush=True)
    cmd = (
        f"{ST} bedcov {bed} {bam_pass_dir}/*.bam"
        f" > {prefix}.bedcov.txt && "
        f"{ST} coverage {bam_pass_dir}/*.bam"
        f" > {prefix}.coverage.txt && "
        f"find {bam_pass_dir} -name '*.bam' -print0"
        f" | xargs -0 -P{THREADS} -n1 {ST} index 2>/dev/null ; "
        f"( find {bam_pass_dir} -name '*.bam' -print0"
        f" | xargs -0 -I{{}} {ST} view -L {bed} -F 4 {{}} 2>/dev/null )"
        f" | awk '{{print length($10)}}'"
        f" | sort -n"
        f" | awk 'BEGIN{{n=0;sum=0}}"
        f" {{a[n++]=$1;sum+=$1}}"
        f" END{{if(n==0){{print \"0 0 0 0\";exit}};"
        f"mean=sum/n;"
        f"if(n%2==1)median=a[int(n/2)];else median=(a[n/2-1]+a[n/2])/2;"
        f"target=sum*0.5;cumsum=0;n50=0;"
        f"for(i=n-1;i>=0;i--){{cumsum+=a[i];if(cumsum>=target){{n50=a[i];break}}}};"
        f"printf \"%.1f %d %d %d\\n\",mean,median,n50,n}}'"
        f" > {prefix}.ontarget_readlen.txt"
    )

    stdout, stderr, rc = _local(cmd)
    if rc != 0:
        err_msg = (stderr or stdout)[:1000]
        print(f"[coverage] {run_id} -- ERROR: {err_msg}", flush=True)
        return

    _print_summary(run_id, local_out, bed_ncols=bed_ncols)


# ---------------------------------------------------------------------------
# BED sync

def _bed_ncols():
    """Return the number of columns in the target BED file."""
    beds = sorted(glob.glob(os.path.join(BED_SRC, "*.bed")))
    if not beds:
        return 3
    with open(beds[0]) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith(('#', 'track', 'browser')):
                return len(line.split('\t'))
    return 3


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
    _, _, rc = _ssh("which mosdepth >/dev/null 2>&1")
    return rc == 0


def _count_bams(bam_pass_dir):
    stdout, _, _ = _ssh(f"ls {bam_pass_dir}/*.bam 2>/dev/null | wc -l")
    try:
        return int(stdout.strip())
    except ValueError:
        return 0


def run_coverage(bam_pass_dir, force=False, bed_ncols=3):
    run_id    = os.path.basename(os.path.dirname(bam_pass_dir))
    local_out = os.path.join(OUT_DIR, run_id)
    prefix    = f"/tmp/cov_{run_id}"

    # Skip if already done
    if not force and os.path.isdir(local_out) and os.listdir(local_out):
        print(f"[coverage] {run_id} -- output exists, skipping (--force to rerun)",
              flush=True)
        _print_summary(run_id, local_out, bed_ncols=bed_ncols)
        return

    n_bams = _count_bams(bam_pass_dir)
    if n_bams == 0:
        print(f"[coverage] {run_id} -- no BAMs in {bam_pass_dir}", flush=True)
        return

    print(f"[coverage] {run_id} -- {n_bams} BAMs found", flush=True)

    use_mosdepth = _has_mosdepth()
    ST = SAMTOOLS

    if use_mosdepth:
        # mosdepth needs a single merged+indexed BAM
        merged   = f"{prefix}.bam"
        filelist = f"{prefix}_bams.txt"
        print(f"[coverage] {run_id} -- merging + mosdepth (this may take a while)...",
              flush=True)
        cmd = (
            f"ls {bam_pass_dir}/*.bam > {filelist} && "
            f"{ST} merge -f -@ {THREADS} -b {filelist} {merged} && "
            f"{ST} index {merged} && "
            f"mosdepth --by {PROM_BED} --no-abbrev -t {THREADS} {prefix} {merged} ; "
            f"rc=$? ; rm -f {merged} {merged}.bai {filelist} ; exit $rc"
        )
    else:
        # Pass all BAMs directly -- bedcov and coverage both accept multiple
        # input files and aggregate without a merge step.
        # With 85 BAMs the glob stays well within ARG_MAX.
        print(f"[coverage] {run_id} -- running samtools bedcov (this may take a while)...",
              flush=True)
        cmd = (
            f"{ST} bedcov {PROM_BED} {bam_pass_dir}/*.bam"
            f" > {prefix}.bedcov.txt && "
            f"{ST} coverage {bam_pass_dir}/*.bam"
            f" > {prefix}.coverage.txt && "
            # Index all BAMs in parallel (required for samtools view -L).
            f"find {bam_pass_dir} -name '*.bam' -print0"
            f" | xargs -0 -P{THREADS} -n1 {ST} index 2>/dev/null ; "
            # samtools view only accepts ONE input BAM; extra positional
            # args are treated as region strings, not BAM files.
            # Run view on each BAM individually via xargs -I{} and pipe
            # all SAM records to a single awk for the mean read length.
            # samtools view only accepts ONE input BAM; extra positional
            # args are treated as region strings, not BAM files.
            # Run view on each BAM individually via xargs -I{} and pipe
            # all SAM records through sort+awk to compute mean, median, N50.
            f"( find {bam_pass_dir} -name '*.bam' -print0"
            f" | xargs -0 -I{{}} {ST} view -L {PROM_BED} -F 4 {{}} 2>/dev/null )"
            f" | awk '{{print length($10)}}'"
            f" | sort -n"
            f" | awk 'BEGIN{{n=0;sum=0}}"
            f" {{a[n++]=$1;sum+=$1}}"
            f" END{{if(n==0){{print \"0 0 0 0\";exit}};"
            f"mean=sum/n;"
            f"if(n%2==1)median=a[int(n/2)];else median=(a[n/2-1]+a[n/2])/2;"
            f"target=sum*0.5;cumsum=0;n50=0;"
            f"for(i=n-1;i>=0;i--){{cumsum+=a[i];if(cumsum>=target){{n50=a[i];break}}}};"
            f"printf \"%.1f %d %d %d\\n\",mean,median,n50,n}}'"
            f" > {prefix}.ontarget_readlen.txt"
        )

    stdout, stderr, rc = _ssh(cmd, timeout=7200)
    if rc != 0:
        err_msg = (stderr or stdout)[:1000]
        print(f"[coverage] {run_id} -- ERROR: {err_msg}", flush=True)
        return

    # Fetch results
    os.makedirs(local_out, exist_ok=True)
    rc2, err2 = _rsync_from_prom(f"{prefix}.*", local_out)
    if rc2 != 0:
        print(f"[coverage] {run_id} -- rsync results failed: {err2}", flush=True)
        return

    # Clean up remote temp files
    _ssh(f"rm -f {prefix}.*")

    _print_summary(run_id, local_out, bed_ncols=bed_ncols)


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


def _parse_bedcov_coverage(bedcov_path, coverage_path, bed_ncols=3):
    """
    Parse samtools bedcov (on-target) and samtools coverage (genome-wide).
    Returns same keys as _parse_mosdepth_summary.

    bed_ncols: number of columns in the original BED file.  bedcov appends
    one depth column per input BAM after all BED columns, so depth values
    start at index bed_ncols.
    """
    result = {}

    # On-target from bedcov.
    # With multiple input BAMs, samtools bedcov emits one depth column per BAM;
    # sum all depth columns (starting at bed_ncols) per region.
    total_cov_sum = 0.0
    total_len     = 0
    n_regions     = 0
    with open(bedcov_path) as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) > bed_ncols:
                length = int(parts[2]) - int(parts[1])
                depth  = sum(float(x) for x in parts[bed_ncols:] if x)
                total_cov_sum += depth
                total_len     += length
                n_regions     += 1
    result['on_target_mean'] = total_cov_sum / total_len if total_len > 0 else 0.0
    result['on_target_len']  = total_len
    result['n_regions']      = n_regions

    # Genome-wide from samtools coverage
    # columns: rname startpos endpos numreads covbases coverage meandepth ...
    if os.path.exists(coverage_path):
        genome_bases  = 0.0
        genome_len    = 0
        total_mapped  = 0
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
                if len(parts) >= 4:
                    total_mapped += int(parts[3])
        if genome_len > 0:
            result['genome_len']      = genome_len
            result['genome_mean']     = genome_bases / genome_len
            result['total_mapped']    = total_mapped
            off_len   = genome_len - total_len
            off_bases = genome_bases - total_cov_sum
            result['off_target_mean'] = off_bases / off_len if off_len > 0 else 0.0
            result['enrichment'] = (
                result['on_target_mean'] / result['off_target_mean']
                if result['off_target_mean'] > 0 else None
            )
    return result


def _print_summary(run_id, local_out, bed_ncols=3):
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
        stats = _parse_bedcov_coverage(bedcov, coverage, bed_ncols=bed_ncols)
        print(f"  Regions assessed:         {stats.get('n_regions', 'N/A'):,}")
        print(f"  Target region length:     {stats['on_target_len']:,} bp")
        print(f"  Mean on-target coverage:  {stats['on_target_mean']:.1f}x")
        if 'off_target_mean' in stats:
            print(f"  Mean off-target coverage: {stats['off_target_mean']:.2f}x")
        if stats.get('enrichment') is not None:
            print(f"  Actual enrichment:        {stats['enrichment']:.1f}x")
        if 'genome_mean' in stats:
            print(f"  Genome-wide mean depth:   {stats['genome_mean']:.2f}x")

        readlen_file = os.path.join(local_out, f"cov_{run_id}.ontarget_readlen.txt")
        if os.path.exists(readlen_file):
            try:
                parts = open(readlen_file).read().strip().split()
                mean_rl   = float(parts[0])
                median_rl = int(parts[1])
                n50_rl    = int(parts[2])
                n_on_tgt  = int(parts[3]) if len(parts) >= 4 else 0
                if mean_rl > 0:
                    print(f"  Mean on-target read len:  {mean_rl:.0f} bp")
                    print(f"  Median on-target read len:{median_rl:,} bp")
                    print(f"  On-target read N50:       {n50_rl:,} bp")
                    if n_on_tgt > 0 and stats.get('total_mapped', 0) > 0:
                        pct = n_on_tgt / stats['total_mapped'] * 100
                        print(f"  On-target reads:          {n_on_tgt:,} / {stats['total_mapped']:,} ({pct:.1f}%)")
            except (ValueError, OSError, IndexError):
                pass


# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="On-target coverage for adaptive sampling runs",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Each RUN_DIR is the run directory on the PromethION "
            "(parent of bam_pass/).\n"
            "Example:\n"
            "  python on_target_coverage.py /data/run1 /data/run2"
        ),
    )
    parser.add_argument("run_dirs", nargs="*", metavar="RUN_DIR",
                        help="Run directory on the PromethION (parent of bam_pass/). "
                             "SSH mode only; omit when using --localBamDir.")
    parser.add_argument("--localBamDir", metavar="BAM_DIR",
                        help="Local NFS path to bam_pass/. "
                             "Skips SSH; preferred for completed runs on cluster.")
    parser.add_argument("--force", action="store_true",
                        help="Re-run even if output already exists")
    args = parser.parse_args()

    if not args.localBamDir and not args.run_dirs:
        parser.error("Provide either --localBamDir or one or more RUN_DIR arguments.")

    os.makedirs(OUT_DIR, exist_ok=True)
    bed_ncols = _bed_ncols()
    print(f"[coverage] BED file has {bed_ncols} columns", flush=True)

    if args.localBamDir:
        run_coverage_local(args.localBamDir, force=args.force, bed_ncols=bed_ncols)
    else:
        sync_bed()
        print(f"[coverage] Processing {len(args.run_dirs)} run(s):", flush=True)
        for run_dir in args.run_dirs:
            run_dir = run_dir.rstrip("/")
            stdout, _, _ = _ssh(
                f"find {run_dir} -maxdepth 6 -type d -name 'bam_pass' 2>/dev/null | head -1"
            )
            bam_pass = stdout.strip()
            if not bam_pass:
                print(f"[coverage] {os.path.basename(run_dir)} -- no bam_pass found under {run_dir}",
                      flush=True)
                continue
            print(f"  {bam_pass}", flush=True)
            run_coverage(bam_pass, force=args.force, bed_ncols=bed_ncols)

    print(f"\n[coverage] Done. Results in {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
