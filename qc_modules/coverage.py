"""
On-target coverage stats loader.

Reads the output files produced by on_target_coverage.py and returns a dict
of coverage metrics for inclusion in the QC report.
"""

import glob
import os


def _bed_ncols_from_file(bed_path):
    if not bed_path or not os.path.exists(bed_path):
        return 4
    with open(bed_path) as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith(('#', 'track', 'browser')):
                return len(line.split('\t'))
    return 4


def load_coverage_stats(coverage_dir, bed_path=None):
    """
    Load pre-computed on-target coverage stats from a directory produced by
    on_target_coverage.py.

    coverage_dir : path to the run-specific output directory, e.g.
                   /.mounts/.../coverage/20261208_1425_3C_PBQ47497_ffb6c72d/
    bed_path     : optional path to the target BED file (used to detect how
                   many BED columns precede the depth columns in bedcov output;
                   defaults to 4 if not provided).

    Returns a dict with keys (all optional depending on available files):
        on_target_mean      -- mean depth over target regions (float)
        off_target_mean     -- mean depth off-target (float)
        enrichment          -- on_target_mean / off_target_mean (float)
        genome_mean         -- genome-wide mean depth (float)
        on_target_len       -- total target length in bp (int)
        n_regions           -- number of BED regions assessed (int)
        on_target_read_len  -- mean read length for on-target reads (float)

    Returns None if no bedcov file is found in coverage_dir.
    """
    bed_ncols = _bed_ncols_from_file(bed_path)

    bedcov_files = sorted(glob.glob(os.path.join(coverage_dir, "*.bedcov.txt")))
    if not bedcov_files:
        return None

    bedcov_path = bedcov_files[0]
    base = os.path.basename(bedcov_path)
    run_id = base[len("cov_"):] if base.startswith("cov_") else base
    run_id = run_id[:-len(".bedcov.txt")]

    coverage_path = os.path.join(coverage_dir, f"cov_{run_id}.coverage.txt")
    readlen_path  = os.path.join(coverage_dir, f"cov_{run_id}.ontarget_readlen.txt")

    # --- On-target from bedcov -----------------------------------------------
    total_cov_sum = 0.0
    total_len     = 0
    n_regions     = 0
    with open(bedcov_path) as fh:
        for line in fh:
            parts = line.strip().split('\t')
            if len(parts) > bed_ncols:
                length = int(parts[2]) - int(parts[1])
                depth  = sum(float(x) for x in parts[bed_ncols:] if x)
                total_cov_sum += depth
                total_len     += length
                n_regions     += 1

    if total_len == 0:
        return None

    on_target_mean = total_cov_sum / total_len
    result = {
        'on_target_mean': round(on_target_mean, 1),
        'on_target_len':  total_len,
        'n_regions':      n_regions,
    }

    # --- Genome-wide from samtools coverage ----------------------------------
    if os.path.exists(coverage_path):
        genome_bases = 0.0
        genome_len   = 0
        total_mapped = 0
        with open(coverage_path) as fh:
            for line in fh:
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
            genome_mean = genome_bases / genome_len
            off_len     = genome_len - total_len
            off_bases   = genome_bases - total_cov_sum
            off_mean    = off_bases / off_len if off_len > 0 else 0.0
            enrichment  = on_target_mean / off_mean if off_mean > 0 else None
            result['genome_mean']     = round(genome_mean, 2)
            result['genome_len']      = genome_len
            result['total_mapped']    = total_mapped
            result['off_target_mean'] = round(off_mean, 2)
            result['enrichment']      = round(enrichment, 1) if enrichment is not None else None

    # --- On-target read length stats and % on-target reads -------------------
    if os.path.exists(readlen_path):
        try:
            parts = open(readlen_path).read().strip().split()
            mean_rl  = float(parts[0])
            median_rl = int(parts[1])
            n50_rl    = int(parts[2])
            n_on_tgt  = int(parts[3]) if len(parts) >= 4 else 0
            if mean_rl > 0:
                result['on_target_read_len']        = round(mean_rl, 0)
                result['on_target_read_len_median'] = median_rl
                result['on_target_read_len_n50']    = n50_rl
            if n_on_tgt > 0 and result.get('total_mapped', 0) > 0:
                result['n_on_target_reads'] = n_on_tgt
                result['pct_on_target']     = round(n_on_tgt / result['total_mapped'] * 100, 1)
        except (ValueError, OSError, IndexError):
            pass

    return result
