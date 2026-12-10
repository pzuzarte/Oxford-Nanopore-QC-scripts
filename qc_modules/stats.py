import pandas as pd


def compute_n50(pf_df):
    """
    Compute N50 from a pass-filter DataFrame sorted by length (desc).
    Returns None if the DataFrame is empty.
    """
    if pf_df.empty:
        return None
    sorted_df = pf_df.sort_values('sequence_length_template', ascending=False).copy()
    sorted_df['cumsum'] = sorted_df['sequence_length_template'].cumsum()
    total = sorted_df['sequence_length_template'].sum()
    row = sorted_df[sorted_df['cumsum'] <= total / 2]
    if row.empty:
        return int(sorted_df['sequence_length_template'].iloc[0])
    return int(row['sequence_length_template'].iloc[-1])


def compute_stats(df, cutoff_length=20000):
    """
    Compute summary statistics from a sequencing summary DataFrame.

    Parameters
    ----------
    df : pd.DataFrame
        Full dataframe (pass + fail reads).
    cutoff_length : int
        Read length threshold for proportion-above metric.

    Returns
    -------
    dict
    """
    pf = df[df['passes_filtering'] == True]

    total_reads = len(df)
    pf_reads = len(pf)
    pct_pf = round((pf_reads / total_reads * 100), 2) if total_reads > 0 else 0.0

    yield_gb = round(df['sequence_length_template'].sum() / 1e9, 3)
    pf_yield_gb = round(pf['sequence_length_template'].sum() / 1e9, 3)

    run_time_hr = round(df['start_time'].max() / 3600, 2)

    # Channels that produced a read in the first 10 minutes — proxy for
    # pores available for sequencing at the start of the run.
    pores_t0 = int(df[df['start_time'] <= 600]['channel'].nunique())

    n50 = compute_n50(pf)

    mean_read_length = round(pf['sequence_length_template'].mean(), 0) if pf_reads > 0 else 0
    sd_read_length = round(pf['sequence_length_template'].std(), 0) if pf_reads > 0 else 0
    max_read_length = int(pf['sequence_length_template'].max()) if pf_reads > 0 else 0

    mean_qscore = round(pf['mean_qscore_template'].mean(), 2) if pf_reads > 0 else 0

    pf_above = pf[pf['sequence_length_template'] >= cutoff_length]
    total_pf_bases = pf['sequence_length_template'].sum()
    bases_above = pf_above['sequence_length_template'].sum()
    prop_above = round(bases_above / total_pf_bases, 4) if total_pf_bases > 0 else 0.0

    top10 = (
        pf.sort_values('sequence_length_template', ascending=False)
        .head(10)[['read_id', 'sequence_length_template']]
        .reset_index(drop=True)
    )
    top10.index += 1  # 1-based rank

    return {
        'run_time_hr': run_time_hr,
        'pores_t0': pores_t0,
        'total_reads': total_reads,
        'pf_reads': pf_reads,
        'pct_pf': pct_pf,
        'yield_gb': yield_gb,
        'pf_yield_gb': pf_yield_gb,
        'n50': n50,
        'mean_read_length': int(mean_read_length),
        'sd_read_length': int(sd_read_length),
        'max_read_length': max_read_length,
        'mean_qscore': mean_qscore,
        'cutoff_length': cutoff_length,
        'prop_above_cutoff': prop_above,
        'top10_reads': top10,
    }


def write_summary_txt(stats, outpath, adaptive_stats=None):
    """Write a human-readable summary text file."""
    with open(outpath, 'w') as f:
        print(f"Run time:                         {stats['run_time_hr']} hrs", file=f)
        print(f"Pores available @ T=0:            {stats['pores_t0']:,}", file=f)
        print(f"Total reads:                      {stats['total_reads']:,}", file=f)
        print(f"Pass-filter reads:                {stats['pf_reads']:,}", file=f)
        print(f"% pass-filter:                    {stats['pct_pf']} %", file=f)
        print(f"Total yield:                      {stats['yield_gb']} Gb", file=f)
        print(f"Pass-filter yield:                {stats['pf_yield_gb']} Gb", file=f)
        print(f"N50:                              {stats['n50']:,} bp", file=f)
        print(f"Mean PF read length:              {stats['mean_read_length']:,} bp", file=f)
        print(f"SD PF read length:                {stats['sd_read_length']:,} bp", file=f)
        print(f"Longest PF read:                  {stats['max_read_length']:,} bp", file=f)
        print(f"Mean PF Q-score:                  {stats['mean_qscore']}", file=f)
        print(
            f"Proportion PF bases >= {stats['cutoff_length']:,} bp:  {stats['prop_above_cutoff']}",
            file=f,
        )
        print("\nTop 10 longest PF reads:", file=f)
        print(stats['top10_reads'].to_string(index=True), file=f)

        if adaptive_stats:
            print("\n--- Adaptive Sampling ---", file=f)
            print(f"Run time at analysis:             {adaptive_stats.get('run_time_hr', 'N/A')} hr", file=f)
            print(f"Reads rejected (adaptive):        {adaptive_stats['n_rejected']:,}", file=f)
            print(f"Rejection rate:                   {adaptive_stats['rej_rate']} %", file=f)
            if adaptive_stats.get('expected_rej_rate') is not None:
                print(
                    f"Expected rejection rate:          {adaptive_stats['expected_rej_rate']} %",
                    file=f,
                )
                print(
                    f"Adaptive sampling efficiency:     {adaptive_stats['efficiency']} %",
                    file=f,
                )
                print(
                    f"Theoretical max enrichment:       {adaptive_stats['theo_enrichment']}x",
                    file=f,
                )
                print(
                    "  (Actual enrichment requires alignment-based on-target rate.)",
                    file=f,
                )
            if adaptive_stats.get('bases_wasted_mb') is not None:
                print(
                    f"Bases in rejected reads:          {adaptive_stats['bases_wasted_mb']:,} Mb",
                    file=f,
                )
            if adaptive_stats.get('decision_latency_s') is not None:
                print(
                    f"Est. decision latency:            {adaptive_stats['decision_latency_s']} s",
                    file=f,
                )
            if adaptive_stats.get('med_rej_length') is not None:
                print(
                    f"Median rejected read length:      {adaptive_stats['med_rej_length']:,} bp",
                    file=f,
                )
            if adaptive_stats.get('mean_rej_length') is not None:
                print(
                    f"Mean rejected read length:        {adaptive_stats['mean_rej_length']:,} bp",
                    file=f,
                )
            if adaptive_stats.get('med_kept_length') is not None:
                print(
                    f"Median completed read length:     {adaptive_stats['med_kept_length']:,} bp",
                    file=f,
                )
            if adaptive_stats.get('mean_kept_length') is not None:
                print(
                    f"Mean completed read length:       {adaptive_stats['mean_kept_length']:,} bp",
                    file=f,
                )
            if adaptive_stats.get('n50_completed') is not None:
                print(
                    f"N50 of completed reads:           {adaptive_stats['n50_completed']:,} bp",
                    file=f,
                )
            if adaptive_stats.get('pct_over_1kb') is not None:
                print(
                    f"Completed reads > 1 kb:           {adaptive_stats['pct_over_1kb']} %",
                    file=f,
                )
            if adaptive_stats.get('on_target_mean') is not None:
                print("", file=f)
                print("On-target coverage", file=f)
                print("-" * 40, file=f)
                print(
                    f"Mean on-target depth:             {adaptive_stats['on_target_mean']:.1f}x",
                    file=f,
                )
                if adaptive_stats.get('off_target_mean') is not None:
                    print(
                        f"Mean off-target depth:            {adaptive_stats['off_target_mean']:.2f}x",
                        file=f,
                    )
                if adaptive_stats.get('enrichment') is not None:
                    print(
                        f"Actual enrichment:                {adaptive_stats['enrichment']:.1f}x",
                        file=f,
                    )
                if adaptive_stats.get('genome_mean') is not None:
                    print(
                        f"Genome-wide mean depth:           {adaptive_stats['genome_mean']:.2f}x",
                        file=f,
                    )
                if adaptive_stats.get('pct_on_target') is not None:
                    n   = adaptive_stats.get('n_on_target_reads', 0)
                    tot = adaptive_stats.get('total_mapped', 0)
                    print(
                        f"On-target reads:                  {adaptive_stats['pct_on_target']:.1f}% ({n:,} / {tot:,})",
                        file=f,
                    )
                if adaptive_stats.get('on_target_read_len') is not None:
                    print(
                        f"Mean on-target read length:       {int(adaptive_stats['on_target_read_len']):,} bp",
                        file=f,
                    )
                if adaptive_stats.get('on_target_read_len_median') is not None:
                    print(
                        f"Median on-target read length:     {adaptive_stats['on_target_read_len_median']:,} bp",
                        file=f,
                    )
                if adaptive_stats.get('on_target_read_len_n50') is not None:
                    print(
                        f"On-target read N50:               {adaptive_stats['on_target_read_len_n50']:,} bp",
                        file=f,
                    )
