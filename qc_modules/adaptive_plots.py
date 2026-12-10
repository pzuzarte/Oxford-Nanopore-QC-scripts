"""
Adaptive sampling (ReadUntil) QC plots.

In MinKNOW 6.x / Dorado, reads rejected by adaptive sampling carry
end_reason 'data_service_unblock_mux_change', which is distinct from
'unblock_mux_change' (mux-scan interruptions).  This module uses that
label to quantify rejection rate, compare rejected vs completed read
lengths, and -- when a target BED file and genome size are supplied --
compute an efficiency metric and theoretical enrichment factor.
"""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import seaborn as sns

try:
    import plotly.graph_objects as go
    _PLOTLY_AVAILABLE = True
except ImportError:
    _PLOTLY_AVAILABLE = False

sns.set_theme(style="darkgrid")

_FIGSIZE = (10, 8)
_PAL     = sns.color_palette()
_KEEP_COLOR = _PAL[0]   # blue   - completed reads
_REJ_COLOR  = _PAL[1]   # orange - adaptively rejected reads

_ADAPTIVE_LABEL = 'data_service_unblock_mux_change'
_FALLBACK_LABEL = 'unblock_mux_change'

_HG38_GENOME_SIZE = 3_088_286_401


def _save(fig, path):
    fig.savefig(path, bbox_inches='tight', dpi=150)
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# Detection and stats helpers
# ---------------------------------------------------------------------------

def detect_adaptive_label(df):
    """
    Return the end_reason label used for adaptive-sampling rejections, or None.

    Preference order:
      1. 'data_service_unblock_mux_change'  (MinKNOW 6.x / Dorado -- unambiguous)
      2. 'unblock_mux_change'               (older MinKNOW -- mixes mux scans + unblocks)
    Returns None if end_reason column is absent or neither label is found.
    """
    if 'end_reason' not in df.columns:
        return None
    reasons = set(df['end_reason'].dropna().unique())
    if _ADAPTIVE_LABEL in reasons:
        return _ADAPTIVE_LABEL
    if _FALLBACK_LABEL in reasons:
        return _FALLBACK_LABEL
    return None


def compute_target_fraction(bed_path, genome_size=_HG38_GENOME_SIZE):
    """
    Compute the fraction of the genome covered by a BED file.

    Parameters
    ----------
    bed_path : str
        Path to BED file (tab-delimited, columns: chrom, start, end [, name, ...]).
    genome_size : int
        Total genome length in bp (default: hg38 = 3,088,286,401).

    Returns
    -------
    float between 0 and 1, or None on failure.
    """
    try:
        bed = pd.read_csv(
            bed_path, sep='\t', header=None, comment='#',
            usecols=[1, 2], names=['start', 'end'],
        )
        total_bp = int((bed['end'] - bed['start']).clip(lower=0).sum())
        frac = total_bp / genome_size
        print(
            f'[adaptive] BED target: {total_bp:,} bp / {genome_size:,} bp genome '
            f'= {frac*100:.2f}% of genome'
        )
        return frac
    except Exception as exc:
        print(f'[adaptive] Could not read BED file: {exc}')
        return None


def _n50(lengths_series):
    """Compute N50 from a Series of read lengths. Returns None if empty."""
    s = lengths_series.dropna()
    s = s[s > 0]
    if s.empty:
        return None
    s_sorted = s.sort_values(ascending=False)
    cumsum = s_sorted.cumsum()
    threshold = s_sorted.sum() / 2
    idx = (cumsum >= threshold).idxmax()
    return int(s_sorted.loc[idx])


def compute_adaptive_stats(df, label, target_fraction=None):
    """
    Compute adaptive-sampling summary statistics.

    Parameters
    ----------
    df : pd.DataFrame
    label : str
        end_reason label for rejected reads (from detect_adaptive_label).
    target_fraction : float or None
        Fraction of genome targeted; enables efficiency/enrichment calculation.

    Returns
    -------
    dict  (empty dict if label is None or end_reason absent)
    """
    if label is None or 'end_reason' not in df.columns:
        return {}

    total     = len(df)
    rejected  = df[df['end_reason'] == label]
    completed = df[df['end_reason'] == 'signal_positive']

    n_rejected  = len(rejected)
    n_completed = len(completed)
    rej_rate    = n_rejected / total if total > 0 else 0.0

    rej_lens  = rejected['sequence_length_template']
    kept_lens = completed['sequence_length_template']

    med_rej_len  = int(rej_lens.median())             if n_rejected > 0  else None
    med_kept_len = int(kept_lens.median())            if n_completed > 0 else None
    mean_rej_len = int(round(rej_lens.mean()))        if n_rejected > 0  else None
    mean_kept_len = int(round(kept_lens.mean()))      if n_completed > 0 else None

    n50_completed = _n50(kept_lens)

    pct_over_1kb = (
        round(len(kept_lens[kept_lens >= 1000]) / n_completed * 100, 1)
        if n_completed > 0 else None
    )

    bases_wasted_mb = round(rej_lens.sum() / 1e6, 1) if n_rejected > 0 else 0.0

    # Decision latency: median rejected length / median sequencing speed (bp/s)
    decision_latency_s = None
    if 'sequencing_speed' in df.columns and med_rej_len is not None:
        speed_vals = completed['sequencing_speed'].dropna()
        speed_vals = speed_vals[(speed_vals > 10) & (speed_vals < 5000)]
        if not speed_vals.empty:
            med_speed = float(speed_vals.median())
            if med_speed > 0:
                decision_latency_s = round(med_rej_len / med_speed, 2)

    run_time_hr = round(float(df['start_time'].max()) / 3600, 1)

    result = {
        'adaptive_label':     label,
        'n_rejected':         n_rejected,
        'rej_rate':           round(rej_rate * 100, 2),
        'med_rej_length':     med_rej_len,
        'mean_rej_length':    mean_rej_len,
        'med_kept_length':    med_kept_len,
        'mean_kept_length':   mean_kept_len,
        'n50_completed':      n50_completed,
        'pct_over_1kb':       pct_over_1kb,
        'bases_wasted_mb':    bases_wasted_mb,
        'decision_latency_s': decision_latency_s,
        'run_time_hr':        run_time_hr,
        'target_fraction':    target_fraction,
    }

    if target_fraction is not None and 0 < target_fraction < 1:
        expected_rej    = (1.0 - target_fraction) * 100
        efficiency      = min((rej_rate / (1.0 - target_fraction)) * 100, 100.0)
        theo_enrichment = round(1.0 / target_fraction, 1)
        result.update({
            'expected_rej_rate': round(expected_rej, 2),
            'efficiency':        round(efficiency, 1),
            'theo_enrichment':   theo_enrichment,
        })

    return result


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def plot_rejection_rate_over_time(df, label, outpath, target_fraction=None, bin_min=30):
    """
    Line chart of adaptive-sampling rejection rate (%) per time bin.

    An expected-rejection reference line is drawn when target_fraction is supplied.
    """
    if label is None or 'end_reason' not in df.columns:
        return None

    work = df[['start_time', 'end_reason']].copy()
    bin_s = bin_min * 60
    work['bin_hr'] = (work['start_time'] // bin_s) * (bin_min / 60.0)

    total_per_bin = work.groupby('bin_hr').size().rename('total')
    rej_per_bin   = (
        work[work['end_reason'] == label]
        .groupby('bin_hr').size().rename('rejected')
    )
    bins = total_per_bin.to_frame().join(rej_per_bin, how='left').fillna(0)
    bins['rej_pct'] = bins['rejected'] / bins['total'] * 100

    fig, ax = plt.subplots(figsize=_FIGSIZE)
    ax.plot(bins.index, bins['rej_pct'],
            color=_REJ_COLOR, linewidth=1.8, label='Observed rejection rate')

    if target_fraction is not None and 0 < target_fraction < 1:
        exp_pct = (1.0 - target_fraction) * 100
        ax.axhline(
            exp_pct, color='grey', linestyle='--', linewidth=1.4,
            label=f'Expected ({target_fraction*100:.1f}% target): {exp_pct:.1f}%',
        )

    ax.legend(fontsize=11)
    ax.set_title('Adaptive Sampling: Rejection Rate over Time', fontsize=16)
    ax.set_xlabel('Run Time (hr)', fontsize=13)
    ax.set_ylabel(f'Rejection Rate (%) per {bin_min}-min bin', fontsize=12)
    ax.set_ylim(0, 100)
    return _save(fig, outpath)


def plot_rejected_vs_kept_lengths(df, label, outpath, max_length=None, min_length=None):
    """
    KDE overlay comparing read lengths of adaptively rejected vs completed reads.

    Rejected reads should be significantly shorter than completed reads if
    adaptive sampling is working correctly (early rejection = less wasted pore time).
    """
    if label is None or 'end_reason' not in df.columns:
        return None

    rejected  = df[df['end_reason'] == label]['sequence_length_template'].dropna()
    completed = df[df['end_reason'] == 'signal_positive']['sequence_length_template'].dropna()

    if rejected.empty or completed.empty:
        return None

    if max_length is None:
        max_length = int(np.percentile(completed, 99))
    if min_length is None:
        min_length = 0

    rej_clipped  = rejected[(rejected >= min_length) & (rejected <= max_length)]
    kept_clipped = completed[(completed >= min_length) & (completed <= max_length)]

    med_rej  = int(rejected.median())
    med_kept = int(completed.median())

    fig, ax = plt.subplots(figsize=_FIGSIZE)

    if len(rej_clipped) > 1:
        sns.kdeplot(
            rej_clipped, ax=ax, color=_REJ_COLOR, fill=True, alpha=0.35,
            label=f'Rejected  (n={len(rejected):,}, median={med_rej:,} bp)',
            linewidth=1.8,
        )
    if len(kept_clipped) > 1:
        sns.kdeplot(
            kept_clipped, ax=ax, color=_KEEP_COLOR, fill=True, alpha=0.35,
            label=f'Completed (n={len(completed):,}, median={med_kept:,} bp)',
            linewidth=1.8,
        )

    ax.axvline(med_rej,  color=_REJ_COLOR,  linestyle='--', linewidth=1.2, alpha=0.9)
    ax.axvline(med_kept, color=_KEEP_COLOR, linestyle='--', linewidth=1.2, alpha=0.9)

    ax.set_title('Adaptive Sampling: Rejected vs Completed Read Lengths', fontsize=16)
    ax.set_xlabel('Read Length (bp)', fontsize=13)
    ax.set_ylabel('Density', fontsize=13)
    ax.legend(fontsize=11)
    ax.set_xlim(min_length, max_length)
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda x, _: f'{int(x):,}'))

    return _save(fig, outpath)


# ---------------------------------------------------------------------------
# Interactive Plotly histogram
# ---------------------------------------------------------------------------

_END_REASON_COLORS = {
    'signal_positive':                 '#2196F3',  # blue   -- completed
    'data_service_unblock_mux_change': '#FF9800',  # orange -- adaptively rejected
    'unblock_mux_change':              '#9C27B0',  # purple -- mux unblock
    'mux_change':                      '#9E9E9E',  # grey   -- mux scan
    'signal_negative':                 '#F44336',  # red    -- signal negative
    'api_unblock':                     '#00BCD4',  # teal   -- API unblock
    'analysis_config_change':          '#795548',  # brown  -- config change
}

_END_REASON_LABELS = {
    'signal_positive':                 'Completed',
    'data_service_unblock_mux_change': 'Adaptively Rejected',
    'unblock_mux_change':              'Unblock (mux)',
    'mux_change':                      'Mux Change',
    'signal_negative':                 'Signal Negative',
    'api_unblock':                     'API Unblock',
    'analysis_config_change':          'Config Change',
}


def plot_end_reason_histogram_plotly(df, max_length=None, min_length=None):
    """
    Interactive Plotly histogram of read lengths coloured by end_reason.

    Includes a range slider below the x-axis so the user can interactively
    select the min/max read length displayed.  One trace per end_reason;
    traces can be toggled on/off via the legend.

    Returns an HTML string for direct insertion into the QC report, or None
    if plotly is not installed or required columns are absent.
    """
    if not _PLOTLY_AVAILABLE:
        print('[ont_qc] plotly not installed -- skipping end-reason histogram.')
        return None
    if 'end_reason' not in df.columns or 'sequence_length_template' not in df.columns:
        return None

    work = df[['sequence_length_template', 'end_reason']].dropna()
    if work.empty:
        return None

    lengths = work['sequence_length_template']
    if max_length is None:
        max_length = int(lengths.quantile(0.99))
    if min_length is None:
        min_length = 0

    # ~300 bins across the full data range; at least 50
    bin_size = max(1, (max_length - min_length) // 300)

    # Order: completed first so it renders behind the rejection trace
    all_reasons = work['end_reason'].unique().tolist()
    ordered = (
        [r for r in ['signal_positive', 'data_service_unblock_mux_change',
                     'unblock_mux_change', 'mux_change'] if r in all_reasons]
        + [r for r in sorted(all_reasons)
           if r not in ('signal_positive', 'data_service_unblock_mux_change',
                        'unblock_mux_change', 'mux_change')]
    )

    fig = go.Figure()
    for reason in ordered:
        subset = work[work['end_reason'] == reason]['sequence_length_template']
        label  = _END_REASON_LABELS.get(reason, reason)
        color  = _END_REASON_COLORS.get(reason, None)
        fig.add_trace(go.Histogram(
            x=subset,
            name=f'{label} (n={len(subset):,})',
            opacity=0.65,
            marker_color=color,
            xbins=dict(start=min_length, end=max_length + bin_size, size=bin_size),
            hovertemplate='Length: %{x:,.0f} bp<br>Count: %{y:,}<extra></extra>',
        ))

    fig.update_layout(
        barmode='overlay',
        title=dict(text='Read Length Distribution by End Reason', font=dict(size=18)),
        xaxis=dict(
            title='Read Length (bp)',
            range=[min_length, max_length],
            tickformat=',',
            rangeslider=dict(visible=True, thickness=0.07),
        ),
        yaxis=dict(title='Read Count', tickformat=','),
        legend=dict(title='End Reason', x=1.01, y=1, bgcolor='rgba(0,0,0,0)'),
        height=550,
        margin=dict(l=70, r=200, t=60, b=80),
        plot_bgcolor='white',
        paper_bgcolor='white',
    )
    fig.update_xaxes(showgrid=True, gridcolor='#eeeeee')
    fig.update_yaxes(showgrid=True, gridcolor='#eeeeee')

    return fig.to_html(full_html=False, include_plotlyjs=True)
