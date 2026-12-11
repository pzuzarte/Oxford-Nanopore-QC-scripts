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

    if min_length is None:
        min_length = 0

    # Always derive max_length from the data so the x-axis focuses on where
    # reads actually are. Use 99th percentile of both groups; respect an
    # explicit cap only when it is smaller than the data-derived value.
    data_max = int(max(
        np.percentile(rejected,  99) if len(rejected)  > 0 else 0,
        np.percentile(completed, 99) if len(completed) > 0 else 0,
    ))
    if max_length is None or max_length > data_max:
        max_length = data_max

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

# Okabe-Ito colorblind-safe palette
_END_REASON_COLORS = {
    'signal_positive':                 '#0072B2',  # blue         -- completed
    'data_service_unblock_mux_change': '#E69F00',  # orange       -- adaptively rejected
    'unblock_mux_change':              '#CC79A7',  # pink         -- mux unblock
    'mux_change':                      '#999999',  # grey         -- mux scan
    'signal_negative':                 '#D55E00',  # vermillion   -- signal negative
    'api_unblock':                     '#56B4E9',  # sky blue     -- API unblock
    'analysis_config_change':          '#009E73',  # bluish green -- config change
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
    Interactive read-length histogram coloured by end_reason.

    Fine-grained bin counts (10 bp) are embedded as JSON; JS re-aggregates
    them dynamically to the target bin size as the user zooms, so the chart
    always shows an appropriate number of bars for the visible range.

    Returns an HTML string for direct insertion into the QC report, or None
    if plotly is not installed or required columns are absent.
    """
    import json as _json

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

    init_xmin = 1000
    init_xmax = 20000

    # Fine-grain resolution embedded in HTML; JS re-aggregates dynamically.
    # 10 bp x ~10 k bins per trace -> ~350 kB JSON total: acceptable.
    FINE = 10
    fine_edges = np.arange(min_length, max_length + FINE + 1, FINE, dtype=float)

    # Initial render: target ~100 bins across the initial view.
    _NICE = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000]
    _init_range = init_xmax - init_xmin
    INIT_BIN = next((n for n in _NICE if n >= _init_range / 200), _NICE[-1])
    INIT_BIN = max(FINE, (INIT_BIN // FINE) * FINE)
    init_edges = np.arange(min_length, max_length + INIT_BIN + 1, INIT_BIN, dtype=float)
    init_centers = ((init_edges[:-1] + init_edges[1:]) / 2).tolist()

    all_reasons = work['end_reason'].unique().tolist()
    _PREF = ['signal_positive', 'data_service_unblock_mux_change',
             'unblock_mux_change', 'mux_change']
    ordered = (
        [r for r in _PREF if r in all_reasons]
        + [r for r in sorted(all_reasons) if r not in _PREF]
    )

    # Pre-compute fine-grain counts for all end reasons (even those with 0 reads)
    fine_data = {}
    for reason in ordered:
        vals = work[work['end_reason'] == reason]['sequence_length_template']
        counts, _ = np.histogram(vals, bins=fine_edges)
        fine_data[reason] = counts.tolist()

    fig = go.Figure()
    for reason in ordered:
        vals = work[work['end_reason'] == reason]['sequence_length_template']
        init_counts, _ = np.histogram(vals, bins=init_edges)
        label = _END_REASON_LABELS.get(reason, reason)
        color = _END_REASON_COLORS.get(reason, None)
        fig.add_trace(go.Bar(
            x=init_centers,
            y=init_counts.tolist(),
            name=f'{label} (n={len(vals):,})',
            opacity=0.65,
            marker_color=color,
            hovertemplate='Length: %{x:,.0f} bp<br>Count: %{y:,}<extra></extra>',
        ))

    fig.update_layout(
        barmode='overlay',
        bargap=0,
        title=dict(text='Read Length Distribution by End Reason', font=dict(size=18)),
        xaxis=dict(
            title='Read Length (bp)',
            range=[init_xmin, init_xmax],
            tickformat=',',
            rangeslider=dict(visible=True, thickness=0.07, range=[min_length, max_length]),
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

    div_id = 'end_reason_hist'
    html = fig.to_html(full_html=False, include_plotlyjs=True, div_id=div_id)

    fine_data_json   = _json.dumps(fine_data)
    ordered_json     = _json.dumps(ordered)

    js = f"""
<script>
(function() {{
    var FINE     = {FINE};
    var FINE_MIN = {min_length};
    var fineData = {fine_data_json};
    var reasons  = {ordered_json};

    // Target ~100 visible bins; round to the smallest "nice" multiple of FINE.
    var NICE = [10, 20, 50, 100, 200, 500, 1000, 2000, 5000];
    function targetBin(width) {{
        var raw = width / 200;
        for (var i = 0; i < NICE.length; i++) {{
            if (NICE[i] >= raw) return Math.max(FINE, Math.round(NICE[i] / FINE) * FINE);
        }}
        return NICE[NICE.length - 1];
    }}

    // Aggregate fine-grain counts into coarser bins, return {{x, y}} arrays.
    function makeBins(reason, binSize) {{
        var fine = fineData[reason];
        if (!fine) return {{x: [], y: []}};
        var factor = Math.max(1, Math.round(binSize / FINE));
        var x = [], y = [];
        for (var i = 0; i < fine.length; i += factor) {{
            var sum = 0, end = Math.min(i + factor, fine.length);
            for (var j = i; j < end; j++) sum += fine[j];
            x.push(FINE_MIN + (i + (end - i) / 2) * FINE);
            y.push(sum);
        }}
        return {{x: x, y: y}};
    }}

    var _curBin = {INIT_BIN};
    var _busy   = false;

    function rescaleY(el) {{
        if (_busy) return;
        var xr = el.layout && el.layout.xaxis && el.layout.xaxis.range;
        if (!xr) return;
        var xMin = xr[0], xMax = xr[1], maxY = 0;
        el.data.forEach(function(trace) {{
            if (trace.visible === 'legendonly' || !trace.x) return;
            for (var i = 0; i < trace.x.length; i++) {{
                if (trace.x[i] >= xMin && trace.x[i] <= xMax && trace.y[i] > maxY)
                    maxY = trace.y[i];
            }}
        }});
        if (maxY > 0) {{
            _busy = true;
            Plotly.relayout(el, {{'yaxis.range': [0, maxY * 1.15]}});
            setTimeout(function() {{ _busy = false; }}, 150);
        }}
    }}

    function update(el) {{
        var xr = el.layout && el.layout.xaxis && el.layout.xaxis.range;
        if (!xr) return;
        var bin = targetBin(xr[1] - xr[0]);
        if (bin !== _curBin) {{
            _curBin = bin;
            var xData = [], yData = [], wData = [];
            reasons.forEach(function(r) {{
                var b = makeBins(r, bin);
                xData.push(b.x); yData.push(b.y);
                wData.push(bin);
            }});
            Plotly.restyle(el, {{x: xData, y: yData, width: wData}});
        }}
        rescaleY(el);
    }}

    function attach() {{
        var el = document.getElementById('{div_id}');
        if (!el || typeof el.on !== 'function') {{ setTimeout(attach, 200); return; }}
        el.on('plotly_relayout', function(evt) {{
            if (evt['xaxis.range[0]'] === undefined && evt['xaxis.range'] === undefined) return;
            setTimeout(function() {{ update(el); }}, 80);
        }});
        el.on('plotly_restyle', function() {{
            setTimeout(function() {{ rescaleY(el); }}, 80);
        }});
        setTimeout(function() {{ update(el); }}, 300);
    }}
    attach();
}})();
</script>"""

    return html + js


def plot_cumulative_ontarget_depth_plotly(
    df,
    pct_on_target=None,
    on_target_read_len=None,
    on_target_len=None,
):
    """
    Cumulative on-target sequencing depth over run time.

    Each completed read contributes an estimated depth increment of:
        (pct_on_target / 100) * on_target_read_len / on_target_len

    Using on_target_read_len (mean length of BAM-confirmed on-target reads)
    and on_target_len (target region size from samtools bedcov) ensures the
    final cumulative value matches the depth reported in the stats table.

    Falls back to cumulative completed bases (Gb) when parameters are absent.

    Returns HTML string or None.
    """
    if not _PLOTLY_AVAILABLE:
        return None
    required = {'start_time', 'sequence_length_template', 'end_reason'}
    if not required.issubset(df.columns):
        return None

    comp = df[df['end_reason'] == 'signal_positive'][
        ['start_time', 'sequence_length_template']
    ].dropna().copy()
    if comp.empty:
        return None

    comp = comp.sort_values('start_time').reset_index(drop=True)
    comp['time_hr'] = comp['start_time'] / 3600

    can_show_depth = (
        pct_on_target is not None
        and on_target_read_len is not None
        and on_target_len and on_target_len > 0
    )

    if can_show_depth:
        per_read = (pct_on_target / 100.0) * on_target_read_len / on_target_len
        comp['y'] = per_read * (np.arange(len(comp)) + 1)
        y_title = 'Cumulative On-Target Depth (x)'
        hover_fmt = '.1f'
        hover_unit = 'x'
        label_note = f' ({pct_on_target:.1f}% on-target)'
    else:
        comp['y'] = comp['sequence_length_template'].cumsum() / 1e9
        y_title = 'Cumulative Completed Bases (Gb)'
        hover_fmt = '.3f'
        hover_unit = 'Gb'
        label_note = ''

    # Downsample to ~2000 points for smooth rendering
    if len(comp) > 2000:
        comp = comp.iloc[:: len(comp) // 2000]

    fig = go.Figure()
    fig.add_trace(go.Scatter(
        x=comp['time_hr'],
        y=comp['y'],
        mode='lines',
        line=dict(color='#0072B2', width=2),
        name='On-target depth',
        hovertemplate='%{x:.2f} hr<br>%{y:' + hover_fmt + '} ' + hover_unit + '<extra></extra>',
        fill='tozeroy',
        fillcolor='rgba(0,114,178,0.10)',
    ))

    fig.update_layout(
        title=dict(
            text=f'Cumulative On-Target Depth over Time{label_note}',
            font=dict(size=18),
        ),
        xaxis=dict(title='Run Time (hr)', tickformat='.1f'),
        yaxis=dict(title=y_title, rangemode='tozero'),
        height=420,
        margin=dict(l=70, r=180, t=60, b=60),
        plot_bgcolor='white',
        paper_bgcolor='white',
    )
    fig.update_xaxes(showgrid=True, gridcolor='#eeeeee')
    fig.update_yaxes(showgrid=True, gridcolor='#eeeeee')

    import uuid as _uuid
    div_id = 'cumul_depth_' + _uuid.uuid4().hex[:8]
    plot_html = fig.to_html(full_html=False, include_plotlyjs=False, div_id=div_id)

    tip_id = div_id + '_tip'
    btn_id = div_id + '_btn'

    if can_show_depth:
        tip_body = (
            '<b>How depth is estimated</b><br><br>'
            'Each completed read contributes:<br>'
            '&nbsp;&nbsp;(pct_on_target / 100) &times; mean_on_target_read_len / target_size<br><br>'
            '<b>Values used:</b><br>'
            f'&nbsp;&bull; pct_on_target = {pct_on_target:.1f}% '
            '(fraction of reads overlapping target BED, from samtools)<br>'
            f'&nbsp;&bull; mean_on_target_read_len = {on_target_read_len:,.0f} bp '
            '(mean read length of BAM-confirmed on-target reads)<br>'
            f'&nbsp;&bull; target_size = {on_target_len:,} bp '
            '(sum of BED region lengths from samtools bedcov)<br><br>'
            'The final value is calibrated to match the mean on-target depth in the stats table.'
        )
    else:
        tip_body = (
            'Depth parameters unavailable &mdash; showing cumulative completed bases (Gb).'
        )

    info_html = f"""
<div style="position:relative">
  {plot_html}
  <div style="position:absolute;top:12px;right:12px;z-index:1000">
    <button id="{btn_id}"
      onclick="var t=document.getElementById('{tip_id}');t.style.display=t.style.display==='none'?'block':'none';"
      title="How is depth calculated?"
      style="background:#6c757d;color:#fff;border:none;border-radius:50%;width:22px;height:22px;
             font-size:13px;line-height:1;cursor:pointer;padding:0;display:flex;
             align-items:center;justify-content:center;">&#9432;</button>
    <div id="{tip_id}"
      style="display:none;position:absolute;right:0;top:28px;width:400px;
             background:#fff;border:1px solid #ccc;border-radius:6px;
             padding:12px 14px;font-size:13px;line-height:1.6;
             box-shadow:0 2px 8px rgba(0,0,0,0.18);text-align:left;z-index:9999;">
      {tip_body}
    </div>
  </div>
</div>"""

    return info_html


def plot_decision_latency_over_time_plotly(df, label, bin_min=10):
    """
    Median duration (s) of adaptively rejected reads per time bin.

    Rising latency over the course of a run indicates GPU saturation: the
    basecaller is falling behind, so more data is sequenced before a reject
    decision is returned.  The shaded band shows the 25th-75th percentile.

    Returns HTML string or None.
    """
    if not _PLOTLY_AVAILABLE:
        return None
    if label is None or 'end_reason' not in df.columns:
        return None
    if 'duration' not in df.columns or 'start_time' not in df.columns:
        return None

    rej = df[df['end_reason'] == label][['start_time', 'duration']].dropna().copy()
    if rej.empty:
        return None

    bin_hr = bin_min / 60.0
    rej['bin_hr'] = (rej['start_time'] / 3600 // bin_hr) * bin_hr

    stats = (
        rej.groupby('bin_hr')['duration']
        .agg(median='median',
             q25=lambda x: x.quantile(0.25),
             q75=lambda x: x.quantile(0.75))
        .reset_index()
    )

    fig = go.Figure()

    # Shaded IQR band
    fig.add_trace(go.Scatter(
        x=pd.concat([stats['bin_hr'], stats['bin_hr'].iloc[::-1]]),
        y=pd.concat([stats['q75'], stats['q25'].iloc[::-1]]),
        fill='toself',
        fillcolor='rgba(255,152,0,0.18)',
        line=dict(color='rgba(255,255,255,0)'),
        showlegend=True,
        name='IQR (25th-75th %ile)',
        hoverinfo='skip',
    ))

    # Median line
    fig.add_trace(go.Scatter(
        x=stats['bin_hr'],
        y=stats['median'],
        mode='lines+markers',
        line=dict(color='#FF9800', width=2),
        marker=dict(size=5),
        name='Median latency',
        hovertemplate='%{x:.2f} hr<br>Median: %{y:.2f} s<extra></extra>',
    ))

    # Reference lines at 0.5 s and 1.0 s
    for ref, dash in ((0.5, 'dash'), (1.0, 'dot')):
        fig.add_hline(
            y=ref, line_dash=dash, line_color='#aaaaaa', line_width=1,
            annotation_text=f'{ref} s', annotation_position='right',
        )

    fig.update_layout(
        title=dict(text='GPU Decision Latency over Time', font=dict(size=18)),
        xaxis=dict(title='Run Time (hr)', tickformat='.1f'),
        yaxis=dict(title='Rejected Read Duration (s)', rangemode='tozero'),
        legend=dict(x=1.01, y=1, bgcolor='rgba(0,0,0,0)'),
        height=420,
        margin=dict(l=70, r=180, t=60, b=60),
        plot_bgcolor='white',
        paper_bgcolor='white',
    )
    fig.update_xaxes(showgrid=True, gridcolor='#eeeeee')
    fig.update_yaxes(showgrid=True, gridcolor='#eeeeee')

    return fig.to_html(full_html=False, include_plotlyjs=False)


def plot_sequencing_efficiency_over_time_plotly(df, label, bin_min=10):
    """
    Mb sequenced per time bin broken down by end_reason.

    Shows how much sequencing capacity goes to productive completed reads vs
    overhead from adaptive rejections vs mux events over the course of the run.

    Returns HTML string or None.
    """
    if not _PLOTLY_AVAILABLE:
        return None
    if 'end_reason' not in df.columns or 'sequence_length_template' not in df.columns:
        return None
    if 'start_time' not in df.columns:
        return None

    work = df[['start_time', 'sequence_length_template', 'end_reason']].dropna().copy()
    if work.empty:
        return None

    bin_hr = bin_min / 60.0
    work['bin_hr'] = (work['start_time'] / 3600 // bin_hr) * bin_hr

    pivot = (
        work.groupby(['bin_hr', 'end_reason'])['sequence_length_template']
        .sum()
        .div(1e6)  # convert to Mb
        .reset_index()
        .pivot(index='bin_hr', columns='end_reason', values='sequence_length_template')
        .fillna(0)
        .reset_index()
    )

    # Order: completed first (bottom of stack), rejected second, rest after
    pref = ['signal_positive', label, 'mux_change', 'unblock_mux_change']
    ordered_cols = (
        [c for c in pref if c in pivot.columns]
        + [c for c in sorted(pivot.columns) if c not in pref and c != 'bin_hr']
    )

    fig = go.Figure()
    for col in ordered_cols:
        label_str = _END_REASON_LABELS.get(col, col)
        color     = _END_REASON_COLORS.get(col, None)
        fig.add_trace(go.Bar(
            x=pivot['bin_hr'],
            y=pivot[col],
            name=label_str,
            marker_color=color,
            hovertemplate='%{x:.2f} hr<br>' + label_str + ': %{y:.1f} Mb<extra></extra>',
        ))

    fig.update_layout(
        barmode='stack',
        title=dict(text='Sequencing Output by End Reason over Time', font=dict(size=18)),
        xaxis=dict(title='Run Time (hr)', tickformat='.1f'),
        yaxis=dict(title=f'Bases per {bin_min}-min bin (Mb)'),
        legend=dict(title='End Reason', x=1.01, y=1, bgcolor='rgba(0,0,0,0)'),
        height=420,
        margin=dict(l=70, r=200, t=60, b=60),
        plot_bgcolor='white',
        paper_bgcolor='white',
    )
    fig.update_xaxes(showgrid=True, gridcolor='#eeeeee')
    fig.update_yaxes(showgrid=True, gridcolor='#eeeeee')

    return fig.to_html(full_html=False, include_plotlyjs=False)


def plot_sequencing_speed_over_time_plotly(df, bin_min=10):
    """
    Median sequencing speed (bases/s) of completed reads per time bin.

    A drop in speed over the course of a run can indicate pore quality
    degradation or temperature drift.

    Returns HTML string or None.
    """
    if not _PLOTLY_AVAILABLE:
        return None
    required = {'start_time', 'duration', 'sequence_length_template', 'end_reason'}
    if not required.issubset(df.columns):
        return None

    comp = df[df['end_reason'] == 'signal_positive'][
        ['start_time', 'duration', 'sequence_length_template']
    ].dropna().copy()
    comp = comp[comp['duration'] > 0]
    if comp.empty:
        return None

    comp['speed'] = comp['sequence_length_template'] / comp['duration']
    bin_hr = bin_min / 60.0
    comp['bin_hr'] = (comp['start_time'] / 3600 // bin_hr) * bin_hr

    stats = (
        comp.groupby('bin_hr')['speed']
        .agg(median='median',
             q25=lambda x: x.quantile(0.25),
             q75=lambda x: x.quantile(0.75))
        .reset_index()
    )

    fig = go.Figure()

    fig.add_trace(go.Scatter(
        x=pd.concat([stats['bin_hr'], stats['bin_hr'].iloc[::-1]]),
        y=pd.concat([stats['q75'], stats['q25'].iloc[::-1]]),
        fill='toself',
        fillcolor='rgba(33,150,243,0.15)',
        line=dict(color='rgba(255,255,255,0)'),
        showlegend=True,
        name='IQR (25th-75th %ile)',
        hoverinfo='skip',
    ))

    fig.add_trace(go.Scatter(
        x=stats['bin_hr'],
        y=stats['median'],
        mode='lines+markers',
        line=dict(color='#2196F3', width=2),
        marker=dict(size=5),
        name='Median speed',
        hovertemplate='%{x:.2f} hr<br>Speed: %{y:,.0f} bases/s<extra></extra>',
    ))

    fig.update_layout(
        title=dict(text='Sequencing Speed over Time (Completed Reads)', font=dict(size=18)),
        xaxis=dict(title='Run Time (hr)', tickformat='.1f'),
        yaxis=dict(title='Bases per Second', tickformat=',', rangemode='tozero'),
        legend=dict(x=1.01, y=1, bgcolor='rgba(0,0,0,0)'),
        height=420,
        margin=dict(l=70, r=180, t=60, b=60),
        plot_bgcolor='white',
        paper_bgcolor='white',
    )
    fig.update_xaxes(showgrid=True, gridcolor='#eeeeee')
    fig.update_yaxes(showgrid=True, gridcolor='#eeeeee')

    return fig.to_html(full_html=False, include_plotlyjs=False)
