"""Shared appearance and theme controls for TagForge HTML reports."""

from html import escape

from .layout import BOUNDARY_STATES


def artifact_panel(metrics):
    if not metrics:
        return ""
    rows = "".join(
        f"<tr><td>{escape(key.replace('_', ' ').capitalize())}</td><td>{int(n):,}</td></tr>"
        for key, n in sorted(metrics["decisions"].items())
    )
    breakdown = ""
    if "eligible_by_type" in metrics:
        kinds = "".join(
            f"<tr><td>{escape(k.replace('_', ' ').upper())}</td><td>{n:,}</td>"
            f"<td>{metrics['eligible_by_type'][k]:,}</td></tr>"
            for k, n in metrics["event_types"].items()
        )
        breakdown = (
            f'<p>Eligible 1:1 assignments · {metrics["one_to_one_candidates"]:,}</p>'
            '<table><tr><th>1 bp event</th><th>Observed</th><th>Eligible</th></tr>'
            + kinds + '</table>'
        )
    return (
        '<section class="panel"><h2>UMI artifact review</h2>'
        f'<p>Mode <code>{escape(metrics["mode"])}</code> · {metrics["events"]:,} observations'
        f' · {metrics["candidates"]:,} eligible · {metrics["merged"]:,} merged'
        f' · {metrics["recovered_reads"]:,} reads recovered</p>'
        f'<p class="sub">Before multi-PB filtering, molecules changed from {metrics["molecules_before"]:,}'
        f' to {metrics["molecules_after"]:,}. Supporting reads changed from {metrics["reads_before"]:,}'
        f' to {metrics["reads_after"]:,}.</p>'
        + breakdown + '<table><tr><th>Proposed action or reason held</th><th>Observations</th></tr>'
        + rows + '</table></section>'
    )


def confidence_panel(metrics):
    if not metrics:
        return ""
    total = int(metrics["retained_molecules"])
    rows = []
    for grade, label in (("A", "Repeated paired agreement"), ("B", "Concordant evidence"),
                         ("C", "Limited evidence or indirect merge"), ("D", "Review needed")):
        n = int(metrics["grade_" + grade])
        percent = f"{n/total:.2%}" if total else "—"
        rows.append(f"<tr><td>{grade}</td><td>{label}</td><td>{n:,}</td><td>{percent}</td></tr>")
    return (
        '<section class="panel"><h2>Molecule confidence</h2>'
        f'<p>Mode <code>{escape(metrics["mode"])}</code> · '
        f'{int(metrics["retained_changed"]):,} representatives changed · '
        f'{int(metrics["retained_ambiguous"]):,} unresolved ties</p>'
        '<p class="sub">All grades are retained after rmMP. Sequence evidence and ambiguous '
        'molecule assignments are recorded separately.</p>'
        '<table><tr><th>Grade</th><th>Evidence</th><th>Molecules</th><th>Share</th></tr>'
        + "".join(rows) + "</table></section>"
    )


def paired_panel(metrics):
    if not metrics:
        return ""
    rows = "".join(
        f"<tr><td>{escape(key.replace('_', ' ').capitalize())}</td><td>{value:,}</td></tr>"
        for key, value in metrics.items() if key.startswith(("consensus_", "structure_"))
    )
    return (
        '<section class="panel"><h2>Paired UMI and insert structure</h2>'
        f'<p>Consensus <code>{escape(metrics["consensus"])}</code> · '
        f'Structure <code>{escape(metrics["structure"])}</code> · '
        f'{metrics["examined"]:,} eligible read pairs · {metrics["action_correct"]:,} corrected · '
        f'{metrics["action_filter"]:,} excluded</p>'
        '<p class="sub">Each pair contributes one consensus status and one structure status. '
        'A missing anchor alone does not exclude a pair.</p>'
        '<table><tr><th>Check</th><th>Read pairs</th></tr>' + rows + '</table></section>'
    )


def boundary_panel(metrics):
    if not metrics:
        return ""
    total = int(metrics["examined"])
    rows = []
    for key in BOUNDARY_STATES:
        count = int(metrics[key])
        rate = f"{count / total:.2%}" if total else "—"
        rows.append(f"<tr><td>{key.replace('_', ' ').capitalize()}</td><td>{count:,}</td><td>{rate}</td></tr>")
    return (
        '<section class="panel"><h2>FB and downstream linker</h2>'
        f'<p>Expected gap {int(metrics["expected_gap"])} nt · Search radius ±{int(metrics["search_radius"])} nt'
        f' · Policy <code>{escape(metrics["policy"])}</code></p>'
        f'<p class="sub">{total:,} reads passed barcode, annotation and UMI checks. '
        f'The linker policy excluded {int(metrics["filtered"]):,} of them.</p>'
        '<table><tr><th>Boundary status</th><th>Reads</th><th>Share before filtering</th></tr>'
        + "".join(rows) + '</table></section>'
    )

REPORT_CSS = 'body{margin:0;background:#f5f7fb;color:#172033;font:15px Arial,sans-serif}main{max-width:1180px;margin:auto;padding:36px}h1{font-size:36px;margin:0}.section-title{margin:36px 0 16px;padding-top:28px;border-top:1px solid #dce3ee}.sub{color:#64748b}.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(230px,1fr));gap:14px;margin:28px 0}.mini-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:14px;margin:14px 0}.pi-column{min-width:0}.pi-metrics{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:14px;margin:0 0 14px}.pi-top-panel h3{margin:0 0 8px}.pi-top-panel h4{margin:8px 0 0}.report-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(480px,1fr));gap:14px;align-items:stretch;margin:16px 0}.report-grid .panel{margin:0;display:flex;flex-direction:column;min-width:0;overflow:hidden}#sat,#features{width:100%;min-width:0}.scroll-window{height:520px;overflow:auto;border:1px solid #e6ebf2;border-radius:8px}.scroll-window th{position:sticky;top:0;z-index:1}.icon-button{display:inline-flex;align-items:center;justify-content:center;width:36px;height:36px;padding:0;border:1px solid #94a3b8;border-radius:8px;background:white;color:#172033;cursor:pointer;font-size:19px}.card,.panel{background:white;border:1px solid #dce3ee;border-radius:14px;padding:18px}.value{font-size:28px;font-weight:750;color:#155e75}.panel{margin:16px 0;overflow:auto}table{border-collapse:collapse;width:100%}td,th{padding:9px;border-bottom:1px solid #e6ebf2;text-align:left}th{color:#475569;background:#f8fafc}'

SCROLLBAR_CSS = (
    '.scroll-window,.scroll,.overview,.panel{scrollbar-color:transparent transparent;scrollbar-width:none}'
    '.scroll-window::-webkit-scrollbar,.scroll::-webkit-scrollbar,.overview::-webkit-scrollbar,.panel::-webkit-scrollbar{width:0;height:0}'
    '.scroll-window::-webkit-scrollbar-track,.scroll::-webkit-scrollbar-track,.overview::-webkit-scrollbar-track,.panel::-webkit-scrollbar-track,.scroll-window::-webkit-scrollbar-corner,.scroll::-webkit-scrollbar-corner,.overview::-webkit-scrollbar-corner,.panel::-webkit-scrollbar-corner{background:transparent}'
    '.scroll-window::-webkit-scrollbar-thumb,.scroll::-webkit-scrollbar-thumb,.overview::-webkit-scrollbar-thumb,.panel::-webkit-scrollbar-thumb{background:transparent;border:2px solid transparent;background-clip:padding-box;border-radius:999px;transition:background-color .15s ease}'
    '.scroll-window.scrolling,.scroll.scrolling,.overview.scrolling,.panel.scrolling{scrollbar-color:#cbd5e1 transparent;scrollbar-width:thin}'
    '.scroll-window.scrolling::-webkit-scrollbar,.scroll.scrolling::-webkit-scrollbar,.overview.scrolling::-webkit-scrollbar,.panel.scrolling::-webkit-scrollbar{width:10px;height:10px}'
    '.scroll-window.scrolling::-webkit-scrollbar-thumb,.scroll.scrolling::-webkit-scrollbar-thumb,.overview.scrolling::-webkit-scrollbar-thumb,.panel.scrolling::-webkit-scrollbar-thumb{background:#cbd5e1}'
    '.scroll-window::-webkit-scrollbar-thumb:hover,.scroll::-webkit-scrollbar-thumb:hover,.overview::-webkit-scrollbar-thumb:hover,.panel::-webkit-scrollbar-thumb:hover{background:#94a3b8;border:2px solid transparent;background-clip:padding-box}'
    'body.dark .scroll-window,body.dark .scroll,body.dark .overview,body.dark .panel{scrollbar-color:transparent transparent;scrollbar-width:none}'
    'body.dark .scroll-window::-webkit-scrollbar,body.dark .scroll::-webkit-scrollbar,body.dark .overview::-webkit-scrollbar,body.dark .panel::-webkit-scrollbar{width:0;height:0}'
    'body.dark .scroll-window.scrolling,body.dark .scroll.scrolling,body.dark .overview.scrolling,body.dark .panel.scrolling{scrollbar-color:#475569 transparent;scrollbar-width:thin}'
    'body.dark .scroll-window.scrolling::-webkit-scrollbar,body.dark .scroll.scrolling::-webkit-scrollbar,body.dark .overview.scrolling::-webkit-scrollbar,body.dark .panel.scrolling::-webkit-scrollbar{width:10px;height:10px}'
    'body.dark .scroll-window.scrolling::-webkit-scrollbar-thumb,body.dark .scroll.scrolling::-webkit-scrollbar-thumb,body.dark .overview.scrolling::-webkit-scrollbar-thumb,body.dark .panel.scrolling::-webkit-scrollbar-thumb{background:#475569;border:2px solid transparent;background-clip:padding-box}'
    'body.dark .scroll-window::-webkit-scrollbar-thumb:hover,body.dark .scroll::-webkit-scrollbar-thumb:hover,body.dark .overview::-webkit-scrollbar-thumb:hover,body.dark .panel::-webkit-scrollbar-thumb:hover{background:#64748b;border:2px solid transparent;background-clip:padding-box}'
)

SCROLLBAR_JS = (
    "document.querySelectorAll('.scroll-window,.scroll,.overview,.panel').forEach(element=>{let timer;"
    "const reveal=()=>{element.classList.add('scrolling');clearTimeout(timer);"
    "timer=setTimeout(()=>element.classList.remove('scrolling'),800)};"
    "element.addEventListener('scroll',reveal,{passive:true});"
    "element.addEventListener('pointermove',reveal,{passive:true});"
    "element.addEventListener('pointerdown',reveal,{passive:true})});"
)

REPORT_CSS += SCROLLBAR_CSS

DARK_CSS = '.theme{float:right}body.dark{background:#07111f;color:#e5edf8}body.dark .card,body.dark .panel{background:#0f1d30;border-color:#24344d}body.dark .sub{color:#94a3b8}body.dark th{background:#17263b;color:#93c5fd}body.dark td,body.dark th,body.dark .scroll-window{border-color:#24344d}body.dark .value{color:#5eead4}body.dark .section-title{border-color:#24344d}body.dark .icon-button{background:#0f1d30;color:#e5edf8;border-color:#64748b}'

THEME_JS = (
    "function toggleTheme(button,ids){const dark=document.body.classList.toggle('dark');"
    "button.textContent=dark?'☀':'☾';"
    "button.setAttribute('aria-label',dark?'Switch to light theme':'Switch to dark theme');button.title=button.getAttribute('aria-label');"
    "const grid=dark?'#24344d':'#e2e8f0';const surface=dark?'#0f1d30':'#ffffff';const font=dark?'#cbd5e1':'#172033';"
    "ids.forEach(id=>{if(document.getElementById(id))Plotly.relayout(id,{'paper_bgcolor':surface,'plot_bgcolor':surface,"
    "'font.color':font,'font.family':'Arial','xaxis.gridcolor':grid,'yaxis.gridcolor':grid,'yaxis2.gridcolor':grid,'yaxis3.gridcolor':grid})})}"
) + SCROLLBAR_JS
