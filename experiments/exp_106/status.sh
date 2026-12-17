#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
OUT="${1:-runs/final_turnover}"

if [[ "${2:-}" == "--watch" || "${1:-}" == "--watch" ]]; then
    if [[ "${1:-}" == "--watch" ]]; then OUT="runs/final_turnover"; fi
    exec watch -n 10 -c "bash '$0' '$OUT'"
fi

echo "============================================================"
echo " exp_105 (BRCA1_ABC_final_symmetric) — Estado en vivo"
echo " Host: $(hostname) | Fecha: $(date -u '+%Y-%m-%d %H:%M:%S UTC')"
echo "============================================================"

echo ""
echo "--- Sistema y tmux ---"
uptime
tmux ls 2>/dev/null || echo "Sin sesiones tmux activas"
ps -eo pid,pcpu,pmem,etime,comm --sort=-pcpu | grep -E "PID|python3|turnover" | head -n 8 || true

echo ""
echo "--- Progreso de la generación actual ---"
python3 - "$OUT" <<'PY'
import csv, glob, json, os, sys, time
from pathlib import Path

out = Path(sys.argv[1])
if not out.exists():
    print(f"No existe el directorio {out}")
    sys.exit(0)

status_file = out / "STATUS.json"
if status_file.exists():
    print("STATUS.json:", json.dumps(json.loads(status_file.read_text()), indent=2))

states = sorted(out.glob("gen_[0-9][0-9]_state.json"))
if not states:
    print("Aún no hay archivos gen_XX_state.json")
    sys.exit(0)

latest = states[-1]
st = json.loads(latest.read_text())
g = st["gen"]
n_acc = len(st.get("accepted", []))
n_sim = st.get("n_sim", 0)
n_prej = st.get("n_prior_reject", 0)
eps = st.get("eps", float("inf"))
complete = st.get("complete", False)

settings_file = out / "settings.json"
target_n = 1000
if settings_file.exists():
    target_n = json.loads(settings_file.read_text()).get("n", 1000)

pct = 100.0 * n_acc / target_n if target_n else 0.0
acc_rate = (n_acc / n_sim * 100.0) if n_sim > 0 else 0.0
bar_len = 25
filled = int(round(bar_len * min(1.0, n_acc / target_n)))
bar = "#" * filled + "-" * (bar_len - filled)

mtime = latest.stat().st_mtime
age_s = time.time() - mtime

prev_summary = out / f"gen_{g-1:02d}_summary.json"
t_start = prev_summary.stat().st_mtime if prev_summary.exists() else (settings_file.stat().st_mtime if settings_file.exists() else mtime)
dt = max(1.0, time.time() - t_start)
sims_per_min = n_sim / (dt / 60.0) if dt > 0 else 0.0
rate_str = f" | {sims_per_min:.1f} eval/min"

def format_duration(seconds):
    h = int(seconds // 3600)
    m = int((seconds % 3600) // 60)
    if h > 0:
        return f"{h}h {m:02d}m"
    return f"{m}m"

dur_str = format_duration(dt)
eta_str = "calculando..."
if n_acc > 0 and n_acc < target_n and not complete:
    rem_acc = target_n - n_acc
    eta_sec = dt * (rem_acc / n_acc)
    eta_str = f"~{format_duration(eta_sec)}"
elif complete:
    eta_str = "completada"

print(f"Gen {g:02d} | eps={eps:.6g} | [{bar}] {n_acc}/{target_n} ({pct:.1f}%)")
print(f"Simuladas: {n_sim} | Prior-rejected: {n_prej} | Acc rate: {acc_rate:.2f}%{rate_str}")
print(f"Estado: {'COMPLETA' if complete else 'EN CURSO'} | Tiempo transcurrido: {dur_str} | ETA gen {g:02d}: {eta_str}")
PY

echo ""
echo "--- Historial (diagnostics.csv + tiempos por generación) ---"
if [[ -f "$OUT/diagnostics.csv" ]]; then
    python3 - "$OUT" <<'PY'
import csv, glob, json, os, sys
from pathlib import Path

out = Path(sys.argv[1])
diag_file = out / "diagnostics.csv"
rows = list(csv.DictReader(open(diag_file)))
if not rows:
    print("diagnostics.csv vacío")
    sys.exit(0)

settings_file = out / "settings.json"
t_base = settings_file.stat().st_mtime if settings_file.exists() else None

durations = {}
timestamps = {}
for g in range(len(rows)):
    s_file = out / f"gen_{g:02d}_summary.json"
    if s_file.exists():
        t_end = s_file.stat().st_mtime
        timestamps[g] = t_end
        t_prev = timestamps.get(g - 1, t_base)
        if t_prev is not None:
            durations[g] = max(0, t_end - t_prev)

def fmt_dur(sec):
    if sec is None:
        return "-"
    h = int(sec // 3600)
    m = int((sec % 3600) // 60)
    if h > 0:
        return f"{h}h {m:02d}m"
    return f"{m}m"

header = f"{'gen':>3} {'eps':>9} {'sim':>7} {'acc%':>7} {'duración':>9} {'ESS':>7} {'ESS%':>6} {'med_wSSE':>9} {'stable':>6} {'fail':>4}"
print(header)
print("-" * len(header))
for r in rows:
    g = int(r['gen'])
    acc_pct = f"{float(r['acc_rate'])*100:.2f}%" if r.get("acc_rate") else "-"
    eps = f"{float(r['eps']):.4f}" if r.get("eps") not in ("", "inf") else str(r.get("eps", "-"))
    ess = f"{float(r['ess']):.1f}" if r.get("ess") else "-"
    ess_pct = f"{float(r['ess_pct']):.1f}%" if r.get("ess_pct") else "-"
    med = f"{float(r['wsse_median']):.4f}" if r.get("wsse_median") else "-"
    dur = fmt_dur(durations.get(g))
    st = r.get("stable", "-") or "-"
    nf = r.get("n_quantities_failing", "-") or "-"
    print(f"{g:>3} {eps:>9} {r.get('simulated','-'):>7} {acc_pct:>7} {dur:>9} {ess:>7} {ess_pct:>6} {med:>9} {st:>6} {nf:>4}")
PY
else
    echo "Aún sin diagnostics.csv (se genera al completar G00)"
fi

echo ""
echo "--- Últimas líneas de tmux ---"
tmux capture-pane -pt exp105 2>/dev/null | grep -v '^$' | tail -n 8 || echo "(sin salida visible en tmux)"
