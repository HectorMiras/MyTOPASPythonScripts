#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figura 5: la curva de dosis PREDICHA por el modelo, antes del experimento.

Genera docs/figs/fig5_curva_dosis.png a partir de los resumenes de la serie de dosis, que se
corren variando unicamente `maximum_dose_Gy` en examples/I125_cellsnp_exposure_standard.ini. El
script de produccion deriva la tasa de dosis inicial de la dosis entregada con el tiempo de
exposicion fijo, rate = D*lambda/(1-exp(-lambda*T)), asi que bajar el tope reproduce exactamente
lo que hace una fuente decaida: menos dosis en las mismas 24 h, a tasa proporcionalmente menor.

Las dosis corresponden al calendario semanal de decaimiento del I-125 (T_1/2 = 59,49 d).

Uso:   ../venv/bin/python docs/fig5_curva_dosis.py

-- HM, 2026-12-24
"""
import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_error import sf_con_error  # noqa: E402

W = ('/home/radiofisica/hector/mytopassimulations/TOPAS_CellsNPs/work/'
     'NanoBrachy-CellColony-MDAMB231-med0-cell0')
SEMANA = {3.55: 0, 3.02: 2, 2.56: 4, 1.85: 8, 1.33: 12, 0.96: 16, 0.69: 20}
SALIDA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figs', 'fig5_curva_dosis.png')


def lee(tag):
    d = os.path.join(W, f'chronorepair_dosecurve_{tag}')
    p = os.path.join(d, 'chronorepair_stats_summary.txt')
    if not os.path.isfile(p):
        return None
    t = open(p, encoding='utf-8').read()

    def num(pat):
        m = re.search(pat, t)
        return float(m.group(1)) if m else float('nan')

    # La barra de error correcta suma el muestreo de las 80 celulas a la estocasticidad del
    # modelo; sd/sqrt(nrepeats) solo recoge la segunda. Ver docs/sf_error.py.
    _sf, _eem, _ = sf_con_error(d, clonogenica=True)
    return {
        'sf': _sf,
        'eem': _eem,
        'mis': num(r'Misrejoins per cell:\s*([0-9.]+) total'),
        'inter': num(r'total,\s*([0-9.]+) between different chromosomes'),
        'dosis': num(r'Dose actually read per cell: mean ([0-9.]+)'),
    }


filas = []
for Dnom in sorted(SEMANA, reverse=True):
    r = lee(f'{Dnom:.2f}'.replace('.', 'p'))
    if r is not None:
        r['Dnom'] = Dnom
        filas.append(r)
if len(filas) < 3:
    raise SystemExit(f'Solo {len(filas)} puntos; hacen falta al menos 3.')

D = np.array([f['dosis'] for f in filas])
sf = np.array([f['sf'] for f in filas])
sem = np.array([f['eem'] for f in filas])
mis = np.array([f['mis'] for f in filas])

# Ajustes: LQ efectivo y exponente de dosis de las malas reuniones.
y = -np.log(sf)
alpha, beta = np.linalg.lstsq(np.vstack([D, D**2]).T, y, rcond=None)[0]
a_lin = float(np.linalg.lstsq(D[:, None], y, rcond=None)[0][0])
n, logA = np.polyfit(np.log(D), np.log(mis), 1)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.2))
fig.suptitle('Curva de dosis predicha por el modelo, antes del experimento',
             x=0.015, ha='left', fontsize=14)

# --- panel izquierdo: supervivencia
dd = np.linspace(D.min() * 0.92, D.max() * 1.04, 200)
ax1.plot(dd, np.exp(-a_lin * dd), color='0.55', lw=1.4, ls='--', zorder=1,
         label=f'exponencial pura, $\\alpha$ = {a_lin:.3f} Gy$^{{-1}}$')
ax1.plot(dd, np.exp(-(alpha * dd + beta * dd**2)), color='tab:blue', lw=2, zorder=2,
         label=f'LQ efectivo: {alpha:.3f}D {beta:+.4f}D$^2$')
ax1.errorbar(D, sf, yerr=sem, fmt='o', color='tab:blue', ms=7, capsize=3, zorder=3,
             label='modelo, 80 células × 10 repeticiones')
# El unico punto experimental, que es al que se ajusto q.
ax1.plot([3.55], [0.56], marker='*', ms=18, color='tab:red', ls='none', zorder=4,
         label='único dato experimental (al que se ajustó $q$)')
ax1.set_yscale('log')
ax1.set_xlabel('Dosis en 24 h  (Gy)')
ax1.set_ylabel('SF clonogénica')
ax1.set_title('La forma NO está ajustada a nada', fontsize=11, loc='left')
ax1.legend(frameon=False, fontsize=9, loc='lower left')

# --- panel derecho: malas reuniones, log-log
ax2.plot(dd, np.exp(logA) * dd**n, color='tab:orange', lw=2, zorder=2,
         label=f'ajuste: $\\propto D^{{{n:.2f}}}$')
ax2.plot(D, mis, 'o', color='tab:orange', ms=7, zorder=3, label='modelo')
# Referencias: lineal (intra-track) y cuadratica (entre tracks), ancladas al punto de mas dosis.
for exp_, est, txt in ((1.0, ':', 'lineal  $D^1$  (intra-track)'),
                       (2.0, '-.', 'cuadrática  $D^2$  (entre tracks)')):
    ax2.plot(dd, mis[0] * (dd / D[0])**exp_, color='0.6', lw=1.2, ls=est, zorder=1, label=txt)
ax2.set_xscale('log')
ax2.set_yscale('log')
ax2.set_xlabel('Dosis en 24 h  (Gy)')
ax2.set_ylabel('Malas reuniones por célula')
ax2.set_title('El exponente dice de dónde salen', fontsize=11, loc='left')
ax2.legend(frameon=False, fontsize=9, loc='upper left')

for ax in (ax1, ax2):
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis='y', color='0.9', lw=0.8)
    ax.set_axisbelow(True)

fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(SALIDA, dpi=150)
print(f'escrita {SALIDA}')
print(f'  LQ efectivo: -ln SF = {alpha:.4f} D {beta:+.5f} D^2')
print(f'  exponente de las malas reuniones: D^{n:.3f}')
