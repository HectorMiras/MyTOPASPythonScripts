#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figura 1: supervivencia por escenario a dosis igualada, con la barra de error correcta.

Genera docs/figs/fig1_sf_escenarios.png a partir de los resumenes de los cinco escenarios en los
dos modelos de reparacion. Las barras son el error estandar de la media que calcula
`docs/sf_error.py`, que suma el muestreo de las 80 celulas de TOPAS a la estocasticidad del
modelo. La version anterior de esta figura usaba sd_entre_repeticiones/sqrt(10), que es
aproximadamente la mitad y no es la barra adecuada para comparar escenarios; ver el aviso de
§4 del informe.

Uso:   ../venv/bin/python docs/fig1_sf_escenarios.py

-- HM, 2026-12-24
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sf_error import sf_con_error, sigma_diferencia  # noqa: E402

W = '/home/radiofisica/hector/mytopassimulations/TOPAS_CellsNPs/work/NanoBrachy-CellColony-MDAMB231-'
SALIDA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figs', 'fig1_sf_escenarios.png')
DATO_EXPERIMENTAL = 0.56

ESCENARIOS = [
    ('control\n0 mg/mL', 'med0-cell0'),
    ('cell1\ndisperso', 'med0-cell1'),
    ('cell1\nagregado', 'med0-cell1-clustered'),
    ('cell5\ndisperso', 'med0-cell5'),
    ('cell5\nagregado', 'med0-cell5-clustered'),
]
# El control de `standard` se corrio en su propio directorio; el resto comparte el nombre.
MODELOS = [
    ('standard', 'tab:blue', {'med0-cell0': 'chronorepair_f800_standard'}, 'chronorepair'),
    ('foci_cycle', 'tab:orange', {}, 'chronorepair_focicycle'),
]

datos = {}
for modelo, color, especiales, por_defecto in MODELOS:
    for etiqueta, carpeta in ESCENARIOS:
        sub = especiales.get(carpeta, por_defecto)
        sf, eem, det = sf_con_error(os.path.join(W + carpeta, sub))
        datos[(modelo, etiqueta)] = (sf, eem, det)

x = np.arange(len(ESCENARIOS))
ancho = 0.38

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.6))
fig.suptitle('Supervivencia a dosis igualada (3,52-3,53 Gy), 80 células × 10 repeticiones',
             x=0.015, ha='left', fontsize=14)

for i, (modelo, color, _, _) in enumerate(MODELOS):
    sf = np.array([datos[(modelo, e)][0] for e, _ in ESCENARIOS])
    eem = np.array([datos[(modelo, e)][1] for e, _ in ESCENARIOS])
    desp = (i - 0.5) * ancho
    ax1.bar(x + desp, sf, ancho, color=color, label=modelo, zorder=2)
    ax1.errorbar(x + desp, sf, yerr=eem, fmt='none', ecolor='black', capsize=3, lw=1.2, zorder=3)
    ax2.errorbar(x + desp, sf, yerr=eem, fmt='o', color=color, ms=8, capsize=4, lw=1.6, zorder=3)

for ax in (ax1, ax2):
    ax.axhline(DATO_EXPERIMENTAL, color='0.35', ls='--', lw=1.4, zorder=1)
    ax.set_xticks(x)
    ax.set_xticklabels([e for e, _ in ESCENARIOS])
    ax.set_ylabel('SF clonogénica')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(axis='y', color='0.9', lw=0.8)
    ax.set_axisbelow(True)

ax1.set_ylim(0, 0.7)
ax1.set_title('A · escala completa', fontsize=11, loc='left')
ax2.set_title('B · detalle, barras = EEM (muestreo de células + modelo)', fontsize=11, loc='left')
ax2.axhspan(DATO_EXPERIMENTAL - 0.02, DATO_EXPERIMENTAL + 0.02, color='0.92', zorder=0)

manejadores = [plt.Rectangle((0, 0), 1, 1, color=c) for _, c, _, _ in MODELOS]
manejadores.append(plt.Line2D([], [], color='0.35', ls='--', lw=1.4))
manejadores.append(plt.Rectangle((0, 0), 1, 1, color='0.92'))
fig.legend(manejadores,
           [m for m, _, _, _ in MODELOS]
           + [f'dato experimental  SF = {DATO_EXPERIMENTAL:.2f}', '± 0,02 alrededor del dato (panel B)'],
           loc='lower center', ncol=4, frameon=False, fontsize=10)

fig.tight_layout(rect=(0, 0.06, 1, 0.94))
fig.savefig(SALIDA, dpi=150)
print(f'escrita {SALIDA}\n')

for modelo, _, _, _ in MODELOS:
    sf0, eem0, _ = datos[(modelo, ESCENARIOS[0][0])]
    print(f'{modelo}: control {sf0:.4f} ± {eem0:.4f}')
    for etiqueta, _ in ESCENARIOS[1:]:
        sf, eem, _ = datos[(modelo, etiqueta)]
        s = sigma_diferencia(eem, eem0)
        nombre = etiqueta.replace('\n', ' ')
        print(f'  {nombre:16s} {sf:.4f} ± {eem:.4f}   dif {sf - sf0:+.4f}  ({abs(sf - sf0) / s:.2f} sigma)')
