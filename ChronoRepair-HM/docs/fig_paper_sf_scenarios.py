#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figura del manuscrito: SF simulada por escenario a dosis igualada. Un panel, en ingles.

Genera docs/figs/paper_sf_scenarios.{pdf,png}. A diferencia de docs/fig1_sf_escenarios.py, que es
la figura interna de dos paneles, esta es la version para el paper: un solo panel, puntos con
barras de error, un unico modelo de reparacion (`standard`, el unico sobre el que descansa algun
resultado publicado) y el dato experimental del control con su propia incertidumbre.

Deliberadamente NO se usa un diagrama de violin sobre las 10 repeticiones, como hacia la figura 11
del manuscrito. Las repeticiones corren sobre las mismas 80 celulas de TOPAS y comparten casi todo
su daño, asi que su dispersion no es una distribucion de muestreo: dibujarla afirma una
variabilidad que no existe y omite el termino dominante del error. Las barras de aqui son la EEM
completa de docs/sf_error.py (muestreo de celulas + estocasticidad del modelo).

Uso:   ../venv/bin/python docs/fig_paper_sf_scenarios.py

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

W = ('/home/radiofisica/hector/mytopassimulations/TOPAS_CellsNPs/work/'
     'NanoBrachy-CellColony-MDAMB231-')
FIGS = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figs')
BASE = os.path.join(FIGS, 'paper_sf_scenarios')

# Dato experimental del control irradiado sin nanoparticulas (Table S1 del manuscrito).
EXP_SF, EXP_SD = 0.56, 0.06

ESCENARIOS = [
    ('Control\n(no AuNP)', 'med0-cell0', 'chronorepair_f800_standard'),
    ('1 mg/mL\ndispersed', 'med0-cell1', 'chronorepair'),
    ('1 mg/mL\nclustered', 'med0-cell1-clustered', 'chronorepair'),
    ('5 mg/mL\ndispersed', 'med0-cell5', 'chronorepair'),
    ('5 mg/mL\nclustered', 'med0-cell5-clustered', 'chronorepair'),
]

sf, eem = [], []
for _, carpeta, sub in ESCENARIOS:
    a, b, _ = sf_con_error(os.path.join(W + carpeta, sub))
    sf.append(a)
    eem.append(b)
sf, eem = np.array(sf), np.array(eem)
x = np.arange(len(ESCENARIOS))

plt.rcParams.update({'font.size': 10, 'axes.labelsize': 11})
fig, ax = plt.subplots(figsize=(7.0, 4.2))

# Referencia tenue al valor experimental, y el dato como punto propio con su barra, junto al
# control: una banda a lo ancho del panel llenaba el fondo y se leia como sombreado, no como dato.
ax.axhline(EXP_SF, color='0.6', ls='--', lw=1.1, zorder=1)
ax.errorbar([-0.30], [EXP_SF], yerr=[EXP_SD], fmt='D', color='tab:red', ms=6, capsize=4, lw=1.6,
            zorder=4, label=f'Experimental control ({EXP_SF:.2f} $\\pm$ {EXP_SD:.2f})')

ax.errorbar(x, sf, yerr=eem, fmt='o', color='tab:blue', ms=7, capsize=4, lw=1.6,
            zorder=3, label='Simulated (ChronoRepair, matched dose)')

ax.set_xticks(x)
ax.set_xticklabels([e for e, _, _ in ESCENARIOS])
ax.set_xlim(-0.62, len(ESCENARIOS) - 0.45)
ax.set_ylim(0.488, 0.642)
ax.set_ylabel('Clonogenic surviving fraction')
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.grid(axis='y', color='0.92', lw=0.8)
ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=9, loc='upper left', ncol=1)

fig.tight_layout()
for ext in ('pdf', 'png'):
    fig.savefig(f'{BASE}.{ext}', dpi=300)
print(f'escritas {BASE}.pdf y {BASE}.png\n')

print('Valores (modelo `standard`, dosis igualada):')
for (etiqueta, _, _), a, b in zip(ESCENARIOS, sf, eem):
    nombre = etiqueta.replace('\n', ' ')
    extra = ''
    if nombre != 'Control (no AuNP)':
        s = sigma_diferencia(b, eem[0])
        extra = f'   diff vs control {a - sf[0]:+.4f}  ({abs(a - sf[0]) / s:.2f} sigma)'
    print(f'  {nombre:20s} {a:.4f} +- {b:.4f}{extra}')
