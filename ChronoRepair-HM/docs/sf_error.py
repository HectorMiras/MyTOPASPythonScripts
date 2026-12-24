#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""La barra de error correcta para una SF de ChronoRepair, y por que no es la obvia.

El script de produccion corre `n_repeats` repeticiones sobre **los mismos** `n_cells`
directorios de celula de TOPAS: `tasks = [(rep, ci) for rep in range(Nrepeats) for ci in
cell_indices]`, con `cell_indices` calculado una sola vez. Ademas, el fondo de daño por celula
se agota casi entero al llegar al tope de dosis (~95 de los 100 runs a 3,55 Gy), asi que las
repeticiones **no son realizaciones independientes del daño**: comparten practicamente el mismo
daño y difieren solo en los sorteos de reparacion, difusion y destino.

De ahi que `sd_entre_repeticiones / sqrt(n_repeats)` sea la barra equivocada para comparar
escenarios: mide con cuanta precision se conoce la respuesta del modelo **para ese conjunto fijo
de celulas**, y tiende a cero al añadir repeticiones. La incertidumbre que de verdad separa un
escenario de otro es la de haber muestreado solo `n_cells` celulas de TOPAS, y esa no se cancela
al repetir, porque cada escenario es un conjunto de celulas distinto.

Aqui se descompone la varianza con los datos que el propio script ya escribe. De
`chronorepair_timeofdeath_*.csv` se reconstruye en cuantas de las repeticiones murio cada celula,
lo que da una probabilidad de muerte por celula p_i. Entonces:

    var_entre_celulas (observada) = var(p_i)                 <- inflada por ruido binomial
    var_dentro        = mean(p_i (1 - p_i))
    var_entre_celulas (real)      = var(p_i) - var_dentro / n_repeats
    EEM^2 = var_entre_celulas_real / n_cells + var_dentro / (n_cells * n_repeats)

El primer sumando es el muestreo de celulas (no baja con mas repeticiones) y el segundo la
estocasticidad del modelo (si baja). En la configuracion de I-125 el primero es el mayor.

Uso como script:  ../venv/bin/python docs/sf_error.py <directorio_de_salida> [...]

-- HM, 2026-12-24
"""
import collections
import csv
import glob
import math
import os
import re


def sf_con_error(directorio, clonogenica=False):
    """Devuelve (SF, eem_total, detalle) para un directorio de salida de ChronoRepair.

    `detalle` trae las piezas por si hace falta citarlas: eem_repeticiones es la barra
    equivocada, que se conserva solo para poder compararlas.
    """
    resumen = os.path.join(directorio, 'chronorepair_stats_summary.txt')
    texto = open(resumen, encoding='utf-8').read()

    clave = (r'Mean clonogenic surviving fraction' if clonogenica
             else r'Mean survival fraction \(alive at end\)')
    m = re.search(clave + r':\s*([0-9.]+)\s*±\s*([0-9.]+)', texto)
    if m is None:
        raise ValueError(f'no encuentro la SF en {resumen}')
    sf, sd_rep = float(m.group(1)), float(m.group(2))
    nCells = int(re.search(r'nCells:\s*(\d+)', texto).group(1))
    nRepeats = int(re.search(r'Nrepeats:\s*(\d+)', texto).group(1))

    # En cuantas repeticiones murio cada celula. Las que no mueren nunca no aparecen en el CSV.
    patron = os.path.join(directorio, 'chronorepair_timeofdeath_*repeats.csv')
    ficheros = glob.glob(patron)
    if not ficheros:
        raise FileNotFoundError(f'sin CSV de tiempos de muerte en {directorio}')
    muertes = collections.Counter()
    with open(ficheros[0], encoding='utf-8') as f:
        lector = csv.reader(f)
        next(lector, None)
        for fila in lector:
            if fila:
                muertes[int(fila[0])] += 1

    p = [muertes[c] / nRepeats for c in sorted(muertes)] + [0.0] * (nCells - len(muertes))
    media = sum(p) / nCells
    var_obs = sum((x - media) ** 2 for x in p) / (nCells - 1)
    var_dentro = sum(x * (1.0 - x) for x in p) / nCells
    var_entre = max(var_obs - var_dentro / nRepeats, 0.0)

    comp_celulas = var_entre / nCells
    comp_modelo = var_dentro / (nCells * nRepeats)
    eem = math.sqrt(comp_celulas + comp_modelo)

    detalle = {
        'nCells': nCells, 'nRepeats': nRepeats,
        'sd_entre_repeticiones': sd_rep,
        'eem_repeticiones': sd_rep / math.sqrt(nRepeats),   # la barra equivocada
        'sd_entre_celulas': math.sqrt(var_entre),
        'eem_muestreo_celulas': math.sqrt(comp_celulas),
        'eem_estocasticidad': math.sqrt(comp_modelo),
        'eem_total': eem,
    }
    return sf, eem, detalle


def misrejoins_con_error(directorio):
    """Malas reuniones por celula y fraccion intercromosomica, con la misma descomposicion.

    Lee `chronorepair_misrejoins_*.csv`, que el script de produccion escribe desde 2026-12-24.
    Devuelve un dict con las medias y sus EEM. La EEM de f sale del estimador de razon
    (linealizando alrededor de las medias por celula), que admite celulas sin ninguna mala
    reunion, donde una f por celula no estaria definida; es algo conservador, porque las medias
    por celula arrastran todavia 1/n_repeticiones del ruido propio del modelo.
    """
    import statistics

    ficheros = glob.glob(os.path.join(directorio, 'chronorepair_misrejoins_*repeats.csv'))
    if not ficheros:
        raise FileNotFoundError(
            f'sin CSV de malas reuniones por celula en {directorio}; la corrida es anterior '
            f'a que se guardara (2026-12-24)')
    por_celula = collections.defaultdict(list)
    with open(ficheros[0], encoding='utf-8') as f:
        lector = csv.DictReader(f)
        for fila in lector:
            por_celula[int(fila['Cell Index'])].append(
                (float(fila['Misrejoins total']), float(fila['Interchromosome'])))

    celulas = sorted(por_celula)
    nRepeats = max(len(por_celula[c]) for c in celulas)

    def _descompone(series):
        medias = [sum(v) / len(v) for v in series]
        n = len(medias)
        dentro = [statistics.variance(v) if len(v) > 1 else 0.0 for v in series]
        var_dentro = sum(dentro) / n
        var_entre = max(statistics.variance(medias) - var_dentro / nRepeats, 0.0)
        return (sum(medias) / n,
                math.sqrt(var_entre / n + var_dentro / (n * nRepeats)))

    tot = [[v[0] for v in por_celula[c]] for c in celulas]
    inter = [[v[1] for v in por_celula[c]] for c in celulas]
    m_tot, eem_tot = _descompone(tot)
    m_int, eem_int = _descompone(inter)

    f_frac = m_int / m_tot if m_tot > 0 else float('nan')
    u = [sum(v) / len(v) for v in inter]
    w = [sum(v) / len(v) for v in tot]
    if m_tot > 0 and len(w) > 1:
        resid = [a - f_frac * b for a, b in zip(u, w)]
        eem_f = statistics.stdev(resid) / (math.sqrt(len(w)) * m_tot)
    else:
        eem_f = float('nan')

    return {'nCells': len(celulas), 'nRepeats': nRepeats,
            'total': m_tot, 'eem_total': eem_tot,
            'interchromosome': m_int, 'eem_interchromosome': eem_int,
            'f': f_frac, 'eem_f': eem_f}


def sigma_diferencia(eem_a, eem_b):
    """Sigma de una diferencia entre dos escenarios: conjuntos de celulas distintos, sin solape."""
    return math.sqrt(eem_a ** 2 + eem_b ** 2)


if __name__ == '__main__':
    import sys
    if len(sys.argv) < 2:
        raise SystemExit(__doc__.strip().splitlines()[-3])
    for d in sys.argv[1:]:
        sf, eem, det = sf_con_error(d)
        print(f'{os.path.basename(d.rstrip("/"))}')
        print(f'  SF                       {sf:.4f}')
        print(f'  EEM total (correcta)     {eem:.4f}')
        print(f'    muestreo de celulas    {det["eem_muestreo_celulas"]:.4f}')
        print(f'    estocasticidad modelo  {det["eem_estocasticidad"]:.4f}')
        print(f'  EEM entre repeticiones   {det["eem_repeticiones"]:.4f}  <- subestima')
