"""Ising cuadrado 2D. Ejecutar con Python, numpy y matplotlib."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent / 'resultados_ising'
L, REPLICAS, EQUIL, MEDIDAS, PASO = 24, 4, 2000, 500, 5
SEMILLA = 20261124
TC = 2 / np.log1p(np.sqrt(2))
RATIOS = [0.8, 1., 1.2]
POSITIVOS = np.array([.03, .08, .15, .25, .4, .6, .8])
CAMPOS = np.r_[-POSITIVOS[::-1], POSITIVOS]
COLORES = ['#176a80', '#9f3b55', '#a35b0c']


def simular(t, h, semilla):
    """Cuatro réplicas en paralelo. Las unidades son J=k_B=1."""
    rng = np.random.default_rng(semilla)
    # Índices de vecinos precalculados con frontera periódica.
    sitios = np.arange(L*L).reshape(L, L)
    vecinos = np.stack([np.roll(sitios, d, axis=a).ravel()
                        for a in (0, 1) for d in (-1, 1)])
    paridad = np.indices((L, L)).sum(axis=0).ravel() % 2
    tablero = []
    for color in (0, 1):
        ids = np.flatnonzero(paridad == color)
        tablero.append((ids, *vecinos[:, ids]))
    # Forma (sitio, réplica). El campo favorece el estado inicial.
    s = np.full((L*L, REPLICAS), np.sign(h), dtype=np.int8)
    # Tabla de aceptación indexada por signo del espín y suma de vecinos.
    signos = np.array([-1, 1])[:, None]
    sumas = np.arange(-4, 5, 2)
    prob = np.exp(-np.maximum(0, 2*signos*(sumas+h))/t)
    m = np.empty((MEDIDAS, REPLICAS))
    e = np.empty_like(m)
    aceptados = np.zeros(REPLICAS, dtype=int)
    giros = np.empty((MEDIDAS, REPLICAS), dtype=int)
    for barrido in range(1, EQUIL + MEDIDAS*PASO + 1):
        for ids, a, b, c, d in tablero:
            suma = s[a]+s[b]+s[c]+s[d]
            viejos = s[ids]
            p = prob[(viejos+1)//2, (suma+4)//2]
            aceptar = rng.random(p.shape) < p
            s[ids] = np.where(aceptar, -viejos, viejos)
            if barrido > EQUIL:
                aceptados += aceptar.sum(axis=0)
        produccion = barrido - EQUIL
        if produccion > 0 and produccion % PASO == 0:
            k = produccion//PASO - 1
            giros[k] = aceptados
            aceptados.fill(0)
            m[k] = s.mean(axis=0)
            # Solo dos vecinos por sitio para contar cada enlace una vez.
            e[k] = -(s*(s[vecinos[0]]+s[vecinos[2]])).mean(axis=0)-h*m[k]
    return m, e, giros


def main():
    if L % 2:
        raise ValueError("La red periódica de tablero requiere L par.")
    OUT.mkdir(exist_ok=True)
    parametros = (f"Red periódica {L} x {L}, N={L**2}, J=kB=1. "
                  f"kB Tc/J={TC:.12f} (red infinita, h=0).\n"
                  f"T/Tc={RATIOS}; kBT/J={np.round(TC*np.array(RATIOS), 9)}.\n"
                  f"h/J={CAMPOS.tolist()}. Semilla base={SEMILLA}.\n"
                  f"{REPLICAS} réplicas por punto; inicio alineado con el campo. "
                  f"{EQUIL} barridos descartados, {MEDIDAS} mediciones cada {PASO} barridos.\n"
                  f"Metropolis por subredes; un intento por sitio y barrido. "
                  f"Error estándar entre réplicas.")
    print(parametros, flush=True)
    print(" T/Tc    h/J      <m> ± EE        E/(NJ) ± EE       Jχ ± EE       aceptación ± EE")
    nombres = ['m', 'e', 'chiJ', 'aceptacion']
    filas, series = [], {}
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout='constrained')
    for i, ratio in enumerate(RATIOS):
        t = ratio*TC
        curva = []
        for j, h in enumerate(CAMPOS):
            seed = np.random.SeedSequence([SEMILLA, i, j])
            m, e, giros = simular(t, h, seed)
            series[f"giros_{i}_{j}"] = giros
            aceptacion = giros.sum(axis=0)/(L*L*MEDIDAS*PASO)
            series[f'm_{i}_{j}'] = m
            series[f'e_{i}_{j}'] = e
            # Estimador de fluctuación dentro de cada réplica.
            chi = L*L*m.var(axis=0, ddof=1)/t
            valores = np.array([m.mean(axis=0), e.mean(axis=0), chi, aceptacion])
            media = valores.mean(axis=1)
            error = valores.std(axis=1, ddof=1)/np.sqrt(REPLICAS)
            fila = dict(i=i, j=j, L=L, T_Tc=ratio, kBT_J=t, h_J=h)
            for nombre, y, dy in zip(nombres, media, error):
                fila[nombre] = y
                fila[nombre+'_ee'] = dy
            print(f"{ratio:5.2f} {h:+6.2f}  " + "   ".join(
                f"{y:7.4f} ± {dy:.4f}" for y, dy in zip(media, error)), flush=True)
            filas.append(fila)
            curva.append((media, error))
        datos = np.asarray(curva)
        for k, ax in enumerate(axes.flat):
            for lado in (CAMPOS < 0, CAMPOS > 0):
                ax.errorbar(CAMPOS[lado], datos[lado,0,k], yerr=datos[lado,1,k],
                            fmt='o-', ms=4, lw=1.4, capsize=2, color=COLORES[i],
                            label=f'{ratio:.2f}' if lado[0] else None)
    titulos = ['Magnetización por espín', 'Energía por espín',
               'Susceptibilidad por espín', 'Fracción de giros aceptados']
    unidades = [r'$\langle m\rangle$', r'$\langle E\rangle/(NJ)$',
                r'$J\chi$', 'Aceptados / propuestos']
    for ax, titulo, unidad in zip(axes.flat, titulos, unidades):
        ax.set(title=titulo, xlabel='Campo reducido h/J', ylabel=unidad)
        ax.axvline(0, lw=.8, color='gray', ls=':')
        ax.grid(alpha=.18)
    axes[0,0].legend(title=r'$T/T_c$', fontsize=8)
    fig.suptitle(f'Ising 2D  |  Respuesta al campo magnético\n'
                 f'{L} × {L} espines · {REPLICAS} réplicas · barras de ±1 error estándar')
    fig.savefig(OUT/'ising_panel.png', dpi=220)
    with (OUT/'ising_datos.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=filas[0])
        w.writeheader()
        w.writerows(filas)
    # Una fila por medición de una réplica, ordenada cronológicamente.
    destino = OUT/'ising_iteraciones.csv'
    temporal = destino.with_suffix('.csv.tmp')
    with temporal.open('w', newline='', encoding='utf-8-sig') as f:
        tabla = csv.writer(f)
        tabla.writerow(['T_Tc', 'kBT_J', 'h_J', 'replica', 'medicion',
                        'barrido_total', 'barrido_produccion', 'm', 'E_por_NJ',
                        'intentos_intervalo', 'giros_aceptados_intervalo'])
        for punto in filas:
            clave = f"{punto['i']}_{punto['j']}"
            m, e, giros = (series[f"{nombre}_{clave}"] for nombre in ('m', 'e', 'giros'))
            for r in range(REPLICAS):
                for k in range(MEDIDAS):
                    barrido = (k + 1)*PASO
                    tabla.writerow([punto['T_Tc'], punto['kBT_J'], punto['h_J'],
                                    r+1, k+1, EQUIL+barrido, barrido,
                                    m[k,r], e[k,r], PASO*L*L, giros[k,r]])
    temporal.replace(destino)
    print(f"Mediciones por réplica y barrido guardadas en {destino}")
    np.savez_compressed(OUT/'ising_series.npz', campos=CAMPOS, ratios=RATIOS, **series)
    debil, fuerte = POSITIVOS.min(), POSITIVOS.max()
    lineas = [parametros, "", "¿Cómo depende la magnetización del campo y la temperatura?",
              f"Comparación a campo fijo h/J={debil:g} y {fuerte:g}:"]
    seleccion = sorted((f for f in filas if f['h_J'] == debil), key=lambda f: f['T_Tc'])
    for f in seleccion:
        g = next(g for g in filas if g['i'] == f['i'] and g['h_J'] == fuerte)
        lineas.append(f"T/Tc={f['T_Tc']:.2f}: m pasa de {f['m']:.4f} a {g['m']:.4f}; "
                      f"cambio {g['m']-f['m']:+.4f}. A campo débil, "
                      f"{50*(1+f['m']):.2f}% de espines a favor del campo.")
    diferencia = seleccion[0]['m'] - seleccion[-1]['m']
    incertidumbre = np.hypot(seleccion[0]['m_ee'], seleccion[-1]['m_ee'])
    lineas.append(f"A campo débil, m(frío) - m(caliente) = {diferencia:.4f} ± {incertidumbre:.4f}.")
    if diferencia > 2*incertidumbre:
        lineas.append("La red fría presenta mayor alineamiento medio a campo débil.")
    lineas.append("Estas curvas cuantifican la respuesta al campo en la red finita. "
                  "Tc se usa como referencia teórica. Cada campo se simula por separado.")
    informe = "\n".join(lineas)
    (OUT/'interpretacion.txt').write_text(informe, encoding='utf-8')
    print(informe, f"\nArchivos en {OUT}")
    plt.show()


if __name__ == '__main__':
    main()
