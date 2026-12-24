# Control estadístico de procesos en un taller textil de alpaca (Puno)

Trabajo del curso **Control Estadístico de Procesos** (VIII semestre), Escuela Profesional de Ingeniería Estadística e Informática, Universidad Nacional del Altiplano – Puno.

> **Aviso:** el taller ("Taller Textil Altiplano") es **ficticio** y los datos de proceso son **simulados** en Python (semilla 2026). Solo las especificaciones y parámetros de contexto provienen de fuentes reales: NTP 231.301:2014 (clase Baby 20,1–23,0 µm; humedad máxima 8 %) y el informe de Berolatti Obando et al. (2020) sobre la fibra de alpaca huacaya en Puno. Las causas asignables son supuestas.

## Contenido

| Carpeta o archivo | Qué es |
|---|---|
| `cep_alpaca.py` | Simula los datos, construye los gráficos X̄-R, I-MR, p y c (Fase I y II), calcula la capacidad y dibuja las figuras |
| `pruebas_previas.py` | Shapiro-Wilk, rachas, autocorrelación y Levene |
| `data/` | Datos simulados (CSV y un Excel con la columna *Estado* de cada punto) |
| `resultados/` | Límites, índices y pruebas en JSON |
| `figuras/` | Gráficos de control, Pareto, capacidad y diagramas de Ishikawa |
| `tablero/index.html` | Tablero interactivo (sin librerías externas) |

## Cómo reproducir

```bash
pip install -r requirements.txt
python cep_alpaca.py salida      # genera datos, resultados.json y figuras en la carpeta salida
python pruebas_previas.py        # pruebas de los supuestos (usa data/ y resultados/)
```

El tablero se abre con doble clic en `tablero/index.html` (o con GitHub Pages si se activa).

## Variables

- **V1** diámetro medio de la fibra (µm): 35 lotes × 5 muestras, gráfico X̄-R, LIE 20,1 / LSE 23,0.
- **V2** humedad de la fibra (%): 40 lecturas individuales, gráfico I-MR, LSE 8,0.
- **V3** chalinas defectuosas: 35 lotes de 80 a 120 chalinas, gráfico p.
- **V4** defectos por muestra de 20 chalinas: 35 muestras, gráfico c.

Autor: Renato Quispe Vargas (UNA Puno). Docente: Mg. Roger Quispe Riquelme.
