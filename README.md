# Control estadístico de procesos en un taller textil de alpaca (Puno)

Trabajo del curso **Control Estadístico de Procesos**, VIII semestre, Escuela Profesional de Ingeniería Estadística e Informática, Universidad Nacional del Altiplano – Puno.
**Docente:** Mg. Roger Quispe Riquelme
**Estudiante:** Renato Quispe Vargas

![Tablero: resumen](imagenes/dashboard_1.png)

> **Aviso:** el taller ("Taller Textil Altiplano") es **ficticio** y los datos de proceso son **simulados** en Python (semilla 2026). Solo las especificaciones y datos de contexto vienen de fuentes reales: NTP 231.301:2014 (clase Baby 20,1–23,0 µm; humedad máxima 8 %) y el informe de Berolatti Obando et al. (2020) sobre fibra de alpaca huacaya en Puno. Las causas asignables son supuestas.

## Problema
El taller compra fibra de alpaca y la convierte en chalinas. Se vigilan cuatro características con gráficos de control (Fase I para fijar límites y Fase II para vigilar) y se mide la capacidad del proceso.

## Variables controladas
| Variable | Tipo | Gráfico | Especificación |
|---|---|---|---|
| V1 Diámetro medio de la fibra (µm), 5 muestras por lote | Continua | X̄-R | 20,1 a 23,0 µm |
| V2 Humedad de la fibra (%), lecturas individuales | Continua | I-MR | máximo 8 % |
| V3 Chalinas defectuosas por lote (80 a 120 chalinas) | Atributo | p | |
| V4 Defectos por muestra de 20 chalinas | Atributo | c | |

## Resultados principales (Fase I depurada)
| Indicador | Valor |
|---|---|
| V1 media X̄ y Cpk | 21,56 µm y 1,16 (unas 717 ppm fuera de especificación) |
| V1 Fase II: media y Cpk | 22,09 µm y 0,73 (el proceso se desplazó) |
| V2 media y Cpu | 5,98 % y 1,93 |
| V3 p̄ y límite superior | 6,03 % y 13,18 % |
| V4 c̄ y límite superior | 8,42 y 17,12 |

Las pruebas previas (Shapiro-Wilk, rachas, autocorrelación y Levene) no rechazan normalidad ni independencia en V1 y V2, lo cual es esperable porque los datos se simularon normales.

## Contenido
| Carpeta o archivo | Qué hay |
|---|---|
| `cep_alpaca.py` | Simula los datos, construye los gráficos X̄-R, I-MR, p y c, calcula la capacidad y dibuja las figuras |
| `pruebas_previas.py` | Shapiro-Wilk, rachas, autocorrelación y Levene |
| `data/` | Datos simulados (CSV y un Excel con el estado de cada punto) |
| `resultados/` | Límites, índices y pruebas en JSON |
| `figuras/` | Gráficos de control, Pareto, capacidad y diagramas de Ishikawa |
| `tablero/index.html` | Tablero interactivo, sin internet ni librerías externas |
| `imagenes/` | Capturas del tablero |

## Cómo ver el tablero
En línea: https://incunalab.com/cep-alpaca/index.html

O descarga `tablero/index.html` y ábrelo con doble clic en el navegador.

| Gráfico X̄-R del diámetro | Capacidad y Pareto |
|---|---|
| ![X-R](imagenes/dashboard_2.png) | ![Capacidad](imagenes/dashboard_5.png) |

## Cómo repetir el análisis
```bash
pip install -r requirements.txt
python cep_alpaca.py salida      # genera datos, resultados.json y figuras en la carpeta salida
python pruebas_previas.py        # pruebas de los supuestos (usa data/ y resultados/)
```
