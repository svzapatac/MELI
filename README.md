# MELI · Black Friday en vivo

![Mercado Libre](web/assets/mercadolibre.png)

Proyecto 11 del taller final de Métodos Numéricos: **estabilización de colas de mensajería (RabbitMQ) bajo carga variable**.
Escenario: Black Friday en un marketplace tipo Mercado Libre, con tres tenants de Elius (Electrónica, Moda y Hogar).
Temas: regresión lineal (ecuaciones normales) y sistemas de segundo orden (sub, crítico y sobreamortiguado).

> Los datos son **sintéticos**. Los pedidos que muestra la web son una estimación con una conversión supuesta, no datos reales. Mercado Libre es marca de sus titulares y aquí se usa solo con fines académicos.

## Estructura
| Carpeta | Contenido |
|---|---|
| `matlab/` | `proyecto11_colas.m` (pide parámetros por consola, ciclos explícitos, validación con `polyfit`/`ode45`) y `trafico_blackfriday.csv` |
| `web/` | Página de 4 vistas: problema y datos, **usuarios y eventos**, **cola en vivo**, análisis y ajuste. Abre `web/index.html` |
| `python/` | `exportar_resultados.py` (réplica del algoritmo para verificar) y `rabbitmq_estadisticas.py` (opcional, lee una cola real) |
| `informe/` | Informe técnico (Word) |

## Cómo correrlo
1. En MATLAB, dentro de la carpeta `matlab/`: `proyecto11_colas` (Enter acepta los valores por defecto). Escribe `web/resultados.js`.
2. Abre `web/index.html` en el navegador (no necesita servidor).

## Usuarios y eventos
Usuarios simulados llegan al azar (Poisson) y hacen acciones distintas a la vez: ver producto, recargar la página, añadir al carrito, pagar, abrir el soporte y escribirle a Eli, el asistente de soporte dentro de la página. Cada acción manda un número de mensajes a la cola; la suma de todas es la demanda λ de la simulación. Las frecuencias son editables y son supuestos, no datos reales.

## Qué se ve en la cola en vivo
Un día de Black Friday corre en 12–96 s. Tres carriles en paralelo: **API directa**, **cola RabbitMQ de capacidad fija** y **cola con autoescalado**. Se ven los mensajes llegando, el buffer llenándose, los workers encendiéndose y los mensajes perdidos en rojo. El botón de flash sale agrega una ráfaga en cualquier momento.

## Modelo
`τ·q'' + (1+d)·q' + g·q = λ − μ₀` con `ζ = (1+d)/(2·√(τ·g))`; la regresión estima `λ(t) = m·t + b` y fija el exceso `F = λ̂ − μ₀`.

## Estado de la verificación
Los números del informe y de la web se generaron con la réplica en Python y coinciden con `polyfit` y `ode45` (errores ~1e-13 % y ~1e-7 %). El script MATLAB no se ejecutó en el entorno donde se escribió: ejecútalo y confirma que sus resultados coinciden.

## Vincular MATLAB con RabbitMQ (opcional)
- Repositorio de MathWorks: https://github.com/mathworks-ref-arch/matlab-rabbitmq (cliente Java, requiere compilar con Maven).
- Alternativa simple: `python/rabbitmq_estadisticas.py` exporta métricas a CSV y MATLAB las lee con `readtable` (no probado contra un broker real).
