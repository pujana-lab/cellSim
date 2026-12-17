# Experimento M2: especificación (17-dic-2026)

**M2 = M0 + θ_D2 libre + prior de δ_low ampliado.** Se calibra con el pipeline de exp_105. Archivos: `m2_settings.json` (configuración) y `common_m2_patch.py` (cambios en `common.py`).

## 1. Motor

Binario `turnover` de exp_105 sin cambios, llamado con 17 argumentos:

```
d xi delta_low nu n_tissues tissue_id0 cap alpha thetaD1 thetaD2 ratio kappa mode tumor_fraction muB muT
```

Con 17 argumentos el motor usa crecimiento tumoral Bernoulli(ν), θ_D2 igual en todos los tejidos (σ = 0) y δ₀ = 0 si d sale de la neutralidad. `cap = 0` desactiva el tope de células sanas (`Tissue.cpp:110`); el tejido empieza con 1000 células.

## 2. Parámetros

| Parámetro | Prior / valor |
|---|---|
| β | log-U[0,0005; 0,05] |
| μ | log-U[0,0002; 0,005] |
| δ_low | log-U[0,003; 3,5] |
| δ_high | log-U[0,1; 3,5], con δ_high > δ_low |
| ν | U[0,05; 0,60] |
| θ_D2 | U[2; 80] |
| θ_D1, κ, α | 2; 2; 1·10⁻⁵ (fijos) |
| d | 1/((1−β)(1−μ)) − 1 (derivado, δ₀ = 0) |

- **Restricción δ_high > δ_low** (como M0): una propuesta que no la cumple se rechaza sin simular (`prior_valid()` del parche), igual que una fuera del cubo; en G0, muestrear del prior hasta cumplirla. Conserva el 75 % del prior.
- δ_high llega a 3,5 para que la restricción no impida β baja (β ≈ 0,006 pide δ_low ≈ 0,8). Con δ_high > 1, n* = ⌊1/δ_high⌋ + 1 = 1 ciclo de *TP53*⁻/⁻ hasta Primed (3 en M0).
- Cantidades derivadas para diagnósticos: d, ξ = β/μ, τ₁ = √(2/((β+μ)δ_low)), t* = (θ_D2 − 2)/δ_low.

## 3. Calibración

- Datos: vector clínico de `common.py` (4/26/46/58/65/70 %, IC 2–7 / 22–30 / 41–52 / 52–65 / 56–73 / 60–80). Distancia wSSE sin cambios.
- ABC-SMC de exp_105: N = 1000, 500 tejidos por propuesta, mismo kernel, ε_t = max(6, mediana anterior), ESS ≥ 50 %, 2 transiciones estables, máx. 25 generaciones, 50 000 propuestas por generación. `analysis_id` 263, semilla 20261218.
- **ε = 6:** desviación media de 1 error estándar por edad (wSSE = suma de 6 términos z²), el nivel de ruido del dato.
- Después: `predictive.py` (2000 tejidos por partícula) y `sensitivity.py`.

**Run de control:** misma configuración con θ_D2 = 5 fijo (5 libres), `analysis_id` 264.

## 4. Antes de lanzar

1. Comprobar que el motor funciona con δ_low y δ_high de hasta 3,5.
2. Prueba con 3 settings, mirando penetrancia y `healthy80`: MAP de M0; β = 0,006 con θ_D2 = 5; β = 0,006 con δ_low = 0,79 y θ_D2 = 17,3.
3. Aplicar el parche a `common.py` y adaptar los scripts con nombres de exp_105:
   - `predictive.py`: lee `delta0` y `G` (línea 25), que no existen; guardar `d`, `xi`, `tau1`, `tstar`.
   - `sensitivity.py`: sustituir sus escenarios por recortes de β a [0,001; 0,009] y de δ_low a [0,05; 0,25].
   - `stability.py`: cantidades = 6 libres + d, ξ, τ₁, t*.
   - `abc_smc.py`: añadir `prior_valid()` al test de soporte (propuestas y G0) y revisar que no tenga otros nombres fijos.
