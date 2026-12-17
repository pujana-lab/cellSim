# BRCA1-ONSET — registro de continuidad para rehacer el manuscrito

**Corte: 4 de diciembre de 2026.** Documento de trabajo, no manuscrito ni validación final. Resume el hilo de desarrollo y señala los archivos originales necesarios para auditarlo. No es una transcripción literal del chat. Las cifras históricas proceden de los análisis y resúmenes de este hilo; la comparación agregada y las tres referencias más recientes se contrastaron con los CSV disponibles al preparar este respaldo. Los resultados individuales se conservan para futuras verificaciones. No se ha recibido todavía el resultado del LHS final de diez parámetros.

## 1. Objetivo y decisiones científicas

Reconstruir BRCA1-ONSET de manera biológicamente más razonable y reproducible antes de recalibrar y rehacer el artículo. Se mantiene la arquitectura no espacial BRCA1/TP53, D1/D2, Primed, eliminación y Tumoral. La penetrancia clínica es el objetivo principal. La composición BRCA1 orienta la exploración, por lo que ya no es una predicción estrictamente independiente. No añadir nuevos mecanismos ni parámetros sin justificación independiente. No fijar priors definitivos ni iniciar ABC-SMC hasta examinar el LHS final y sus confirmaciones. No exigir una combinación perfecta en el barrido para pasar a inferencia.

## 2. Modelo, neutralidad y formulación actual

- 1.000 células iniciales BRCA1+/−;TP53+/+, capacidad del compartimento viable no Tumoral de 1.000; seguimiento de 80 ciclos anuales. Baseline, T1 (TP53+/−), T2 (TP53−/− y BRCA1+/−), T3 (TP53−/− y BRCA1−/−). Pérdida BRCA1 antes de pérdida completa TP53 conduce a no viabilidad en arquitectura de referencia. Se conservan las vías heterocigota y bialélica hacia transformación.
- D1 y D2 iniciales 1. Probabilidad de pérdida genética min(1, mu_g D1), usando D1 previo a actualización. D1 acumula contribución TP53 (0, delta_low, delta_high) y deriva por edad celular alpha=1e−5. D2 añade contribución BRCA1 (delta_low en heterocigosis, kappa*delta_high en pérdida bialélica). Célula TP53−/− cruza thetaD1: si D2>thetaD2 entra en Tumoral persistente; en caso contrario se elimina. El paso Primed se resuelve en el mismo ciclo. Hijas heredan estado, genotipo, D1/D2 y linaje; edad celular se reinicia. D1/D2 son ejes latentes distintos, sin escala biológica absoluta común.
- Recambio fisiológico: delta0 independiente del genotipo entre células viables no Tumorales, antes del ciclo habitual. Tumorales exentas. Neutralidad ideal del estado Baseline a D1=1 y por debajo de capacidad: (1−delta0)(1−muB)(1−muT)(1+d)=1. Así delta0=1−1/[(1−muB)(1−muT)(1+d)]. No es neutralidad exacta del tejido entero. d, muB y muT son parámetros independientes sujetos a muB>=muT y delta0>=0. El recambio fisiológico compensa gran parte de la división, sin requerir pérdidas genéticas muy frecuentes. La salida de Baseline por pérdida TP53 no equivale a muerte celular.
- Expansión: reemplazar nu por tauT (años), G=2^(1/tauT). Nuevas hijas Poisson con media N_T*(G−1), conservando el progenitor y linaje. Se mantiene transición genética anual antes de expansión; no se repiten mutaciones/edad/daño dentro del año. tauT es tiempo efectivo, no medición clínica de duplicación volumétrica. La distribución Poisson no es idéntica a la binomial aunque G coincida. Detección sigue siendo anual: hay sobrepaso del umbral, especialmente con tauT muy baja; lag=0 significa mismo ciclo, no expansión instantánea. Primera aparición registrada antes de expansión Poisson. Recupera formulación ya descrita en Palomero_BRCA1_111226.docx para 10^7 células (tauT=.65 en aquella parametrización, no transferir como valor validado).
- Heterogeneidad: thetaD2_j = mean_thetaD2 * exp(sigma*Z_j − sigma²/2), Z_j normal estándar fijo por tejido. Media preservada en expectativa, no necesariamente en una muestra finita. Sin truncamiento; registrar thetaD2<1. sigma=0 es control homogéneo. Evitar afirmar que es indispensable hasta comparar calibraciones globales equivalentes.
- Endpoint: >=5% de células viables Tumorales; >=50 células como control absoluto. Umbral operativo, no detección clínica literal. Registrar tiempo hasta primera aparición y hasta endpoint, composición en ambos momentos (no equivalentes a genotipo exacto del fundador), linajes y retención sana. Evitar interpretar las células simuladas como un recuento físico literal.

## 3. Datos clínicos y criterios

Kuchenbaecker et al., JAMA 2017, eTable 3 (RRSO-censored): edades 30/40/50/60/70/80; riesgos (%) 4/26/46/58/65/70; IC95% 2–7/22–30/41–52/52–65/56–73/60–80. wSSE = suma de [(riesgo simulado − riesgo observado)/((límite superior−inferior)/3.92)]². Aproximación marginal: las estimaciones acumuladas están correlacionadas; no es una verosimilitud completa. El incremento observado de 60 a 80 es 12 pp, no una restricción exacta. La incertidumbre Monte Carlo afecta a la selección de los mejores valores; con 200 tejidos no concluir que un modelo es imposible por ausencia de un ajuste perfecto.

Composición: criterio principal >50% de células Tumorales BRCA1−/− al endpoint; referencia orientativa 80–90% de tumores en esa categoría, no exigencia estricta. Sensibilidad a >=25%, >=50%, >=75%, >=80%, >=90%; puros y mixtos por separado. LOH medida en tumor bulk depende de pureza y número de copias; mayoría celular es aproximación, no equivalencia universal. No exigir 10–20% de tumores puramente heterocigotos además del criterio de mayoría. Referencias manuscrito: King 2007, Tung 2010, Maxwell 2017, Martins 2012. En la formulación tisular previa se usaron como restricciones suaves ~90% mayoría BRCA1−/− y ~24% de estos con >=25% BRCA1+/−; no son predicciones independientes de aquella calibración. No introducir un score biológico en el wSSE de los barridos actuales. Decidir explícitamente si se usará la composición para la inferencia final y distinguir datos de calibración de validación.

## 4. Historia previa a delta0 (resultados históricos, no reutilizar como finales)

- Corrección de capacidad/homeostasis: todas las células viables elegibles intentan dividirse; las hijas no Tumorales se admiten hasta capacidad tras las pérdidas; no división de no viables, recuento viable. Corrección de RNG: claves de 64 bits para tejidos, células iniciales y descendientes; anterior sistema legacy producía solapamientos. Paquetes de Luis y brca1_onset_abc_package.zip conservan el código. Los resultados legacy se superseden.
- Neutralidad anterior: (1−muB)(1−muT)(1+d)=1, xi=muB/muT. Acoplaba d y pérdida genética; el ABC con rango amplio produjo mediana muB=.0805, muT=.001134, d=.0887, xi=72.33; con prior estrecho muB~.0497. Se consideró una limitación biológica, aunque son parámetros efectivos, no tasas moleculares.
- ABC corregido (sin delta0): Claude v2 final 12 poblaciones, epsilon 4.8133, ESS 38.2%=76/200, parada computacional; Mac frío G12 epsilon 4.5124, ESS 36.9%. No declarar convergencia formal. Calibración amplia de Luis epsilon 5.048, ESS 37.26%; diferencia de priors influía en parámetros, menos en predicción. Mac precisión 400 partículas/500 tejidos: última población completa g10, epsilon 7.056, ESS 37.17%, 35k evaluaciones y 17.5M tejidos; g11 incompleta, no convergencia. Medianas y predicciones en ABC_three_calibrations*.csv y resultados zip. Estas corridas no son posteriores del modelo actual.
- Section 2 corregida del modelo anterior: comparación división igual frente a acelerada, análisis de sensibilidad S2; en grid 8x8, fresh 1.000 tejidos, wSSE 226.64 vs 13.23; S2 500x200, d y xi principales contribuciones RF, OOB R²~.591. No reutilizar como figura final si se adopta nuevo modelo. Piloto de composición antiguo: mayoría BRCA1−/− Mac G12 92.2%, Claude G11 86.9%, pero neutralidad y expansión limitantes.

## 5. Cronología de exploración del nuevo modelo

Los paquetes BRCA1_ONSET_turnover_*.zip contienen diseños, scripts, código y verificaciones; los archivos turnover_*_results.zip contienen las salidas originales de Mac (cuando disponibles). Los IDs de combinación son locales al barrido: siempre citar conjuntamente el nombre del barrido y el ID. No tratar las condiciones pareadas como tejidos independientes.

| Etapa | Diseño | Hallazgo / decisión |
|---|---|---|
| Pilot / grid / exploratory | primeros pilotos y rejillas d, muB, muT, nu | delta0 permite bajar muB; un candidato independiente de 1.000 tejidos con d=.2, muB=.001, muT=.0005, nu=.8 dio wSSE~26.67; piloto ABC de Luis report_MA.html favorecía tumores con BRCA1 retenido. |
| turnover_LHS | 500x200 | Mejor wSSE 14.69 (364), pero composición inadecuada; buen ajuste no garantiza pérdida bialélica. |
| turnover_thresholds | 500x200, 400 independientes + 100 pareadas | Explorar delta_low más pequeño y thetaD2 más alto, sin etaB. Baja delta_low reduce D2 heterocigoto pero también progresión TP53; umbral alto puede provocar eliminación precoz. |
| turnover_directed | 144x200 | Referencia 198 -> setting 118: thetaD1=4, kappa=6; 70% detección a 80, 100% pérdida bialélica al endpoint, lag 8 años; wSSE~115.25. |
| turnover_local | 81x200 | Mejor wSSE 22.23 (59), 100% >=80% BRCA1−/−; 77 recupera heterogeneidad de genotipo pero ajuste pobre. |
| turnover_tauT | 216x200 | Control binomial y 7 tauT por 27 progresiones. Aparición inicial no depende de la expansión en comparaciones pareadas. Acelerar reduce lag y retiene más heterocigosis; tauT=.1 provoca sobrepaso grande del umbral. |
| turnover_tauT_LHS | 500x200 | Mejor wSSE 27.67 (148), persistía exceso tardío y compromiso con composición. |
| turnover_heterogeneity | 30x1000 | 5 referencias, sigma=0/.1/.2/.38/.5/.6. Referencia 102 wSSE 59.73 ->14.26 (sigma=.6), a costa de más transformación heterocigota. |
| turnover_heterogeneity_factorial | 48x1000 | thetaD1, media thetaD2, sigma. Setting 1 wSSE 23.30, mayoría BRCA1−/− 80.6%, lag 2 años; setting 19 wSSE 26.12, mayoría 67.2%. Aumentar media thetaD2 no resolvía por sí sola el ajuste. |
| turnover_genetic_factorial | 108x1000 | Dos referencias y controles sigma=0; variar muB, muT, delta_high. Mejor wSSE 12.12; setting 0 wSSE 17.78, mayoría 79.8%, lag 2 años. |
| turnover_final_LHS | 1000x200 + 10x1000 confirmación | En ejecución en Mac. Resultados aún pendientes. |

## 6. Comparación cuantitativa de arquitecturas (antes del factorial genético)

Archivo turnover_cross_screen_comparison.csv: 2.019 condiciones, 466.200 ejecuciones (incluye semillas comunes). Cifras comprobadas del CSV al realizar este respaldo. Filtro biológico: >=50 detecciones y 80–90% de tumores con estrictamente >50% BRCA1−/−.

| Arquitectura (todas con delta0) | Condiciones | Ejecuciones | Mejor wSSE | N con composición favorable | Mejor wSSE con composición favorable | N composición favorable y wSSE<=50 | N composición favorable y lag<=3 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Binomial | 1252 | 250400 | 14.69 | 11 | 102.62 | 0 | 0 |
| Poisson homogénea | 694 | 142800 | 27.67 | 21 | 78.30 | 0 | 19 |
| Poisson heterogénea | 73 | 73000 | 14.26 | 23 | 23.30 | 5 | 23 |

No comparación global con idéntico esfuerzo de calibración. Al incluir el factorial genético, hay 2.127 condiciones y 574.200 ejecuciones en estos nueve barridos; no incluye pilotos ni LHS final. El modelo heterogéneo es candidato preferido, no demostración de necesidad.

## 7. Último factorial genético (verificado contra review_summary.csv)

108 condiciones, 108.000 ejecuciones, 2.000 IDs distintos, 54 homogéneas y 54 heterogéneas. Mejor wSSE homogéneo 24.62, heterogéneo 12.12. En 43 de 54 pares mejor ajuste con heterogeneidad según análisis previo. No incrementar sigma de manera indiscriminada.

| Setting | wSSE | Riesgos a 30/40/50/60/70/80 (%) | Mayoría BRCA1−/− | Puros BRCA1+/− | lag mediano |
|---|---:|---|---:|---:|---:|
| 86 | 12.1232 | 7.7/25.6/41.9/54.2/64.4/72.3 | 66.528% | 19.087% | 2 |
| 0 | 17.7762 | 5.9/22.0/41.9/59.2/72.2/83.2 | 79.808% | 5.409% | 2 |
| 36 | 19.3756 | 5.6/21.2/38.2/52.7/66.0/77.1 | 75.486% | 8.042% | 2 |
| 87 (control 86) | 116.3638 | 1.8/11.4/26.5/46.3/64.1/76.1 | 100% | 0% | 2 |

Exactos en genetic_audit/genetic_results/review_summary.csv. El setting 0 repite el setting 1 del factorial de heterogeneidad con semillas nuevas (23.30 ->17.78). El 79.8% no debe descartarse por una diferencia de 0.2 pp. Configuraciones exactas en previous_candidates.csv del LHS final. No usar tablas redondeadas como entrada de simulación.

## 8. LHS final y estado de ejecución (pendiente)

Paquete BRCA1_ONSET_turnover_final_LHS.zip. 1.000 combinaciones, 200 tejidos independientes por combinación; 10 confirmaciones de 1.000 tejidos nuevos. d .025–.10 log, muT .001–.004 log, muB max(.002,muT)–.009 log condicional; delta_low .003–.025, delta_high .15–.35, thetaD1 3.5–7, mean_thetaD2 7–14, kappa 3–8, tauT .25–.70, sigma .25–.80 (lineales). alpha 1e−5. delta0 derivado .01312657–.08776293. LHS en coordenadas de muestreo; no priors definitivos. Namespace 199*2^40; confirmación offset 2^38; 200.000 IDs únicos. Selección de confirmación predefinida: 5 mejores wSSE + 5 adicionales por mejor wSSE con >=50 detecciones y 80–90% mayoría; reglas de fallback especificadas en START_HERE.md. No unir resultados de exploración y confirmación como si fueran una confirmación independiente.

**Incidencia Mac:** check_design.py del ZIP inicial exigía igualdad textual al regenerar floats y devolvió AssertionError. Conservar diseño original; sustituir únicamente el comprobador por check_design_fixed.py (incluido por separado). Comprueba SHA-256 del CSV congelado y restricciones numéricas. No cambiar diseño, semillas o ecuaciones. Posible causa: diferencias de representación numérica entre plataformas, no confirmada directamente en el Mac. No se ha recibido aún confirmación del usuario de que pasó el comprobador. Instrucciones:

```bash
cd ~/Downloads/BRCA1_ONSET_turnover_final_LHS
cp ~/Downloads/check_design_fixed.py check_design.py
python3 check_design.py
# Si build.sh falló antes de generar el ejecutable, repetir CXX=g++-14 bash build.sh.
caffeinate -i python3 run_lhs.py --threads 10
python3 review_results.py --select-confirmation
caffeinate -i python3 run_lhs.py --threads 10 --design confirmation_design.csv --out confirmation_results
python3 review_results.py --design confirmation_design.csv --out confirmation_results
zip -r turnover_final_LHS_results.zip joint_LHS_results confirmation_results design.csv confirmation_design.csv confirmation_selection.csv previous_candidates.csv verification.txt
```

La compilación Mac y el resultado completo están pendientes. No reconstruir ejecutable ni editar design.csv durante una reanudación, por la comprobación de hashes. Conservar ZIP del usuario cuando llegue como suplemento a este respaldo.

## 9. Plan para rehacer el artículo

1. Auditar el LHS final y las confirmaciones: riesgos seis edades, wSSE, pendiente tardía, composición, lag, recambio, cola thetaD2<1, límites paramétricos, errores de Monte Carlo y disjunción IDs. Evaluar si hay suficiente región prometedora. No continuar barridos indefinidamente.
2. Definir modelo y priors finales con Luis, Tomás y Víctor. Resolver si composición se incluye como objetivo explícito o se deja como comprobación orientativa, reconociendo que guio el desarrollo. Considerar comparación homogénea con esfuerzo equivalente. Definir tolerancias, pesos, ESS, diagnósticos de estabilidad, parada computacional y predictive independiente; no confundir parada con convergencia. Evaluar sensibilidad de priors y restricciones muB>=muT. No transferir posteriors previos.
3. Rehacer Methods/Fig1: neutralidad y recambio, expansión Poisson y heterogeneidad; documentar orden de eventos, RNG, endpoint y capacidad. Rehacer sección 2 y Fig2/S1/S2 para nueva arquitectura, sin conservar resultados anteriores como actuales. Nueva calibración y Fig3/figuras suplementarias, posterior correlations/identificabilidad, Fig4 composición y founders, Fig5 intercepciones matched, Fig6 escala 10^7 recalibrada y sensibilidad. La escala tisular previa no está validada con delta0 y parámetros actuales. No declarar que ambas escalas ya funcionan con la nueva arquitectura.
4. Separar exploración, calibración, verificación computacional, evaluación predictiva y validación externa. Conservar archivos exactos y semillas; citar observaciones clínicas y limitaciones de LOH, escalas latentes y parámetros efectivos. No extrapolar estimaciones directas de riesgo individual ni interpretar tasa efectiva como tasa molecular.

**Preferencias de redacción:** artículo en inglés científico impersonal, énfasis biológico, formalización detallada en Methods, cambios de texto en negrita cuando se soliciten; discusión de trabajo en español. Las versiones 111226, 113026 y 120226 son referencias históricas, no la versión final del modelo.

## 10. Cómo utilizar el respaldo

Abrir primero este documento. Conservar los ZIP originales sin alterarlos. MANIFEST.tsv contiene nombre relativo, tamaño y SHA-256 de los archivos copiados. Los resultados del LHS final no están incluidos porque no habían llegado al cierre. El respaldo no exporta literalmente todo el chat ni garantiza persistencia de memoria entre conversaciones; guardar el archivo localmente junto al manuscrito y traerlo como referencia si se abre otro hilo. La fuente de verdad son los resultados crudos, diseños congelados y código, no las cifras redondeadas en mensajes. El respaldo histórico conserva versiones y calibraciones anteriores separadas de los resultados del nuevo modelo.
