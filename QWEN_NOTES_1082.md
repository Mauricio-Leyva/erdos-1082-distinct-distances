# Erdős #1082 — bitácora de búsqueda (QWEN_NOTES_1082)

Fecha de trabajo: 2026-12-21. Todo el trabajo se hizo exclusivamente dentro de
`C:\Users\Mauricio\Downloads\mathmining-lab\problems\erdos-1082\`.
No se creó ningún repo ni se hizo `git push`.

## 0. Resumen ejecutivo (honesto)

### Actualización 2026-12-21 (misión de teoría de cota inferior — audit-corregida)
- **n=18 por tamaño de casco (Objetivo 2 de la misión):** se probó
  (módulo Altman 1963 y Fishburn 1995 Theorem 2 para h=16,17) que todo
  hipotético A de 18 puntos, sin 3 colineales y con D(A)≤8 debe tener
  **h≤15**, y si **h=15** entonces **d(H)=8 y H NO es cíclico** (en la
  primera versión de I.4 faltaba explicitar la hipótesis de que H sea
  cíclico; un círculo centrado en x sólo corta en ≤2 vértices si H está
  inscrito en una única circunferencia). Se cerraron h=17 (R17), h=16
  (R16/R17−1: conteo de círculos + eje de simetría + desigualdad
  trigonométrica exacta en Q(ζ68)) y **h=15 cíclico** (incondicional: un
  punto interior no realiza Δ, y 7 valores cubren ≤14<15 vértices en una
  circunferencia). Combinado con `H_BOUND_1082.md`: **h≤15; si h=15 entonces
  d(H)=8 y H no es cíclico; si h=14 entonces d(H)=8** (y si h=14 es cíclico,
  H tiene ≥2 ejes de simetría distintos).
- **Mejora lineal (Objetivo 1 de la misión): NO se obtuvo una prueba
  completa independiente.** Se derivó la identidad exacta de defecto
  `F=2D_T+S_a+S_r=4n(3d−n)−8n+4m_Δ+6h` y se probó que una mejora lineal
  `D≥(1/3+c)n` es equivalente a un Lema de Defecto Cuadrático
  `F≥αn²−O(n)`. Se cuantificó la estabilidad (fracciones de pares con
  r∈{3,4}: 1−18ε; mediatrices con 2 puntos: 1−12ε; interiores
  ≥(1/3−2ε)n). Se identificó el hueco exacto y se exhibieron contraejemplos
  a rutas ingenuas: H8 tiene T=n(n−1) pero F=96; el polígono impar+centro
  tiene D_T=O(n) pero S_r=Ω(n²); el 4-puntos triángulo+centro rompe el
  “grado interior 2” fuera del 2-core; la segunda distancia de Vesztergombi
  sólo controla una columna (O(n)), no Ω(n²). Detalles en
  `LOWER_BOUND_1082.md`.
- **Ataque al LDC (nuevo, `LDC_ATTACK_1082.md` + `scripts/ldc_attack_checks.py`):**
  no se obtuvo α>0 incondicional ni condicional bajo “sin 4 concíclicos”.
  Sí hay teoremas condicionales con constantes explícitas: un círculo centrado
  en P con ≥cn puntos da F≥c²n²−O(n) (basta c≥0.053 para superar 1/4400);
  un círculo general con ≥cn puntos y centro O∉P da F≥c(c−1/2)n²−O(n)
  (audit-corregido 2026-12-21; basta c≥0.506); Empty-Slab da F≥4|A||B|. Bajo “sin 4
  concíclicos”: r≤3, k_L≤1 y N0=B_bad exactos, pero el modelo abstracto
  3-regular los satisface; la ruta se reduce a una asimetría de direcciones
  bajo rotación de 90° que no se pudo acotar. Lema de cuerda corta en arcos:
  tres vecinos en arco<120° tienen una pareja a distancia<R; el conteo no
  cierra. Vesztergombi y reflexiones/rombos fallan por las razones ya dichas.
- **Análisis profundo de `A_90(P)` bajo “sin 3 colineales y sin 4 concíclicos”
  (nuevo, `A90_ANALYSIS_1082.md` + `rust/src/bin/min_a90.rs` + `scripts/verify_a90.py`):**
  se **rompió** el umbral $A_{90}(P) \ge \tfrac14 n^2$ tanto para todo $n$ finito
  ensayado ($n=5..24$) como **asintóticamente**: (i) `A_90 = 0` existe no sólo en
  `n=4`, sino también en **`n=5` (exacto en $\mathbb{Z}[\sqrt{5}]^2$)** y en
  **`n=8` (solución algebraica aislada a 105+ dígitos gracias a 2 sizigias
  universales en $\mathrm{Sym}^2(\mathbb{R}^8)$)**; (ii) `n=6,7` alcanzan el
  mínimo global exacto por paridad `A_90 = 2`, y `n=12,16` bajan hasta
  `A_90/n² = 1/12 ≈ 0.0833` y `1/8 = 0.1250`; (iii) mezclando 3:1 las ventanas
  espirales `{0,1,2,3}` y `{0,1,4,5}` se obtiene una **familia infinita válida
  (`n = 16k`) con `A_90(P) = (7/32)n² = 0.21875 n² < (1/4)n²` exacto** (y se
  prueba por SOS que `7/32` es el mínimo universal de toda mezcla de ventanas
  espirales acopladas). Sin embargo, todas estas configuraciones tienen
  `D_T = n(n−1)` (`T = 0`, `D_T/n² → 1`, `d = C(n,2)`), por lo que **no** rompen
  LDC; probar `A_90 ≥ c n² − O(n)` (p. ej. `c = 7/32` o `c > 0`) o `D_T ≥ c n²`
  incondicionalmente fuera del ansatz espiral sigue abierto.

- **No se encontró ningún contraejemplo exacto a #1082** (ni para n=18 ni para
  ningún otro n). El contraejemplo más pequeño sigue siendo el primero abierto:
  n=18 con ≤8 distancias y sin tres colineales.
- **Objetivo 1 (búsqueda continua/fuera de retículo):** se construyeron dos
  buscadores Rust multi-hilo (annealing con gradiente de k-means 1D + barrera de
  colinealidad; y búsqueda en polígonos regulares concéntricos). En n=18..32,
  con k=⌊n/2⌋−1, **no apareció ninguna configuración con D≤k**; el mínimo
  observado es el polígono regular n-gonal con D=⌊n/2⌋ (y variantes como
  (n−1)-gono regular + centro, también con D=⌊n/2⌋). Los mejores candidatos no
  convexos tienen D3 entre 10 y 212; el único con D3=10 es n=20 (empate con
  ⌊20/2⌋=10, y a tolerancia 10⁻⁶ tiene 148 distancias), no contraejemplo. Nada
  con D≤k.
- **Harborth H8 (exacto en Q(ζ84)):** n=8, **4 distancias globales** (=⌊8/2⌋),
  3 distancias locales por punto, 0 ternas colineales. No se le puede añadir un
  punto manteniendo el mismo paleta de 4 distancias (intersecciones de círculos
  exhaustivas). Sus superconjuntos de tamaños 10..17 con ≤⌊n/2⌋−1 distancias
  están bloqueados por g(4), g(5), g(6), g(7) (salvo comprobaciones menores).
- **Xichuan/eigensolver 42 puntos (exacto en Q(ζ84)):** n=42, **29 distancias
  globales** (no 20; 20 es el número local por punto), 20 distancias locales,
  0 ternas colineales, r0=2cos(3π/7) raíz exacta de x³−x²−2x+1. La familia
  N=42k+21 tiene D/N≈0.7 (>1/2). Búsqueda heurística de subconjuntos: el mejor
  D para n'=20,21 es 10 (=⌊n'/2⌋, empate, no contraejemplo); para n'=18,19 es
  10 (>8,9). Cota exacta (vertex cover por clase, ver abajo): borrar ≤21
  puntos no puede eliminar suficientes clases para bajar de ⌊n'/2⌋. Un solo
  punto nuevo no puede añadirse sin crear alguna distancia nueva (test numérico
  exhaustivo sobre 524 intersecciones de círculos, error mínimo 0.0235).
- **Objetivo 2 (paletas arbitrarias en retículos, Rust exacto):**
  - triangular Z[ω], k=7, M=14..30 normas: **máximo exacto 10 puntos**
    (paleta [1,3,7,9,12,13,19]); k=8..10, M=14..24 (además k=8 hasta M=30,
    k=9 hasta M=28 y k=10 hasta M=26): **máximo exacto 12 puntos**. Para
    k=8,9,10 el óptimo usa en realidad **8 distancias**; hay al menos dos
    conjuntos de 12 puntos no similares (paletas [1,3,12,13,19,21,27,28] y
    [3,4,7,9,13,19,25,28]). Esto sube el récord previo de 10 (paleta no
    estándar) a 12.
  - retículo cuadrado Z², k=7,8: máximo exacto 8; k=9: 9; k=10: 10
    (M=14, 18 y 22).
  - retículo rectangular Z[√2] (norma a²+2b²): k=7→6 (M=14) y 8 (M=18);
    k=8,9,10→8 (M=14 y M=18).
  - **Ninguno se acerca a las metas 18/20/22**; no hay contraejemplo.
- **Objetivo 3 (cota inferior):** la literatura de 2026 ya mejoró
  sustancialmente lo pedido: Ágoston–Bhowmick (arXiv:2611.25148, 18 nov 2026)
  prueban D(A) ≥ ⌊n/3⌋+1 = ⌈(n+1)/3⌉ para n≥4 sin tres colineales;
  Bhowmick (HAL hal-05864246, 2026) prueba además
  **D(A) > (1/3+1/4400)n** para todo n≥4 (y coeficiente asintótico
  1/3+1197/5000000−o(1)); McKenna (aiXiv 2610.02806, 2026) da
  (1/3+1/40)n para n≥10⁴ pero bajo *general position* (también sin 4
  concíclicos). Verificamos aritméticamente la ronda elemental y la cadena de
  desigualdades de Ágoston–Bhowmick; el conteo de triángulos isósceles solo
  **no** alcanza para n=18 (márgenes 180 y 173 frente a 306), y no obtuvimos
  una mejora nueva por métodos simples. Para n=16..32 la mejor cota elemental
  combinada (⌊n/3⌋+1 y h(7)=15⇒D≥8) deja brechas 0..5 respecto de ⌊n/2⌋.

## 1. Estado de arte consultado (2026-12-21)

- `erdosproblems.com/1082` y foro: Q1 abierta; Q2 refutada (Harborth 8 pts;
  Xichuan/eigensolver 42 pts). Altman: todo convexo n-gonal determina ≥⌊n/2⌋.
- `erdosproblemaday.com/report/1082` (jul 2026): D(A)≥⌈n/3⌉; exacto para
  n≤15; `verify_1082.py` + README de este directorio: n=16,17 exactos y
  g_no3(7)=15 módulo el Teorema 1 de Amit–Claude (hexagon:2610.00534v3):
  g(7)=16 con únicos E1,E2 (42 ternas colineales cada uno; máximo sin 3
  colineales =9).
- Ágoston–Bhowmick, arXiv:2611.25148v1 (18 nov 2026): D(A)≥⌊n/3⌋+1.
- Bhowmick, HAL hal-05864246: > (1/3+1/4400)n para n≥4; resumen HAL:
  `(1/3+1197/5000000-o(1))n`, sin restricción de cocirculares.
- McKenna, aiXiv 2610.02806 (28 oct 2026): > (1/3+1/40)n para n≥10⁴ con
  general position (sin 3 colineales y sin 4 cocíclicos).
- Wang, arXiv:2510.09800 (oct 2025): g(k) (tamaño máximo con ≤k distancias
  totales, sin restricción de colinealidad) satisface
  g(k) ≍ k·sqrt(log k); esto usa retículos con muchas colineales y no contradice
  la conjetura en posición general.
- Bao–Yu, arXiv:2509.00880: conjeturas/construcciones en retículo triangular
  con las primeras m distancias; g(7)=16, g(8)=19 (H2 completa) en ese marco.

## 2. Objetivo 1 — contraejemplo finito (búsqueda continua y estructurada)

### 2.1 Herramientas

- `rust/src/bin/anneal.rs`: puntos libres en R² (2n variables). Objetivo:
  - pérdida de k-means 1D sobre las C(n,2) distancias euclídeas (residual
    relativo L/Q),
  - barrera suave sobre el área normalizada de cada terna
    h = area2/maxside2 (penaliza h<0.004; gradiente analítico),
  - repulsión de colisión (d<0.015).
  Descenso Adam con gradientes analíticos, 12 hilos, reinicios con ~11 modos de
  inicialización (Gauss, disco, n-gono regular, 2–3 anillos concéntricos,
  (n−2)-gono + 2 puntos interiores, H2 triangular ± ruido, (n−1)-gono+centro,
  conjunto de 12 puntos + puntos extra, etc.).
- `rust/src/bin/rings.rs`: optimiza parámetros (radios, fases) de hasta 4
  polígonos regulares concéntricos (particiones de n en partes ≥3, con/sin
  centro; si hay centro se omiten anillos pares porque centro+par opuesto es
  colineal). Gradiente por regla de la cadena desde el mismo objetivo.
- `scripts/analyze_candidates.py`: diagnóstico independiente de los ficheros
  de puntos (conteo de clusters a varias tolerancias, min h, casco convexo).
- `scripts/constructions_numeric.py`: exploración numérica de H8/Xichuan.

**Regla de rigor:** ningún “casi-hit” numérico se reporta como contraejemplo.
En esta campaña no hubo siquiera un candidato con D≤k a tolerancia 3·10⁻⁴, así
que no hubo nada que reconstruir algebraicamente. Toda verificación de los
objetos que sí se reportan (H8, Xichuan, testigos reticulares) es aritmética
exacta (enteros o Q(ζ84)).

**Por qué basta mirar n par:** si un conjunto de n impar (n≥19) con D≤⌊n/2⌋−1
y sin 3 colineales existiera, al borrar un punto cualquiera quedaría un
conjunto de n−1 par (≥18) sin 3 colineales y con D'≤D≤⌊n/2⌋−1=(n−1)/2−1=
⌊(n−1)/2⌋−1. Por tanto los objetivos pares 18,20,...,32 cubren también los
impares intermedios 19,21,...,31.

### 2.2 Resultados de la tanda principal (anneal 20 s + rings 8 s por n)

La tabla siguiente se rellena con `results/batch_anneal_rings_log.txt` y
`scripts/analyze_candidates.py`. En todos los casos `D3` es el número de
clusters de distancias a tolerancia relativa 3·10⁻⁴; `objetivo k=⌊n/2⌋−1`.

| n | objetivo k=⌊n/2⌋−1 | mejor D (regular n-gono) | reinicios anneal | mejor no convexo D3 (maxrel/minh, hull) | tareas rings |
|---:|---:|---:|---:|---|---:|
| 18 | 8 | 9 | 5791 | 118 (maxrel 5.6e-4, minh 3.1e-2, hull17/18) | 34 |
| 20 | 9 | 10 | 4094 | 10 (maxrel 4.1e-4, minh 4.1e-2, hull19/20; D4=10, D6=148) | 46 |
| 22 | 10 | 11 | 3275 | 179 (maxrel 5.0e-4, minh 5.7e-3) | 62 |
| 24 | 11 | 12 | 2605 | 212 (maxrel 8.2e-4, minh 2.8e-2) | 81 |
| 26 | 12 | 13 | 2033 | 61 (maxrel 1.3e-14, minh 4.0e-3, Fcol=2.3e-6) | 103 |
| 28 | 13 | 14 | 1604 | 53 (maxrel 1.5e-4, minh 4.4e-3) | 130 |
| 30 | 14 | 15 | 1339 | 213 (maxrel 9.4e-4, minh 1.4e-2) | 161 |
| 32 | 15 | 16 | 1040 | 203 (maxrel 1.7e-3, minh 6.8e-3) | 196 |

(Todos los reinicios anneal con 12 hilos; 20 s por n; rings con 8 s por n y
todas las particiones en ≤4 anillos. El n=20 no convexo con D3=10 es un mínimo
local no convexo con 10 clusters gruesos, pero D6=148 y no tiene D≤9; el
regular 20-gono también da D=10. En la tabla “mejor D” se entiende mínimo de
distancias distintas verificado exactamente por el polígono regular; los
valores no convexos son diagnósticos numéricos, no configuraciones exactas.)

**Búsqueda profunda específica para n=18 (el caso abierto más pequeño):**
`results/deep_n18_log.txt`:
- anneal 90 s, 24168 reinicios: mejor D3=9 (regular 18-gono, maxrel 2.7e-15);
  mejor no convexo D3=113 (maxrel 6e-4, minh 3.2e-2).
- anneal “soft” 45 s con h0=0.01, wcol=0.03 (barrera de colinealidad mucho más
  débil para intentar pasar cerca de H2), 12005 reinicios: idéntico, D3=9;
  mejor no convexo D3=116.
- rings 25 s (34 particiones × 36 reinicios): idéntico, D3=9.
En total >36 000 reinicios para n=18 sin un solo candidato con D≤8.

Interpretación: en todos los n el mejor valor es el polígono regular n-gonal
(D=⌊n/2⌋=k+1, maxrel ~1e-15, minh grande). Ningún reinicio de annealing ni
ninguna familia de anillos produjo D≤k. Salvo el mínimo local no convexo de
n=20 con 10 clusters gruesos (D3=10=D_regular, pero D6=148), los demás
candidatos no convexos (`BEST_NC`) tienen D3 entre 53 y 213: el paisaje k-means
tiene un mínimo muy profundo en el polígono regular, y la barrera de
colinealidad impide que H2 (que sí tiene 8 distancias pero 42+ ternas
colineales) se acerque. Para n=26 el mejor `BEST_NC` tiene Fcl=2.0e-4,
minh≈4e-3 y D3=61 (no es un near-hit de 8/9/... distancias; simplemente
maxrel pequeño con 61 clusters).

### 2.3 Harborth H8 y Xichuan 42 (exacto)

`scripts/verify_constructions_exact.py` (usa `scripts/exact_algebra.py`, campo
Q(ζ84), grado 24, enteros exactos):

| configuración | n | D global exacto | locales | ternas colineales |
|---|---:|---:|---:|---:|
| Harborth H8 (cuadrado + 4 ápices equiláteros) | 8 | **4** | 3..3 | 0 |
| Harborth H8 hacia dentro | 8 | **4** | 3..3 | 0 |
| Xichuan/eigensolver 2×21-gonos (r0, giro π/21) | 42 | **29** | 20..20 | 0 |

Detalles Xichuan:
- r0 = 2cos(3π/7) satisface exactamente r0³−r0²−2r0+1=0 (verificado en
  Q(ζ84)); también r0 = ½(1−√(5−8cos(2π/7))).
- Igualdades del foro verificadas exactamente:
  ‖A1A4‖=‖A1B4‖ y ‖B1B10‖=‖B1A5‖.
- Multiplicidades globales: 19 clases de 21 pares, 9 clases de 42 pares y 1
  clase de 84 pares (suma 861=C(42,2)). **D_global=29**, muy por encima de
  ⌊42/2⌋=21 y de 20.
- La familia N=42k+21 (mismo r0): numéricamente D≈29, 92, 155 para N=21,63,105
  (n=42,126,210), ratio D/n≈0.69–0.74 >1/2. No produce contraejemplos a Q1.
- **Subconjuntos:** `scripts/subset_search.py` (búsqueda local con bitmasks
  sobre la tabla exacta de 29 clases) para cada tamaño n'=4..42. Mejor D
  encontrado: n'=20→10 (=⌊20/2⌋), n'=21→10 (=⌊21/2⌋), n'=18,19→10 (>8,9),
  n'=22→20, n'≥24→21..29. Nunca D≤⌊n'/2⌋−1. Como el conjunto original no
  tiene ternas colineales, todo subconjunto tampoco; el resultado es un aviso
  fuerte (no prueba exhaustiva) de que quitar puntos no basta.
- **Cota exacta de borrado:** las 29 clases se descomponen en:
  18 clases “puras internas” (9 en el 21-gono exterior y 9 en el interior;
  cada una es una unión de ciclos C21, C7 o C3 con τ exacto 11, 12 o 14),
  10 clases “puras cruzadas” (τ=21) y 1 clase mixta (exterior+interior+cruzada,
  τ=27). Para t≤21 no se pueden tener ≥11 borrados en ambos anillos a la vez
  (haría falta t≥22), así que las clases internas eliminables están en un solo
  anillo: como mucho 9. Las cruzadas necesitan ≥21 borrados y la mixta 27; aun
  sumando las 10 cruzadas, se eliminan como mucho 19 clases. Para t≤21 hacen
  falta ≥15 (t=12), ..., ≥19 (t=19,20), ≥20 (t=21) clases eliminadas; 19<20
  y 15>9 (para t≤20 ni siquiera se eliminan cruzadas, máx 9). Por tanto
  **ningún subconjunto con t≤21 borrados (n'≥21) puede bajar de ⌊n'/2⌋**.
  Para t=22..41 la cota de τ no basta; la búsqueda heurística de subconjuntos
  (`subset_search.py`) no encontró nada (mejor D para n'=20,21 es 10=⌊n'/2⌋).
- **Añadir un punto:** `scripts/extendability_test.py`. Cualquier punto nuevo P
  con todas sus distancias a los 42 puntos en el paleta actual (29 valores)
  debería estar en la intersección de dos círculos centrados en dos puntos
  fijos con radios del paleta. Enumeramos las 29×29×2=1682 intersecciones (524
  reales) y comprobamos las 42 distancias: ningún candidato distinto de los 42
  puntos tiene todas sus distancias en el paleta; la desviación mínima máxima es
  0.0235 (muy por encima del error doble ~1e-12). Por tanto no se puede añadir
  ni un punto sin introducir distancias nuevas. Para superar ⌊n/2⌋ añadiendo s
  puntos hacen falta s≥18 y, para s=18,19, cero distancias nuevas; imposible
  por este test. (Para s≥20 podría permitirse 1 distancia nueva; no explorado
  exhaustivamente.)

H8:
- Paleta global exacta en cuadrados: {8, 16, 16+8√3, 32+16√3}, D=4=⌊8/2⌋.
- No se le puede añadir un punto manteniendo la misma paleta (mismo test de
  intersecciones de círculos en `scripts/extendability_test.py`; 0 candidatos
  nuevos).
- Superconjuntos con D≤⌊n/2⌋−1: n=10,11 requerirían D≤4, pero g(4)=9;
  n=12 requeriría D≤5 y g(5)=12 con unicidad de Shinohara (la única
  configuración de 12 puntos y 5 distancias es la reticular con ternas
  colineales, no similar a H8); n=13 requeriría D≤5 y g(5)=12<13; n=14,15
  requerirían D≤6 y g(6)=13<14; n=16,17 requerirían D≤7 y g(7)=16 con
  E1,E2 (max sin 3 colineales 9<16). Para n=18 (D≤8) no hay obstrucción por
  g(8), pero la búsqueda general de arriba no encontró nada que contenga H8.

### 2.4 El hallazgo exacto positivo (12 puntos, 8 distancias, retículo triangular)

Aunque no es contraejemplo (para n=12 el mínimo es 6 =⌊12/2⌋ vía 12-gono), sí
mejora el máximo sin 3 colineales con 8 distancias en retículo triangular
frente al 10 de la literatura/reporte:

- Conjunto A (12 pts, 8 dists, paleta [1,3,12,13,19,21,27,28]):
  `(0,0),(1,0),(4,-6),(3,-6),(6,-4),(6,-3),(5,-2),(5,-3),(3,-5),(2,-5),(1,-1),(0,-1)`
- Conjunto B (12 pts, 8 dists, paleta [3,4,7,9,13,19,25,28], no similar a A
  por las paletas):
  `(0,0),(1,1),(2,3),(3,1),(4,2),(5,0),(5,-2),(4,-3),(0,3),(3,-1),(2,-2),(-1,2)`

Ambos verificados exactamente (enteros, determinantes !=0, sin 3 colineales)
por `scripts/verify_lattice.py`; no son contraejemplo de #1082 porque
D=8 >⌊12/2⌋=6. Además, para el conjunto A se comprobó numéricamente (test
exhaustivo de intersecciones de dos círculos con los 8 radios de su paleta)
que no existe ningún punto nuevo con todas sus distancias a A dentro del
paleta; es decir, A no se puede extender ni a 13 puntos manteniendo 8
distancias (error mínimo >1e-7; los únicos puntos válidos son los 12 de A).

## 3. Objetivo 2 — paletas arbitrarias en retículos (Rust exacto)

### 3.1 Algoritmo y garantía de exhaustividad

`rust/src/bin/lattice.rs`:
- Para una paleta S de k normas (subconjunto de las primeras M normas del
  retículo), genera V = {v≠0 : Q(v)∈S}.
- Grafo de compatibilidad: u~v si Q(u−v)∈S y det(u,v)≠0 (evita colinealidad
  con el origen). Búsqueda exacta de clique máximo con poda por coloración
  greedy (Tomita) y eliminación de puntos colineales con pares ya elegidos
  (máscaras de línea exactas).
- Ruptura de simetría: todo conjunto no vacío puede rotarse/reflejarse por el
  grupo diédrico del retículo (D6 triangular, D4 cuadrado) para que un vector
  caiga en la cuña fundamental; se ancla cada representante.
- Enumeración exhaustiva de todas las paletas de k normas entre las M primeras;
  se comparte la cota inferior global con atómicos (si una paleta no puede
  superar el mejor global, la poda lo certifica). Aritmética entera exacta;
  bitsets de hasta 256 vectores.
- Verificación independiente: `scripts/verify_lattice.py` comprueba todos los
  testigos (distancias en la paleta, det!=0); `scripts/verify_lattice_opt.py`
  reimplementa la búsqueda en Python y reproduce la tabla estándar y paletas
  ganadoras.

**Bug encontrado y corregido (honestidad):** la primera versión inicializaba
`best` (vectors no nulos) con `global_best` (puntos totales incluyendo origen),
un off-by-one que hacía perder el óptimo 12 en k=10. Se corrigió a
`global_best.saturating_sub(1)` y se regeneraron todos los ficheros; el
verificador Python independiente confirma los máximos.

### 3.2 Tabla de máximos exactos (puntos totales incluyendo el origen)

Triangular Z[ω], normas Q(a,b)=a²+ab+b². Se listan las M primeras normas:
1,3,4,7,9,12,13,16,19,21,25,27,28,31,36,37,39,43,48,49,52,57,61,63,64,67,73,75,76,79,...

| k | M=14 | M=16 | M=20 | M=24 | M=28/M=30 | mejor paleta / notas |
|---:|---:|---:|---:|---:|---:|---|
| 7 | 10 | 10 | 10 | 10 | —/**10** (M=30) | [1,3,7,9,12,13,19] (10 pts, 7 dists) |
| 8 | 12 | 12 | 12 | 12 | —/**12** (M=30) | [1,3,12,13,19,21,27,28] (12 pts, 8 dists) |
| 9 | 12 | 12 | 12 | 12 | **12** (M=28)/— | testigo A/B; 8 dists efectivas |
| 10 | 12 | 12 | 12 | 12 | **12** (M=26)/— | mismo conjunto de 12 pts |

(Tiempos: M=24 k=8,9,10 ≈9.7s, 27.2s, 56.2s; M=26 k=10 141.9s (5.31M
paletas, 83M nodos); M=28 k=9 103.0s (6.91M paletas, 81M nodos); M=30 k=8
55.0s (5.85M paletas, 43M nodos), M=30 k=7 14.4s (2.04M paletas, 12M nodos);
12 hilos Ryzen 5 5500.)

Cuadrado Z², Q=dx²+dy² (primeras 22 normas hasta 45):

| k | M=14 | M=18 | M=22 | testigo (paleta / dists efectivas) |
|---:|---:|---:|---:|---|
| 7 | 8 | 8 | 8 | [1,2,4,5,8,9,10], 8 pts, 6 dists efectivas |
| 8 | 8 | 8 | 8 | [1,2,4,5,8,9,10,13], 8 pts, 6 dists |
| 9 | 9 | 9 | 9 | [1,2,4,5,8,10,13,17,18], 9 pts, 9 dists |
| 10 | 10 | 10 | 10 | [1,2,4,5,8,10,13,17,18,26], 10 pts, 10 dists |

Rectangular Z[√2] con Q=dx²+2dy²:

| k | M=14 | M=18 |
|---:|---:|---:|
| 7 | 6 | 8 |
| 8 | 8 | 8 |
| 9 | 8 | 8 |
| 10 | 8 | 8 |

No se corrió M mayor en este retículo.

Testigos exactos (todos verificados por `verify_lattice.py`):
- tri k=9/10 (12 pts, 8 dists):
  `(0,0),(1,1),(2,3),(3,1),(4,2),(5,0),(5,-2),(4,-3),(0,3),(3,-1),(2,-2),(-1,2)`
- square k=10 (10 pts):
  `(0,0),(1,0),(4,1),(5,-1),(3,-3),(4,-1),(3,-2),(2,2),(2,1),(1,-2)`
- (todos los demás en `results/lat_*.txt`).

**Espacio de búsqueda y límites:** los máximos son exactos solo para paletas
formadas por k normas dentro de las M primeras normas del retículo indicado.
No cubren paletas con normas arbitrariamente grandes ni subretículos no
similares (aunque todo subconjunto de Z[ω] ya está en Z[ω], las paletas con
normas fuera de la lista no se enumeraron). M=30 en k=8 (5.85M paletas, 43M
nodos) no subió de 12, lo que sugiere que 12 es el máximo real para k=8 en
Z[ω] con estas paletas pequeñas, pero no es una prueba para todas las paletas.

## 4. Objetivo 3 — cota inferior: auditoría y límites

### 4.1 Lo que ya está probado (literatura 2026)

- Szemerédi (1975): D(A)≥⌈(n−1)/3⌉; report/1082: ≥⌈n/3⌉ (módulo teorema del
  diámetro plano).
- Ágoston–Bhowmick (arXiv:2611.25148, 18 nov 2026): para n≥4 sin 3 colineales,
  **D(A) ≥ ⌊n/3⌋+1 = ⌈(n+1)/3⌉**. Es exacto para n=4,5,6,7 (n-gono regular).
  La prueba usa: conteo de isósceles + desigualdades enteras (r−3)(r−4)≥0,
  (a−2)(a−3)≥0 + teorema del diámetro plano + Altman; si d≤n/3 fuerza h≥4n/5
  y h≤2d+1, dejando solo n≤7 y eliminando n=6 por un argumento en el círculo.
- Bhowmick (HAL hal-05864246, 2026): para n≥4 sin 3 colineales,
  **D(A) > (1/3+1/4400)n**, y asintóticamente
  (1/3+1197/5000000−o(1))n; sin restricción de cocirculares.
- McKenna (aiXiv 2610.02806, 2026): para n≥10⁴ en *general position*
  (sin 3 colineales y sin 4 concíclicos), D(A) > (1/3+1/40)n; verificado en
  Lean 4 con certificado racional exacto (no reproducido aquí).
- Altman (1963): todo conjunto convexo de n puntos cumple D≥⌊n/2⌋; por tanto
  todo contraejemplo debe ser no convexo (el casco convexo tiene <n puntos).

### 4.2 Auditoría propia (`scripts/lower_bound_audit.py`)

Verificado exactamente:
- La función F(m,t) (mínimo de Σ C(b_j,2) con ≤t clases) reproduce los umbrales
  de Szemerédi y el redondeo D≥⌈n/3⌉ para n≤300; el caso de igualdad n=3k+1
  fuerza diámetro 3-regular, imposible (3n/2>n).
- Las desigualdades enteras de Ágoston–Bhowmick y la reducción a n≤7:
  la única tupla factible con d≤n/3, h≥4n/5, h≤2d+1 para n≥4 es (n,d,h)=(6,2,5).
- La cota ⌊n/3⌋+1 comparada con h(7)=15 (⇒D≥8 para n≥16) y la cota lineal:
  para n=16,17 da D=8=⌊n/2⌋ (cerrado); para n=18,19 LB=8 (brecha 1);
  n=20,21 LB=8 (brecha 2); ... n=32 LB=11 (brecha 5).
- **Por qué el conteo de isósceles no cierra n=18:** si n=18 y D=d≤8,
  el perfil por punto da T≥F(17,d)·18; la convexidad global por
  multiplicidades da T≥(2/n)Σm_t²−C(n,2). Para d=8: cotas 180 y 173 frente a
  T≤n(n−1)=306 (margen enorme). Para d=6,7 tampoco hay contradicción.
  Se necesitan restricciones geométricas más finas (anillos/energía aditiva o
  clasificación de configuraciones), no solo el conteo.

### 4.3 Ideas intentadas que NO funcionaron (fallos)

- Mejorar ⌈n/3⌉ solo con isósceles + teorema del diámetro: el método ya da
  exactamente ⌊n/3⌋+1 y se satura en n=6; para n=18 deja margen 180 vs 306.
- Usar solo “varias distancias grandes”/grado del grafo de diámetro: la cota
  Σa_p≤2h es demasiado floja; no se encontró una desigualdad entera nueva que
  elimine d=8 en n=18.
- Cota por “quitar 2 puntos que maten una clase de distancia” para reducir un
  hipotético 18-puntos/8-distancias a un 16-puntos/7-distancias (E1/E2):
  no se probó que siempre exista una clase con vertex cover ≤2; es una idea
  abierta, no un resultado.
- Búsqueda continua: el objetivo k-means se queda atrapado en el n-gono
  regular (D=⌊n/2⌋); los anillos concéntricos no mejoran; no hubo near-hits.
- Para Xichuan, borrar puntos: la cota de vertex cover más el argumento de
  anillos prueba exactamente t≤21 (n'≥21); para t=22..41 la búsqueda
  heurística sugiere que ningún subconjunto baja de ⌊n'/2⌋, pero no es prueba
  exhaustiva.

## 5. Reproducibilidad

Desde `...\erdos-1082\rust`:
```
cargo build --release
.\target\release\lattice.exe tri 8 24 12 ..\results\lat_tri_k8_M24.txt
.\target\release\lattice.exe square 9 18 12 ..\results\lat_sq_k9_M18.txt
.\target\release\anneal.exe 18 8 30 12 demo
.\target\release\rings.exe 18 8 10 12 demo
```
(En PowerShell, evitar `| Select-Object -First 1` porque cierra stdout y el
binario entra en pánico al imprimir; redirigir con `Out-Null` o a fichero.)

Desde `...\erdos-1082`:
```
python verify_1082.py
python scripts\run_all_checks.py
python scripts\analyze_candidates.py
```
`scripts/run_all_checks.py` ejecuta: verificación exacta de H8/Xichuan en
Q(ζ84), verificación exacta de todos los testigos reticulares, auditoría de
cotas inferiores, y verificación independiente en Python de los máximos
reticulares en paletas estándar y ganadoras. Al cierre de esta sesión terminó
con `ALL PYTHON CHECKS COMPLETED` (log en `results/run_all_checks_log.txt`).

## 6. Puntos débiles para auditar

1. **Ningún contraejemplo:** lo reportado es empírico/exacto negativo; las
   metas 18/20/22 en retículos no se alcanzaron. La conjetura queda abierta.
2. **Búsqueda continua no exhaustiva:** anneal/rings son heurísticos; el
   objetivo k-means y la barrera h0=0.004 pueden ocultar soluciones con
   distancias muy próximas o con minh<1e-4. No se hizo reconstrucción
   algebraica porque no hubo ni un candidato con D≤k a tolerancia 3·10⁻⁴.
3. **Retículos:** los máximos exactos son solo sobre paletas de k normas entre
   las M primeras del retículo; normas/muy grandes o paletas arbitrarias no
   enumeradas quedan fuera. La optimalidad de los máximos descansa en el
   código Rust (revisado y contrastado con Python en paletas seleccionadas,
   pero no con un proof assistant). El bug off-by-one ya corregido muestra que
   conviene auditar el código.
4. **Xichuan subconjuntos:** la búsqueda de subconjuntos es heurística; la
   cota exacta de vertex cover + anillos cubre t≤21 (n'≥21); para t=22..41
   solo hay evidencia heurística. El test de “añadir un punto” es numérico
   exhaustivo sobre intersecciones de círculos (error mínimo 0.0235, robusto,
   pero no es certificado de intervalo formal en Q(ζ84)). Para añadir ≥20
   puntos no se descartó todo.
5. **Cota inferior:** las mejoras lineales son de la literatura 2026 y no se
   reprobaron sus pruebas completas (solo la parte aritmética elemental de
   Ágoston–Bhowmick); McKenna/Bhowmick se citan como estado de arte. Las
   cotas “elementales” de la tabla pueden no ser óptimas para n pequeños.
6. **Q(ζ84):** la verificación exacta usa Φ84 de grado 24 y representación
   esparsa; los tests básicos (ζ⁸⁴=1, ζ⁴²=−1, i²=−1) pasan y H8/Xichuan dan
   los valores esperados, pero un auditor debería revisar la reducción modular
   de `exact_algebra.py`.

## 7. Archivos creados (todos dentro de este directorio)

- `QWEN_NOTES_1082.md` (este archivo), `LOWER_BOUND_1082.md`,
  `LDC_ATTACK_1082.md`, `A90_ANALYSIS_1082.md`
- `rust/Cargo.toml`, `rust/Cargo.lock` (generado), `rust/src/bin/lattice.rs`,
  `rust/src/bin/anneal.rs`, `rust/src/bin/rings.rs`, `rust/src/bin/sym_hunt.rs`,
  `rust/src/bin/min_a90.rs`
- `scripts/exact_algebra.py`, `scripts/verify_constructions_exact.py`,
  `scripts/constructions_numeric.py`, `scripts/extendability_test.py`,
  `scripts/verify_lattice.py`, `scripts/verify_lattice_opt.py`,
  `scripts/lower_bound_audit.py`, `scripts/subset_search.py`,
  `scripts/analyze_candidates.py`, `scripts/run_all_checks.py`,
  `scripts/verify_hull_n18.py`, `scripts/stability_audit.py`,
  `scripts/ldc_attack_checks.py`, `scripts/verify_a90.py`
- `results/` (logs y testigos; todos reproducibles con los comandos de arriba;
  incluye `lat_*`, `anneal_*`, `rings_*`, `batch_anneal_rings_log.txt`,
  `deep_n18_log.txt`, `lattice_extra_log.txt`,
  `exact_constructions_log.txt`, `exact_constructions.json`,
  `xichuan_subset_search.json`, `xichuan42_pairs.txt`,
  `candidate_analysis.txt`, `run_all_checks_log.txt`)


## 8. Actualización posterior (2026-12-21)

Ver `PROOF.md`, `H_BOUND_1082.md`, `PRIORITY1_LDC_1082.md` y
`PRIORITY2_LDC_1082.md`: se añadieron las cotas de casco para n=18, el LDC
condicional sin 4 concíclicos (constantes explícitas 3/10 y 3000) y el LDC
incondicional / mejora lineal vía el teorema de distancias ancladas
verificado en Lean 4 (`lean/`).
