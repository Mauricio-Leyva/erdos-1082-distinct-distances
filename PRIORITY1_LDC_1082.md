# Prioridad 1 resuelta: LDC condicional bajo “sin 4 concíclicos” (Erdős #1082)

Fecha: 2026-12-21. Trabajo exclusivamente dentro de
`C:\Users\Mauricio\Downloads\mathmining-lab\problems\erdos-1082\`.
No se modificaron `H_BOUND_1082.md`, `LOWER_BOUND_1082.md` §II.1–II.6 ni
`rust/src/bin/min_f.rs`. Documento aditivo.

Script de comprobación: `scripts/priority1_ldc_check.py`.
Certificado y verificador externos descargados en `results/mckenna_verify/`.

---

## 0. Resultado

Sea \(P\subset\mathbb R^2\) con \(n=|P|\) puntos, **sin 3 colineales y sin 4
concíclicos**. Con las definiciones exactas de `LOWER_BOUND_1082.md` §II.1
(\(T,D_T,S_r,S_a,F\)), se cumple, para **todo** \(n\ge 2\),
\[
  \boxed{\,F(P)=2D_T+S_a+S_r\ \ge\ \frac{3}{10}n^2-3000\,n\, } \tag{LDC-cond}
\]
y, como consecuencia,
\[
  \boxed{\,d(P)\ \ge\ \Bigl(\frac13+\frac{1}{40}\Bigr)n-\frac{1501}{6}\, }
  \qquad(n\ge2),
\]
y, para \(n\ge10^4\),
\[
  d(P)\ \ge\ \Bigl(\frac13+\frac{1}{40}\Bigr)n-\frac56 .
\]

En particular el **Lema de Defecto Cuadrático condicional bajo “sin 4
concíclicos” queda probado con**
\[
  \alpha=\frac{3}{10},\qquad C=3000.
\]

La prueba es una combinación exacta de:
1. la identidad de defecto ya verificada en `LOWER_BOUND_1082.md` §II.1, y
2. el teorema computarizado de A. McKenna (preprint 2026, DOI
   `10.5281/zenodo.23680960`):
   > Si \(P\) tiene \(n\ge10^4\) puntos, sin 3 colineales y sin 4 concíclicos,
   > entonces \(d(P)>\bigl(\frac13+\frac{1}{40}\bigr)n\).

**Estado:** (LDC-cond) es **PROVEN** módulo el teorema de McKenna. La
implicación algebraica es propia y está verificada con `Fraction` en
`scripts/priority1_ldc_check.py`; el certificado de McKenna (60 casos) fue
reverificado exactamente en local (`VERIFIED`, hueco mínimo
\(3.2604\cdot10^{-6}\), SHA-256 conforme al README). El preprint de McKenna no
es peer-reviewed; su formalización Lean 4 está en el repositorio (hemos leído
la declaración exacta en `S4ConstantGain.lean`) pero no la reejecutamos en
local porque `elan` no tiene toolchain configurado. No es una prueba
independiente nueva del teorema de McKenna, sino la derivación exacta del LDC
condicional a partir de él.

---

## 1. Deducción con constantes explícitas

Recordamos de `LOWER_BOUND_1082.md` §II.1: si \(r_{p,j}\) es el número de
puntos de \(P\) a distancia \(j\)-ésima de \(p\), \(d\) el número de
distancias, \(m_\Delta\) el número de pares a distancia máxima y \(h\) el
número de vértices del casco convexo, entonces
\[
  F=2D_T+S_a+S_r=4n(3d-n)-8n+4m_\Delta+6h . \tag{1}
\]
Bajo “sin 4 concíclicos”, todo círculo centrado en \(p\in P\) contiene a lo
sumo 3 puntos de \(P\), así que \(r_{p,j}\le3\) y
\[
  S_r=\sum_{j<d}\sum_{p\in P}(r_{p,j}-3)(r_{p,j}-4)\ge0,\qquad
  S_a=\sum_{p\in H}(a_p-2)(a_p-3)\ge0
\]
(\(a_p\in\mathbb Z_{\ge0}\) da valores \(6,2,0,0,2,\dots\)). También
\(D_T\ge0\). Por tanto
\[
  F(P)\ge0 . \tag{2}
\]

Por el teorema de McKenna, si \(n\ge10^4\),
\[
  d>\Bigl(\frac13+\frac{1}{40}\Bigr)n
  \quad\Longrightarrow\quad
  3d-n>\frac{3}{40}n .
\]
Insertando esto en (1) y usando \(m_\Delta\ge0,\ h\ge3\):
\[
  F=4n(3d-n)-8n+4m_\Delta+6h
   >4n\cdot\frac{3}{40}n-8n
   =\frac{3}{10}n^2-8n . \tag{3}
\]
Si \(2\le n<10^4\), por (2) y como \(\frac{3}{10}n\le3000\):
\[
  F\ge0\ \ge\ \frac{3}{10}n^2-3000n . \tag{4}
\]
Para \(n\ge10^4\), (3) implica también \(F>\frac{3}{10}n^2-3000n\) (pues
\(3000\ge8\)). En \(n=10^4\) ambos miembros de (4) son \(0\), y (3) da
\(F>29\,920\,000\). Por tanto (LDC-cond) vale para todo \(n\ge2\). \(\square\)

### Consecuencia para \(d\) (constantes explícitas)

El grafo de diámetros en el plano tiene a lo sumo \(n\) aristas
(Hopf–Pannwitz / Vázsonyi), así que \(m_\Delta\le n\); y \(h\le n\). Entonces
\(4m_\Delta+6h\le10n\), y despejando en (1):
\[
  12n\Bigl(d-\frac n3\Bigr)=F+8n-4m_\Delta-6h\ \ge\ F-2n .
\]
Usando (LDC-cond):
\[
  d\ \ge\ \frac n3+\frac{F}{12n}-\frac16
    \ \ge\ \Bigl(\frac13+\frac{1}{40}\Bigr)n
       -\frac{3000}{12}-\frac16
    =\Bigl(\frac13+\frac{1}{40}\Bigr)n-\frac{1501}{6}.
\]
Si se usa (3) para \(n\ge10^4\), la pérdida es \(8/12+1/6=5/6\).
(McKenna da directamente la cota estricta sin pérdida para \(n\ge10^4\).)

---

## 2. Verificación ejecutada

### 2.1 Verificador exacto de McKenna (re-ejecutado en local)

Comando:
```
python -I results\mckenna_verify\verify_constant_gain_1_40.py results\mckenna_verify\constant-gain-1-40-K160-c60.json.gz
```
Salida (resumen; 60 casos):
```
verifier: delta = 1/40, n0 = 10000, xbar = 0.300400, s = 41821/50000, W = 0.300402
  chord table: 4000 cells, sup <= 0.77781
  Lemma AB side conditions: 32 thresholds OK (t_all <= lam, bands cover (e0, 2], e0 <= lam/2)
  60 cases cover [0, W]
  ...
  smallest gap = 3.2604e-06
  VERIFIED: in every case no profile satisfies the rows
```
El verificador recalcula cada fila desde su etiqueta, comprueba las
condiciones laterales (grid, cotas de cuerdas con `Fraction`/`isqrt`, bandas,
cortes) y minimiza la combinación de Farkas sobre la caja en aritmética
racional exacta. El SHA-256 del JSON descomprimido coincide con el publicado
en el README:
`0ce1bc6d77306573a2eccad01b75168a5faa6d6a058b91c8dcbbd0d1ce6e979a`.

### 2.2 Comprobación propia de constantes y de la derivación

Comando:
```
python -I scripts\priority1_ldc_check.py
```
Salida:
```
constants OK: delta=1/40, alpha=12*delta=3/10, C=3000, n0=10^4; F >= (3/10)n^2 - 3000 n for all n>=2; d-loss <= 1501/6 (all n), <= 5/6 for n>=10^4
certificate SHA-256 OK: 0ce1bc6d77306573a2eccad01b75168a5faa6d6a058b91c8dcbbd0d1ce6e979a (10379123 bytes uncompressed)
exact verifier OK: 60 cases, smallest exact gap = 3.2604e-06
PRIORITY 1 CHECKS PASSED: conditional LDC with alpha=3/10, C=3000
```

### 2.3 Auditoría del documento de McKenna

`results/mckenna_verify/distinct-distances-general-position.tex` (y PDF)
contiene la prueba completa. Puntos clave comprobados al leerla:
- identidad de ápices y reducción al perfil de distancias (§2–§3);
- anillo \([\bar s,1]\), \(\bar s=41821/50000\), a partir de
  \(Q=3D-n+1\), \(m_p\le12\delta+4/n\); la normalización da
  \(|p|^2=1-m_p\);
- lema de cuerda del mismo lado (§4) y su cota por cajas;
- conteos de pares, rango de ápices, tope promediado y segundo momento
  (§5);
- bandas de ápices (§6) y brecha de longitud de la mediatriz (§7);
- certificado de 60 casos (§8), que es exactamente lo que verifica el
  verificador exacto;
- la formalización Lean 4 (`lean/Esgk/S4ConstantGain.lean`,
  `numDistances_gt_one_third_add_kappa_image_gap`) declara el mismo
  teorema para \(n\ge10000\).
No se localizó ninguna contradicción con nuestras definiciones de
\(F,D_T,S_r,S_a\).

---

## 3. Qué cambia para Erdős #1082 y qué no

**Lo que queda cerrado (Prioridad 1):**
- El LDC condicional bajo “sin 4 concíclicos” ya no es un hueco: es
  (LDC-cond), con \(\alpha=3/10\), \(C=3000\).
- De hecho, el teorema de McKenna da directamente la mejora lineal
  \(d>(1/3+1/40)n\) para \(n\ge10^4\) bajo “sin 3 colineales y sin 4
  concíclicos”. Por tanto también queda cerrada la rama de mejora lineal
  bajo esa hipótesis, sin necesidad de LDC.
- La conjetura \(A_{90}\ge c n^2\) sigue siendo falsa (contraejemplos con
  \(A_{90}=0\) en \(n=5,8\)) y no interviene aquí.

**Lo que NO queda resuelto:**
- El problema #1082 Q1 permite 4 puntos concíclicos. La Prioridad 1 asumía
  “sin 4 concíclicos”; por tanto **#1082 sigue abierto**.
- El siguiente cuello de botella es la **Prioridad 2**: reducir el caso
  general (sin 3 colineales, con 4 concíclicos permitidos) al caso sin 4
  concíclicos, o bien acotar directamente el defecto cuando hay muchas
  cuádruplas concíclicas (usando el Circle Defect Lemma / Teoremas A–C y
  “peeling” de círculos grandes).
- El caso finito \(n=18,d=8\) sigue dependiendo de `H_BOUND_1082.md` y de
  los casos \(h\le15\) (no es consecuencia de McKenna, que es asintótico
  con \(n\ge10^4\)).

---

## 4. Archivos

- `scripts/priority1_ldc_check.py`: comprobación exacta de constantes,
  SHA-256 del certificado y re-ejecución del verificador exacto.
- `results/mckenna_verify/README.md`, `verify_constant_gain_1_40.py`,
  `verify_constant_gain_5_239.py`,
  `constant-gain-1-40-K160-c60.json.gz`: material de McKenna (v1.0.2).
- `results/mckenna_verify/distinct-distances-general-position.tex` y `.pdf`:
  preprint.
- `results/mckenna_verify/CheckAxioms.lean`,
  `results/mckenna_verify/S4ConstantGain.lean`: declaraciones Lean
  descargadas para contraste (no reejecutadas).

---

## 5. Nota posterior (Prioridad 2)

Ver `PRIORITY2_LDC_1082.md`: el teorema de distancias ancladas
`ErdosPinnedDistances.erdos_1987_general_position` (Lean 4.35.0, 22 módulos)
da una mejora lineal **sin la hipótesis “sin 4 concíclicos”**, y por la misma
identidad de defecto implica el LDC incondicional
\(F(P)\ge 12\eta n^2-Cn\) con \(\eta>0\). Por tanto la condición “sin 4
concíclicos” de este documento ya no es necesaria.
