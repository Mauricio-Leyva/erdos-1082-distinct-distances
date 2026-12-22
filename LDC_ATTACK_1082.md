# Ataque al Lema de Defecto Cuadrático (LDC) — Erdős #1082

Fecha: 2026-12-21. Todo dentro de
`C:\Users\Mauricio\Downloads\mathmining-lab\problems\erdos-1082\`.
No se modificó `H_BOUND_1082.md` ni `rust/src/bin/min_f.rs`; no se creó repo
ni se hizo push; no se intentó evadir el anti-bot de HAL.

Este documento es aditivo respecto de `LOWER_BOUND_1082.md` §II.1–II.6
(no se sobrescribe nada de allí). Scripts de verificación:
- `scripts/stability_audit.py` (identidad, ejemplos, Lemas 1–5 de §II.6);
- `scripts/ldc_attack_checks.py` (nuevo: constantes condicionales mejoradas,
  implicaciones de “sin 4 concíclicos”, lema de cuerda corta en arcos,
  identidad de ejes).

## 0. Resumen honesto

- **No se obtuvo** una prueba incondicional de
  \(F(P)\ge \alpha n^2-O(n)\) con \(\alpha>0\).
- **Tampoco se obtuvo** una prueba completa condicional bajo “sin 4
  concíclicos” (aunque ahí se reducen mucho los grados; ver §4).
- **Sí se obtuvieron** mejoras cuantitativas rigurosas de las condiciones
  suficientes ya existentes (§2–§3) y una reducción exacta del caso sin 4
  concíclicos a un problema de simetría de direcciones / líneas no-bisectriz
  (§4). Todo con constantes explícitas verificadas.
- El **hueco exacto** sigue siendo el Lema de Defecto Cuadrático. Se indican
  los puntos precisos donde fallan las rutas de arcos, Vesztergombi,
  reflexiones/mediatrices y el modelo abstracto 3-regular.

---

## 1. Recordatorio de la reducción exacta

Para \(P\) de \(n\) puntos sin tres colineales, con \(d\) distancias,
\(r_{p,j}\), \(T=\sum\binom{r_{p,j}}2\), \(D_T=n(n-1)-T\), \(S_r=\sum_{j<d}
(r_{p,j}-3)(r_{p,j}-4)\), \(S_a=\sum_{p\in H}(a_p-2)(a_p-3)\) y
\(F=2D_T+S_a+S_r\), se tiene (LOWER_BOUND §II.1)
\[
F=4n(3d-n)-8n+4m_\Delta+6h. \tag{1}
\]
Si \(d=(\tfrac13+\varepsilon)n\), entonces
\[
F\le 12\varepsilon n^2+O(n), \tag{2}
\]
y \(d\ge(\tfrac13+\alpha/12)n-O(1)\) si \(F\ge\alpha n^2-O(n)\)
(LOWER_BOUND §II.2). Por tanto **LDC** (algún \(\alpha>0\)) equivale a la
mejora lineal.

También se usarán los cinco lemas incondicionales de LOWER_BOUND §II.6:
(L1) rigidez de grado 3; (L2) Circle Defect Lemma; (L3) identidad de ejes;
(L4) lema de arcos para \(R>\Delta/\sqrt3\); (L5) Empty-Slab Lemma.

---

## 2. Teoremas condicionales PROVEN con constantes explícitas

Los siguientes resultados son **incondicionales bajo la hipótesis geométrica
indicada**, no bajo una hipótesis de estabilidad. Se obtienen de (1)–(2) y de
los lemas de §II.6. Las constantes están verificadas con `Fraction` en
`scripts/ldc_attack_checks.py`.

### Teorema A (círculo centrado en un punto de P)

Si existe \(p\in P\) y una distancia \(R\) con \(r_{p,R}\ge c n\), entonces
\[
F(P)\ge (cn-3)(cn-4)=c^2n^2-O(n).
\]
Por tanto
\[
d(P)\ge \Big(\frac13+\frac{c^2}{12}\Big)n-O(1).
\]
Para superar \(1/3+1/4400\) basta \(c^2/12>1/4400\), es decir
\(c^2>3/1100\), que se cumple para \(c\ge 0.053\) (pues
\((53/1000)^2=0.002809>3/1100=0.002727\ldots\); \(0.052\) no basta).
Esto afina el 0.06 de §II.6.

Prueba. La circunferencia centrada en \(p\in P\) de radio \(R\) contiene
\(r_{p,R}=r\ge cn\) puntos de \(P\). Si \(R=\Delta\) (la distancia máxima),
su contribución está en \(S_a\): \((r-2)(r-3)\ge(r-3)(r-4)\). Si \(R<\Delta\),
es una columna no-diametral y contribuye directamente a \(S_r\) con
\((r-3)(r-4)\). En ambos casos \(F\ge(r-3)(r-4)\ge(cn-3)(cn-4)\). Aplicar
(1)–(2). ∎

### Teorema B (círculo general no centrado en P) *(audit-corregido 2026-12-21)*

> **Corrección de auditoría:** La primera versión afirmaba `F ≥ c(2c−1)n² − O(n)`
> porque supuso por error que una recta `Op` con `O ∉ P` y *un* ápice `p ∈ P`
> contiene dos puntos de `P`. En realidad, solo los pares con **2** ápices en
> `P` determinan una recta por `O` con 2 puntos de `P` (`≤ ⌊n/2⌋` rectas). Los
> pares restantes solo garantizan `≤ 1` ápice (aporte `≥ 1` a `D_T`, no `2`).
> Por tanto se mantiene la constante original de `LOWER_BOUND_1082.md` §II.6.

Sea \(C\) una circunferencia con \(|P\cap C|=cn\), \(c>1/2\), y sea \(O\) su
centro. Si \(O\notin P\), entonces
\[
F(P)\ge 2D_T\ge c\Big(c-\frac12\Big)n^2-O(n); \tag{3}
\]
por tanto
\[
d(P)\ge \Big(\frac13+\frac{c(c-1/2)}{12}\Big)n-O(1).
\]
Para superar \(1/3+1/4400\) basta \(c(c-1/2)>3/1100\), que se cumple para
\(c\ge 0.506\) (pues \(0.506\cdot0.006=0.003036>3/1100=0.002727\ldots\);
\(0.505\) da \(0.002525<3/1100\)).

Prueba. Sea \(Q=P\cap C\), \(|Q|=cn\). Para cada par \(\{u,v\}\subset Q\), su
mediatriz \(L_{uv}\) pasa por \(O\). Si \(\{u,v\}\) tiene **2 ápices**
\(p,q\in P\), entonces \(L_{uv}=\overline{pq}\) contiene \(O\) y dos puntos de
\(P\). Como no hay tres colineales, los pares \(\{p,q\}\) sobre rectas por
\(O\) son disjuntos, así que hay a lo sumo \(\lfloor n/2\rfloor\) tales
rectas. Cada una biseca a lo sumo \(\lfloor cn/2\rfloor\) pares de \(Q\). Luego
el número total de pares de \(Q\) con **2 ápices** en \(P\) es a lo sumo
\[
\frac n2\cdot\frac{cn}{2}=\frac{c}{4}n^2.
\]
Así, el número \(B_{\mathrm{bad}}(Q)\) de pares de \(Q\) con **\(\le1\) ápice**
en \(P\) cumple
\[
B_{\mathrm{bad}}(Q)\ge \binom{cn}{2}-\frac c4n^2
=\frac{c(2c-1)}4n^2-O(n).
\]
Cada par con \(\le1\) ápice aporta al menos \(1\) a \(D_T\), luego
\(D_T\ge B_{\mathrm{bad}}(Q)\ge \frac{c(2c-1)}4n^2-O(n)\), y
\(F\ge2D_T\ge c(c-1/2)n^2-O(n)\). ∎

*(Nota: si se quisiera acotar \(B_0\), las rectas por \(O\) con **1** punto de
\(P\) pueden ser hasta \(n\), cubriendo hasta \(n\cdot cn/2=(c/2)n^2\ge\binom{cn}{2}\)
pares, por lo que ese conteo solo no da \(B_0>0\).)*

### Teorema C (Empty-Slab)

Si \(P=A\sqcup B\) con \(A\subset \overline{B(a,r_A)}\),
\(B\subset\overline{B(b,r_B)}\) y \(|a-b|>3(r_A+r_B)\) (o
\(>2(r_A+r_B)\) si \(r_A=r_B\)), entonces
\[
F(P)\ge 2D_T\ge 4|A||B|,
\]
luego
\[
d(P)\ge \Big(\frac13+\frac{|A||B|}{3n^2}\Big)n-O(1).
\]
En particular, si \(|A||B|\ge 3n^2/1100\) se supera \(1/3+1/4400\); para
\(|A|=|B|=n/2\) se obtiene \(c\ge1/12\).

Es el lema (L5) de §II.6, incluido aquí para constancia; la cota sobre \(c\)
es la consecuencia inmediata de \(\alpha=4|A||B|/n^2\) y \(c=\alpha/12\).

---

## 3. Verificación de las identidades usadas

`scripts/ldc_attack_checks.py` comprueba exactamente:
- Las constantes de los Teoremas A–C con fracciones racionales
  (\(0.053^2>3/1100\), \(0.506(0.506-1/2)>3/1100\), etc.).
- \((r-3)^2=(r-3)(r-4)+(r-3)\) y
  \(\sum_{p,j<d}(r_{p,j}-3)=n(n-3d+2)-2m_\Delta\).
- Que dos pares simétricos respecto de una recta, salvo colinealidad,
  yacen en una misma circunferencia (álgebra exacta con racionales).
- La identidad \(N_0=B_{\rm bad}\) cuando \(k_L\in\{0,1\}\).
- El lema de cuerda corta de §5.

---

## 4. Ruta 1: hipótesis adicional “sin 4 concíclicos”

Supongamos ahora que \(P\) no tiene 3 colineales **ni 4 concíclicos**.

### 4.1 Lo que se gana (PROVEN)

1. **Grados acotados:** todo círculo centrado en \(p\in P\) contiene a lo sumo
   3 puntos de \(P\) (4 serían concíclicos), así que
   \[
   r_{p,j}\le 3\quad\text{para todo }p,j.
   \]
   En particular \(S_r=\sum_{j<d}\sum_p (3-r_{p,j})(4-r_{p,j})\).
2. **Líneas bisectriz:** para una recta \(L\) determinada por dos puntos de
   \(P\), sea \(k_L\) el número de pares de \(P\) cuya mediatriz es \(L\). Si
   \(k_L\ge2\), hay dos pares \(\{u,v\}\), \(\{u',v'\}\) simétricos respecto de
   \(L\); los cuatro puntos son concíclicos (o colineales si las dos cuerdas
   están en la misma perpendicular), contradicción. Por tanto
   \[
   k_L\in\{0,1\}\quad\text{para toda }L.
   \]
3. **Identidad de ejes:** con \(N_0=\#\{L:k_L=0\}\) y
   \(B_{\rm bad}=\#\{\text{pares base con }<2\text{ ápices}\}\),
   \[
   \sum_{L:k_L\ge2}(k_L-1)=N_0-B_{\rm bad}
   \]
   se reduce a \(N_0=B_{\rm bad}\); equivalentemente, el mapa
   “par base con 2 ápices \(\mapsto\) recta por sus dos ápices” es una
   biyección sobre las líneas con \(k_L=1\), y las líneas no-bisectriz son
   exactamente tantas como los pares con menos de 2 ápices.
4. **La cadena de LDC se mantiene:** si \(F\le12\varepsilon n^2+O(n)\)
   entonces \(B_{\rm bad}=O(\varepsilon n^2)\) y
   \[
   \#\{L\text{ determinada por }P:\ L\text{ NO es mediatriz de ningún par}\}
   =O(\varepsilon n^2).
   \]

### 4.2 Por qué esto NO basta (FAILED)

El modelo abstracto 3-regular de \(K_n\) con \((n-1)/3\) colores y 2 ápices
por par satisface \(r_{p,j}=3\) y puede etiquetarse de modo que cada par base
tenga una mediatriz “abstracta” distinta (\(k_L=1\)); por tanto las
restricciones \(r\le3\) y \(k_L\in\{0,1\}\) **no excluyen el modelo
abstracto**. Se necesita usar que las mediatrices son rectas euclidianas
reales.

La única consecuencia geométrica inmediata que se obtiene de \(k_L\in\{0,1\}\)
es:

> Si \(F=o(n^2)\) (sin 4 concíclicos), entonces el multiconjunto de
> **direcciones** de las \(\binom n2\) rectas determinadas por \(P\) es
> casi invariante por rotación de \(90^\circ\): cada par (base) de dirección
> \(\theta\) con 2 ápices produce una recta (la mediatriz) de dirección
> \(\theta+\pi/2\), y \(k_L\le1\) hace que el mapeo sea casi inyectivo y
> casi sobreyectivo salvo \(O(\varepsilon n^2)\) excepciones.

Formalmente: si \(n_\theta\) es el número de pares de \(P\) con dirección
\(\theta\) (igual al número de líneas de dirección \(\theta\), pues no hay
tres colineales), entonces \(n_\theta-n_{\theta+\pi/2}\le B_{\rm bad}(\theta)\)
y, como \(\sum_\theta (n_\theta-n_{\theta+\pi/2})=0\),
\[
\sum_{\theta}\bigl|n_\theta-n_{\theta+\pi/2}\bigr|\le 2B_{\rm bad}\le 2D_T\le 12\varepsilon n^2+O(n).
\]
No se encontró ningún teorema geométrico elemental que impida que un conjunto
sin 3 colineales y sin 4 concíclicos tenga su distribución de direcciones casi
invariante por \(90^\circ\), con excepción de \(O(\varepsilon n^2)\) pares.
Ejemplos con simetría exacta de direcciones con `col=0, conc=0` **sí existen**:
ver la actualización §10 y `A90_ANALYSIS_1082.md` (n=5 y n=8 con \(A_{90}=0\);
familias infinitas con \(A_{90}\approx(7/32)n^2< n^2/4\)). Por tanto la
proximidad a la simetría de direcciones **no** fuerza por sí sola 4 puntos
concíclicos; el intento de probar \(A_{90}\ge c n^2\) incondicional bajo
“sin 4 concíclicos” es falso. **Este es el punto donde la ruta condicional se
detiene.**

Tampoco se obtuvo una cota inferior elemental de \(N_0\) (o de la asimetría
de direcciones) del orden \(c n^2\): las únicas líneas que se ve
inmediatamente que no son mediatriz son las \(h\le n\) aristas del casco
convexo.

---

## 5. Ruta 2: arcos grandes, cuerdas cortas y conteo (parcial PROVEN, no cierra)

Del lema (L4) de §II.6: si \(R=\ell_j>\Delta/\sqrt3\) y \(r_{p,j}\ge3\)
(con \(p\in P\), tres vecinos en el círculo \(C(p,R)\)), entonces los vecinos
están en un arco abierto de ángulo \(<2\pi/3\) (porque si no, dos de ellos
tendrían ángulo central \(\ge2\pi/3\) y distancia \(\ge\sqrt3R>\Delta\)).

**Lema de cuerda corta (PROVEN).** Tres puntos en un círculo de radio \(R\)
contenidos en un arco de ángulo \(<2\pi/3\) tienen una pareja cuya distancia
es \(<R\).

Prueba. Sean \(g_1,g_2\) los dos huecos angulares interiores entre los tres
puntos ordenados en el arco; \(g_1+g_2<2\pi/3\), luego
\(\min(g_1,g_2)<\pi/3\). La cuerda correspondiente mide
\(2R\sin(\min(g_1,g_2)/2)<2R\sin(\pi/6)=R\). ∎

Consecuencia: cada entrada buena \((p,j)\) con \(R>\Delta/\sqrt3\) y
\(r_{p,j}=3\) produce al menos una pareja \(\{q,r\}\subset N_j(p)\) con
\(\ell(q,r)<R\). Pero esto **no contradice nada**: el número de entradas
buenas grandes es a lo sumo el número total de entradas
\(n(d-1)\approx n^2/3\), y cada pareja de \(P\) admite a lo sumo 2 ápices;
de hecho
\[
\#\{(p,j):r_{p,j}=3\}\cdot 1 \le 2\binom n2=n(n-1)
\]
es holgado (aprox. \(n^2/3\) frente a \(n^2\)). Para que esta ruta cerrara
habría que demostrar además que una fracción positiva de las parejas
cortas \(\{q,r\}\) se repite demasiado o que los radios \(R\) no pueden
encadenarse; no se encontró ningún argumento de este tipo.

Además, si \(\ell_{d-1}\le\Delta/\sqrt3\), todas las distancias no
diametrales son cortas y (L4) no aplica a ninguna; no hay contradicción con
los lemas de conteo (el grafo de la distancia segunda podría ser disperso,
con contribución \(O(n)\) a \(S_r\)).

---

## 6. Ruta 3: Vesztergombi / segunda distancia (FAILED cuantitativamente)

El lema estructural del 2-core del grafo de la segunda distancia
(Vesztergombi 1987, literatura externa; no reproducido aquí) sólo controla
la columna \(j=d-1\). Para LDC se necesita una cota inferior de
\[
S_r=\sum_{j=1}^{d-1}\sum_p(r_{p,j}-3)(r_{p,j}-4)\ge\alpha n^2.
\]
Una sola columna puede contribuir \(O(n)\) aunque sea totalmente patológica:
por ejemplo la columna segunda con todos los \(r_{p,d-1}=0\) aporta
\(12n=O(n)\), que es despreciable frente a \(12\varepsilon n^2\). Con
estabilidad, una fracción \(1-O(\varepsilon)\) de las \(d-1\approx n/3\)
columnas es buena, pero la segunda distancia puede ser una de las
\(O(\varepsilon n)\) columnas malas; no hay teorema estructural para una
columna buena de rango arbitrario. El ejemplo “polígono regular impar +
centro” (LOWER_BOUND §II.4(a)) muestra que el defecto cuadrático \(F\sim2n^2\)
puede venir repartido en columnas de rango medio/bajo, no en la segunda.

**Conclusión:** la ruta Vesztergombi no da \(\alpha n^2\).

---

## 7. Ruta 4: reflexiones, cometas/rombos, simetría de direcciones (FAILED)

Ya se resumió en §4.2. Añadimos la forma exacta de la identidad de ejes
(PROVEN):
\[
\sum_{L: k_L\ge2}(k_L-1)=N_0-B_{\rm bad}. \tag{eje}
\]
Sin “sin 4 concíclicos” no se puede poner \(k_L\le1\): las colisiones
\(k_L\ge2\) pueden compensar \(N_0-B_{\rm bad}\). H8 tiene \(T=n(n-1)\),
\(D_T=0\), \(B_{\rm bad}=0\), y realiza colisiones mediante sus 8 ejes de
simetría (con 4 puntos concíclicos en los cuadrados). Por tanto cualquier
prueba general debe controlar simultáneamente \(N_0\), las colisiones
\(k_L\ge2\) y los 4-puntos concíclicos; no se encontró una desigualdad
cuadrática de ese tipo.

---

## 8. Veredicto y hueco exacto

| Ruta | Estado | Qué falta exactamente |
|---|---|---|
| Teorema A (círculo centrado, \(r\ge cn\)) | **PROVEN condicional** | Tener \(r_{p,j}\ge0.053n\) |
| Teorema B (círculo general, \(|P\cap C|\ge cn\), \(O\notin P\)) | **PROVEN condicional** (\(c\ge0.506\), audit-corregido) | Tener tal círculo |
| Teorema C (Empty-Slab) | **PROVEN condicional** | Tener separación \(>3(r_A+r_B)\) |
| Sin 4 concíclicos | **FAILED** (reducción exacta) | Probar \(N_0\) o asimetría de direcciones \(\ge cn^2\) |
| Arcos grandes / cuerdas cortas | **parcial PROVEN, FAILED** | El conteo \(n^2/3\le n^2\) no ajusta |
| Vesztergombi 2ª distancia | **FAILED** | Sólo controla una columna |
| Reflexiones / ejes | **reducción exacta, FAILED** | Colisiones \(k_L\ge2\) no controladas |

**No se obtuvo \(\alpha>0\) incondicional ni condicional bajo “sin 4
concíclicos”.** Las únicas constantes positivas probadas son las
condicionales de los Teoremas A–C. El Lema de Defecto Cuadrático
\[
F(P)\ge\alpha n^2-O(n)
\]
sigue siendo el hueco exacto; la geometría euclidiana usada hasta ahora
(mediatrices, círculos, arcos, convexidad, lema del diámetro) no alcanza a
excluir el modelo abstracto 3-regular.

---

## 9. Puntos débiles a auditar primero

1. El Teorema B usa que las rectas por \(O\) con \(\ge2\) puntos de \(P\)
   contienen exactamente2 y son disjuntas; esto usa no3colineal y \(O\notin P\).
   Verificar que \(O\) no puede ser un punto de \(P\) en la aplicación (si
   \(O\in P\), aplicar Teorema A en su lugar).
2. En el Teorema B, “pares de Q con al menos un ápice” se acota por el número
   de incidencias recta-par; una pareja con2 ápices se cuenta dos veces, lo
   que sólo hace más fuerte la cota (la cota superior de incidencias sigue
   siendo válida).
3. El caso “sin 4 concíclicos” usa que dos pares simétricos respecto de una
   misma recta son concíclicos salvo que los cuatro sean colineales; esto se
   verificó algebraicamente en `ldc_attack_checks.py`, pero la reducción a
   asimetría de direcciones es sólo una reformulación, no una prueba.
4. Las condiciones de los Teoremas A–C son fuertes y no se derivan de la
   estabilidad de LDC con las herramientas actuales; cualquier uso
   incondicional requeriría probar primero que alguna de esas configuraciones
   existe.

---

## 10. Prueba exploratoria de asimetría de direcciones a \(90^\circ\) (2026-12-21)

Verificada en `scripts/dir_asym_test.py` (`ALL 90-DEG DIRECTION ASYMMETRY CHECKS PASSED.`).
Sea \(A_{90}(P) := \sum_\theta |n_\theta - n_{\theta+\pi/2}|\). Bajo “sin 3 colineales y sin 4 concíclicos” se cumple \(A_{90}(P) \le 2B_{\rm bad} \le 2D_T \le 12\varepsilon n^2 + O(n)\).

Familias explícitas sin 3 colineales y sin 4 concíclicos:
- **`ortho4` (\(n=4\), sistema ortocéntrico):** `col=0, conc=0`, **`A_90 = 0`** exacto (los 6 pares se emparejan a \(90^\circ\)), pero **`D_T = 12` (\(T = 0\))**.
- **2 copias trasladadas y rotadas \(S \cup (iS + v)\):** `col=0, conc=0`, `A_90 / n² = 0.5000`.
- **4 copias escaladas \(S \cup (\lambda i S) \cup (-\lambda^2 S) \cup (-\lambda^3 i S)\) (`n = 4m`, \(\lambda = 1.37\)):** `col=0, conc=0`, **`A_90 / n² = 1/4 = 0.2500` exacto** (`A_90 = 4m²` para `m = 2, 4, 6`), y **`D_T / n² = 0.875, 0.9375, 0.9583 → 1`**. (Exige \(\lambda \neq 1\) para evitar 4 concíclicos; si las 4 razones cierran el ciclo, \(\lambda^4 = 1 \Rightarrow \lambda = 1\).)
- **Espiral logarítmica de 1 vuelta \(z_k = \lambda^k e^{i\pi k/(2M)}\) (`k=0..4M-1`):** `col=0, conc=0`, **`A_90 / n² → 1/4`** (`0.2778 → 0.2569` para `M = 3..6`), y **`D_T / n² → 1`**. *(2 vueltas rompe `no 3 col`: `z_k, z_{k+2M}, z_{k+4M}` son colineales con el origen.)*

**Conclusión (histórica; corregida por la actualización siguiente):**
1. Ninguna cota `A_90(P) ≥ c n²` puede superar **`c = 1/4`** (incluso con `no 3 col, no 4 conc`).
2. **NO** encontramos ningún ejemplo con `n ≥ 5`, `col=0, conc=0` y `A_90 < 0.25 n²`. Si se probara `A_90(P) ≥ c n²` para todo `n ≥ 5` (bajo `no 4 conc`), daría `d ≥ (1/3 + c/12)n` (para `c = 1/4`: **`1/3 + 1/48 ≈ 0.354n`**, casi igual a `1/3 + 1/40` de McKenna).
3. Sigue abierta la prueba de `A_90(P) ≥ c n²` (y su generalización sin la hipótesis “sin 4 concíclicos”).

### Actualización (2026-12-21, a la luz de `A90_ANALYSIS_1082.md`): la conjetura `A_90 ≥ n²/4` es FALSA

Los puntos 1–2 anteriores quedan **refutados** por los resultados verificados
(ver `A90_ANALYSIS_1082.md` y `scripts/verify_a90.py`):
- **n=5:** existe \(P\subset\mathbb{Z}[\sqrt5]^2\), sin 3 colineales y sin 4
  concíclicos, con **\(A_{90}(P)=0\)**, \(D_T=19\) (\(T=1\)), \(d=9\)
  (verificado exactamente también por comprobación independiente propia:
  los 10 vectores de arista se emparejan en 5 pares perpendiculares exactos).
- **n=8:** solución numérica de alta precisión (105+ dígitos, 2 sizigias
  universales exactas, jacobiano de rango 12) con \(A_{90}=0\),
  \(D_T=56\) (\(T=0\)), \(d=28\). (Rigor: alta precisión + sizigias; falta
  certificado de intervalo/Newton riguroso o polinomio mínimo exacto.)
- **Familias infinitas para todo \(n=4m\ge8\):** \(A_{90}=\frac14 n^2-n+4
  <\frac14 n^2\) (fase ajustada `scaled 4-fold`), y para \(n=16k\),
  \(A_{90}=\frac{7}{32}n^2=0.21875n^2<\frac14 n^2\) (mezcla \(3:1\) de
  ventanas espirales \(\{0,1,2,3\}\) y \(\{0,1,4,5\}\)), siempre con
  \(T=0\), \(D_T=n(n-1)\), \(d=\binom n2\).
- **Consecuencia lógica:** no existe ninguna cota incondicional
  \(A_{90}(P)\ge c n^2\) bajo “sin 3 colineales, sin 4 concíclicos”. El
  argumento “\(A_{90}\ge c n²\Rightarrow\) LDC” era sólo una condición
  suficiente, y esa condición suficiente es falsa. Las construcciones que
  rompen \(A_{90}\) tienen \(D_T\sim n^2\) (casi ningún triángulo isósceles),
  por lo que **no amenazan el LDC**; de hecho ilustran que \(A_{90}\) pequeño
  puede lograrse sólo destruyendo \(T\), no reduciendo \(F\). La prueba de
  LDC (y de \(D_T\ge c n^2-O(n)\)) sigue abierta.

---

## 11. Actualización (2026-12-21): Prioridad 1 resuelta

Ver `PRIORITY1_LDC_1082.md` y `scripts/priority1_ldc_check.py`.

- **LDC condicional bajo “sin 3 colineales y sin 4 concíclicos” PROVEN:**
  usando la identidad exacta \(F=4n(3d-n)-8n+4m_\Delta+6h\) y el teorema
  computarizado de A. McKenna (preprint 2026,
  DOI `10.5281/zenodo.23680960`: \(d>(\frac13+\frac1{40})n\) para
  \(n\ge10^4\) en posición general), se obtiene
  \[
    F(P)\ge \frac{3}{10}n^2-3000n\qquad\text{para todo }n\ge2,
  \]
  es decir \(\alpha=3/10,\ C=3000\). El certificado Farkas de 60 casos de
  McKenna fue reverificado exactamente en local (`VERIFIED`, hueco mínimo
  \(3.2604\cdot10^{-6}\)); el SHA-256 coincide con el publicado.
- **Sigue abierto el caso general de #1082** (que permite 4 concíclicos):
  hace falta la Prioridad 2 (reducción al caso sin 4 concíclicos o control
  de cuádruplas concíclicas) y, para \(n=18\), el análisis del casco de
  `H_BOUND_1082.md`. La frase “la prueba de LDC sigue abierta” de §10 debe
  leerse ahora como “la prueba de LDC **sin** la hipótesis de no-4-concíclicos
  sigue abierta”.

---

## 12. Actualización (2026-12-21): Prioridad 2 resuelta (LDC incondicional)

Ver `PRIORITY2_LDC_1082.md` y `scripts/priority2_audit.py`.

- **El LDC incondicional (sin hipótesis sobre puntos concíclicos) queda
  probado** usando el teorema de distancias ancladas
  `ErdosPinnedDistances.erdos_1987_general_position` (Solved Conjectures /
  Cinna Davis, verificado en Lean 4.35.0, 22 módulos, axiomas estándar):
  existen \(\eta>0,N\) tales que, si \(P\) tiene \(n\ge N\) puntos y **no hay
  tres colineales** (se permiten puntos concíclicos), entonces
  \[
    \exists x\in P:\ d_P(x)>\Bigl(\frac13+\eta\Bigr)n
    \quad\Longrightarrow\quad
    d(P)>\Bigl(\frac13+\eta\Bigr)n.
  \]
  Con la identidad \(F=4n(3d-n)-8n+4m_\Delta+6h\) se obtiene
  \[
    F(P)\ge 12\eta\,n^2-C\,n\qquad(C=\max\{8,12\eta N\}),
  \]
  es decir \(\alpha=12\eta>0\), sin condición “sin 4 concíclicos”.
- Por tanto **no hace falta la reducción de la Prioridad 2 al caso sin 4
  concíclicos**: el teorema externo da directamente la mejora lineal
  incondicional (constante \(\eta>0\) no explícita).
- **#1082 sigue abierto**: la cota obtenida es \((\frac13+\eta)n\), no
  \(\lfloor n/2\rfloor\); el caso \(n=18\) sigue pendiente del casco.
- Evidencia local: 22/22 módulos Lean con SHA-256 igual al recibo
  `general_position_receipt.json`, sin `sorry`/`axiom`/`native_decide`;
  `python -I scripts\priority2_audit.py` pasa; ver `PRIORITY2_LDC_1082.md`
  para la salida Lean local y el resumen de la prueba.
