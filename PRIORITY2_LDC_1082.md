# Prioridad 2 resuelta: LDC incondicional y mejora lineal sin “sin 4 concíclicos”

Fecha: 2026-12-21. Documento aditivo.

Script de auditoría: `scripts/priority2_audit.py`.
Material descargado: `results/pinned_distance_audit/` y los 22 módulos Lean
en `lean/` (copia del cierre de 22 módulos de `solved-conjectures`).

---

## 0. Resultado

La Prioridad 2 queda resuelta **en una forma más fuerte que la reducción al
caso sin 4 concíclicos**: no hace falta reducir; existe una prueba
Lean-verificada de una mejora lineal incondicional para conjuntos **sin tres
colineales** (con tantos puntos concíclicos como se quiera).

> **Teorema (Davis / Solved Conjectures, `erdos_1987_general_position`).**
> Existen constantes absolutas \(\eta>0\) y \(N\) tales que, para todo
> \(P\subset\mathbb R^2\) finito con \(n=|P|\ge N\) y **sin tres puntos
> colineales** (sin restricción sobre puntos concíclicos),
> \[
>   \sum_{x\in P} d_P(x) > \Bigl(\frac13+\eta\Bigr)n^2,
>   \qquad
>   \exists\,x\in P:\ d_P(x)>\Bigl(\frac13+\eta\Bigr)n,
> \]
> donde \(d_P(x)=|\{|x-y|:y\in P\setminus\{x\}\}|\).

Como \(d(P)\ge d_P(x)\) para todo \(x\in P\), se obtiene inmediatamente
\[
  \boxed{\ d(P)>\Bigl(\frac13+\eta\Bigr)n\quad(n\ge N)\ }
\]
**sin la hipótesis “sin 4 concíclicos”**. Además, insertando esto en la
identidad exacta de defecto se obtiene el **LDC incondicional**:
\[
  \boxed{\ F(P)=2D_T+S_a+S_r\ \ge\ 12\eta\,n^2-C\,n
  \qquad\text{para todo }n\ge2,\ }
  \tag{LDC}
\]
con \(C=\max\{8,\,12\eta N\}\) (constantes positivas, posiblemente no
explícitas). En particular, ya no hay hipótesis condicional en el LDC.

**Estado:** el teorema de distancias ancladas está verificado en Lean 4
(`ErdosPinnedDistances.erdos_1987_general_position`, 22 módulos, axiomas
estándar `propext`, `Classical.choice`, `Quot.sound`). La implicación a (LDC)
es algebraica exacta y está comprobada en `scripts/priority2_audit.py`. El
artículo no ha pasado revisión externa (el propio repositorio lo declara);
las constantes \(\eta,N\) son no explícitas. La prueba es de un equipo
externo (Cinna Davis / Solved Conjectures); aquí se audita y se traduce a
nuestras definiciones.

---

## 1. Consecuencia exacta para nuestras definiciones

Recordamos la identidad exacta de `LOWER_BOUND_1082.md` §II.1, válida para
todo \(P\) sin tres colineales (no requiere nada sobre círculos):
\[
  F(P)=2D_T+S_a+S_r
      =4n(3d-n)-8n+4m_\Delta+6h. \tag{1}
\]

Por el teorema, para \(n\ge N\),
\[
  d(P)\ge d_P(x)>\Bigl(\frac13+\eta\Bigr)n
  \quad\Longrightarrow\quad
  3d(P)-n>3\eta n .
\]
Insertando en (1), y usando \(m_\Delta,h\ge0\),
\[
  F(P)>4n\cdot 3\eta n-8n
      =12\eta\,n^2-8n. \tag{2}
\]
Para \(2\le n<N\) se tiene \(F(P)\ge0\): en efecto, bajo “sin 3
colineales” cada par tiene a lo sumo 2 ápices, luego \(T\le2\binom n2=n(n-1)\)
y \(D_T=n(n-1)-T\ge0\); y \((r-3)(r-4)\ge0\) para todo entero \(r\ge0\), así
que \(S_r,S_a\ge0\). Por tanto, tomando \(C=\max\{8,12\eta N\}\),
\[
  F(P)\ge 12\eta\,n^2-Cn
\]
para todo \(n\ge2\). Esto es (LDC) con
\[
  \alpha=12\eta>0,\qquad C=\max\{8,12\eta N\}.
\]
Por la equivalencia de `LOWER_BOUND_1082.md` §II.2, también
\[
  d(P)\ge\Bigl(\frac13+\eta\Bigr)n-O(1).
\]

---

## 2. Auditoría de la prueba del teorema

La prueba escrita está en `results/pinned_distance_audit/PROOF.md`
(12 KB, autocontenida) y su revisión independiente en `REVIEW.md`. Resumen
de los pasos verificados:

1. **Doble conteo de clases de radio.** Para cada pin \(x\in P\) y cada radio
   ocupado \(r>0\), sea \(t=t(x,r)=|\{y\in P\setminus\{x\}:|x-y|=r\}|\).
   Entonces
   \[
     \sum t=n(n-1),\qquad \sum t(t-1)\le 2n(n-1),
   \]
   porque los pines equidistantes de un par ordenado \((y_1,y_2)\) yacen en
   la mediatriz y no hay 3 colineales (a lo sumo 2). Por tanto
   \[
     0\le \sum(t-3)^2
       =\sum t(t-1)-5\sum t+9\sum_{x\in P}d_P(x)
       \le 9\sum_{x\in P}d_P(x)-3n(n-1). \tag{3}
   \]
   Si se intenta un contraejemplo con \(\sum_x d_P(x)\le(1/3+o(1))n^2\),
   (3) da \(\sum(t-3)^2=o(n^2)\). Como \(t\le4(t-3)^2\) para todo entero
   positivo \(t\ne3\), el número \(E\) de pares ordenados (pin, base) fuera de
   clases de tamaño 3 es \(o(n^2)\).

2. **Cuádruplas buenas y marginales.** Cuádrupla buena ordenada:
   \((x;y_1,y_2,y_3)\) con \(x\) el pin y \(\{y_1,y_2,y_3\}\) exactamente la
   clase de radio de \(x\). Hay \(Q=2(n(n-1)-E)=2n^2-o(n^2)\). Para
   cualquiera de las 6 proyecciones a dos coordenadas, cada par tiene a lo
   sumo 2 completaciones. Por tanto, si \(q_n\) es la ley uniforme en las
   cuádruplas buenas y \(s_n\) la medida empírica uniforme en \(P\), cada
   marginal bidimensional de \(q_n\) está a distancia de variación total
   \(o(1)\) de \(s_n\otimes s_n\).

3. **Disco mínimo y límite compacto.** Sea \(B\) un disco cerrado de radio
   mínimo que contiene al menos \(2n/3\) puntos; por semejanza, \(B\) es el
   disco unidad. Sea \(A=P\setminus 3B\). La desigualdad triangular impide
   que, con una base en \(A\), el pin y otra base estén ambos en \(B\).
   Contando cuádruplas buenas se obtiene \(n|A|\le3(n+E)\), luego
   \(|A|=o(n)\). Se retienen los puntos en \(3B\) y las cuádruplas buenas con
   todas sus coordenadas en \(3B\); se pierden \(o(n^2)\) cuádruplas. Además,
   por minimalidad de \(B\), todo disco abierto de radio \(1/2\) tiene masa
   \(s_n\le3/4\). Pasando a una subsucesión débil, se obtienen medidas
   límite \(\mu\) (soporte compacto \(K\subset3B\)) y \(q\) en \((3B)^4\), con
   todas las marginales bidimensionales de \(q\) iguales a \(\mu\otimes\mu\),
   y con la relación cerrada \(|X-Y_1|=|X-Y_2|=|X-Y_3|\). Además \(K\) no es
   un punto.

4. **Bases distintas y obstrucciones de soporte.** Como las marginales son
   \(\mu\otimes\mu\), las colisiones entre bases solo ocurren en el evento
   diagonal \(X=Y_1\), que fuerza las cuatro coordenadas iguales. Así, si
   \(X\ne Y_1\), las tres bases son distintas casi seguramente.
   - Si \(K\) fuera finito, para todo par distinto \(x,y\in K\) el pin \(x\)
     tendría al menos 3 puntos de \(K\) a distancia \(|x-y|\); en particular
     todo extremo de un diámetro tendría grado \(\ge3\) en el grafo de
     diámetros, imposible en el plano (lema elemental de diámetro).
   - Si \(K\) estuviera contenido en un círculo (junto con su centro), un
     círculo centrado en \(x\) corta al círculo soporte en a lo sumo 2
     puntos, salvo el caso del centro, que también fuerza soporte finito.
   Ambas alternativas contradicen \(K\) infinito/no trivial.

5. **Elevación al paraboloides y normalidad.** Sea
   \(F(y)=(y_1,y_2,\|y\|^2)\), \(m=\mathbb E_\mu F(Y)\),
   \(\Sigma=\operatorname{Cov}_\mu F(Y)\). Si \(\Sigma\) fuera singular, \(K\)
   estaría en una recta o un círculo, ya excluidos; luego \(\Sigma\succ0\).
   Con \(G=T^{-1}(F-m)\), \(T=\Sigma^{1/2}\), y
   \(a_x=(-2x_1,-2x_2,1)\), se tiene
   \(a_x\cdot F(y)=\|y-x\|^2-\|x\|^2\); la igualdad de distancias hace que
   \(G(Y_1),G(Y_2),G(Y_3)\) tengan la misma proyección sobre
   \(e_X=Ta_X/\|Ta_X\|\). Para \(U=(G(Y_1)+G(Y_2)+G(Y_3))/3\):
   \[
     \mathbb E\|U\|^2=1,\qquad
     \mathbb E(U\cdot e_X)^2=1.
   \]
   La segunda igualdad usa que \(U\cdot e_X=G(Y_1)\cdot e_X\), que \(X\) es
   independiente de \(Y_1\) y que \(\operatorname{Cov}G(Y_1)=I\). Como
   \((U\cdot e_X)^2\le\|U\|^2\), se tiene igualdad casi segura:
   \(U\parallel e_X\). Pasando al límite diagonal
   \(X,Y_1,Y_2,Y_3\to x\in K\) (posible porque \(\mu\) da masa positiva a
   todo entorno de \(x\)), resulta
   \[
     \Sigma^{-1}(F(x)-m)\parallel a_x
     \quad\Longleftrightarrow\quad
     \nabla q(x)=0,\qquad
     q(x)=(F(x)-m)^{\mathsf T}\Sigma^{-1}(F(x)-m).
   \]
   Es decir, todo \(x\in K\) es punto crítico de \(q\).

6. **Clasificación de los puntos críticos de \(q\).** El término principal
   de \(q\) es \(a\|x\|^4\) con \(a>0\) y el cúbico es \((b\cdot x)\|x\|^2\).
   Tras trasladar para eliminar el cúbico y normalizar, las ecuaciones
   críticas son
   \[
     (s-b)x+my=u,\qquad mx+(s-c)y=v,\qquad s=x^2+y^2.
   \]
   Con \(D(s)=(s-b)(s-c)-m^2\), todo punto crítico satisface
   \[
     sD(s)^2-(u(s-c)-mv)^2-(v(s-b)-mu)^2=0.
   \]
   El miembro izquierdo es un polinomio mónico de grado 5 en \(s\); por
   tanto hay finitos valores de \(s\), y para cada uno la intersección de
   dos rectas con el círculo \(x^2+y^2=s\) da a lo sumo 2 puntos, salvo el
   caso de rango 0 (\(m=0,b=c,u=v=0\)), en el que el lugar crítico es un
   círculo (más su centro). Así, el conjunto de puntos críticos es finito o
   está contenido en un círculo junto con su centro: contradicción con el
   paso 4. Por tanto no existe la sucesión contraejemplo y el teorema vale.

Los pasos algebraicos 1 y 6 están comprobados exactamente en
`scripts/priority2_audit.py`.

---

## 3. Verificación ejecutada

### 3.1 Auditoría de fuentes y álgebra

Comando:
```
python -I scripts\priority2_audit.py
```
Salida:
```
sources OK: 22/22 SHA-256 match receipt; no sorry/axiom/native_decide; endpoints present
counting algebra OK: (t-3)^2 = t(t-1)-5t+9; t <= 4(t-3)^2 for 1<=t<20000, t!=3
quartic elimination OK: monic degree-5 polynomial; identity verified on rational samples
LDC implication OK: F >= 12*eta*n^2 - C*n, C=max(8,12*eta*N), all n>=2
PRIORITY 2 AUDIT PASSED (source, algebra, implication)
```
El recibo `results/pinned_distance_audit/general_position_receipt.json`
(commit `7ab4f7d87840`) declara `status: PASS`, 22 módulos, 270
declaraciones (216 teoremas) y axiomas permitidos `propext`,
`Classical.choice`, `Quot.sound`. Los 22 ficheros Lean descargados tienen
SHA-256 idéntico al recibo.

También se ejecutó el comprobador finito incluido en el repositorio:
```
python -I results\pinned_distance_audit\verify_finite.py
```
Salida:
```
4 x 4 grid, all subsets of size at least three with no collinear triple
  sets: 4675
  sets with triple classes: 736
  ordered quadruples: 4944
  diameter triples: 0
Two additional examples, including concentric classes of sizes 8 and 3
  ordered quadruples: 12
  diameter triples: 1
```

### 3.2 Verificación Lean local

Ver sección 4 (reconstrucción local con Lean 4.35.0 completada con éxito).

---

## 4. Resultado de la comprobación Lean local

Se usó el toolchain oficial `leanprover/lean4:v4.35.0` y se reconstruyó el cierre de 22 módulos del teorema
(con Mathlib v4.35.0, revisión `56a005855e`).

Comando:
```
lake build Conjectures.ErdosPinnedDistance
```
Resultado (`results/lean_build_priority2.log`):
```
✔ [3617/3617] Built Conjectures.ErdosPinnedDistance (15s)
Build completed successfully (3617 jobs).
lake build exit 0
```
Solo aparecen avisos de imports de Mathlib; no hay errores.

Comprobación de axiomas y declaración exacta (desde `lean/`,
`CheckErdosPinned.lean`):
```
lake env lean -DwarningAsError=true CheckErdosPinned.lean
```
Salida (`results/lean_check_priority2.log`):
```
'ErdosPinnedDistances.erdos_1987_general_position' depends on axioms: [propext, Classical.choice, Quot.sound]
ErdosPinnedDistances.erdos_1987_general_position : ∃ η N,
  0 < η ∧
    ∀ (P : Finset ErdosPinnedDistances.Plane),
      N ≤ P.card →
        ErdosPinnedDistances.NoThreeCollinear P →
          (1 / 3 + η) * ↑P.card ^ 2 < ∑ x ∈ P, ↑(ErdosPinnedDistances.pinnedCount P x) ∧
            ∃ x ∈ P, (1 / 3 + η) * ↑P.card < ↑(ErdosPinnedDistances.pinnedCount P x)
```
El enunciado cuantificado no contiene `NoFourCocircular`; solo
`NoThreeCollinear P`. Los únicos axiomas son los tres estándar de Lean;
no hay `sorry`, `admit`, `native_decide` ni axiomas propios en los 22
módulos.

---

## 5. Qué cambia para Erdős #1082 y qué no

**Lo que queda cerrado:**
- La Prioridad 2 ya no es un hueco: el **LDC incondicional** (LDC) vale para
  todo conjunto sin tres colineales, sin hipótesis alguna sobre puntos
  concíclicos.
- La mejora lineal **incondicional** \(d(P)>(1/3+\eta)n\) para \(n\ge N\)
  queda probada (con \(\eta>0\) absoluto no explícito).
- La reducción al caso sin 4 concíclicos deja de ser necesaria; el teorema
  de distancias ancladas prueba directamente el caso general.

**Lo que NO queda resuelto:**
- Erdős #1082 pide \(d(P)\ge\lfloor n/2\rfloor\), muy por encima de
  \((1/3+\eta)n\). El teorema no da una constante numérica y no alcanza
  \(n/2\).
- El caso finito \(n=18,d=8\) sigue dependiendo de `H_BOUND_1082.md` y del
  análisis del casco convexo.
- No se obtiene una constante explícita \(\eta\) de la prueba (la prueba da
  existencia por contradicción/compactidad).

---

## 6. Archivos

- `scripts/priority2_audit.py`: auditoría de hashes, álgebra y deducción.
- `results/pinned_distance_audit/`: `PROOF.md`, `REVIEW.md`, `README.md`,
  `FORMALIZATION.md`, `AUDIT.md`, recibo y `TargetAudit.lean` descargados.
- `lean/`: 22 módulos de `1337isnot1337/solved-conjectures` (commit
  `7ab4f7d87840`, licencia MIT en `lean/LICENSE-solved-conjectures`), con
  `lakefile.toml`, `lake-manifest.json`, `lean-toolchain` (Lean 4.35.0) y
  `CheckErdosPinned.lean`. Los SHA-256 coinciden con el recibo.
- `results/lean_build_priority2.log`: salida de `lake build
  Conjectures.ErdosPinnedDistance` (exit 0, 3617 jobs).
- `results/lean_check_priority2.log`: salida de
  `lake env lean ... CheckErdosPinned.lean` con `#print axioms` y `#check`.
- `results/pinned_distance_audit/verify_finite.py` y su salida (4x4 grid,
  4675 conjuntos, 4944 cuádruplas ordenadas).
