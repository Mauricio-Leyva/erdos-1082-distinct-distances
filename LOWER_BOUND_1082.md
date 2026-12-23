# Erdős #1082 — análisis de cota inferior y ataque a n=18 por tamaño del casco

Fecha: 2026-12-21. Todo dentro de
`C:\Users\Mauricio\Downloads\mathmining-lab\problems\erdos-1082\`.
No se creó repo ni se hizo `git push`; no se intentó evadir el anti-bot de
`hal.science` (no se descargó el preprint HAL).

Este documento contiene:

1. **Objetivo 2 (n=18, d=8, tamaño h del casco):** *(Audit-corregido 2026-12-21)*
   resultado riguroso **h ≤ 15** (módulo la clasificación de Altman–Fishburn
   para h=17,16) y **h=15 con casco cíclico imposible** (incondicional: si H
   es cíclico y h=15, el lema del diámetro y el conteo de círculos dan
   2·7=14<15). En la versión inicial de I.4 faltaba explicitar la hipótesis de
   que H es cíclico ("circunferencia circunscrita de H"); para un 15-ágono
   convexo **no cíclico** con d(H)=8, el conteo de círculos sobre una única
   circunferencia no aplica. Combinado con `H_BOUND_1082.md`: **h ≤ 15**; si
   h=15 entonces **d(H)=8 y H no es cíclico**; si h=14 entonces **d(H)=8**.
2. **Objetivo 1 (mejora lineal):** derivación completa de la identidad exacta
   de “defecto”, de la equivalencia entre una mejora lineal y una cota
   cuadrática de defecto, y del análisis de estabilidad con constantes
   explícitas. Se identifica con precisión el único lema que falta
   (**Lema de Defecto Cuadrático**), se prueban ejemplos que rompen las
   versiones demasiado ingenuas de ese lema (H8, polígono impar + centro,
   triángulo equilátero + centro), y se concluye honestamente que **no se
   obtuvo una prueba completa independiente de la mejora lineal**.

Scripts exactos añadidos:
- `scripts/verify_hull_n18.py` (Q(ζ16), Q(ζ17), Q(ζ68), enteros exactos).
- `scripts/stability_audit.py` (identidad, ejemplos, consecuencias lineales).

---

# PARTE I — Objetivo 2: n=18, d=8, y el casco convexo

## I.1 Planteamiento

Sea A ⊂ R², |A|=18, sin tres puntos colineales, con D(A)≤8. Queremos
contradicción. Sea H el conjunto de vértices del casco convexo de A y
h=|H|. Sea D(H) el número de distancias entre puntos de H. Como H⊂A,
D(H)≤D(A)≤8.

Hechos externos usados (se indican como tales; no se reprochan aquí):
- **Altman (1963)**: todo h-ágono convexo estricto cumple D(H)≥⌊h/2⌋; si h
  es impar y D(H)=(h-1)/2, entonces H es similar al h-ágono regular R_h.
- **Fishburn (1995), Theorem 2**: para h par ≥8, un h-ágono convexo con
  exactamente h/2 distancias es similar a R_h o a R_{h+1} menos un vértice
  (R_{h+1}−1).
- Altman: D(H)≥⌊h/2⌋ y si H es convexo, el diámetro de A tiene ambos
  extremos en H (ya usado en el reporte/1082).

De Altman: ⌊h/2⌋≤D(H)≤8 ⇒ **h≤17**.

## I.2 h=17 (cerrado)

h=17 impar. D(H)≤8 y Altman ⇒ D(H)≥⌊17/2⌋=8, luego D(H)=8. Por Altman
(unicidad impar), H∼R_17.

Sea x∈A\H. Como H son todos los vértices del casco, x está estrictamente
dentro de conv(H) (si estuviera en una arista, habría tres colineales).

Afirmación: **no existe x∈R²\H con todas sus distancias a los 17 vértices
de R_17 en el paleta S_17 de las 8 cuerdas de R_17.**

Prueba:
- S_17 = {2 sin(πj/17): j=1,...,8}; equivalentemente en cuadrados
  Q_17 = {2−2cos(2πj/17): j=1,...,8} (8 valores).
- Si x=O (centro de la circunferencia circunscrita), todas las distancias a
  los vértices valen el radio R. Si R fuera una cuerda, 2sin(πj/17)=1, es
  decir sin(πj/17)=1/2, lo que exigiría j/17=1/6 (o 5/6), imposible para
  j entero 1..8. Luego x=O no sirve.
- Si x≠O, para cada valor r∈S_17, el círculo centrado en x de radio r corta
  la circunferencia circunscrita de R_17 en a lo sumo 2 puntos. Por tanto 8
  valores cubren a lo sumo 16 vértices, y no pueden cubrir los 17 vértices
  de H. Contradicción.

Verificación exacta de “1∉Q_17”: `verify_hull_n18.py` reduce
2−ζ^j−ζ^{−j} y 1 en Q(ζ17) y comprueba que ningún j=1..8 da 1; también
comprueba que las 8 cuerdas son distintas y sus multiplicidades (17 pares
cada clase en R_17). ∎

## I.3 h=16 (cerrado)

h=16 par. D(H)≤8 y Altman ⇒ D(H)≥8, luego D(H)=8. Fishburn Theorem 2
(h=16≥8) ⇒ H∼R_16 o H∼R_17−1. Las dos opciones se excluyen.

### Caso h=16, H=R_16

S_16 tiene 8 valores; el diámetro de R_16 es 2 (cuadrado 4), que pertenece
al paleta (cuerda j=8: 2sin(8π/16)=2). El radio 1 no pertenece al paleta:
2sin(πj/16)=1 ⇒ sin(πj/16)=1/2 ⇒ j/16=1/6 (o 5/6), j=8/3, imposible.

Sea x∈A\H; x está estrictamente dentro del disco unidad (conv(H)⊂disco
unidad abierto para puntos interiores). Si x=O, todas las distancias a los
vértices son 1∉S_16, imposible. Si x≠O, los 8 valores del paleta cubren a
lo sumo 2 vértices cada uno; como hay 16 vértices, **cada uno de los 8
valores debe realizarse exactamente dos veces**, en particular el valor
diámetro 2 debe ser |x−v| para algún vértice v. Pero |x−v|≤|x|+1<2 porque
|x|<1. Contradicción. ∎

### Caso h=16, H=R_17−1

Normalizamos R_17 con vértices ζ^k (k=0,...,16), ζ=e^{2πi/17}, y
H={ζ^k: k=1,...,16} (falta el vértice ζ^0=(1,0)). El paleta de H es
exactamente Q_17 (8 valores; `verify_hull_n18.py` comprueba que las 8
clases aparecen, cada una con multiplicidad 15: 8·15=120=C(16,2)).

Sea x∈A\H. Otra vez x está estrictamente dentro de conv(H), luego |x|<1.

- Si x=O: distancias todas 1∉Q_17 (ya verificado exactamente), imposible.
- Supongamos x≠O. Como x no es el centro de la circunferencia circunscrita,
  cada círculo centrado en x corta la circunferencia en ≤2 puntos. Con 8
  valores y 16 vértices, cada valor se realiza exactamente 2 veces. Por
  tanto, para cada v∈H, el otro punto de H a distancia |x−v| de x es su
  reflexión respecto de la recta Ox. Así **H es invariante por la reflexión
  σ en la recta Ox**.

  Lema de eje: la única reflexión del círculo que preserva H es la reflexión
  en el eje real (la recta que pasa por el vértice ausente ζ^0 y O).
  Prueba: si σ(θ)=2φ−θ (en ángulos) y tomamos los vértices ζ^1,ζ^2∈H,
  sus imágenes son vértices ζ^a,ζ^b con a,b∈{1,...,16} (índices mod17).
  Restando, 2π/17≡2π(a−b)/17 (mod 2π), y de 2φ−2π/17≡2πa/17 se obtiene
  2φ≡2πs/17 con s=a+1∈Z/17. Así σ(ζ^k)=ζ^{s−k} para todo k (es una
  simetría del 17-gono regular). Como σ(H)=H y H omite sólo ζ^0, debe
  σ(ζ^0)=ζ^0, es decir s=0. Luego φ≡0 mod π y Ox es el eje real. ∎

  Por tanto x=(t,0) con t∈R. La intersección de conv(H) con el eje real es
  el segmento
  \[
  [-\cos(\pi/17),\ \cos(2\pi/17)]
  \]
  (arista entre ζ^8 y ζ^9 en el lado negativo, y arista entre ζ^1 y ζ^{16}
  en el positivo). En particular |t|≤cos(π/17).

  El valor máximo del paleta es la cuerda de paso 8:
  L_max = 2 sin(8π/17) = 2 cos(π/34). Pongamos c=cos(π/34)∈(0,1).
  Como cos(π/17)=cos(2·π/34)=2c²−1,
  \[
  1+\cos(\pi/17) = 2c^2 < 2c = L_{\max}.
  \]
  Pero para cualquier vértice v de H,
  |x−v|≤|t|+1≤1+cos(π/17)<L_max,
  así que el valor máximo L_max del paleta no se puede realizar desde x.
  Esto contradice que cada uno de los 8 valores se realiza exactamente dos
  veces. ∎

(`verify_hull_n18.py` verifica exactamente en Q(ζ68) la identidad
(2cos(π/34))²=2+2cos(π/17) y en Q(ζ17) los datos del paleta.)

## I.4 h=15 **cíclico** (cerrado; el caso no cíclico con d(H)=8 sigue abierto)

> **Corrección de auditoría (2026-12-21):** La primera redacción asumía sin
> demostrar que todo 15-ágono convexo H tiene circunferencia circunscrita
> (es decir, que es cíclico). Para H **no cíclico**, un círculo centrado en
> un punto interior x puede cortar a H en más de 2 vértices, por lo que el
> argumento de conteo 2·7=14<15 **solo excluye cascos cíclicos**. El caso
> h=15 con d(H)=7 ya queda excluido por `H_BOUND_1082.md` (Parte 3); el único
> subcaso h=15 que permanece abierto es **d(H)=8 y H no cíclico**.

**Proposición (corregida).** Si |A|=18, sin tres colineales, D(A)≤8, h=15 y
**H es cíclico** (todos sus vértices yacen en una misma circunferencia C),
entonces hay contradicción.

Prueba. Se necesitan 3 puntos de A\H, todos estrictamente interiores a
conv(H). Sea Δ el diámetro de A. Sus extremos son vértices de H (diámetro
de un conjunto finito se alcanza en el casco), así que Δ∈D(H)⊂D(A).
Lema elemental: si x está estrictamente dentro de conv(H) y v∈H, entonces
|x−v|<Δ. En efecto, x es combinación convexa de al menos dos vértices de H
con pesos positivos; la función estrictamente convexa y↦|y−v|² satisface
|x−v|² < max_{w∈H}|w−v|² ≤ Δ² (el máximo de |w−v| sobre conv(H) se
alcanza en un vértice w, y |w−v|≤diámetro(H)=Δ). Por tanto **ningún punto
interior x puede realizar el valor Δ con ningún vértice de H**.

Ahora sea x∈A\H. Todas las distancias de x a los 15 vértices de H
pertenecen a D(A), que tiene a lo sumo 8 valores, y ninguno es Δ. Quedan
a lo sumo 7 valores posibles.

- Si x no es el centro O de la circunferencia C de H, cada círculo centrado
  en x corta a C en ≤2 puntos, así que 7 valores cubren a lo sumo 14
  vértices de H, menos que 15. Imposible.
- Luego todo punto de A\H tendría que ser O. Pero A\H tiene 3 puntos
  distintos y sólo hay un O. Contradicción. ∎

(Verificado aritméticamente: 2·(8−1)=14<15 en `verify_hull_n18.py`. En
general, el mismo argumento prueba que **ningún h-ágono convexo cíclico**
con h≥2d−1 puede ser el casco de un conjunto de n≥h+2 puntos sin 3
colineales con d distancias.)

## I.5 Conclusión del ataque a n=18 y qué queda

Combinando I.2–I.4 *(audit-corregido 2026-12-21)*:

\[
\boxed{\text{Si }|A|=18,\ \text{sin 3 colineales y }D(A)\le 8,\ \text{entonces }h\le 15,\text{ y si }h=15\text{ entonces }H\text{ no es cíclico},}
\]
**módulo** la clasificación de Altman (h=17) y Fishburn Theorem 2 (h=16).
Para h=15 cíclico la obstrucción es incondicional (sólo el lema del diámetro
y conteo de círculos en C).

**Nota (2026-12-22):** `N18_GENERAL_1082.md` cierra n=18 y n=19 por otro camino.

Este argumento no cierra n=18: quedan h=3,...,14 y h=15 no cíclico (con d(H)=8). Comentarios honestos:

- **Trabajo paralelo en el mismo directorio:** `H_BOUND_1082.md` +
  `scripts/verify_h_bound.py` (aportados por la sesión paralela) prueban,
  módulo Altman y Fishburn, que en general no se puede tener h=2d+1,
  h=2d, (h,d(H))=(2d−1,d−1) ni (h,d(H))=(2d−2,d−1). Para n=18,d=8:
  excluyen h=17, h=16, (h=15,d(H)=7) y (h=14,d(H)=7). Nuestra prueba
  independiente de h=17 y h=16 en I.2–I.3 es autocontenida (con las mismas
  entradas externas); nuestra obstrucción de I.4 excluye además **h=15
  cíclico incluso cuando d(H)=8**. Combinando ambos: **h≤15; si h=15
  entonces d(H)=8 y H no es cíclico; si h=14 entonces d(H)=8**.
- Para h=14 **cíclico**, el argumento de I.4 da: cada punto interior x no
  circuncentro debe realizar exactamente 7 valores en los 14 vértices, cada
  uno dos veces; por tanto H debe ser invariante por reflexión en la recta
  Ox. Como hay 4 puntos interiores y a lo sumo uno es O, al menos 3 son
  distintos de O; no pueden estar todos en la misma recta Ox (3 colineales),
  así que H tendría **al menos 2 ejes de simetría distintos** (grupo diedral
  no trivial). Para h=14 no cíclico y para d(H)=8 en general no hay
  clasificación de 14-gonos convexos con 8 distancias (Fishburn 1995 no la da;
  sólo conjetura para impares ≥9).
- Para h≤13 el conteo de círculos permite 2·7=14≥h vértices, así que no hay
  contradicción inmediata. El “peeling” del casco (quitar H y repetir
  Altman/Fishburn en las capas interiores) no da una cota de distancias
  globales suficientemente fuerte: las distancias de capas distintas pueden
  coincidir; no se obtuvo con esto una exclusión de h≤14.
- Las desigualdades de Ágoston–Bhowmick / isósceles para n=18,d=8 no
  excluyen ningún h≤14 (ya se vio en QWEN_NOTES: márgenes 180/173 frente a
  306). El grafo del diámetro sólo aporta m_Δ≤h y los grados de diámetro
  sobre H; con d=8>n/3 la desigualdad principal es trivial.

---

# PARTE II — Objetivo 1: intento de mejora lineal (1/3+c)n

## II.1 Identidad exacta de defecto

Sea P un conjunto de n puntos sin tres colineales, con d distancias
distintas ℓ_1<⋯<ℓ_d=Δ. Para p∈P y 1≤j≤d sea
r_{p,j}=|{q≠p: |p−q|=ℓ_j}|. Entonces:
- r_{p,j} son enteros ≥0; Σ_{j=1}^d r_{p,j}=n−1 para todo p.
- Σ_{p,j} r_{p,j}=n(n−1).
- T:=Σ_{p,j} C(r_{p,j},2) cuenta triángulos isósceles con ápice distinguido
  (equiláteros tres veces). Cada base {u,v} tiene sus ápices en la mediatriz
  de uv; por no haber tres colineales hay a lo sumo 2 puntos de P en esa
  mediatriz, así que
  \[
  T\le 2\binom n2=n(n-1).
  \]
  Definimos el defecto de bisectrices D_T:=n(n−1)−T≥0.
- Sea Q:=Σ_{p,j} r_{p,j}². Entonces Q=2T+n(n−1)=3n(n−1)−2D_T.
- Para cada entero r se tiene exactamente
  \[
  r^2=7r-12+(r-3)(r-4),\quad (r-3)(r-4)\ge0,
  \]
  y para los grados de diámetro a_p:=r_{p,d}:
  \[
  a_p^2-7a_p=(a_p-2)(a_p-3)-2a_p-6,\quad (a_p-2)(a_p-3)\ge0.
  \]
- Sea m_Δ el número de pares a distancia Δ, H el casco convexo, h=|H|.
  Todos los extremos de un diámetro están en H (si |p−q|=Δ, el disco de
  centro q y radio Δ contiene P y su tangente en p soporta P), y
  Σ_{p∈H} a_p=2m_Δ (a_p=0 fuera de H).

Definamos los defectos no negativos
\[
S_r:=\sum_{p\in P}\sum_{j=1}^{d-1}(r_{p,j}-3)(r_{p,j}-4)\ge0,
\]
\[
S_a:=\sum_{p\in H}(a_p-2)(a_p-3)\ge0,
\]
\[
F:=2D_T+S_a+S_r\ge0.
\]

**Lema 1 (identidad exacta de defecto).**
\[
\boxed{F=4n(3d-n)-8n+4m_\Delta+6h.}
\]

Prueba línea por línea:
\[
\begin{aligned}
Q&=\sum_{p\in P}\Big[a_p^2+\sum_{j<d}r_{p,j}^2\Big]\\
&=\sum_{p\in P}\Big[a_p^2+7(n-1-a_p)-12(d-1)
  +\sum_{j<d}(r_{p,j}-3)(r_{p,j}-4)\Big]\\
&=7n(n-1)-12n(d-1)+\sum_{p\in P}(a_p^2-7a_p)+S_r\\
&=7n(n-1)-12n(d-1)-4m_\Delta-6h+S_a+S_r.
\end{aligned}
\]
En el último paso se usa Σ_{p∈H}a_p=2m_Δ y que sólo los p∈H tienen a_p≠0,
aplicando a_p²−7a_p=(a_p−2)(a_p−3)−2a_p−6 término a término en H.
Por otro lado Q=3n(n−1)−2D_T. Igualando:
\[
3n(n-1)-2D_T=7n(n-1)-12n(d-1)-4m_\Delta-6h+S_a+S_r,
\]
de donde
\[
2D_T+S_a+S_r=-4n(n-1)+12n(d-1)+4m_\Delta+6h
=4n(3d-n)-8n+4m_\Delta+6h.
\]
∎

Consecuencia inmediata (la prueba de Ágoston–Bhowmick): como F≥0,
\[
6h+4m_\Delta\ \ge\ 4n(n-3d+2). \tag{1}
\]
El teorema del diámetro plano en H da m_Δ≤h, luego 10h≥6h+4m_Δ≥4n(n−3d+2).
Junto con Altman h≤2d+1 se recupera exactamente su teorema (d≥⌊n/3⌋+1).
(Todo esto verificado en `stability_audit.py`.)

## II.2 Equivalencia exacta con un defecto cuadrático

**Proposición 2.** Sea α>0, β≥0. Si para todo P sin tres colineales con
n grande se cumple
\[
F(P)\ \ge\ \alpha n^2-\beta n, \tag{D}
\]
entonces
\[
D(P)=d\ \ge\ \Big(\frac13+\frac{\alpha}{12}\Big)n-O(1).
\]
Recíprocamente, si D(P)≥(1/3+c)n para todo n grande, entonces
F(P)≥12c n²−8n=Ω(n²).

Prueba. De la identidad, m_Δ≤h y Altman h≤2d+1:
\[
F=4n(3d-n)-8n+4m_\Delta+6h
\le 4n(3d-n)-8n+10h
\le 4n(3d-n)-8n+10(2d+1).
\]
Es decir
\[
F\le 12n(d-n/3)+20d-8n+10. \tag{2}
\]
Comparando (D) con (2):
\[
\alpha n^2-\beta n \le 12n(d-n/3)+20d-8n+10,
\]
y como d≤n,
\[
12n(d-n/3)\ge \alpha n^2-(\beta+20+8)n-10,
\]
luego
\[
d-\frac n3\ge \frac{\alpha}{12}n-O(1),
\]
i.e. d≥(1/3+α/12)n−O(1). Recíprocamente, si d≥(1/3+c)n, la identidad da
F=4n(3d−n)−8n+4m_Δ+6h≥12c n²−8n (pues m_Δ,h>0). ∎

**Conclusión lógica:** probar una mejora lineal (con constante) es
**exactamente equivalente** a probar el

> **Lema de Defecto Cuadrático (LDC):** existe α>0 tal que, para todo
> conjunto P de n puntos sin tres colineales,
> F(P)=2D_T+S_a+S_r ≥ α n² − O(n).

Ninguna manipulación algebraica de las identidades de conteo puede dar
α>0: F es el slack exacto; hace falta geometría nueva. Lo que sigue explica
qué se puede y qué no se puede obtener de la estabilidad y dónde está el
hueco exacto.

## II.3 Estabilidad cuantitativa de la prueba (constantes explícitas)

Sea d=(1/3+ε)n (ε>0 fijo pequeño). Por (2):
\[
F\le 12\varepsilon n^2+\Big(20\varepsilon-\frac43\Big)n+10. \tag{3}
\]
A partir de F=2D_T+S_a+S_r, con cada término ≥0:

- **Defecto de bisectrices.** D_T≤F/2≤6εn²+O(n). Cada base con <2 ápices
  aporta 1 o 2 a D_T; por tanto la fracción de pares {u,v} cuya mediatriz
  NO contiene exactamente 2 puntos de P es
  \[
  \le \frac{D_T}{\binom n2}\le 12\varepsilon+O(1/n).
  \]
  Equivalentemente, al menos una fracción 1−12ε−O(1/n) de las C(n,2)
  mediatrices contiene exactamente dos puntos de P.
- **Defecto de grados.** S_r≤F≤12εn²+O(n). Cada entrada (p,j), j<d, con
  r_{p,j}∉{3,4} aporta al menos 2 a S_r ((r−3)(r−4) vale 12,6,2,0,0,2,6,...).
  El número total de entradas es n(d−1)≈n²/3, así que la fracción de pares
  (p,j) con r_{p,j}=3 o 4 es al menos
  \[
  1-18\varepsilon-O(1/n).
  \]
  En particular, para 1−O(ε) de las entradas, cada punto ve 3 o 4 puntos a
  cada distancia global no-diametral.
- **Casco e interior.** Altman h≤2d+1=(2/3+2ε)n+1, luego
  \[
  |P\setminus H|=n-h\ge \Big(\frac13-2\varepsilon\Big)n-1. \tag{4}
  \]
  Además S_a≤F: salvo O(εn²) (en todo caso) puntos del casco, los grados
  de diámetro en H son 2 o 3.
- **Diámetro.** Los puntos interiores no son extremos de diámetro
  (a_p=0). El grafo del diámetro tiene m_Δ≤h aristas (teorema del diámetro
  plano). La cota de Vesztergombi (1987) para la segunda distancia mayor es
  m_2≤3n/2, i.e. grado promedio ≤3 en el grafo de la segunda distancia.

Estas son exactamente las afirmaciones de estabilidad del enunciado, ahora
con constantes explícitas (12,18,...). Por sí solas no contradicen nada para
ε fijo pequeño: (3) permite O(εn²) defecto.

## II.4 Por qué las rutas ingenuas fallan (contraejemplos exactos)

### (a) T cerca de su máximo no da defecto cuadrático

El polígono regular de m lados (m impar≥5) junto con su centro da un
conjunto P de n=m+1 puntos sin tres colineales (el eje por un vértice no
contiene otro vértice opuesto porque m es impar; el radio no es cuerda
porque m no es divisible por 6). Tiene:
- d=(m+1)/2=n/2 distancias;
- T=m(m−1)=n(n−1)−2(n−1), luego **D_T=2(n−1)=O(n)**;
- S_r=2m²+2m−6=Ω(n²) (el centro aporta una clase de tamaño m y los
  vértices no ven todas las clases);
- S_a=0, F=2m²+6m−6=Ω(n²).

Verificado exactamente en `stability_audit.py` para todo m impar 5≤m<100.
Conclusión: **es falso** que T≤n(n−1)−c n² para todo conjunto sin tres
colineales; de hecho D_T=o(n²) es posible para infinitos n. Por tanto el
problema de Kelly (“¿cuándo toda mediatriz contiene 2 puntos?”) y una
posible brecha cuadrática en T **no bastan**; hay que usar también S_r (o
S_a).

### (b) H8: T máximo exacto con S_r grande

La configuración de Harborth H8 (8 puntos: cuadrado + 4 ápices
equiláteros) no tiene tres colineales y satisface **T=n(n−1)=56** (toda
mediatriz de un par contiene exactamente dos puntos de P), D_T=0. Pero sus
filas de grados (d=4, columna diámetro=4ª) son
\[
(4,1,2,0)^4,\qquad (2,0,4,1)^4,
\]
de donde S_r=88, S_a=8, **F=96=1.5 n²** (verificado exactamente en
`stability_audit.py`, y la identidad 96=4·8·(12−8)−64+8+24 se cumple).
H8 es la excepción de 8 puntos de Erdős–Purdy/Kelly; no tiene sentido
cerca de n/3 (d=4>n/3) y su defecto F es cuadrático por S_r.

### (c) El lema de Vesztergombi de grado interior 2: cuidado con el 2-core

El lema estructural conocido del grafo de la segunda distancia (Vesztergombi
1987; no reproducimos aquí su prueba, es literatura externa) dice que tras
borrar iterativamente vértices de grado ≤1, en el 2-core todo punto
interior tiene grado exactamente 2, y los grados exteriores están acotados.
No se puede usar sin la hipótesis de 2-core: el conjunto de 4 puntos
“triángulo equilátero + centro” (sin tres colineales) tiene un punto
interior de grado 3 en el grafo de la segunda distancia (el centro está a
distancia r de los tres vértices, y los vértices están a √3r>r entre sí;
el centro es el único punto interior). En ese ejemplo los vértices
exteriores tienen grado 1, así que el 2-core se vacía; la conclusión de
grado 2 no aplica al grafo original.

Aun concediendo el lema del 2-core, su efecto sobre S_r se concentra en una
sola columna (j=d−1): si todos los n vértices del 2-core son interiores con
grado 2, el coste en S_r es 2n=O(n), no Ω(n²). La cota numérica de
Vesztergombi m_2≤3n/2 es además compatible con r_{p,d−1}=3 para todo p
(suma 3n), que aporta 0 a S_r. Por tanto la segunda distancia por sí sola
no da el LDC.

### (d) Mediatrices/reflexiones/rombos

Traducción geométrica de D_T pequeño: para la mayoría de los pares {u,v},
la mediatriz L_{uv} contiene dos puntos p,q∈P; la reflexión en la recta pq
intercambia u y v y fija p,q (una cometa/rombo de diagonales perpendiculares
con una que biseca a la otra). Recíprocamente, cada recta L determinada por
dos puntos de P (no hay tres colineales, así que hay C(n,2) rectas) puede
ser mediatriz de k_L pares simétricos respecto de L, con k_L≤(n−2)/2.
Contar sólo estas incidencias da exactamente T y D_T; no da una cota
cuadrática (véase (a)). Además las aristas del casco convexo no pueden ser
mediatrices de ningún par de P (una recta soporte no puede reflejar un punto
de P fuera de P), lo que fuerza “colisiones” k_L≥2 o defecto; H8 realiza
esas colisiones mediante sus ejes de simetría. Pasar de aquí a una
prohibición cuantitativa de configuraciones casi simétricas es precisamente
el problema abierto de Kelly cuantitativo, agravado por la necesidad de
controlar S_r; no se obtuvo una prueba.

## II.5 Enunciado exacto del hueco y estado honesto

Lo que queda probado en esta sesión (sin citar HAL):
- La identidad exacta F=4n(3d−n)−8n+4m_Δ+6h.
- La equivalencia: LDC (F≥αn²−O(n)) ⇔ mejora lineal
  d≥(1/3+α/12)n−O(1).
- Las cotas de estabilidad explícitas de II.3.
- Los contraejemplos (a),(b),(c) que muestran que:
  1. D_T solo no puede dar αn² (polígono impar+centro).
  2. T máximo exacto existe (H8) y no implica F pequeño.
  3. El argumento de grado 2 del 2-core de la segunda distancia sólo
     controla una columna (O(n)), no Ω(n²), y falla sin 2-core.
- Por tanto el punto exacto donde se detiene el intento es:

> **Falta probar el Lema de Defecto Cuadrático**: no se encontró ningún
> argumento geométrico/combinatorio que descarte F=o(n²). Las herramientas
> de conteo (isósceles, mediatrices, grados de diámetro) y la estructura del
> casco convexo dejan libres configuraciones abstractas con
> r_{p,j}∈{3,4} y casi toda mediatriz con 2 puntos; descartarlas
> cuantitativamente requiere la parte geométrica fina del preprint de
> Bhowmick (subconjunto grande casi en una circunferencia + mayorante
> angular cuártica), que no se pudo consultar por la restricción de no
> evadir el anti-bot de HAL y que no se ha reproducido aquí.

No se afirma, por tanto, ninguna constante nueva c>0 para la cota lineal.
La cota de Ágoston–Bhowmick d≥⌊n/3⌋+1 y las citas de literatura de
QWEN_NOTES siguen siendo las cotas vigentes.

## II.6 Nuevos lemas estructurales incondicionales sobre F (2026-12-21)

Aunque aún no cierran LDC (F ≥ αn² − O(n)) en general, los siguientes cinco
lemas exactos (verificados en `scripts/stability_audit.py`) acotan con mucha
más fuerza cualquier hipotético conjunto P con d = (1/3 + ε)n y F ≤ 12εn² + O(n):

1. **Rigidez exacta a grado 3 (mejora II.3).** Como (r−3)² = (r−3)(r−4) + (r−3),
   sumando sobre todo p ∈ P y j < d:
   \[
   \sum_{p\in P}\sum_{j=1}^{d-1}(r_{p,j}-3)^2
   = S_r + n(n-3d+2) - 2m_\Delta \le 9\varepsilon n^2 + 2n.
   \]
   Por tanto, al menos una fracción **1 − 27ε − O(1/n)** de las entradas
   (p,j) con j < d cumple **r_{p,j} = 3 exactamente** (no sólo r ∈ {3,4}).

2. **Lema de Defecto de Círculo (Circle Defect Lemma).** Sea C = C(O,R)
   cualquier circunferencia con |P ∩ C| = cn (sin 3 colineales):
   - **Si O ∈ P:** r_{O,R} ≥ cn aporta directamente a S_r (si R < Δ) o a S_a
     (si R = Δ; en ambos casos (r−2)(r−3) ≥ (r−3)(r−4) para r ≥ 3), luego
     \[
     F \ge (cn - 3)(cn - 4) = c^2 n^2 - O(n).
     \]
     En particular, si d = (1/3 + ε)n, entonces **max_{p,j} r_{p,j} ≤ √(12ε)·n + 4**.
   - **Si O ∉ P y c > 1/2:** como no hay 3 colineales, las rectas por O que
     contienen ≥ 2 puntos de P tienen pares disjuntos, así que hay a lo sumo
     ⌊n/2⌋ de tales rectas. Cada una biseca a lo sumo ⌊cn/2⌋ pares de Q = P ∩ C.
     Por tanto al menos C(cn,2) − cn²/4 = c(2c−1)n²/4 − O(n) pares de Q tienen
     ≤ 1 ápice en P, dando
     \[
     F \ge 2D_T \ge c\Big(c - \frac12\Big)n^2 - O(n).
     \]
     (Además, si c > 2/3, directamente d ≥ cn/2 − 1/2 porque todo p ∈ P\{O}
     corta a C en ≤ 2 puntos por distancia.)
   - **Corolario cuantitativo:** para superar a Bhowmick (1/3 + 1/4400) bastaría
     probar que algún círculo centrado en P contiene ≥ 0.06n puntos (α = 0.0036
     ⇒ α/12 = 0.0003 > 1/4400), o que algún círculo general contiene ≥ 0.506n
     puntos.

3. **Identidad de ejes / trapecios isósceles.** Para cada par {p,q} ⊂ P
   (sin 3 colineales, las C(n,2) rectas L = pq son distintas), sea k_L el
   número de pares {u,v} ⊂ P\{p,q} cuya mediatriz es L. Sea N_0 = #{L : k_L = 0}
   y D_bad el número de pares {u,v} con < 2 ápices (D_T/2 ≤ D_bad ≤ D_T).
   Como ∑_L k_L = C(n,2) − D_bad:
   \[
   \sum_{L:\,k_L\ge 2}(k_L - 1) = N_0 - D_{\mathrm{bad}}.
   \]
   Cada línea con k_L ≥ 2 genera C(k_L,2) trapecios isósceles (cuádruplas
   concíclicas). Si además **no hay 4 concíclicos**, entonces k_L ∈ {0,1} para
   toda recta L y N_0 = D_bad.

4. **Lema de arco para radios grandes (R > Δ/√3).** Si p ∈ P tiene r_{p,j} ≥ 3
   a distancia R = ℓ_j > Δ/√3, entonces p ∉ conv(N_j(p)) (si estuviera en
   conv, por Carathéodory estaría en un triángulo △uvw de N_j(p) con algún
   ángulo central ≥ 2π/3, dando |u−v| ≥ √3·R > Δ, contradicción). Por tanto
   todos los vecinos de N_j(p) yacen en un único arco abierto de C(p,R) de
   ángulo ≤ 2 arcsin(Δ/(2R)) < 2π/3.

5. **Lema de separación de discos (Empty-Slab Bisector Lemma).** Si A,B ⊂ P
   caben en discos cerrados B(a,r_A) y B(b,r_B) con |a−b| > 3(r_A+r_B)
   (basta |a−b| > 2(r_A+r_B) cuando r_A = r_B), entonces para todo (u,v) ∈ A×B
   y todo w ∈ A∪B se cumple |w−u| ≠ |w−v|, luego L_{uv} ∩ (A∪B) = ∅. Si
   A∪B = P, cada par (u,v) ∈ A×B aporta 2 a D_T, dando
   \[
   F \ge 2D_T \ge 4|A||B|.
   \]

---

# PARTE III — Resumen de scripts y verificaciones exactas

- `scripts/verify_hull_n18.py`: verifica en Q(ζ16), Q(ζ17), Q(ζ68)
  (1) paletas exactas de R16, R17, R17−1, 8 valores distintos;
  (2) 1 no es cuerda en R16 ni R17; 4 (diámetro al cuadrado) sí está en R16;
  (3) multiplicidades: R17 8×17 pares; R17−1 8×15 pares; R16 16×7+8 pares;
  (4) identidad exacta (2cos(π/34))²=2+2cos(π/17);
  (5) 2·(8−1)=14<15 para h=15.
- `scripts/stability_audit.py`: verifica la tabla de grados de H8 y
  F=96; las fórmulas exactas del polígono impar+centro para m<100; la
  desigualdad F≤12n(d−n/3)+20d−8n+10 y la consecuencia lineal.
- `scripts/run_all_checks.py` ejecuta también ambos scripts.
- Archivos de la sesión paralela en el mismo directorio (no creados aquí):
  `H_BOUND_1082.md`, `scripts/verify_h_bound.py`; sus resultados generales
  de casco se citan en I.5.
