# Conjuntos con simetría rotacional — Erdős #1082

Fecha: 2026-12-21.

**Estado.** #1082 (Q1) sigue **abierto**. Aquí se prueba Q1 para una clase de conjuntos: los
invariantes bajo una rotación de orden grande respecto de su tamaño. Consecuencia para la frontera
$n=18$: un contraejemplo de 18 puntos solo puede tener simetría rotacional de orden 1, 2 o 3.

| Resultado | Rigor |
|---|---|
| Teorema 1: orden $k\ge 17\sqrt n$ $\Rightarrow d(P)\ge\lfloor n/2\rfloor$ | Prueba escrita, módulo Beukers–Smyth (§1) |
| Teorema 2: a lo sumo 3 órbitas de rotación (y $n\ge18$) $\Rightarrow d(P)\ge\lfloor n/2\rfloor$ | Prueba escrita para $k$ grande (módulo Beukers–Smyth) + cómputo exhaustivo en doble precisión para $k$ pequeño |
| Corolario $n=18$ | Se sigue de la parte computacional; **no** usa Beukers–Smyth |
| Búsqueda en módulos ciclotómicos (§6) | Heurística: no demuestra nada |

No se ha revisado si estos teoremas ya están en la literatura.

Notación: $d(P)$ = número de distancias distintas; $\mu_k$ = raíces $k$-ésimas de la unidad;
$\zeta=e^{2\pi i/k}$. $P$ es finito e invariante bajo la rotación de orden $k\ge3$ con centro $O=0$.
Sea $\varepsilon=1$ si $O\in P$ y $0$ si no. $P\setminus\{O\}$ es unión de $M$ órbitas de tamaño $k$,
luego $n=Mk+\varepsilon$. Sean $\rho_1,\dots,\rho_s$ los radios distintos, y $m_tk$ el número de puntos
de $P$ en la circunferencia $C_t$ de radio $\rho_t$; $\sum_t m_t=M$.

---

## 1. Lema de solapamiento

**Entrada externa (Beukers–Smyth, *Cyclotomic points on curves*, 2002).** Una curva plana $f=0$ sobre
$\mathbb C$ contiene infinitos puntos con ambas coordenadas raíces de la unidad, o a lo sumo
$22\,V(f)$, donde $V(f)$ es el área del polígono de Newton de $f$.
*(Nota de honestidad: el enunciado se tomó del resumen del artículo; no se pudo abrir el PDF.
Conviene cotejarlo antes de citarlo formalmente.)*

Para $\rho,\rho'>0$ y $|\omega|=1$ sea
$$E(\rho,\rho';\omega)=\{\rho^2+\rho'^2-\rho\rho'(\omega\xi+\overline{\omega\xi}) : \xi\in\mu_k\}\setminus\{0\},$$
el conjunto de cuadrados de distancias entre un punto de una circunferencia y una órbita de la otra.

**Lema 1.** Si $\{\rho,\rho'\}\ne\{\sigma,\sigma'\}$, entonces
$|E(\rho,\rho';\omega)\cap E(\sigma,\sigma';\omega')|\le44$. Además:
- (a) si $\omega^2,\omega'^2$ son raíces de la unidad, la cota baja a $14$;
- (b) si solo $\omega'=1$ y $\omega^{2}\notin\mu_k$, y $\sigma=\sigma'$, la cota baja a $22$.

*Prueba.* Sean $A=\rho^2+\rho'^2$, $B=\rho\rho'$ y $A',B'$ los análogos. La pareja $(A,B)$ determina
$\{\rho,\rho'\}$, así que $(A,B)\ne(A',B')$. Cada elemento común da al menos un punto
$(\xi,\xi')$ de coordenadas raíces de la unidad en
$$f(X,Y)=A-A'-B(\omega X+\omega^{-1}X^{-1})+B'(\omega'Y+\omega'^{-1}Y^{-1})=0 ,$$
cuyo polígono de Newton es $\operatorname{conv}\{\pm e_1,\pm e_2\}$, de área $2$. Basta excluir el caso
infinito. En ese caso (Ihara–Serre–Tate, Lang) la curva contiene
$\{(c_1\tau^a,c_2\tau^b)\}$ con $c_1,c_2$ raíces de la unidad y $(a,b)\ne(0,0)$ primos entre sí.
Si $|a|\ne|b|$, el coeficiente de $\tau^{\max(|a|,|b|)}$ es no nulo, imposible. Si $|a|=|b|=1$, la
anulación del coeficiente de $\tau$ da $B=B'$ al tomar módulos, y el término constante da $A=A'$,
contradicción. Luego hay a lo sumo $22\cdot2=44$ puntos.

(a) Si $\omega^2$ es raíz de la unidad, $\xi\mapsto\omega^{-2}\xi^{-1}$ conserva el valor y manda raíces de la
unidad en raíces de la unidad; igual con $\xi'$. Cada valor común proviene de 4 puntos, salvo a lo sumo
4 valores extremos ($\omega\xi=\pm1$ u $\omega'\xi'=\pm1$), que provienen de al menos 1. Total
$\le4+40/4=14$.
(b) Cada valor común proviene de al menos 2 puntos ($\xi'$ y $\xi'^{-1}$), salvo quizá el de $\xi'=-1$:
total $\le(44+1)/2$, es decir $\le22$. $\square$

**Lema 2.** Un punto $p\ne O$ ve a $N$ puntos de una circunferencia centrada en $O$ (distintos de $p$) a
$\ge N/2$ distancias distintas. *Prueba:* cada circunferencia centrada en $p$ corta a la otra en
$\le2$ puntos. $\square$

**Lema 3 (una sola circunferencia).** Si $P\setminus\{O\}$ está en una circunferencia centrada en $O$,
entonces $d(P)\ge\lfloor n/2\rfloor$ (sin hipótesis de simetría).
*Prueba.* Sea $N=|P\setminus\{O\}|$. Por el Lema 2, $d\ge\lceil(N-1)/2\rceil=\lfloor N/2\rfloor$. Solo falta
$\varepsilon=1$ con $N$ impar. Si $d=(N-1)/2$, desde cada $p$ toda distancia se realiza exactamente
dos veces, de modo que $P\setminus\{O\}$ es simétrico respecto de cada recta $Op$; reflejando la separación
angular mínima se propaga a todas y resulta un $N$-gono regular. El radio tendría que ser una cuerda:
$2\sin(\pi j/N)=1$, o sea $6\mid N$, imposible con $N$ impar. $\square$

---

## 2. Teorema 1

> **Teorema 1.** Si $P$ es invariante bajo una rotación de orden $k\ge17\sqrt n$, entonces
> $d(P)\ge\lfloor n/2\rfloor$. (No se necesita la hipótesis de no colinealidad.)

*Prueba.* Si $s=1$, es el Lema 3. Sea $s\ge2$, así que $M\ge2$, y numeremos con $m_1=\max_t m_t$.

*Familias.* Para cada $t$, sea $F_t$ el conjunto de distancias desde un punto de $C_t$ a los demás puntos de
$C_t$: es unión de $m_t$ conjuntos $E(\cdot)$ y $|F_t|\ge(m_tk-1)/2$. Para $t\ge2$, tomemos un punto de
$C_t$ y $c_t\le m_1$ órbitas de $C_1$: sus distancias forman un conjunto $G_t$, unión de $c_t$ conjuntos
$E(\cdot)$, con $|G_t|\ge c_tk/2$. Como $(s-1)m_1\ge\max(M-m_1,m_1)\ge M/2$, se pueden elegir los $c_t$
con $\sum c_t=X:=\lceil M/2\rceil$.

*Conteo.* Las familias corresponden a parejas de radios distintas. Por el Lema 1 dos familias de pesos
$w,w'$ (número de conjuntos $E$) comparten a lo sumo $44ww'$ valores. Con $W=M+X$,
$$d(P)\ \ge\ \frac{Mk-s}2+\frac{Xk}2-44\cdot\frac{W^2}2 .$$
Como $\lfloor n/2\rfloor\le(Mk+1)/2$, basta $Xk\ge s+1+44W^2$. Se tiene $X\ge M/2$, $s\le M$ y
$W\le(3M+1)/2\le\frac74M$, así que basta $k\ge270M+3$. Por último, $k^2\ge289n\ge289Mk$ da
$k\ge289M\ge270M+3$. $\square$

---

## 3. Dos órbitas ($M\le2$)

> **Proposición.** Si $M\le2$ y $k\ge3$, entonces $d(P)\ge\lfloor n/2\rfloor$.

Para $M=1$ es el Lema 3. Sea $M=2$; hay que ver $d\ge k$ (vale con o sin centro). Con $s=1$ es el Lema 3.
Escalando, $P\supset V\cup zV$ con $V=\mu_k$, $|z|\ne1$. Sean $I$, $I'$ las cuerdas de $V$ y de $zV$, y
$X=\{|z-\zeta^j|\}$.

- Si $z^k\notin\mathbb R$, los $k$ números de $X$ son distintos: $d\ge k$.
- Si $z^k\in\mathbb R$ (órbitas *alineadas*), $|I|=|I'|=\lfloor k/2\rfloor$ y $|X|\ge\lceil k/2\rceil$, luego sin
  coincidencias $d\ge k$. Por el Lema 1(a), $d\ge2\lfloor k/2\rfloor+\lceil k/2\rceil-42\ge k$ para $k\ge85$.
  Para $k\le84$, $d\le k-1$ obliga a alguna coincidencia entre $I,I',X$, que es una ecuación de grado
  $\le2$ en $R=|z|$: quedan finitos $R$, y `rust/src/bin/two_orbits.rs` los revisa **todos** (hasta
  $k=120$: 727 837 candidatos, 0 violaciones; `results/two_orbits_log.txt`). $\square$

La cota se alcanza fuera de los polígonos regulares: $k=3$ ($n=6$, $d=3$) y $k=4$ ($n=8$, $d=4$, el
conjunto de Harborth), sin ternas colineales; y $k=5,6,12$ ($n=24$, $d=12$) con ternas colineales.

---

## 4. Tres órbitas ($M=3$)

> **Teorema 2.** Sea $P$ sin tres puntos colineales, con $n\ge18$, invariante bajo una rotación de orden $k$
> con $M\le3$ órbitas (más, quizá, el centro). Entonces $d(P)\ge\lfloor n/2\rfloor$.

Aquí la hipótesis de no colinealidad **sí** hace falta: el hexágono de 19 puntos del retículo triangular
menos su centro tiene $k=6$, $n=18$ y $d=8$ (48 ternas colineales). El cómputo muestra que es la única
excepción con $M=3$, $k\ge5$.

*Prueba.* Resta $M=3$, $k\ge6$. Sea $L=\lfloor n/2\rfloor-1$.

**$k$ grande.** Con $s=1$ es el Lema 3.
- Dos órbitas no alineadas de radios distintos: $|X|=k$ y $|I|,|I'|\ge(k-1)/2$; por el Lema 1,
  $d\ge2k-1-14-22-22\ge(3k+1)/2$ si $k\ge119$.
- Si no, toda pareja no alineada tiene igual radio; como la alineación es transitiva y $s\ge2$, las tres
  están alineadas. Si $s=3$, usando las tres familias cruzadas y dos internas,
  $d\ge\frac{3k}2+(k-1)-10\cdot14\ge(3k+1)/2$ si $k\ge142$. Si $s=2$, dos órbitas forman un
  $2k$-gono regular y $d\ge k+\frac{k-1}2+k-3\cdot14\ge(3k+1)/2$ si $k\ge43$.

**$k$ pequeño (exhaustivo, `rust/src/bin/three_orbits.rs`).** Escalamos para que la primera órbita sea $V$ y
tenga el menor radio. Toda pareja de órbitas tiene $\le L$ distancias, así que $z_2,z_3$ y $z_3/z_2$ están en
$$Z=\{z:\ |z|\ge1,\ zV\ne V,\ d(V\cup zV\,(\cup\,O))\le L\}.$$

- *$Z$ es finito y se enumera completo.* Si $z$ está alineado, contar da al menos una coincidencia, una
  ecuación de grado $\le2$ en $|z|$. Si no lo está, $X$ tiene $k$ valores y el conteo da al menos
  `margin` valores de $X$ que son cuerdas de $V$ o de $zV$ (o radios, si $O\in P$). Cada uno es una
  circunferencia (o recta) $p|z|^2-2\operatorname{Re}(\bar\zeta^{\,j}z)+q=0$; dos de ellos, uno con $j=0$ tras rotar,
  determinan $z$. Las dos curvas solo pueden coincidir si $4\mid k$ (cuerda$^2$ $=2$ y $j$ opuestos), y entonces
  `margin` $\ge3$ permite escoger otra pareja; el programa lo comprueba en cada caso.
- *Caso no alineado con $|z|=1$.* Se trata aparte: ninguna distancia de $X$ es cuerda de $V$ (lo contrario
  alinearía), así que $d\ge\lfloor k/2\rfloor+k>L$, salvo si $O\in P$, $k$ es impar y $z=e^{\pm i\pi/3}$ (módulo rotación);
  esos dos $z$ se añaden a mano en el programa.
- *Separación.* Dos órbitas distintas de $Z$ no pueden estar a menos de $10^{-5}$: todas las curvas anteriores
  pasarían por $1$, donde se cortan con ángulo múltiplo de $\pi/k$, así que su otro punto común dista de $1$ al
  menos $\frac23\sin^2(\pi/k)>2\cdot10^{-4}$ para $k\le150$. (En el caso alineado, $|R-1|\ge\frac13\sin^2(\pi/k)>10^{-4}$.)
  Esto justifica descartar órbitas numéricamente iguales.
- *Redondeo.* Las distancias se agrupan con tolerancia relativa $10^{-6}$. Agrupar solo puede **bajar** el
  conteo, de modo que no se puede perder una violación.
- *Centro.* Si $k$ es par, el centro no cambia $\lfloor n/2\rfloor$ y solo añade distancias; si $k$ es impar se
  corren ambos casos.

Resultado (`results/three_orbits_log.txt`, 212 casos; alineado hasta $k=145$ y no alineado hasta $k=119$):
la única violación es el hexágono reticular citado. `scripts/verify_orbits.py` recalcula $Z$ para
$5\le k\le10$ por otro método, sin el argumento de `margin` ni el filtro $z_3/z_2\in Z$, y coincide. $\square$

---

## 5. Consecuencias

**Corolario 1 ($n=18$).** Si $|P|=18$, sin tres colineales y $d(P)\le8$, el grupo de rotaciones de $P$
tiene orden $1$, $2$ o $3$. *Prueba:* el orden $k$ divide a $18$ (centro fuera de $P$) o a $17$ (centro en
$P$). $k=17,18$: Lema 3; $k=9$: §3; $k=6$: §4. $\square$

Los casos $k=6,9$ están en el rango del cómputo, así que el corolario no depende de Beukers–Smyth, ni de Altman ni de Fishburn.
Se combina con las restricciones de casco de `H_BOUND_1082.md` ($h\le15$, etc.).

**Corolario 2.** Todo contraejemplo de #1082 con $n\ge18$ y simetría rotacional de orden $k$ cumple
$k\le n/4$ y $k<17\sqrt n$.

En particular, aumentar el tamaño de los anillos en construcciones tipo Xichuan (2 anillos de
21) no puede dar contraejemplos a Q1: harían falta al menos 4 órbitas, y cada vez más al crecer $k$.

---

## 6. Búsqueda en módulos ciclotómicos (heurística)

`rust/src/bin/orbit_search.rs` busca uniones de órbitas de $D_k$ o $C_k$ dentro de sumas de hasta $W$ raíces
$N$-ésimas de la unidad, sin tres colineales, minimizando $d-n/2$ (búsqueda en haz). Se corrieron 48
combinaciones $(N,k)$ con $N\in\{5,\dots,84\}$, $1\le k\le13$ y $n\le78$
(`results/orbit_search_log.txt`). **Ningún candidato con $d<\lfloor n/2\rfloor$.** Con puntos en más de una
circunferencia centrada en $O$, los únicos empates $d=\lfloor n/2\rfloor$ aparecieron con $n\le8$; para
$n\ge9$ todos los empates eran subconjuntos de una sola circunferencia.

---

## 7. Qué falta

1. **$n=18$ con $k=3$** (6 triángulos equiláteros concéntricos) y **$k=2$** (9 pares antipodales): demasiados
   parámetros para la enumeración de §4. Para $k=3$ ayuda una relación lineal exacta: si $a,b,c$ son los
   cuadrados de las distancias de un punto del triángulo $j$ a los vértices del triángulo $i$ y $s_i,s_j$ los
   cuadrados de los lados, entonces $a+b+c=s_i+s_j$ y $3(a^2+b^2+c^2+s_i^2)=(a+b+c+s_i)^2$, con todos los
   valores en una paleta de 8.
2. **Conjuntos sin simetría**: nada de lo anterior aplica. La mejor cota general sigue siendo
   $(\frac13+\eta)n$, y pasar de ahí a $n/2$ requiere una idea nueva.
3. El exponente $\sqrt n$ del Teorema 1 es el límite de este método: con solapamientos por pares acotados por una
   constante no se garantizan más de $O(k^2)$ distancias, y hacen falta $Mk/2$.

## 8. Reproducir

```powershell
cd rust; cargo build --release --locked
.\target\release\two_orbits.exe 120 8
.\target\release\three_orbits.exe 5 92 92 8
.\target\release\three_orbits.exe 93 119 119 8
.\target\release\three_orbits.exe 120 119 145 8
.\target\release\orbit_search.exe 24 6 3 3 2000 48 d 8 600
cd ..; python scripts\verify_orbits.py
```

Argumentos de `three_orbits`: `KMIN KMAX_NO_ALINEADO KMAX_ALINEADO HILOS`.
