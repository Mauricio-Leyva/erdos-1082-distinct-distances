# Problemas vecinos y una idea que se puede traer — Erdős #1082

Fecha: 2026-12-22.

**Esto no resuelve Q1.** Es un repaso de problemas parecidos, una técnica de uno de ellos extendida a conjuntos no convexos (§2, con prueba) y una lista de lo que falta.

## 1. Los vecinos

| Problema | Estado | Qué nos sirve |
|---|---|---|
| [#93](https://www.erdosproblems.com/93): distancias en posición convexa | Resuelto (Altman, 1963) | La prueba es una cadena de distancias crecientes. Ya se usa en [`H_BOUND_1082.md`](H_BOUND_1082.md) |
| **Direcciones** entre $n$ puntos | Resuelto para todo $n$ ([Ungar 1982; Jamison 1986 sin tres colineales](https://arxiv.org/abs/1811.01055)) | El más parecido: misma hipótesis y mismo óptimo, el polígono regular. Se resuelve contando **cambios de orden** |
| [#982](https://www.erdosproblems.com/982): algún vértice de un polígono convexo ve $\lfloor n/2\rfloor$ distancias | Abierto. $0.41n$ para todo $n$ ([Puniru](https://github.com/Puniru01/erdos-982-note)); $n/2$ anunciado para $n\ge2^{366.55}$ ([borrador](https://hexagonmath.org/2612.03846v1) que sus autores dan por no comprobado) | Los cambios de orden, §2. También un modelo de prueba con umbral explícito, §4 |
| Las $j$ distancias mayores ([Erdős–Lovász–Vesztergombi 1989](https://link.springer.com/content/pdf/10.1007/BF02187746.pdf)) | Abierto incluso en posición convexa. Lo mejor es $(2j-1)n$ ([Morić–Pritchard](https://arxiv.org/abs/1103.0412)) | Implicaría Q1, §3 |
| [#1081](https://www.erdosproblems.com/1081): sumas de dos números | Resuelto en negativo | Nada: es teoría de números |

## 2. Cambios de orden, sin convexidad

Sea $P$ un conjunto de $n$ puntos y $D(p)$ el número de distancias distintas desde $p$ a los demás. Para $p\ne q$ en $P$:

- $I(p,q)$ es el número de pares $\{x,y\}\subset P$ cuya mediatriz separa estrictamente $p$ de $q$. Son los pares que cambian de orden de cercanía al ir de $p$ a $q$;
- $s(p,q)$ es el número de pares cuya mediatriz es la recta $pq$.

> **Lema 1.** $D(p)+D(q)+I(p,q)+s(p,q)\ge n-1$.

*Prueba.* A cada $x\in P$ se le asigna la casilla $(|px|,|qx|)$. Dos puntos comparten casilla solo si son simétricos respecto de $pq$, así que hay $n-s$ casillas distintas. Están en una tabla con $D(p)+1$ filas y $D(q)+1$ columnas.
Un par cambia de orden justo cuando una coordenada sube y la otra baja. Quitando una casilla por cada uno de esos pares queda una cadena creciente en las dos coordenadas, que tiene a lo sumo $D(p)+D(q)+1$ casillas. Luego $n-s-I\le D(p)+D(q)+1$. $\square$

> **Corolario.** Si $P$ tiene menos de $\lfloor n/2\rfloor$ distancias, entonces $I(p,q)+s(p,q)\ge1$ para **todo** par de puntos. Es decir: si hay dos puntos de $P$ que ninguna mediatriz separa y cuya recta no es mediatriz de ningún par, Q1 se cumple para $P$.

*Prueba.* Con $k$ distancias y $n\ge2k+2$, el lema da $I+s\ge n-1-2k\ge1$. $\square$

Sea ahora $p_1,\dots,p_n$ un recorrido cerrado por todos los puntos de $P$, sin tres colineales. Un *contacto* de una mediatriz con el recorrido es un vértice por el que pasa, o un lado que separa estrictamente. Sea $c$ el número medio de contactos por mediatriz y $s=\sum_i s(p_i,p_{i+1})$.

> **Teorema 2.** La media de $D(p)$ sobre $P$ es al menos $\dfrac{(6-c)(n-1)}{10}-\dfrac{s}{5n}$.

*Prueba.* Un círculo de centro $p$ con $a$ puntos aporta $\binom a2\ge2a-3$ mediatrices por $p$. Por $p$ pasan, por tanto, al menos $2(n-1)-3D(p)$. Cada lado aporta, por el Lema 1, al menos $n-1-D(p_i)-D(p_{i+1})-s(p_i,p_{i+1})$ contactos.
Al sumar, $c\binom n2\ge3n(n-1)-5\sum D(p)-s$. $\square$

- **Conjunto convexo.** Con el recorrido por el borde, $c=2$ y $s=0$, así que algún vértice ve al menos $\frac25(n-1)$ distancias. **No es un récord:** Puniru tiene $0.41n$ con la misma idea, que él usa para polígonos convexos.
- **Conjunto cualquiera.** Si hay un recorrido con $c<2.5$ y $s$ pequeño, se supera $0.35n$. La cota general de Puniru para el #1082 ($0.345n$, y $0.35n$ para $n\ge510\,000$) no usa cambios de orden. No hemos visto escrita la versión no convexa.

**Límite.** El método sirve si los puntos van más o menos a lo largo de una curva. Si llenan una región, una mediatriz típica cruza cualquier recorrido muchas veces (del orden de $\sqrt n$) y el Teorema 2 no dice nada. Y aun a lo largo de una curva tiene techo: cada mediatriz separa dos vértices del recorrido, así que lo toca al menos dos veces. Luego $c\ge2$, y el Teorema 2 nunca pasa de $0.4(n-1)$.
Aplicado solo a los $h$ vértices del casco da menos que Altman ($h/2$).

## 3. Las distancias mayores

> **Pregunta.** Sin tres puntos colineales, ¿aparecen las $j$ distancias mayores a lo sumo $jn$ veces, para todo $j$?

Con $j=D$ daría $\binom n2\le Dn$, es decir, **Q1 para todo $n$**. La ventaja sería poder razonar por inducción en $j$ y no en $n$. El inconveniente es que contiene la conjetura de Erdős, Lovász y Vesztergombi para polígonos convexos, abierta desde 1989.

Buscamos contraejemplos con `rust/src/bin/large_distances.rs`: 214 992 arranques de búsqueda local, $5\le n\le24$, $j\le11$, en retículos, diagonales de polígonos y sumas de raíces de la unidad. **No apareció ninguno.** Se alcanza la igualdad, por ejemplo en polígonos regulares.
Es un indicio débil: para $j\ge6$ la búsqueda queda lejos del límite.

## 4. Qué falta

Las piezas sugieren separar dos casos:

1. **Puntos a lo largo de una curva** (hay un recorrido con pocos contactos). Los cambios de orden dan como mucho $0.4n$ (§2). También aquí hace falta otra idea.
2. **Puntos repartidos por una región.** En la práctica es el caso fácil. Queda reducido a una conjetura concreta sobre triángulos isósceles (§5.2).

Otra meta concreta: demostrar que un contraejemplo tiene un círculo con al menos $\frac52n^{7/8}$ puntos. Con [`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md) eso cerraría Q1. El borrador del #982 sigue ese camino para polígonos convexos (primero concentrar los puntos en uno o dos círculos) y anuncia un umbral de 111 cifras. No lo hemos comprobado, y sigue siendo inalcanzable para un ordenador.

## 5. El caso de la región: pares espejo

Sin tres colineales, la mediatriz de un par $\{x,y\}\subset P$ contiene 0, 1 o 2 puntos de $P$. Sean $N_0,N_1,N_2$ los números de pares de cada tipo.
Un par es de tipo 2 cuando $x$ e $y$ son simétricos respecto de la recta que une dos puntos de $P$. Lo llamamos **par espejo**. Con la notación de §2, $N_2=\sum_{p<q}s(p,q)$.

> **Lema 3.** $\displaystyle\sum_{x\in P}D(x)\ \ge\ \binom n2-\frac{N_2-N_0}{3}$. En particular, si $N_2-N_0<\tfrac32n$, Q1 se cumple para $P$.

*Prueba.* Contamos los triángulos isósceles: un vértice $x$ y dos puntos a la misma distancia de él. Cada par aporta tantos como puntos hay en su mediatriz, así que hay $N_1+2N_2$.
Por otro lado, si $x$ ve $a_d$ puntos a distancia $d$, aporta $\sum_d\binom{a_d}2\ge\sum_d(2a_d-3)\ge2(n-1)-3D(x)$, porque $\binom a2\ge2a-3$ para todo entero $a$. Restando $N_0+N_1+N_2=\binom n2$ sale la desigualdad.
Si hubiera menos de $\lfloor n/2\rfloor$ distancias, sería $\sum D(x)\le n(n/2-1)$, y el lema daría $\sum D(x)>n(n/2-1)$ cuando $N_2-N_0<\frac32n$. $\square$

Dicho de otro modo: $N_2-N_0$ es el número $T$ de triángulos isósceles menos $\binom n2$, y Q1 se cumple si $T<\frac{n(n+2)}2$. El recuento trivial da $T\le n(n-1)$, así que hay que bajarlo a la mitad.

Es el recuento clásico de triángulos isósceles (el de Ágoston y Bhowmick), escrito para separar los dos tipos de pares. Qué ocurre en conjuntos concretos (`mirror()` en `scripts/verify_exchange.py`):

| Conjunto | $n$ | distancias / $n$ | $N_0$ | $N_2$ |
|---|---|---|---|---|
| Harborth | 8 | 0.50 | 0 | 28 |
| Xichuan (dos 21-gonos) | 42 | 0.69 | 273 | 420 |
| 21-gono regular | 21 | 0.48 | 0 | 0 |
| 21-gono regular y su centro | 22 | 0.50 | 21 | 210 |
| dos 13-gonos concéntricos | 26 | 0.73 | 169 | 156 |
| tres 9-gonos concéntricos, girados | 27 | 1.44 | 243 | 0 |
| sin tres en línea, cuadrícula 20×20 | 30 | 4.70 | 383 | 14 |
| sin tres en línea, cuadrícula 10×10, perturbado | 16 | 7.44 | 120 | 0 |

- **Puntos repartidos** (cuadrículas): casi no hay pares espejo, y tienen entre 4 y 15 veces más distancias de las necesarias. El Lema 3 los resuelve con mucho margen.
- **Pocas distancias** (polígonos regulares y sus uniones alineadas): hay tantos pares espejo como de mediatriz vacía, o más. Ahí están los casos de igualdad, y es la zona que tratan [`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md) y [`SYMMETRY_THEOREM_1082.md`](SYMMETRY_THEOREM_1082.md).
- El Lema 3 es solo una condición suficiente: el 21-gono con su centro tiene $N_2-N_0=189$ y cumple Q1.

### 5.1 Las mediatrices muy repetidas no son el problema

> **Proposición 4.** Hay una constante $C$ tal que, en todo contraejemplo de $n$ puntos y para todo $t\ge1$, los pares cuya mediatriz comparten al menos $t$ pares son como mucho $C\,n^{23/8}/t$.

*Prueba.* Por [`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md), en un contraejemplo ningún círculo tiene $M=\frac52n^{7/8}$ puntos, y ninguna recta tiene más de 2. [Lund, Sheffer y de Zeeuw](https://arxiv.org/abs/1411.6868) (Teorema 2.1) acotan entonces los cuádruples ordenados con mediatriz común: $E=O(M^{2/5}n^{12/5+\varepsilon}+Mn^2)$. Con $\varepsilon=\frac18$ queda $E\le 4C\,n^{23/8}$. Si $b(\ell)$ es el número de pares con mediatriz $\ell$, entonces $E=4\sum b(\ell)^2\ge4t\sum_{b(\ell)\ge t}b(\ell)$. $\square$

Con $t=Kn^{7/8}$ y $K$ grande, esos pares son una fracción de $n^2$ tan pequeña como se quiera. Un contraejemplo tiene $T\ge\frac{n(n+2)}2$, y por tanto al menos $\frac{n^2}4$ pares cuya mediatriz pasa por puntos de $P$. **Casi todos usan mediatrices poco repetidas**, compartidas por $O(n^{7/8})$ pares. La constante $C$ no es explícita, así que esto no da ningún umbral para $n$.

### 5.2 Lo que falta

> **Conjetura 5.** Si $n\ge11$, no hay tres puntos colineales y ningún círculo contiene más de $\max(4,n/3)$ puntos, entonces $T<\frac{n(n+2)}2$.

Con el Lema 3 y el teorema del círculo rico para $n/3$ puntos, la conjetura daría Q1 para **todo $n\ge2\cdot10^6$**. No está demostrada. Para puntos en pocos círculos, Q1 sí está demostrada por otro camino: [`RINGS_1082.md`](RINGS_1082.md), que también da una versión más débil de lo que falta (su Conjetura 4).

La probamos con una búsqueda local (`rust/src/bin/mirror_pairs.rs`) sobre retículos y anillos de polígonos: 43 279 arranques con $8\le n\le42$, repartidos entre cuatro topes para los círculos, y 45 275 más con $9\le n\le16$ y el tope $n/3$. Mayor valor encontrado de $T-\frac{n(n+2)}2$:

| Puntos por círculo, como mucho | $n=8$ | 9 | 10 | 11 | 12 | 14 | 16 | 20 | 24 | 30 | 36 | 42 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $\max(4,n/2)$ | 16 | 8 | 14 | 3 | 2 | 2 | 32 | 40 | 48 | 18 | −10 | 0 |
| $\max(4,n/3)$ | 16 | 8 | 3 | −3 | −4 | −4 | −23 | −60 | −112 | −169 | −239 | −345 |

- **Para $n=8$, 9 y 10 es falsa.** El conjunto de Harborth tiene los 28 pares de tipo espejo, y 16 de sus 20 ejes llevan un solo par. Esos $n$ ya están resueltos en el repositorio.
- **Con $n/2$ en lugar de $n/3$ también es falsa:** dos polígonos concéntricos de $n/2$ lados llegan al límite, y el conjunto de Xichuan lo supera ($N_2-N_0=147$, y el límite es $\frac32n=63$). La condición sobre los círculos es necesaria.
- Con $n/3$ el margen crece con $n$: desde $n=24$, los mejores conjuntos encontrados se quedan entre el 57 % y el 78 % del límite.
- Una búsqueda local no descarta que haya conjuntos mejores fuera de estas familias.

### 5.3 Puntos repartidos: capas de distancias

Un punto del centro de $P$ nunca ve las distancias grandes, y uno del borde sí. Por eso las distancias de unos y otros no pueden ser todas las mismas.

> **Proposición 6.** Supongamos que no hay tres puntos colineales. Repartimos las $k$ distancias en capas (intervalos) $\ell$, y sea $V_p(\ell)$ el número de puntos cuya distancia a $p$ está en la capa $\ell$. Entonces
> $$k\ \ge\ \frac{1}{3n(n-1)}\Big(\sum_\ell\sqrt{W_\ell}\Big)^2,\qquad W_\ell=\sum_{p\in P}V_p(\ell)^2 .$$

*Prueba.* Sea $a_p(d)$ el número de puntos a distancia $d$ de $p$. Cada par tiene a lo sumo 2 puntos de $P$ en su mediatriz, así que $\sum_{p,d}\binom{a_p(d)}2\le n(n-1)$ y $\sum_{p,d}a_p(d)^2\le3n(n-1)$. Si la capa $\ell$ tiene $k_\ell$ distancias, $\sum_{d\in\ell}a_p(d)^2\ge V_p(\ell)^2/k_\ell$. Sumando, $\sum_\ell W_\ell/k_\ell\le3n(n-1)$. Por Cauchy–Schwarz, $(\sum\sqrt{W_\ell})^2\le\sum k_\ell\cdot\sum W_\ell/k_\ell\le 3n(n-1)\,k$. $\square$

Con una sola capa es la cota clásica $k\ge\frac{n-1}3$. Con dos capas, «más lejos que $r$» y «no más lejos», da
$$k\ \ge\ \frac{n-1}3\,(1+4\sigma^2),$$
donde $\sigma^2$ es la varianza, al variar $p$, de la fracción de puntos que están a más de $r$ de $p$.

**Cuánto se gana.** Si los puntos se reparten de manera uniforme en una figura, la cota tiende a $\beta n$ cuando $n$ crece. Para el disco se calcula con una integral; el resto son simulaciones con 1500 puntos y 40 capas:

| Figura | disco | cuadrado | rectángulo $1\times4$ | campana de Gauss | anillo, radio interior 0.7 | círculo |
|---|---|---|---|---|---|---|
| $\beta$ | 0.388 | 0.39 | 0.41 | 0.42 | 0.36 | 0.333 |

La mejor cota general que conocemos es de unas $0.35n$, así que para puntos bien repartidos es una mejora. No hemos mirado si está publicada.

**Hasta dónde llega.** No llega a $\frac n2$. En el disco, un programa lineal que además usa que los $a_p(d)$ son enteros y que los dos puntos están en la mediatriz da 0.39 (numérico), así que ese es el techo de usar solo estas condiciones. En un círculo no se gana nada, porque todos los puntos ven lo mismo.

**Búsqueda.** `rust/src/bin/spread_sets.rs` busca conjuntos sin tres colineales, repartidos en muchos círculos, con las menos distancias posibles (6281 arranques, $42\le n\le156$). Los mejores valores de $k/n$ en el tramo $40\le n<60$, donde la búsqueda es más fiable:

| Puntos por círculo, como mucho | $n/4$ | $n/6$ | $n/9$ | $n/14$ |
|---|---|---|---|---|
| $k/n$ | 1.33 | 1.90 | 2.42 | 4.09 |
| distancias vistas desde un punto, en media, entre $n$ | 0.76 | 0.80 | 0.77 | 0.85 |

Con $n$ mayor salen valores más altos, pero ahí la búsqueda empeora y no se puede saber cuánto se debe a eso.

## 6. Comprobaciones

`python scripts/verify_exchange.py` (20 segundos, enteros exactos salvo donde se dice):

- el paso de las casillas en las 71 273 familias de casillas de siete tablas pequeñas;
- el Lema 1 en 205 655 pares de puntos de retículo. En 10 509 el lema obliga a que haya cambios de orden, y también se cumple;
- la desigualdad del Teorema 2 en 39 083 recorridos cerrados;
- la Proposición 6 en 60 conjuntos de retículo sin tres colineales, y la integral del disco;
- el Lema 3 en los conjuntos de la tabla de §5. Las cuadrículas, con enteros; los demás, en coma flotante.

Los dos últimos recuentos dependen de la velocidad del equipo, porque las pruebas tienen el tiempo fijado. La Proposición 4 no tiene comprobación por ordenador: es una deducción corta a partir del teorema citado. No está en Lean ni lo ha revisado nadie externo.
