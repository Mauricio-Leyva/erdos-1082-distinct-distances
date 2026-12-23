# $n=18$ y $n=19$: demostración asistida por computador — Erdős #1082

Fecha: 2026-12-22.

> **Teorema.** Todo conjunto de 18 puntos del plano sin tres colineales determina al menos 9 distancias.

> **Corolario.** La pregunta Q1 de #1082 tiene respuesta afirmativa para $n=18$ y $n=19$: $\lfloor18/2\rfloor=\lfloor19/2\rfloor=9$, y un conjunto de 19 puntos contiene uno de 18.
> Los polígonos regulares de 18 y 19 vértices alcanzan el 9.

El mismo programa da también:

> **Teorema (bis).** Todo conjunto de 16 puntos sin tres colineales determina al menos 8 distancias. Esto cierra $n=16$ y $n=17$ sin usar la clasificación de Amit y Claude.

**La conjetura general sigue abierta.** Este resultado no es el primero: Puniru ([`erdos-1082-note`](https://github.com/Puniru01/erdos-1082-note), 16-12-2026, sin revisar) anuncia Q1 para todo $n\le23$, también con computador. La prueba de aquí es independiente:
se hizo sin conocer aquella y con otro método. La continuación, para $20\le n\le25$, está en [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md).

| Pieza | Rigor |
|---|---|
| Reducción a cinco casos (§1, §2) | Prueba escrita, autocontenida (usa solo el teorema de Kőnig) |
| Clasificación de patrones y soluciones (§3) | Computador: álgebra exacta sobre $\mathbb Z$ e intervalos con redondeo hacia fuera |
| Extensión a 18 puntos (§4) | Prueba escrita del método + computador con intervalos; usa $g(t)\le2t+1$ para $t\le4$ (Erdős–Fishburn) |
| Comprobación independiente (§6) | Python, sin código común; **parcial**: no repite el cómputo entero |

No depende de los teoremas de Altman y de Fishburn sobre polígonos convexos ni de `H_BOUND_1082.md`. **Sí** usa un dato externo: un conjunto plano con $t=1,2,3,4$ distancias tiene a lo sumo
$g(t)=3,5,7,9$ puntos (Erdős–Fishburn, 1996). Los Lemas 1 a 4 están verificados en Lean 4 (`lean/chains/`); el cómputo no. Nadie ajeno lo ha revisado.

Notación: *GP* = sin tres colineales. Los conjuntos son finitos. $G(Y)$ es el grafo de los pares de $Y$ a la distancia máxima $D$ de $Y$; $\tau$ es el
tamaño mínimo de un recubrimiento por vértices de $G(Y)$ y $\nu$ el de un emparejamiento máximo.

---

## 1. Reducción

**Lema 1.** Los extremos de aristas de $G(Y)$ están en posición estrictamente convexa, y dos aristas sin extremos comunes se cruzan.

*Prueba.* Si $|xy|=D$, $Y$ está en el disco de centro $x$ y radio $D$, e $y$ está en su borde: es punto extremo de la envolvente. Si $ab$ y $cd$ fueran aristas disjuntas que no se
cruzan, serían lados opuestos del cuadrilátero convexo que forman, y sus diagonales sumarían más que $|ab|+|cd|=2D$. $\square$

**Lema 2.** O bien $\nu\ge\tau$, o bien $G(Y)$ contiene un ciclo de longitud $2\tau-1$.

*Prueba.* Si $G$ no tiene ciclos impares, es bipartito y $\nu=\tau$ (Kőnig). Sea $C$ un ciclo impar, de longitud $2r+1$.
- *Toda arista $xy$ tiene un extremo en $C$.* Si no, cada arista de $C$ cruza $xy$ y los vértices de $C$ alternan de lado respecto de la recta $xy$: imposible en un ciclo impar.
- *$C$ no tiene cuerdas en $G$.* Una cuerda $xy$ parte $C$ en un camino de longitud par, que con $xy$ forma un ciclo impar $C'$, y otro de longitud impar, al menos 3, cuya segunda arista no toca $C'$. Contradice lo anterior.
- *Un vértice $y\notin C$ tiene a lo sumo un vecino.* Sus vecinos están en $C$. Si $x,z$ fueran dos, el camino impar de $C$ entre ellos forma con $xyz$ un ciclo impar $C'$. El camino par, si mide 4 o más, tiene una segunda arista que no toca $C'$.
  Si mide 2, es $xpz$ y $xpzy$ es un rombo de lado $D$; como $|xz|^2+|py|^2=4D^2$, una diagonal supera $D$.

Así, $G$ es $C$ con algunas aristas colgantes. Si no hay ninguna, $\tau=r+1$ y $C$ mide $2\tau-1$. Si hay una, $pq$ con $p\in C$, entonces $G-p$ es bipartito y $q$ queda aislado en él:
$\tau(G)\le1+\tau(G-p)=1+\nu(G-p)\le\nu(G)$. $\square$

Llamemos **$N$-corona** a $N$ puntos $u_0,\dots,u_{N-1}$ en posición estrictamente convexa, en ese orden, con $|u_iu_{i+r}|=D$ para todo $i$, donde $r=\lfloor N/2\rfloor$ y $D$ es su distancia máxima.

**Lema 3.** Si $\tau(G(Y))\ge t\geq 2$, $Y$ contiene una $2t$-corona o una $(2t-1)$-corona.

*Prueba.* Si $\nu\ge t$, hay $t$ aristas disjuntas, que se cruzan dos a dos; cada una deja $t-1$ extremos a cada lado, luego une puntos opuestos de los $2t$. Si no, $\nu<t\le\tau$. Por el Lema 2, $G$ tiene un ciclo
de longitud $2\tau-1$, que contiene $\tau-1$ aristas disjuntas; así $\tau-1\le\nu<t$ y $\tau=t$. Sea $xy$ una arista del ciclo. El resto del camino de $y$ a $x$ tiene $2t-3$ vértices que
alternan de lado respecto de $xy$: hay $t-1$ a un lado y $t-2$ al otro. Luego las $2t-1$ aristas del ciclo son los $2t-1$ pares $u_iu_{i+t-1}$. $\square$

**Proposición 1.** Sea $X$ un conjunto GP de 18 puntos con a lo sumo 8 distancias. Entonces $X$ contiene uno de estos subconjuntos:
- **(a)** 7 puntos con a lo sumo 6 distancias;
- **(b14)**, **(b13)** una 14-corona o una 13-corona, con a lo sumo 8 distancias;
- **(b12)**, **(b11)** una 12-corona o una 11-corona, con a lo sumo 7 distancias.

*Prueba.* Si $\tau(G(X))\ge7$, el Lema 3 da (b14) o (b13). Si no, al quitar un recubrimiento quedan 12 puntos o más, $X'$, sin la distancia máxima de $X$: a lo sumo 7 distancias. Si $\tau(G(X'))\ge6$, el Lema 3 da (b12) o (b11).
Si no, al quitar otro recubrimiento quedan al menos $18-6-5=7$ puntos con a lo sumo 6 distancias. $\square$

Para 16 puntos y 7 distancias basta un paso: o hay una 12-corona o una 11-corona, o quedan al menos $16-5=11$ puntos con a lo sumo 6 distancias, y se está en (a).

## 2. Coronas: tablas de rangos

Demos rango $s$ a la distancia máxima de una $N$-corona con a lo sumo $s$ distancias, $s-1$ a la siguiente, etc. Sea $g$ la distancia cíclica entre $i$ y $j$ ($1\le g\le r$).

**Lema 4.** Al alejar $u_j$ de $u_i$ un paso, $|u_iu_j|$ crece estrictamente, siempre que la nueva distancia cíclica sea $\le r$ si $N$ es impar, o $\le r-1$ si $N$ es par.

*Prueba.* Comparemos $|u_0u_j|$ con $|u_0u_{j+1}|$. El punto $w=u_{j+1+r}$ cumple $|wu_{j+1}|=D\ge|wu_j|$, así que no está estrictamente del lado de $u_{j+1}$ de la mediatriz $m$ de $u_ju_{j+1}$. La recta $m$ corta el lado $u_ju_{j+1}$ del
polígono y otro punto del borde, situado entre $u_{j+1}$ y $w$. Los vértices estrictamente posteriores a $w$, hasta $u_j$, están estrictamente del lado de $u_j$. Uno de ellos es $u_0$ si $j+1+r<N$, es decir, $j+1\le r$ para $N$ impar y $j+1\le r-1$ para $N$ par. $\square$

Por tanto el rango de $|u_iu_j|$ es $s$ si $g=r$, y en otro caso está entre $g$ y $g+e$, con $e=s-r$ ($N$ impar) o $e=s-r+1$ ($N$ par). **En los cuatro casos $e=2$.** Hay pocas tablas de rangos para 7 vértices consecutivos:

| Caso | (b11) | (b12) | (b13) | (b14) |
|---|---|---|---|---|
| Tablas | 36 893 | 40 469 | 40 469 | 40 898 |

Cada tabla fija el patrón (qué distancias son iguales) de los 7 puntos. Si tiene a lo sumo 6 distancias, es el caso (a). Si no se decide, se añade el siguiente vértice de la corona, con todos sus rangos posibles.

## 3. Patrones: qué conjuntos hay

Un *patrón* es una coloración de los pares de $n$ puntos con $k$ colores; el color $c$ tiene una incógnita $x_c$, la distancia al cuadrado.
Primero se descartan los patrones que incumplen reglas de incidencia (dos circunferencias se cortan en a lo sumo 2 puntos; una mediatriz contiene a lo sumo 2; no hay 4 puntos equidistantes) o contienen un patrón ya descartado.

**Ecuaciones.** Los menores $3\times3$ de la matriz de Gram son formas cúbicas en $x_0,\dots,x_{k-1}$ que se anulan en todo conjunto plano del patrón. Hay formas que **no** se anulan: $x_a$, $x_a-x_b$ y $16\,\text{área}^2$ de cada triángulo.
Si $\ell h\in I$ con $\ell$ no nula, $h$ también se anula y se añade al ideal $I$ (saturación).

**Refutaciones.** Un patrón no tiene ningún conjunto si ocurre una de estas cosas:
- *Rango:* las ecuaciones generan todos los monomios de algún grado. Se comprueba módulo un primo, y es válido porque el rango módulo $p$ no supera al rango sobre $\mathbb Q$.
- *Certificado:* un producto $L$ de formas no nulas cumple $L\cdot R_e\subset I$, con $R_e$ todos los monomios de grado $e$. Se comprueba sobre una base exacta del dual de $I_d$: vectores enteros que se anulan en todos los generadores por monomios, y que son tantos
  como permite el rango módulo $p$. Todo en enteros de 128 bits con control de desbordamiento.

**Soluciones.** Si el ideal tiene finitas soluciones, cada una da una solución de un problema de autovalores $y(P-tQ)=0$ construido con el dual. Tras un cambio de base aproximado, $P$ es casi diagonal y $Q$ casi la identidad. Mirando la coordenada mayor de $y$, los
discos de Gershgorin encierran $t$, después $y$, y después cada $x_c$. No se pierde ninguna solución, porque el cambio de base solo tiene que ser invertible, y la dominancia diagonal lo garantiza. Cuando los autovalores están demasiado juntos se usa subdivisión con Newton de intervalos.

**Clasificación con a lo sumo 6 distancias** (los que quedan contienen todos los realizables, y quizá alguno que no lo es):

| Puntos | Candidatos | Refutados por rango | Refutados por certificado | Quedan |
|---|---|---|---|---|
| 5 | 1150 | 356 (rango o saturación) | | 794 |
| 6 | 375 037 | 234 065 | 126 232 | 14 740 |
| 7 | 7337 | 5189 | 216 | **1932** |

## 4. Extensión hasta 18 puntos

Sea $S=\{p_1,\dots,p_n\}\subset X$ una semilla con $k$ distancias, conocida salvo un error de intervalo, y $b=8-k$ el número de distancias nuevas que pueden aparecer. Siempre $n\ge b+2$.

**Lema 5 (candidatos).** Cada $q\in X\setminus S$ es
1. un corte de dos circunferencias con centro en $S$ y radio una distancia de $S$; o
2. un corte de una de esas circunferencias con la mediatriz de un par de $S$; o
3. el circuncentro de tres puntos de $S$; o
4. si $n\le2b$, el corte de dos mediatrices distintas de pares disjuntos de $S$, o un punto de un eje común a $n-b$ o más pares disjuntos de $S$. Cada eje contiene a lo sumo 2 puntos de $X$.

*Prueba.* Según cuántas distancias de $q$ a $S$ sean antiguas: si dos o más, (1). Si una, las otras $n-1>b$ usan a lo sumo $b$ valores y dos coinciden: (2). Si ninguna y un valor se repite tres veces, (3). Si ninguna y no hay valores triples, $n\le2b$ y hay al
menos $n-b\ge2$ pares disjuntos equidistantes de $q$: (4). $\square$

Los ejes se reconocen por el patrón: $p_i,p_j$ y $p_s,p_t$ solo pueden tener la misma mediatriz si $|p_ip_s|=|p_jp_t|$ y $|p_ip_t|=|p_jp_s|$. En ese caso, intercambiar $p_i\leftrightarrow p_j$ y $p_s\leftrightarrow p_t$ es una isometría:
una reflexión (hay eje común) o una media vuelta, y entonces las mediatrices se cortan en el punto medio de $p_ip_j$, que no puede estar en $X$ porque sería colineal con ellos. Si hay varios ejes, se suman los puntos que admite cada uno, y dos ejes solo se
identifican cuando los puntos medios de los pares son distintos, lo que descarta la media vuelta.

Los candidatos cuyas cajas se solapan se unen en *cúmulos*. Se descarta el cúmulo que ve $S$ con más de $b$ distancias
seguro nuevas (número de intervalos disjuntos entre sí y de las distancias antiguas).

**Lema 6 (cúmulos sobre un punto $p$ de $S$).** Si la caja es pequeña y $n-2>2(b-1)$, no contiene ningún otro punto $q$ de $X$.

*Prueba.* $|qp|$ es menor que todas las demás distancias, luego nueva. Para $p_j\ne p$, $|qp_j|$ es igual a $|pp_j|$ o nueva. Lo primero ocurre para a lo sumo un $j$: con dos, $q$ sería el simétrico de $p$ respecto de $p_ip_j$, que está lejos. Un mismo valor nuevo no se repite tres
veces: $q$ sería el circuncentro de tres puntos $p_j$. Las distancias de $p$ a esos tres puntos son antiguas y difieren entre sí en menos que la separación entre distancias antiguas, luego son iguales, $p$ es también el circuncentro y $q=p$. Así hay al menos $1+\frac{n-2}2$ distancias nuevas, y $n-2\le2(b-1)$. $\square$

**Un punto por cúmulo.** Se buscan conjuntos de cúmulos que junto con $S$ (y los posibles puntos de los ejes) lleguen a 18, con a lo sumo $b$ distancias nuevas en total. De nuevo se cuentan solo intervalos disjuntos, que es una cota inferior.

**Dos puntos $q,q'$ en un cúmulo.** Sea $t\ge1$ el número de distancias dentro de los cúmulos. Son nuevas y menores que todas las demás; un cúmulo tiene a lo sumo $g(t)=2t+1$ puntos si $t\le4$. A lo sumo dos puntos $r\in X$ equidistan de $q$ y $q'$. Para los demás,
$|qr|\ne|q'r|$ están en un mismo intervalo que toca a lo sumo una distancia antigua, luego una de las dos es nueva. Al quitar dos puntos de $S$, los intervalos hacia los demás forman grupos disjuntos: uno que toca una distancia antigua cuesta al menos una nueva, y uno que no, dos.
Sea $c$ el coste total y $m$ el número de grupos del primer tipo.
- Si $c+t>b$ para toda elección de los dos puntos quitados, el cúmulo tiene un solo punto. Si no, puede tener hasta $2t+1$.
- *Presupuesto reducido.* Llamemos $\omega$ a la mayor anchura de un intervalo entre cajas. En un grupo que toca una distancia antigua $y$ hay una distancia nueva a menos de $\omega$ de $y$. Todo intervalo que la contenga está a menos de $\omega$ de $y$. Por tanto, las distancias nuevas de los
  intervalos que están *más lejos* de toda distancia antigua son otras: quedan a lo sumo $b-t-m$ para ellas, y solo esos intervalos se cuentan en la búsqueda.
- *Excepciones.* Si $c+t=b$, todas las distancias nuevas están ya localizadas: $t$ dentro de los cúmulos y $c$ dentro de los grupos. Cada $r\in X$ que no equidista de $q$ y $q'$ tiene una distancia nueva a uno de ellos, luego se ve desde el cúmulo dentro de un grupo. Solo escapan los que
  equidistan, 2 como mucho. Si algún punto de $S$ queda fuera de los grupos, es uno de ellos.

Se repite la búsqueda con cada cúmulo en el papel de doble, con estas restricciones y con peso $2t+1$ para los cúmulos que pueden tener varios puntos.

Las condiciones de «caja pequeña» se comprueban con intervalos. Si fallan, el patrón queda sin decidir.

**Patrones sin decidir** (con infinitas soluciones, o cuya extensión no se descarta). En (b), se añade otro vértice de la corona. En (a) se procede así:
1. Se añade un octavo punto con todas las distancias posibles que respetan las reglas de incidencia y la lista de patrones: 1 357 602 formas. Si la semilla tiene finitas soluciones, sus coordenadas son conocidas salvo un intervalo, y se eliminan las formas incompatibles con todas ellas
   (el punto está determinado por dos de sus distancias, o por una distancia y una mediatriz, o por dos mediatrices, y las demás tienen que cuadrar). Quedan 666 319, y se decide cada una.
2. Todo punto de $X$ fuera de la semilla tiene una de las posiciones aún sin decidir para esa semilla. Los patrones de 9, 10, … puntos se forman combinando solo esas posiciones, con el mismo filtro. A partir de 10 puntos se exige además que cada pareja de puntos añadidos forme con la semilla un patrón de 9 puntos sin decidir.
3. Se repite hasta que no queda ninguno.

## 5. Resultado

| Caso | Puntos | Patrones | Sin conjuntos | Finitos, no extendibles a 18 | Sin decidir |
|---|---|---|---|---|---|
| (a) | 7 | 1932 | 0 | 1847 | 85 |
|  | 8 | 666 319 | 656 699 | 9029 | 591 |
|  | 9 | 17 531 | 15 290 | 1693 | 548 |
|  | 10 | 249 | 19 | 17 | 213 |
|  | 11 | 40 | 0 | 0 | 40 |
|  | 12 | 8 | 0 | 0 | 8 |
|  | 13 | 0 | 0 | 0 | **0** |
| (b11) | 7 | 6993 | 6911 | 74 | 8 |
|  | 8 | 3 | 3 | 0 | **0** |
| (b12) | 7 | 7341 | 7232 | 94 | 15 |
|  | 8 | 49 | 27 | 22 | **0** |
| (b13) | 7 | 12 109 | 11 835 | 164 | 110 |
|  | 8 | 859 | 831 | 28 | **0** |
| (b14) | 7 | 12 109 | 11 835 | 164 | 110 |
|  | 8 | 933 | 883 | 44 | 6 |
|  | 9 | 64 | 48 | 16 | **0** |

(Las filas de un mismo caso son refinamientos: los patrones sin decidir de una fila se amplían con un punto más en la siguiente.)

Con 16 puntos y 7 distancias, los casos (a), (b11) y (b12) también quedan decididos, en menos de un minuto.

En los cinco casos no queda ningún patrón, y eso prueba el teorema. Registro completo: `results/n18_proof_log.txt`. $\square$

## 6. Comprobaciones

- **Control positivo** (`n18_proof control`). En nueve conjuntos conocidos con a lo sumo 8 distancias (polígonos regulares de 12 a 17 vértices, con y sin centro, y otros), ninguno de sus subconjuntos de 7 puntos con a lo sumo 6 distancias se refuta ni se declara no extendible hasta el tamaño del conjunto.
- **Control de toda la cadena.** Con 15 puntos y 7 distancias el caso (a) **no** debe cerrarse, por el 15-gono regular. Los patrones que quedan sin decidir con 10, 11, 12, 13 y 14 puntos son 56, 70, 56, 28 y 8 (más uno flexible con 10): exactamente $\binom83,\dots,\binom87$, las formas de
  completar 7 vértices consecutivos del 15-gono con los otros 8.
  Con 14 puntos y 7 distancias quedan 28 patrones de 14 puntos. Un recuento aparte en Python da exactamente $8+5+15=28$ formas de completar una semilla hasta el 15-gono menos un vértice, el 14-gono y el 13-gono con su centro.
  Es decir, el programa conserva los conjuntos que existen y nada más.
- **Python independiente** (`scripts/verify_n18_general.py`, sin código común con Rust):
  - el Lema 2 en los 5684 grafos de diámetros con hasta 10 vértices;
  - las cuatro cantidades de tablas de rangos de §2, con otra recursión;
  - los patrones de 5 puntos, a partir de todas las particiones de los 10 pares: salen 1015 candidatos (Rust parte de 1150 porque aplica las reglas de incidencia solo a ternas con el último punto), y los 221 que no están en la lista certificada se refutan de nuevo, módulo otro primo;
  - los subconjuntos de 7 puntos de doce conjuntos conocidos (polígonos, retículos triangular y cuadrado…) están en la lista certificada;
  - en el registro, los recuentos cuadran, todos los casos terminan decididos y los dos controles de toda la cadena dan los números esperados.
- **Revisión del código y de la nota** por un segundo agente de IA, sin acceso al razonamiento previo y con el encargo de buscar huecos. No encontró ninguno que dejara escapar un contraejemplo. Sus pruebas: 260 000 comparaciones del Lema 4 en coronas al azar, 13 806 extensiones reales a 8 puntos (todas generadas) y unos 2 millones de conjuntos con puntos
  casi coincidentes, sin ninguna exclusión errónea. No sustituye a una revisión humana.
- **Búsqueda numérica previa** (`seed_search.rs`, `results/seed_search_log.txt`): otro programa, con punto flotante y arranques aleatorios, encontró 788, 13 863 y 1730 patrones realizables de 5, 6 y 7 puntos. Todos están en las listas certificadas (794, 14 740 y 1932), y ninguna semilla se extendía a 18 puntos.

**Qué hay que creer.** El programa (unas 2000 líneas de Rust), el compilador y la aritmética IEEE-754 de doble precisión. La comprobación en Python cubre las piezas, no repite la extensión de §4 ni todas las refutaciones. Una segunda implementación completa, o una revisión externa, sería el
siguiente paso natural antes de citar el resultado como definitivo.

## 7. Qué falta para $n\ge20$

El mismo esquema para $n=20$ y 9 distancias: sin coronas de 13 a 16 puntos, quitar dos recubrimientos deja $20-7-6=7$ puntos con a lo sumo **7** distancias, no 6. Habría que clasificar esos patrones, que son muchos más. Este método no da nada para $n$ general.

**Nota.** [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) resuelve $20\le n\le25$ con cadenas más largas, que llegan a 6 puntos con a lo sumo 7 distancias.

## 8. Reproducir

```powershell
cd rust
$env:RUSTFLAGS="-C target-cpu=native"; $env:CARGO_PROFILE_RELEASE_OVERFLOW_CHECKS="true"
cargo build --release --locked --bin n18_proof
.\target\release\n18_proof.exe 18 8 a b11 b12 b13 b14 --threads 12
.\target\release\n18_proof.exe 16 7 a b11 b12 --threads 12
.\target\release\n18_proof.exe control
.\target\release\n18_proof.exe 15 7 a; .\target\release\n18_proof.exe 14 7 a   # controles: deben acabar en OPEN
cd ..; python scripts\verify_n18_general.py
```

La primera orden tarda unos 30 minutos con 12 hilos (18 de ellos en el caso (a)); la segunda, un minuto más la clasificación (3 minutos); Python, menos de un minuto.
