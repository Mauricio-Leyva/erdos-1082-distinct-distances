# $n=18$: un contraejemplo no tiene simetría rotacional — Erdős #1082

Fecha: 2026-12-21.

**Nota (2026-12-22).** `N18_GENERAL_1082.md` demuestra Q1 para $n=18$ y $n=19$ sin suponer simetría. Lo que sigue es anterior e independiente, y clasifica además los conjuntos simétricos con ternas colineales.

**Estado.** #1082 (Q1) sigue **abierto**. Aquí se cierran los dos casos que
`SYMMETRY_THEOREM_1082.md` dejaba pendientes: rotación de orden $2$ y de orden $3$.

> **Teorema.** Sea $P$ un conjunto de 18 puntos del plano con $d(P)\le8$, invariante bajo una rotación de
> orden $2$ o $3$ (su centro no está en $P$, porque $17$ no es múltiplo de $2$ ni de $3$). Entonces $P$ es semejante a uno de dos conjuntos del retículo
> triangular, ambos con distancias$^2$ $\{1,3,4,7,9,12,13,16\}$:
> - $H$: el hexágono de 19 puntos menos su centro (48 ternas colineales; órdenes $2$, $3$ y $6$);
> - $T$: los 18 puntos a distancia$^2$ $\frac13,\frac43,\frac73,\frac{13}3$ del centro de un triángulo del retículo
>   (63 ternas colineales; orden $3$).

> **Corolario.** Si $|P|\in\{18,19\}$, $P$ no tiene tres puntos colineales y $d(P)<\lfloor|P|/2\rfloor$, entonces
> ninguna rotación no trivial deja $P$ invariante.

| Pieza | Rigor |
|---|---|
| Reducción a relaciones lineales y cuadráticas (§1, §3) | Prueba escrita |
| Lema de los dos cúmulos (§2), reglas de los seis puntos y de los polígonos regulares (§4) | Prueba escrita; usa $g(2)=5$ y $g(3)=7$ (Erdős–Fishburn) |
| Enumeración de paletas | Exhaustiva, **aritmética entera exacta** (sin punto flotante) |
| Comprobación independiente | Python, otro método, sin código común (§6) |

No se ha revisado si el resultado está en la literatura, y no está formalizado en Lean.

Notación: $g(d)$ es el máximo de puntos del plano con $d$ distancias; $g(2)=5$, $g(3)=7$. La *paleta*
$d_1<\dots<d_8$ es el conjunto de distancias$^2$; si hay menos de 8 se completa con valores cualesquiera
(menores que el máximo).

---

## 1. Orden 2: nueve pares antipodales

$P=\{\pm z_1,\dots,\pm z_9\}$. El *tamaño* de un par es $S_w=4|w|^2$, que está en la paleta. Para dos pares, con
$a=|w-v|^2$ y $b=|w+v|^2$,
$$2(a+b)=S_w+S_v,\qquad 4\,w\cdot v=b-a. \tag{1}$$
La máxima distancia es un diámetro: $d_8=S_z$ con $z$ de norma máxima. Tres vectores del plano tienen
determinante de Gram nulo; con (1), eso es una **cúbica** en la paleta.

**Etapa 1 (lineal).** Sea $m_i$ el número de pares de tamaño $d_i$. Fijado $w$, cada solución $\{a,b\}$ de (1) da a lo
sumo 2 pares de tamaño dado (reflejados en la recta $Ow$), y solo 1 si $a=b$. Por tanto un par de tamaño $d_i$
necesita soluciones de peso total $\ge m_j$ hacia el tamaño $d_j$ ($\ge m_i-1$ si $j=i$). Se recorren todos los
$(m_i)$ y se ramifica sobre las relaciones (1) hasta que los conteos se cumplen idénticamente. Los conjuntos
de paletas que quedan son conos poliédricos racionales (*flats*), guardados por sus rayos extremos en las
coordenadas $g_i=d_i-d_{i-1}\ge0$. Una relación tiene solución con todos los $g_i>0$ en un flat si y solo si es
idénticamente nula en él o toma los dos signos en sus rayos: el corte es exacto.
Resultan 9763 puntos, 6844 rectas y 999 planos (dimensión proyectiva).

**Etapa 2 (cúbica).** Una paleta $p$ de un flat $V$ cumple alguna relación (1) que no vale en todo $V$, y entonces
está en una sección de dimensión menor (se generan todas), o solo cumple las que valen en $V$. En el segundo caso
hay finitos candidatos para cada par, vistos desde el par exterior $z$, y dos candidatos son compatibles solo si
se anula una de sus cúbicas y $S_z(4w\cdot v)-(4z\cdot w)(4z\cdot v)$ tiene el signo correcto. Se subdivide $V$ en
símplices: si los coeficientes de Bernstein de una forma tienen un solo signo, no se anula en la celda. La celda se descarta
cuando no queda un conjunto de 8 candidatos compatibles dos a dos, o por el lema de §2. En las rectas, un cero en el extremo
no cuenta, porque el extremo no es una paleta. En los flats de dimensión 0 la paleta es entera y la búsqueda es exacta.

**Resultado** (`rust/src/bin/central_symmetry.rs`, 15 s): **0 celdas sin decidir**; de 127 004 paletas explícitas solo
una admite 9 pares, $\{1,3,4,7,9,12,13,16\}$, y de una única forma: $H$. $\square$

## 2. Lema de los dos cúmulos

Cerca de paletas degeneradas $(0,\dots,0,1,\dots,1)$ la subdivisión no termina. Ese caso se excluye a mano.

> **Lema.** Sea $P$ como en §1. No puede ocurrir que, eligiendo en cada par el representante más cercano a $z$, todos
> cumplan $|w-z|^2\le\sigma$ con $36\sigma<d_8$.

*Prueba.* Sea $A$ el conjunto de los 9 representantes, $P=A\cup-A$. Como $2|z|>6\sqrt\sigma$, para $w,v\in A$ se tiene
$|w-v|\le2\sqrt\sigma$ y $|w+v|>4\sqrt\sigma$. La paleta se parte en $j$ valores *chicos* (los de $A$) y $L$ *grandes*
$L_1<\dots<L_L$, con $j+L\le8$; los tamaños son grandes. Visto desde $O$, $A$ cabe en un ángulo $<45°$.

*Círculos.* Si $m$ puntos de $A$ están en el círculo de tamaño $L_i$, desde un extremo del arco se ven $m-1$
distancias $a$ distintas, y $b=L_i-a$ son grandes y menores que $L_i$. Luego $m\le i$, y $9\le1+\dots+L$ da $L\ge4$.
Como $g(3)=7<9$, $j\ge4$. Así $j=L=4$ y los círculos tienen $(m_1,\dots,m_4)$ igual a
$(0,2,3,4)$, $(1,1,3,4)$, $(1,2,2,4)$ o $(1,2,3,3)$.

*Caso $m_4=4$.* Desde cada extremo del arco se ven los tres valores $L_3,L_2,L_1$; comparando ambos extremos, los
cuatro puntos están igualmente espaciados, con ángulo $2s$, $6s<90°$. Con $A_i=\operatorname{sen}^2(is)$ (y $L_4=1$), los chicos
incluyen $A_1<A_2<A_3$ y $L_{4-i}=1-A_i$. Dos puntos en el círculo $L_3$ dan un chico $L_3-L_2=A_2-A_1=:U$ o
$L_3-L_1=A_3-A_1=:V$, y tres puntos dan ambos; dos puntos en el círculo $L_2$ dan $L_2-L_1=A_3-A_2=:W$. Para $0<s<15°$,
$$A_1<U<A_2<W<V<A_3 .$$
($U=\operatorname{sen}3s\operatorname{sen}s$, $V=\operatorname{sen}4s\operatorname{sen}2s$, y con $x=\cos2s$,
$W-A_2=-2(x-1)(x^2-\frac34)>0$.) En los tres casos aparecen dos de $U,V,W$: al menos cinco chicos, contradicción.

*Caso $(1,2,3,3)$.* Los tres puntos del círculo $L_3$ solo ven $L_2,L_1$: están igualmente espaciados con ángulo
$\beta<45°$, y son chicos $X=L_3-L_2=L_3\operatorname{sen}^2\frac\beta2$ e $Y=L_3-L_1=L_3\operatorname{sen}^2\beta$. El
círculo $L_2$ da $L_2-L_1=Y-X$. Además $y:=Y/X=4\cos^2\frac\beta2\in(2+\sqrt2,4)$, así que los cuatro chicos son
$X<Y-X<Y$ y otro más, $T$. Sea $U=L_4-L_3>0$.
- Un extremo del círculo $L_4$ (3 puntos) ve dos valores de $\{U,U+X,U+Y\}$.
- Un punto del círculo $L_4$ ve los 3 del círculo $L_3$, con $2a=L_3+L_4-2b$: dos valores de
  $\{\frac U2,\frac U2+X,\frac U2+Y\}$.

A lo sumo uno de cada pareja es $T$, luego otro está en $\{X,Y-X,Y\}$. Como $U+Y>Y$, eso obliga a
$U/X\in E$ y $U/(2X)\in E$, con $E=\{1,\,y-2,\,y-1,\,y\}$. Para $y\in(2+\sqrt2,4)$ no hay dos elementos de $E$ en razón
$2$. Contradicción. $\square$

---

## 3. Orden 3: seis triángulos concéntricos

$P$ es unión de $\{w,\omega w,\omega^2w\}$, $\omega=e^{2\pi i/3}$. El tamaño $S_w=3|w|^2$ es el lado$^2$. Sean $s\ge t$ los
tamaños de dos triángulos y $a\le b\le c$ las distancias$^2$ de un vértice de uno a los tres del otro. Entonces
$$a+b+c=s+t,\qquad 3(a^2+b^2+c^2)=(s+t)^2+2st,\qquad 3a\le s,\quad b<s,\quad c>t. \tag{2}$$
Si $w$ es el vértice más cercano a $z$, $\bar zw=\frac16\big(s+t-3a\pm(c-b)\sqrt{-3}\big)$ es **lineal** en la paleta. De
$\overline{\bar zw}\cdot\bar zv=|z|^2\,\bar wv$ se sigue que las tres distancias entre los triángulos de $w$ y $v$ son formas
cuadráticas en la paleta divididas por $12S_z$. Todo el problema queda en formas lineales y cuadráticas enteras.

La etapa 1 es como en §1 con la parte lineal de (2) (cada terna da a lo sumo 2 triángulos, 1 si dos valores
coinciden). Un círculo con $m$ triángulos da, desde un vértice, $m-1$ distancias menores que el lado y al menos
$\frac{m-1}2$ mayores; y 18 puntos concíclicos dan 9 distancias. Eso acota los $(m_i)$.

En la etapa 2 cada flat (dimensión $\le4$) se triangula y se subdivide. En cada **cara abierta** de cada celda se decide por
signos qué relaciones pueden cumplirse, si alcanzan los conteos y si hay 5 triángulos compatibles con uno
exterior y entre sí. Lo que queda se resuelve como en §1: secciones por una relación más, o parte genérica. En las
rectas la parte genérica es exacta: la paleta es raíz de una de las cuadráticas binarias, y cada raíz (racional o
cuadrática irracional) se prueba con aritmética exacta.

## 4. Tres reglas

**Seis puntos.** Sea $A$ formado por un vértice de cada triángulo, el más cercano a $z$, y $\sigma$ el mayor $|w-z|^2$. Si
$4\sigma<d_3$, los 6 puntos de $A$ solo pueden tener las distancias $d_1,d_2$, imposible porque $g(2)=5$.

**Polígonos regulares.** Sean $m$ triángulos en un mismo círculo de tamaño $s$, y supongamos que las soluciones de (2)
hacia el propio círculo tienen peso total exactamente $m-1$. Entonces cada triángulo ve a los otros $m-1$ en todas las
posiciones permitidas, que son las mismas para todos. Si $\Theta\subset\mathbb R/120°$ es el conjunto de los ángulos, $\Theta-\theta$ no
depende de $\theta\in\Theta$, luego $\Theta$ es una clase lateral de un subgrupo de orden $m$ y los $3m$ puntos forman un polígono
regular. Para $m=3$ (eneágono, una terna de peso 2) y $m=4$ (dodecágono, una de peso 2 y otra de peso 1), la terna
de peso 2 cumple $\{a,b,c\}/s=\{\frac23(1-\cos\theta)\}$ con $\theta=40°,80°,160°$ o $\theta=30°,90°,150°$ respectivamente. El programa exige
esas razones con cotas racionales de $10^{-7}$ a cada lado.

**Dos eneágonos.** Supongamos dos círculos con 3 triángulos cada uno, con ángulos $\Theta$ y $\Theta'$. Si las soluciones
del primero hacia sí mismo tienen peso 2, $\Theta$ es una clase lateral de $\langle40°\rangle$. Si además las soluciones del primero
hacia el segundo tienen peso total exactamente 3, $\Theta'-\theta$ no depende de $\theta\in\Theta$ y $\Theta'$ es invariante bajo $40°$; lo mismo si
el segundo también tiene peso 2 hacia sí mismo. En ambos casos $P$ son dos eneágonos regulares concéntricos, y $d(P)\ge9$
(`SYMMETRY_THEOREM_1082.md`, §3; `verify_threefold.py` lo recalcula: si no están alineados, un vértice ve 9 distancias al
otro eneágono; si lo están, hay al menos 10).

**Resultado** (`rust/src/bin/threefold_symmetry.rs`): los 910 vectores $(m_i)$ posibles dan 226 000 rectas,
307 000 planos, 44 000 flats de dimensión 3 y 859 de dimensión 4; **0 flats sin decidir**. Solo aparece la paleta
$\{1,3,4,7,9,12,13,16\}$, con $(m_i)=(0,2,0,0,2,2,0,0)$, que es $H$, y $(1,0,1,2,0,0,2,0)$, que es $T$. Unos 10 minutos con
12 hilos. $\square$

---

## 5. Consecuencias

*Prueba del corolario.* Sea $r>1$ el orden del grupo de rotaciones de $P$, $n=|P|$. Se tiene $d(P)\le8$ en ambos casos.
- $n=18$, centro fuera de $P$: $r\mid18$, hay una rotación de orden $2$ o $3$, y $P$ es $H$ o $T$, con ternas colineales.
- $n=18$, centro en $P$: $r=17$, y $d\ge9$ por el Lema 3 de `SYMMETRY_THEOREM_1082.md`.
- $n=19$, centro fuera de $P$: $r=19$ y $P$ es un polígono regular con $d=9$.
- $n=19$, centro en $P$: $r\mid18$. Con orden $2$, $z,O,-z$ son colineales. Con orden $3$, $P\setminus\{O\}$ es $H$ o $T$. $\square$

Así, el grupo de simetría de un contraejemplo con 18 o 19 puntos es trivial o está generado por una reflexión.
Las búsquedas que imponen polígonos concéntricos u órbitas de rotación (`rings`, la parte multiórbita de `sym_hunt`,
`orbit_search`) no pueden encontrarlo.

**Qué falta para $n=18$.**
1. Simetría por una **reflexión**: $2q$ puntos en parejas y a lo sumo 2 sobre el eje. No hay una relación lineal tan fuerte como (1) o (2).
2. Conjuntos **sin simetría**, que es el caso esencial. El método usa que cada órbita ata muchas distancias; sin
   órbitas no hay relaciones lineales entre los valores de la paleta.

## 6. Controles

- Los programas encuentran lo que debe aparecer. Orden 2: hexágono, octágono, decágono y dodecágono regulares (los que tienen paleta
  irracional salen como «sin decidir», nunca se pierden) y las piezas reticulares. Orden 3: hexágono, eneágono, dodecágono y el conjunto
  de 12 puntos con 5 distancias.
- No encuentran nada donde no debe haber nada: 12 puntos con 5 distancias y orden 2; 14 con 6; 16 con 7; 15 con 6 y orden 3.
- `scripts/verify_central.py` y `scripts/verify_threefold.py` enumeran por búsqueda directa los conjuntos simétricos de los retículos
  hasta una cota de diámetro y obtienen exactamente las mismas paletas racionales. El segundo lista además todas las
  configuraciones de orden 3 con la paleta de $H$ y $T$ y cuenta sus ternas colineales.
- Los cómputos de $n=18$ se corrieron con detección de desbordamiento entero activada
  (`CARGO_PROFILE_RELEASE_OVERFLOW_CHECKS=true`); el de orden 2 también sin ella, con idéntico resultado.
- Estos controles no sustituyen a una formalización: la exhaustividad descansa en los dos programas en Rust.

## 7. Reproducir

```powershell
cd rust; cargo build --release --locked
.\target\release\central_symmetry.exe 8 9 8
0..39 | ForEach-Object { .\target\release\threefold_symmetry.exe 8 6 12 40 $_ }
cd ..; python scripts\verify_central.py; python scripts\verify_threefold.py
```

Argumentos: `central_symmetry D PARES HILOS`; `threefold_symmetry D TRIANGULOS HILOS BLOQUES BLOQUE`.
Registros: `results/central_symmetry_log.txt`, `results/threefold_symmetry_log.txt`.
