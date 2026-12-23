# Conjuntos con muchos puntos en un círculo — Erdős #1082

Fecha: 2026-12-22.

> **Teorema 1.** Sea $P$ un conjunto de $n$ puntos del plano. Si algún círculo contiene al menos $\tfrac52\,n^{7/8}$ puntos de $P$, entonces $P$ determina al menos $\lfloor n/2\rfloor$ distancias. Vale para todo $n$, y se permiten tres puntos colineales.

> **Teorema 2.** Lo mismo si algún círculo contiene al menos $cn$ puntos y $n\ge n_0(c)$:
>
> | $c$ | $1/2$ | $2/5$ | $1/3$ | $1/4$ | $1/5$ | $1/10$ |
> |---|---|---|---|---|---|---|
> | $n_0(c)$ | $4\cdot10^4$ | $5\cdot10^5$ | $2\cdot10^6$ | $3\cdot10^7$ | $2\cdot10^8$ | $5\cdot10^{10}$ |

Dicho al revés: en un contraejemplo a Q1, **todo** círculo tiene menos de $\tfrac52n^{7/8}$ puntos.

**La conjetura general sigue abierta.** Un contraejemplo no tiene por qué tener muchos puntos en un círculo. Además, el Teorema 1 no dice nada para $n<(5/2)^8\approx1526$, donde $\tfrac52n^{7/8}>n$. En particular no ayuda con $n=26$.

**Qué es nuevo y qué no.** El método y el exponente $7/8$ **no** son nuestros. Son de Puniru ([`orbitcircle.tex`](https://github.com/Puniru01/erdos-1082-note/blob/main/papers/05_orbits/orbitcircle.tex), 2026, sin revisar), que sigue a [Yu](https://zenodo.org/records/24730456). Su teorema con $k\le(1-c)n$ pide $7c^{-3/8}n^{7/8}$ puntos, es decir, unos $9.08\,n^{7/8}$ cuando $k<n/2$.
Aquí solo mejoran las constantes:

| | Puniru | Aquí |
|---|---|---|
| Puntos que hacen falta | $9.08\,n^{7/8}$ | $2.5\,n^{7/8}$ |
| Primer $n$ para el que dice algo | $\approx4.6\cdot10^7$ | $\approx1.5\cdot10^3$ |
| Círculo con la mitad de los puntos | $n\gtrsim1.2\cdot10^{10}$ | $n\ge4\cdot10^4$ |

La mejora sale de usar la constante de Ackerman en el lema de cruces, pasada al toro con recubrimientos (§3), y de tener en cuenta el tamaño real de los círculos (§4).
Puniru también tiene, para todo $n$, el caso de un círculo con más puntos que distancias. Aquí no se usa.

| Pieza | Rigor |
|---|---|
| §1–§3 y el resto de §5 | Prueba escrita. Usa el lema de cruces de [Ackerman](https://arxiv.org/abs/1509.01932) (publicado) |
| §4, la parte $x\ge1/10$ de §5 y las constantes $2.53$ y $0.86$ | Computador: desigualdades en una variable, por cajas, en coma flotante con margen relativo $10^{-6}$ |
| Revisión | Un segundo agente de IA la rehízo paso a paso y no encontró fallos graves; sus correcciones están incluidas. Ninguna persona externa la ha revisado, y no está en Lean |

---

## 1. Preparación

Sea $k$ el número de distancias y supongamos $k<\lfloor n/2\rfloor$, o sea $2k+2\le n$. Pongamos $q=n-1$, así que $2k+1\le q$. Sea $O$ el centro del círculo rico.
Los puntos de $P\setminus\{O\}$ se reparten en $R$ círculos de centro $O$, con $t_1\ge t_2\ge\dots\ge t_R$ puntos y radios $r_i$, y $\sum t_i\ge q$. Escribimos $x_i=t_i/q$, de modo que $\sum x_i\ge1$.

**$R\ge2$.** Si $R=1$, sea $U$ el conjunto de los $N\ge n-1$ ángulos. Cada distancia da a lo sumo dos diferencias $\pm\delta\ne0$, así que $N\le|U-U|\le2k+1\le n-1$. Entonces hay igualdad en todo: $N=n-1$ es impar, $O\in P$ y $U$ es un polígono regular de $N$ lados.
El radio también es una distancia, y tiene que ser una de las cuerdas porque las $k=(N-1)/2$ cuerdas ya son todas. Eso exige $6\mid N$, contradicción.

**Tablas.** Una *tabla* $j\to i$ se obtiene al elegir un punto del círculo $j$ y anotar sus distancias a los puntos del círculo $i$ (sin contar la distancia $0$ si $i=j$). Tiene $t_i$ entradas, o $t_i-1$ si $i=j$, y cada distancia sale a lo sumo dos veces.
Usaremos tablas con pares de radios $\{r_i,r_j\}$ distintos. Para dos tablas, una *marca* es un par formado por una entrada de cada una con la misma distancia.

**Lema 1** (Puniru). Si las tablas tienen $S$ entradas en total y hay $M$ marcas, sumando sobre todos los pares de tablas, entonces $2k\ge S-M/2$.

*Prueba.* Fijada una distancia, sean $h_\rho\le2$ sus apariciones en cada tabla, $h=\sum h_\rho$ y $p=\sum_{\rho<\sigma}h_\rho h_\sigma$. Basta ver que $h-2\le p/2$. Para $h\le2$ es claro y para $h=3$ se tiene $p\ge2$. Para $h\ge4$, $p=\frac12(h^2-\sum h_\rho^2)\ge\frac12h(h-2)\ge2(h-2)$. $\square$

## 2. Las curvas

Sean dos tablas con círculos de llegada de tamaños $u,v$, y ángulos $U,V$. Una marca es un punto $(x,y)$, donde $x,y$ son los ángulos relativos de los dos puntos de llegada. Está en la curva del toro
$$\Gamma:\ \cos y=A+B\cos x,\qquad B>0,\ (A,B)\ne(0,1).$$
Se tiene $A=0$ justo cuando las dos sumas de cuadrados de radios coinciden. Marcas distintas son puntos distintos.

**Dos trasladadas de $\Gamma$ se cortan a lo sumo 4 veces**, salvo si $A=0$ y la traslación es $(\pi,\pi)$, que da la misma curva (Puniru). Con los desplazamientos en $\pm(\alpha,\beta)$, sumar y restar las ecuaciones da
$$(\cos\beta\cos y,\ \sin\beta\sin y)=(A+B\cos\alpha\cos x,\ B\sin\alpha\sin x).$$
Son dos elipses distintas, que se cortan a lo sumo en 4 puntos. Si alguna degenera en un segmento también salen a lo sumo 4:

- si $\sin\beta=0$, entonces $\sin\alpha\ne0$ y $\sin x=0$: 2 valores de $x$, y a lo sumo 2 de $y$ para cada uno. Si $\sin\alpha=0$ es igual, con $x,y$ cambiados;
- si $\cos\beta=0$ y $\cos\alpha\ne0$, está fijado $\cos x$, y cada $x$ fija $\sin y$: a lo sumo $2\cdot2$. Si $\cos\alpha=0$ y $\cos\beta\ne0$ es igual;
- si $\cos\alpha=\cos\beta=0$, no hay soluciones salvo que $A=0$, que es la excepción del enunciado.

## 3. Número de marcas

**Lema de cruces en el toro.** Un multigrafo sin lazos dibujado en el toro, con $W$ vértices, $E$ aristas, multiplicidad $\le\mu$ y $E\ge6.95\,\mu W$, tiene al menos $E^3/(29\mu W^2)$ cruces.

*Prueba.* En el plano y para grafos simples es el Teorema 6 de Ackerman. Su prueba da $\mathrm{cr}\ge5m/p^2-\frac{139}6w/p^3$ para todo $0<p\le1$, que es lineal en $m$. Para multiplicidad $\mu$, de cada haz de $j$ aristas paralelas se elige una con probabilidad $j/\mu$ y se toman esperanzas: las aristas se dividen por $\mu$ y los cruces por $\mu^2$.
Para el toro se toma su recubrimiento de $T\times T$ hojas y se corta por dos rectas genéricas. Queda un dibujo plano con $T^2W$ vértices, $T^2E-O(T)$ aristas y a lo sumo $T^2X$ cruces. Se divide por $T^2$ y se hace $T\to\infty$. $\square$

**Lema 2.** Sea $L=uv\ge9.7\,q$. El número de marcas entre las dos tablas es a lo sumo
$$(232\,q^4/L)^{1/3}+8\quad(A\ne0),\qquad 2\,(58\,q^4/L)^{1/3}+2\quad(A=0).$$

*Prueba.* Trasladamos $\Gamma$ por $(-u',-v')$ para cada $u'\in U$, $v'\in V$. Son $L$ curvas, y todas las marcas trasladadas caen en una misma rejilla, trasladada de $(U-U)\times(V-V)$, con $W\le(2k+1)^2\le q^2$ puntos.

*Caso $A\ne0$.* A lo sumo 4 marcas tienen un ángulo $0$ o $\pi$: el intervalo permitido de $\cos x$ tiene dos extremos, y cada uno da a lo sumo dos. Sin esos puntos, $\Gamma$ son a lo sumo 4 arcos simples abiertos. En cada arco trasladado unimos los puntos consecutivos de la rejilla. Si hay $s$ marcas, $E\ge(s-8)L$.
Por dos puntos distintos pasan a lo sumo 4 trasladadas (otra vez por §2), luego $\mu=4$. Hay a lo sumo $4\binom L2\le2L^2$ cruces. El lema de cruces da $(s-8)^3\le29\cdot4\cdot2\,W^2/L$, o bien $s-8\le27.8\,W/L$. Lo segundo es más pequeño que la cota del enunciado cuando $L\ge9.7q$.

*Caso $A=0$.* Cambiando los ejes, $0<B<1$. $\Gamma$ son dos gráficas disjuntas que se intercambian al trasladar por $(\pi,\pi)$. Por esa simetría, cada una corta a sus trasladadas a lo sumo 2 veces. Para una sola gráfica con $s_0$ marcas: $E\ge(s_0-1)L$, $\mu=2$ y a lo sumo $L^2$ cruces, luego $(s_0-1)^3\le58\,W^2/L$. Se suman las dos. $\square$

## 4. Teorema 2

Tomamos $m_1\le R$ tablas $j\to1$ y $m_2\le R-1$ tablas $j\to2$ con $j\ge2$. Todos los pares de radios son distintos y se pierden a lo sumo 2 entradas. Como $2k\le q-1$, los Lemas 1 y 2 dan
$$q\,(m_1x_1+m_2x_2-1)\ \le\ 1+\sum_{\text{pares}}\Big(4+\tfrac12\,(232)^{1/3}\kappa\,q^{2/3}(x_ax_b)^{-1/3}\Big),\tag{1}$$
donde $x_a,x_b$ son los tamaños de los círculos de llegada. Se tiene $\kappa=1$, salvo en los pares con sumas de cuadrados iguales, donde $\kappa=2\,(58/232)^{1/3}=2^{1/3}$. Esos pares tienen llegadas distintas, y hay a lo sumo $\min(m_1,m_2)$. Para usar el Lema 2 hace falta además $x_ax_b\,q\ge9.7$ en todos los pares; el programa también lo comprueba.

Si (1) falla para algún $(m_1,m_2)$, no hay contraejemplo. Que (1) falle, y que se cumpla $x_ax_b\,q\ge9.7$, se conserva al crecer $q$, $x_1$ o $x_2$. Además $x_2\ge(1-x_1)/(R-1)$ y $R\ge1/x_1$. Por tanto basta comprobar $q=n_0-1$ con $x_1$ en cajas de ancho $10^{-3}$ y $R$ entre $\lceil1/x_1\rceil$ y 15 más. Para $R$ mayor se usan solo tablas al círculo 1.
Lo hace `thresholds()` en [`scripts/verify_rich_circle.py`](scripts/verify_rich_circle.py). $\square$

## 5. Teorema 1

Ahora $x=x_1\ge\frac52n^{7/8}/(n-1)\ge\frac52q^{-1/8}$.

**$x\ge1/10$.** Se repite §4 en cada caja $[x,y]$ con $q=(5/(2y))^8$, que es el menor valor posible (`uniform()`).

**$x<1/10$.** Sea $X=1/x>10$. Se cumple $X\le\frac25q^{1/8}$ y $q>25^8$. Damos peso $1$ a cada tabla al círculo 1, y $y_2^{-1/3}$ a cada tabla al círculo 2, con $y_2=t_2/t_1$. Existen tablas con al menos $(2-x)q$ puntos de llegada y peso total $w\le2.53X$:

- Si $R\ge2X$, se toman $\lceil2X\rceil\le2.1X$ tablas al círculo 1.
- Si $R<2X$, se toman las $R$ tablas al círculo 1 y $\min(R-1,\lceil(2X-R)/y_2\rceil)$ al círculo 2. Si se usan todas, las llegadas suman al menos $R+(X-1)\ge2X-1$ en unidades de $t_1$. Como $1/y_2\le(R-1)/(X-1)$, con $\rho=R/X\in[1,2]$ y $\rho'=\rho+(\rho-1)/9$ el peso cumple
$$w/X\le\rho+\big((2-\rho)\rho'+\tfrac1{10}\big)\rho'^{1/3}<2.53 .$$

La suma de $\kappa w_aw_b$ sobre los pares es a lo sumo $w^2/2$. En efecto, cada tabla está en a lo sumo un par con $\kappa\ne1$, y el exceso $0.26\,w_aw_b$ cabe en los cuadrados $\frac12\sum w_a^2$ que sobran. La condición $L\ge9.7q$ se cumple porque $y_2\ge9/19$. Entonces el lado derecho de (1) es a lo sumo
$$1+2w^2+\tfrac14(232)^{1/3}w^2X^{2/3}q^{2/3}\ \le\ 1+2.1\,q^{1/4}+0.86\,q\ <\ 0.9\,q ,$$
y el izquierdo es al menos $(1-x)q>0.9q$. Contradicción. $\square$

## 6. Comprobaciones

`python scripts/verify_rich_circle.py` tarda unos segundos. Además de las cuentas de §4 y §5 prueba:

- el Lema 1 y la cota del Lema 2 en 400 conjuntos sobre círculos de $\mathbb Z^2$, con enteros. Para el Lema 2 es una prueba débil: las marcas no pasan del 1 % de la cota;
- los «a lo sumo 4» de §2 y §3 en 1500 curvas al azar;
- (1) con tamaños de círculos al azar, sin usar las cajas.

## 7. Límite del método

El exponente $7/8$ sale de la cota del Lema 2, y mejorar constantes no lo cambia. Con estas mismas tablas el coeficiente podría bajar de $2.5$ a algo más de $2$, y $n_0(1/2)$ a unos $3.3\cdot10^4$.
Para bajar el exponente haría falta una cota mejor de las marcas. Si los ángulos son de un polígono regular ya se conoce: hay a lo sumo 44 marcas por par, y bastan $8.3\sqrt n$ puntos (Puniru, con Beukers–Smyth).
