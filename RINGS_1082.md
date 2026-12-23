# Puntos en pocos círculos — Erdős #1082

Fecha: 2026-12-22. $P$ es un conjunto de $n$ puntos del plano. Aquí se permiten tres puntos colineales.

> **Teorema 1.** Si $P$, quitando quizá un punto $O$, está en a lo sumo $\frac18n^{1/4}$ círculos de centro $O$, entonces $P$ determina al menos $\lfloor n/2\rfloor$ distancias. Vale para todo $n$. Para $n\ge10^9$ bastan $\frac14n^{1/4}$ círculos.

> **Teorema 2.** En un contraejemplo a Q1, para **todo** punto $O$ del plano, los círculos de centro $O$ con al menos $8n^{3/4}$ puntos contienen entre todos menos de $3n^{15/16}$ puntos. (Dice algo desde $n=3^{16}\approx4.3\cdot10^7$.)

> **Teorema 3.** En un contraejemplo a Q1, dos círculos cualesquiera con al menos $4n^{3/4}$ puntos cada uno son **concéntricos**. (Dice algo desde $n\approx4\cdot10^3$.)

> **Corolario.** En un contraejemplo a Q1:
> 1. todos los círculos con al menos $8n^{3/4}$ puntos tienen el mismo centro, y quitando menos de $3n^{15/16}$ puntos no queda ninguno;
> 2. si $n\ge3\cdot10^{12}$, hacen falta más de $\frac1{16}n^{1/4}$ círculos, de centros cualesquiera, para cubrir los puntos.

**La conjetura general sigue abierta.** Un contraejemplo no tiene por qué estar en pocos círculos. El Teorema 1 dice algo solo desde $n=65\,536$, que es cuando $\frac18n^{1/4}$ llega a 2; con más anillos que esos, este método no dice nada.

**Qué aporta.** [`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md) ya resolvía hasta unos $\frac25n^{1/8}$ anillos, porque entonces alguno tiene $\frac52n^{7/8}$ puntos. Aquí el exponente pasa de $1/8$ a $1/4$. Y tras quitar menos de $3n^{15/16}$ puntos, los círculos permitidos bajan de $n^{7/8}$ a $n^{3/4}$. Un solo círculo con $n^{0.8}$ puntos sigue sin excluirse.

**Qué es nuevo y qué no.** El método es conocido: contar pares de segmentos iguales y acotarlos con incidencias entre puntos y curvas. El Teorema 3, con una constante sin calcular en lugar de 4, es consecuencia inmediata de [Pach y de Zeeuw](https://arxiv.org/abs/1308.0177), que acotan las distancias entre dos curvas; aquí solo se calcula la constante. Ellos excluyen los círculos concéntricos, y ese es el caso de los Teoremas 1 y 2.
[Sheffer, Zahl y de Zeeuw](https://arxiv.org/abs/1308.5620) tienen un resultado parecido, que ningún círculo tiene $\Omega(n^{5/6})$ puntos, pero para conjuntos con $o(n)$ distancias, no con $n/2$. No hemos encontrado publicados los Teoremas 1 y 2, y solo hemos hecho una búsqueda breve.

| Pieza | Rigor |
|---|---|
| Teoremas 1 y 2 | Prueba escrita. Usan los Teoremas 1 y 2 de `RICH_CIRCLE_1082.md`, que en parte dependen del ordenador, y el lema de cruces de Ackerman |
| Teorema 3 | Prueba escrita. Usa solo el lema de cruces en el toro, demostrado en `RICH_CIRCLE_1082.md` §3 a partir del de Ackerman |
| Revisión | Un segundo agente de IA rehízo paso a paso todas las pruebas y no encontró fallos graves; sus correcciones están incluidas. Ninguna persona externa ha revisado la nota, y no está en Lean |

---

## 1. Contar segmentos iguales

Sea $k$ el número de distancias y supongamos $k<\lfloor n/2\rfloor$, es decir, $k\le\frac{n-2}2$. Sean $S\subset P$ con $N$ puntos, repartidos en círculos $C_1,\dots,C_c$ de centro $O$, con $O\notin S$. Sean $S_i=S\cap C_i$, $r_i$ el radio de $C_i$, $t_i=|S_i|$ y $t=\max t_i$.

Sea $Q$ el número de cuádruples $(a,b,a',b')\in S^4$ con $a\ne b$, $a'\neq b'$ y $|ab|=|a'b'|$. Hay $N(N-1)$ pares ordenados y $k$ distancias, así que
$$Q\ \ge\ \frac{N^2(N-1)^2}{k}\ \ge\ \frac{2N^2(N-1)^2}{n-2}.\tag{1}$$

Acotamos $Q$ por arriba según los círculos $(C_i,C_j,C_{i'},C_{j'})$ de $a,b,a',b'$. El cuádruple de círculos es **degenerado** si $\{r_i,r_j\}=\{r_{i'},r_{j'}\}$.

**Los degenerados** son $(i,j,i,j)$ y $(i,j,j,i)$. Fijados tres de los cuatro puntos, el cuarto tiene a lo sumo 2 posiciones, porque su distancia a un punto que no es $O$ está fijada. Suman a lo sumo $4\sum_{i,j}t_it_j\min(t_i,t_j)-2\sum t_i^3$. Con $F(u)=\sum_{t_i>u}t_i\le N$ se tiene $\sum_{i,j}t_it_j\min(t_i,t_j)=\int F^2\le N\int F=N\sum t_i^2$. Luego
$$Q_{\deg}\ \le\ 4N\sum t_i^2-2\sum t_i^3\ \le\ 4tN^2.\tag{2}$$

## 2. Anillos concéntricos: los no degenerados

Con $\{r_i,r_j\}\ne\{r_{i'},r_{j'}\}$ y ángulos $\alpha,\beta,\alpha',\beta'$, la condición $|ab|=|a'b'|$ dice que $(\alpha-\beta,\alpha'-\beta')$ está en una curva $\Gamma:\cos y=A+B\cos x$ con $B>0$ y $(A,B)\ne(0,1)$. Son las curvas de `RICH_CIRCLE_1082.md` §2.
Es decir, el punto $(\beta,\beta')$ está en la trasladada $\Gamma+(\alpha,\alpha')$. Hay $W=t_jt_{j'}$ puntos y $L=t_it_{i'}$ trasladadas en el toro. Repetimos el dibujo del Lema 2 de aquella nota, con estos puntos en lugar de la rejilla. Cada curva pierde a lo sumo 8 incidencias al pasar a aristas ($8L$ en total). Conservamos la alternativa $27.8\,W$ del lema de cruces, así que no hace falta su condición $L\ge9.7q$. Si $A=0$ se toman las dos gráficas por separado, porque la traslación $(\pi,\pi)$ las intercambia, y si además $B>1$ se cambian los ejes. Resulta:

- si $A\ne0$, las incidencias $I$ cumplen $(I-8L)^3\le232\,(WL)^2$ o $I-8L\le27.8\,W$;
- si $A=0$, cada una de las dos gráficas cumple $(I_0-L)^3\le58\,(WL)^2$ o $I_0-L\le13.9\,W$.

Como $2\cdot58^{1/3}<7.75$, en los dos casos $I\le7.75\,(WL)^{2/3}+27.8\,W+8\,L$. Sumando sobre los $c^4$ cuádruples, y con $\sum t_i^{2/3}\le c^{1/3}N^{2/3}$ (Hölder),
$$Q-Q_{\deg}\ \le\ 7.75\,c^{4/3}N^{8/3}+35.8\,c^2N^2.\tag{3}$$

## 3. Teorema 1

Sea $S=P\setminus\{O\}$, así que $N\in\{n-1,n\}$, y sea $c\le\frac18n^{1/4}$. Si $c=1$, Q1 se cumple por `RICH_CIRCLE_1082.md` §1. Si $c\ge2$, entonces $n\ge65\,536$. Si algún anillo tiene al menos $n/2$ puntos, se aplica el Teorema 2 de aquella nota ($n\ge4\cdot10^4$).

Queda el caso $t<n/2$. La función $4x^2-2x^3$ es convexa en $[0,\frac12]$ y vale $\frac34$ en $\frac12$, así que allí $4x^2-2x^3\le\frac32x$. Con $x=t_i/n$, (2) da $Q_{\deg}\le\frac32n^2N$. Dividiendo (1) y (3) por $Nn^2$,
$$\frac{2(n-1)(n-2)}{n^2}\ \le\ \frac32+\frac{7.75}{16}+\frac{35.8}{64\sqrt n}.$$
Para $n=65\,536$ el lado izquierdo supera al derecho en $0.013$, y la diferencia crece con $n$. Contradicción.

Para $n\ge10^9$ y $c\le\frac14n^{1/4}$: por el Teorema 1 de aquella nota, $t<\frac52n^{7/8}$, y $Q_{\deg}\le4tN^2$. Queda $\frac{2(n-1)(n-2)}{n^2}\le10n^{-1/8}+\frac{7.75}{4^{4/3}}+\frac{35.8}{16\sqrt n}$, que también falla. $\square$

## 4. Teorema 2

Sea $S$ el conjunto de puntos en los círculos de centro $O$ con al menos $8n^{3/4}$ puntos. Si hay alguno, $n\ge4096$ y $N\ge8n^{3/4}$. Además $c\le N/(8n^{3/4})$ y $t<\frac52n^{7/8}$. Dividiendo por $N^2$,
$$\frac{2(N-1)^2}{n}\ <\ 10\,n^{7/8}+\frac{7.75}{16}\cdot\frac{N^2}{n}+\frac{35.8}{64}\cdot\frac{N^2}{n^{3/2}}.$$
Con esos tamaños resulta $1.4\,N^2<10\,n^{15/8}$, y por tanto $N<3n^{15/16}$. $\square$

## 5. Teorema 3

Sean $C_1,C_2$ dos círculos no concéntricos con al menos $4n^{3/4}$ puntos de $P$ cada uno. Entonces $n\ge256$. Sea $m=\lceil4n^{3/4}\rceil$, y sean $S_1\subset P\cap C_1$ y $S_2\subset P\cap C_2$ con $m$ puntos cada uno (pueden compartir hasta 2). Sea $Q$ el número de $(a,b,a',b')$ con $a,a'\in S_1$, $b,b'\in S_2$ y $|ab|=|a'b'|$. Contando la distancia $0$ hay a lo sumo $k+1\le\frac n2$ valores, luego
$$Q\ \ge\ 2m^4/n.\tag{4}$$

Sean $o,\rho$ el centro y el radio de $C_2$. Para $a,a'\in S_1$ sea $\gamma_{a,a'}=\{(b,b')\in C_2\times C_2:|ab|=|a'b'|\}$. Con $b=o+\rho u$, $b'=o+\rho u'$, $p=a-o$ y $p'=a'-o$, es
$$p\cdot u-p'\cdot u'=\tfrac1{2\rho}\big(|p|^2-|p'|^2\big).\tag{5}$$
La curva es **buena** si $p,p'\ne0$ y $|p|\ne|p'|$. Midiendo los ángulos $x$ de $u$ y $y$ de $u'$ desde $p$ y $p'$, es $\cos y=A+B\cos x$ con $B>0$.

> **Lema 3.** Dos curvas buenas distintas ($(a_1,a_1')\ne(a_2,a_2')$) se cortan en a lo sumo 4 puntos.

*Prueba.*
- *$p_1,p_2$ independientes, y $p_1',p_2'$ también.* Las dos ecuaciones dan $u=Mu'+v$ con $M$ invertible, y $v\ne0$ porque los términos independientes de (5) no son cero. Al recorrer $u'$ el círculo unidad, $u$ recorre una elipse de centro $v\neq0$, que no es el círculo unidad y lo corta en a lo sumo 4 puntos.
- *$p_2=\lambda p_1$ y $p_2'=\lambda p_1'$ con el mismo $\lambda$.* Restando sale $\lambda^2(|p_1|^2-|p_1'|^2)=\lambda(|p_1|^2-|p_1'|^2)$ si hay algún punto común. Como $\lambda\ne0$, es $\lambda=1$ y las curvas son la misma.
- *Resto de casos.* Se elimina una de las variables y queda una ecuación lineal no trivial en la otra: a lo sumo 2 valores. Cada uno deja a lo sumo 2 para la primera. $\square$

**Incidencias malas.** Como $C_1$ no tiene centro $o$, dado $a$ hay a lo sumo 2 puntos $a'$ con $|p'|=|p|$. Así que hay a lo sumo $2m$ curvas malas con $|p|=|p'|\ne0$, a lo sumo $2m$ con exactamente uno de $p,p'$ igual a cero, y quizá la curva $a=a'=o$. Todas esas curvas ($4m$ como mucho) tienen a lo sumo $2m$ puntos cada una, porque fijado $b$ (o $b'$) quedan 2 posiciones para el otro. La última tiene a lo sumo $m^2$. En total son a lo sumo $9m^2$ incidencias.
La relación $|ab|=|a'b'|$ no cambia al intercambiar los papeles de $C_1$ y $C_2$. Por tanto, los puntos $(b,b')$ malos (definidos igual, con el centro de $C_1$) aportan a lo sumo otras $9m^2$, y por dos puntos buenos distintos pasan a lo sumo 4 curvas.

**Incidencias buenas.** Hay a lo sumo $L=m^2$ curvas y $W=m^2$ puntos en el toro. Cada curva es $\cos y=A+B\cos x$ con $A\ne0$ en sus coordenadas, así que tiene a lo sumo 4 puntos especiales y 4 arcos, como en el Lema 2 de `RICH_CIRCLE_1082.md`. Con multiplicidad 4 y a lo sumo $2L^2$ cruces, son a lo sumo $6.15\,(WL)^{2/3}+27.8\,W+8L$.

Sumando todo, $Q\le6.15\,m^{8/3}+53.8\,m^2$. Con (4) y $m\ge4n^{3/4}$,
$$12.6\ <\ 2\cdot4^{4/3}\ \le\ \frac{2m^{4/3}}n\ \le\ 6.15+\frac{53.8}{m^{2/3}}\ <\ 7.5,$$
porque $m\ge256$. Contradicción. $\square$

**Corolario.** El apartado 1 junta los Teoremas 2 y 3. Para el 2, supongamos que $c\le\frac1{16}n^{1/4}$ círculos cubren $P$. Los que tienen al menos $8n^{3/4}$ puntos cubren menos de $3n^{15/16}$, que es a lo sumo $\frac n2$ si $n\ge6^{16}$ ($\approx2.8\cdot10^{12}$). Los demás cubren menos de $8cn^{3/4}\le\frac n2$. No llegan a cubrir los $n$ puntos. $\square$

## 6. Qué queda para Q1

Los puntos que quita el Corolario son una fracción despreciable de $n$. Por eso, para demostrar Q1 con $n$ grande **basta** la conjetura siguiente. (Puniru anuncia Q1 para $n$ grande por otro camino, sin revisar y sin un umbral útil.)

> **Conjetura 4.** Hay $\delta>0$ tal que, si $n$ es grande, no hay tres puntos colineales y ningún círculo tiene $9n^{3/4}$ puntos, entonces hay al menos $(\frac12+\delta)n$ distancias.

Se pone 9 en lugar de 8 porque, al quitar puntos, el conjunto que queda es algo menor que $n$.

Frente a la Conjetura 5 de [`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md), aquí se supone más sobre los círculos ($9n^{3/4}$ puntos en lugar de $n/3$) y a cambio se pide un margen $\delta$. En las búsquedas de aquella nota ese margen aparece. No está demostrada.

La mejor cota que conocemos para conjuntos sin tres colineales es del orden de $0.35n$ ([Puniru](https://github.com/Puniru01/erdos-1082-note), sin revisar), y unas $0.39n$ si los puntos se reparten de manera uniforme en un disco o un cuadrado ([`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md) §5.3), así que lo que falta sigue siendo mucho.

## 7. Comprobaciones

`python scripts/verify_rings.py` (unos 15 segundos):

- las desigualdades numéricas de §3, §4 y §5;
- la cota (2), y la de §2 para cada cuádruple de anillos, en 60 conjuntos en coma flotante. La (2) es casi exacta (los polígonos regulares llegan al 99 %). Para la otra la prueba es débil: no se pasa del 16 % de la cota;
- el Lema 3 y el recuento de las incidencias malas en parejas de círculos no concéntricos de $\mathbb Z^2$, con enteros. Solo ve los cortes que caen en puntos del retículo, no todos los de las curvas.

El revisor contó además los cortes en todo el toro para 144 682 pares de curvas buenas de §5, con vectores $p,p'$ enteros pequeños, y nunca salieron más de 4. Los contó por cambios de signo, así que las tangencias no se ven.
