# Análisis de Asimetría Direccional a $90^\circ$ ($A_{90}(P)$) bajo Posición General — Erdős #1082

Fecha: 2026-12-21. Todo el trabajo se realizó exclusivamente dentro de
`C:\Users\Mauricio\Downloads\mathmining-lab\problems\erdos-1082\`.
No se modificó `H_BOUND_1082.md`, `LOWER_BOUND_1082.md`, `LDC_ATTACK_1082.md` ni
`rust/src/bin/min_f.rs`; no se creó repo ni se hizo `git push`; no se intentó
evadir el anti-bot de HAL.

Herramientas y scripts asociados:
- `rust/src/bin/min_a90.rs` (optimizador multi-hilo sin dependencias externas:
  Adam con emparejamiento ortogonal dinámico + barreras suaves de colinealidad y
  razón doble de conciclicidad + pulidor exacto de Levenberg–Marquardt hasta
  error angular $<10^{-11}$, más modo reducido `U1/U3` para familias `scaled 4-fold`).
- `scripts/verify_a90.py` (verificador independiente en Python con aritmética
  exacta en $\mathbb{Q}(\sqrt{5})$, refinamiento `Decimal` a 105+ dígitos con
  certificación simbólica de sizigias, familias infinitas y auditoría estricta de
  todos los candidatos JSON).

---

## 0. Resumen ejecutivo y veredicto honesto

Sea $P \subset \mathbb{R}^2$ un conjunto de $n$ puntos **sin 3 colineales y sin 4
concíclicos**, y sea
\[
A_{90}(P) := \sum_{\theta \in [0,\pi)} \bigl|n_\theta - n_{\theta+\pi/2}\bigr|
= 2\bigl(\tbinom{n}{2} - 2 \cdot \mathrm{matched}(P)\bigr).
\]
En `LDC_ATTACK_1082.md` §4.2 y §10 se probó que bajo esta hipótesis
$A_{90}(P) \le 2 B_{\mathrm{bad}} \le 2 D_T \le 12\varepsilon n^2 + O(n)$ cuando
$d = (\tfrac13+\varepsilon)n$, y las pruebas exploratorias habían sugerido el
techo/piso empírico $A_{90}(P)/n^2 \ge 1/4 = 0.25$ para $n \ge 5$ (`ortho4` daba
$A_{90}=0$ sólo en $n=4$).

**Resultados principales de esta misión (separados por nivel de rigor):**

1. **Se ROMPIÓ $A_{90}(P) \ge \tfrac14 n^2$ tanto para todo $n$ finito ensayado
   como ASINTÓTICAMENTE ($n \to \infty$):**
   - **`A_90 = 0` existe para $n = 5$ (`PROVEN` / `EXACT ALGEBRAIC` en
     $\mathbb{Z}[\sqrt{5}]^2$) y también para $n = 8$ (`EXACT/VERIFIED` a 105+
     dígitos con 2 sizigias universales exactas `PROVEN`).** Por tanto `ortho4`
     ($n=4$) **no** es la única excepción con $A_{90}=0$.
   - Para $n=6$ y $n=7$ (donde $\binom{n}{2} \in \{15,21\}$ es impar, luego
     $A_{90} \ge 2$ por paridad), se alcanza el **mínimo global exacto
     $A_{90} = 2$** (`EXACT/VERIFIED` a tolerancia $<10^{-10}$).
   - Para **todo $n \in \{5,6,7,8,9,10,12,16,20,24\}$** se encontraron conjuntos
     válidos (`col=0, conc=0`) con $A_{90}/n^2$ estrictamente menor que $0.25$:
     en particular $n=12$ alcanza **$A_{90}=12$ ($A_{90}/n^2 = 1/12 \approx 0.0833$)**
     y $n=16$ alcanza **$A_{90}=32$ ($A_{90}/n^2 = 1/8 = 0.1250$)**.
   - **Ruptura asintótica (`PROVEN`):** mezclando en proporción $3:1$ dos tipos
     de ventanas orbitales ($\{0,1,2,3\}$ y $\{0,1,4,5\}$) de una semejanza
     espiral $z \mapsto \lambda i z$, se construye una **familia infinita válida
     (`col=0, conc=0`) para todo $n = 16k$** con
     \[
     A_{90}(P) = \frac{7}{32}\,n^2 = 0.21875\,n^2 < \frac{1}{4}\,n^2
     \quad\text{exacto para todo } k \ge 1.
     \]
2. **Piso exacto $\tfrac{7}{32}n^2$ sobre familias espirales acopladas (`PROVEN`),
   pero ningún contraejemplo con $A_{90}=o(n^2)$ ni prueba incondicional de
   $A_{90} \ge c n^2 - O(n)$ (`FAILED / OPEN`):**
   - Mediante una identidad exacta de suma de cuadrados (SOS) sobre la forma
     cuadrática infinita de diferencias de ventanas, probamos que **ninguna**
     distribución de ventanas espirales acopladas $E_a \cup (E_a+1)$ (de rango
     arbitrario $L \to \infty$) puede bajar de **$\tfrac{7}{32}n^2$**.
   - **Ninguna** de las construcciones con $A_{90}$ pequeño amenaza el LDC: en
     todas ellas se tiene **$D_T = n(n-1)$ ($T=0$, o $T=1$ en $n=5$), es decir
     $D_T/n^2 = 1 - 1/n \to 1$ y $d/n \approx (n-1)/2$** (`PROVEN` para toda
     familia espiral genérica con $\lambda>1$ trascendente). El mecanismo que
     reduce $A_{90}$ (semejanza espiral con $\lambda \ne 1$ para evitar cuadrados
     concíclicos) destruye simultáneamente todos los triángulos isósceles.
   - **Muro exacto (`FAILED`):** no se obtuvo una prueba incondicional de
     $A_{90}(P) \ge c n^2 - O(n)$ (ni de $D_T(P) \ge c n^2 - O(n)$ vía
     mediatrices reales) para conjuntos generales fuera del ansatz espiral.

---

## 1. Tabla consolidada de mejores configuraciones verificadas (`col=0, conc=0`)

Todos los candidatos siguientes fueron auditados independientemente por
`scripts/verify_a90.py` con `col=0` (umbral $10^{-5}$), `conc=0` (umbral
$10^{-5}$), emparejamiento circular módulo $\pi$ libre de efectos de borde y
coincidencia exacta con `dir_asym_test.direction_asym` a tolerancia angular
$\le 10^{-8}$ (y de hecho error angular $<10^{-10}$ salvo $n=5$ numérico donde
existe además testigo algebraico exacto con error $0$).

| $n$ | $\binom{n}{2}$ | Mejor $A_{90}$ | Pares $\perp$ (`matched`) | $A_{90}/n^2$ | $D_T$ | $D_T/n^2$ | $d$ | $d/n$ | Error ang. máx. | Tipo / Estado |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 4 | 6 | **0** | 3 / 6 | **0.000000** | 12 | 0.7500 | 6 | 1.5000 | `0` (exacto) | `ortho4` (`PROVEN`, mín. global) |
| 5 | 10 | **0** | 5 / 10 | **0.000000** | 19 | 0.7600 | 9 | 1.8000 | `0` (exacto) | $\mathbb{Z}[\sqrt{5}]^2$ (`PROVEN`, mín. global) |
| 6 | 15 | **2** | 7 / 15 | **0.055556** | 30 | 0.8333 | 15 | 2.5000 | `9.47e-11` | `EXACT/VERIFIED` (mín. global por paridad) |
| 7 | 21 | **2** | 10 / 21 | **0.040816** | 42 | 0.8571 | 21 | 3.0000 | `4.44e-16` | `EXACT/VERIFIED` (mín. global por paridad) |
| 8 | 28 | **0** | 14 / 28 | **0.000000** | 56 | 0.8750 | 28 | 3.5000 | `< 1e-105` | 2 sizigias (`EXACT/VERIFIED` 105 díg., mín. global) |
| 9 | 36 | **8** | 16 / 36 | **0.098765** | 72 | 0.8889 | 36 | 4.0000 | `8.88e-16` | `base8` + Tales (`EXACT/VERIFIED` 100 díg.) |
| 10 | 45 | **18** *(22 Rust)* | 18 / 45 | **0.180000** | 90 | 0.9000 | 45 | 4.5000 | `< 1e-14` | `base8` + 2 inters. Tales (`VERIFIED` en `verify_a90.py`) |
| 12 | 66 | **12** | 30 / 66 | **0.083333** | 132 | 0.9167 | 66 | 5.5000 | `9.55e-15` | `scaled4_u13` con sizigia (`VERIFIED` 100 díg.) |
| 16 | 120 | **32** | 52 / 120 | **0.125000** | 240 | 0.9375 | 116 | 7.2500 | `5.98e-12` | `scaled4_u13` antisimétrico (`VERIFIED` 100 díg.) |
| 20 | 190 | **64** | 79 / 190 | **0.160000** | 380 | 0.9500 | 190 | 9.5000 | `2.24e-14` | `scaled4_u13` $4(m-1)^2$ (`VERIFIED`) |
| 24 | 276 | **100** | 113 / 276 | **0.173611** | 552 | 0.9583 | 276 | 11.5000 | `7.26e-14` | `scaled4_u13` $4(m-1)^2$ (`VERIFIED`) |
| $16k$ ($\to\infty$) | $\binom{16k}{2}$ | **$56k^2$** | $\binom{16k}{2}/2 - 14k^2$ | **0.218750** ($=7/32$) | $n(n-1)$ | $1 - 1/n$ | $\binom{n}{2}$ | $\frac{n-1}{2}$ | `0` (exacto) | Mezcla $3:1$ de ventanas (`PROVEN` $\forall k\ge1$) |

*(Nota sobre $n=10$: la tanda libre de `min_a90.rs` guardó $A_{90}=22$
($A_{90}/n^2=0.2200$) en `min_a90_candidates.json`; la extensión analítica de
`base8` mediante dos intersecciones de circunferencias de Tales verificada en
`scripts/verify_a90.py` da $A_{90}=18$, $A_{90}/n^2=0.1800$.)*

---

## 2. Clasificación exacta para $n = 5$ y existencia de $A_{90} = 0$ en $n = 8$

### 2.1 Cota elemental de paridad (`PROVEN`)

Como cada par emparejado consume 2 aristas de $K_n$,
\[
A_{90}(P) = 2\bigl(\tbinom{n}{2} - 2M\bigr) \equiv 2\tbinom{n}{2} \pmod{4}.
\]
Si $n \equiv 2, 3 \pmod 4$, $\binom{n}{2}$ es impar y por tanto **$A_{90}(P) \ge 2$**
para todo conjunto sin 3 colineales. Esto certifica que $A_{90}=2$ es el
**mínimo global exacto** en $n=6$ y $n=7$.

### 2.2 Teorema algebraico exacto para $n = 5$: $A_{90}(P) = 0$ en $\mathbb{Z}[\sqrt{5}]^2$ (`PROVEN`)

Los $9!! = 945$ emparejamientos perfectos de las $10$ aristas de $K_5$ se dividen
bajo la acción de $S_5$ en **exactamente 15 clases de isomorfismo**:
- 12 órbitas no tienen soluciones reales válidas (son algebraicamente
  inconsistentes o fuerzan degeneración `col > 0` o `conc > 0`, como la
  extensión de `ortho4` mediante dos círculos de Tales $C_{12} \cap C_{34}$, cuyos
  únicos dos puntos de corte son $p_1p_3 \cap p_2p_4$ y $p_1p_4 \cap p_2p_3$,
  ambos colineales con pares existentes).
- **Exactamente 3 órbitas** (Órbitas 4, 6 y 7 en orden lexicográfico canónico)
  poseen curvas 1-dimensionales de soluciones con `col = 0` y `conc = 0`.

**Parametrización completa de la Órbita 4:**
\[
\mathcal{M}_4 = \bigl\{\,\{01, 02\},\ \{03, 12\},\ \{04, 13\},\ \{14, 23\},\ \{24, 34\}\,\bigr\}.
\]
Fijando por semejanza euclidiana $p_0=(0,0)$, $p_1=(1,0)$ y $p_2=(0,b)$ ($b \ne 0$):
1. $p_0p_3 \perp p_1p_2 \iff p_3 = (tb,\, t)$ ($t \ne 0$).
2. $p_0p_4 \perp p_1p_3 \iff p_4 = \bigl(-st,\, s(tb-1)\bigr)$ ($s \ne 0$).
3. $p_1p_4 \perp p_2p_3$ es lineal en $s$ y determina racionalmente
   \[
   s = \frac{tb}{b - t(1+b^2)}.
   \]
4. La quinta condición $p_2p_4 \perp p_3p_4$, tras cancelar factores no nulos
   $b^2 t / (b - t(1+b^2))^2$, equivale exactamente a la curva plana
   \[
   Q(b,t) = (b^2+1)t^3 + 2b^3 t^2 - (4b^2+1)t + 2b = 0.
   \]
Sustituyendo $b = u t$ se obtiene una cuadrática en $t^2$ con discriminante
notablemente simple:
\[
(2u^3+u^2)t^4 + (1-4u^2)t^2 + (2u-1) = 0, \qquad
\Delta(u) = (1-4u^2)^2 - 4u^2(4u^2-1) = 1 - 4u^2.
\]
Poniendo $2u = \frac{1-k^2}{1+k^2}$ y $\sqrt{\Delta} = \frac{2k}{1+k^2}$ ($k>0$),
la rama positiva da
\[
t^2 = \frac{2k(1+k^2)}{(k+1)^2}.
\]
- **No existen soluciones en $\mathbb{Q}^2$ sobre la Órbita 4:** $t \in \mathbb{Q}$
  equivale a $Y^2 = 2k(1+k^2)$, isomorfa a la curva elíptica de números congruentes
  $v^2 = x^3 + 4x$ de rango $0$ sobre $\mathbb{Q}$ (cuyos únicos puntos racionales
  dan $k \in \{0,1\}$, geométricamente degenerados).
- **Testigo explícito en $\mathbb{Z}[\sqrt{5}]^2$ ($k = 2$):** tomando $k = 2$ se
  obtiene $u = -3/10$, $t = \frac{2\sqrt{5}}{3}$, $b = -\frac{\sqrt{5}}{5}$,
  $s = \frac{2}{3\sqrt{5}}$; reescalando por $45$:
  \[
  P_5 = \bigl\{\, (0,0),\ (45,0),\ (0,-9\sqrt{5}),\ (-30,30\sqrt{5}),\ (-20,-10\sqrt{5}) \,\bigr\}.
  \]
  `scripts/verify_a90.py` verifica en aritmética exacta sobre $\mathbb{Q}(\sqrt{5})$
  que las 10 áreas de ternas son $\ne 0$ (`col=0`), los 5 determinantes de
  conciclicidad son $\ne 0$ (`conc=0`), y los 5 productos escalares de
  $\mathcal{M}_4$ son **idénticamente $0$**, luego **$A_{90}(P_5) = 0$** (con
  $D_T = 19$, $T = 1$, $d = 9$).

### 2.3 Solución algebraica aislada con $A_{90}(P) = 0$ para $n = 8$ (`EXACT/VERIFIED` + sizigias `PROVEN`)

Para $n = 8$, el espacio de configuraciones módulo semejanza tiene dimensión
$2n - 4 = 12$, mientras que $A_{90} = 0$ exige $\binom{8}{2}/2 = 14$ ecuaciones de
perpendicularidad disjuntas (sobredeterminado por $2$ en conteo genérico). Sin
embargo, `min_a90.rs` descubrió el emparejamiento perfecto de las 28 aristas de
$K_8$:
\[
\begin{aligned}
\mathcal{M}_{14} = \bigl\{
&(01,67),\ (02,36),\ (03,07),\ (16,25),\ (04,37),\ (05,35),\ (06,17),\\
&(12,56),\ (13,57),\ (14,24),\ (15,26),\ (23,45),\ (27,34),\ (46,47)
\bigr\}.
\end{aligned}
\]
Escribiendo $f_r(P) := (p_{b_r}-p_{a_r})\cdot(p_{d_r}-p_{c_r})$ ($r=0,\dots,13$),
las 14 formas cuadráticas satisfacen **dos sizigias lineales universales
idénticas** en $\mathrm{Sym}^2(\mathbb{R}^8)$ (válidas para **cualesquiera**
$p_0,\dots,p_7 \in \mathbb{R}^2$, verificadas simbólicamente en `verify_a90.py`):
1. **Sizigia ortocéntrica de longitud 3 sobre $\{1,2,5,6\}$:**
   \[
   -f_3 - f_7 + f_{10} = -(p_6-p_1)\cdot(p_5-p_2) - (p_2-p_1)\cdot(p_6-p_5) + (p_5-p_1)\cdot(p_6-p_2) \equiv 0.
   \]
2. **Sizigia cíclica alternante de longitud 7:**
   \[
   f_0 + f_1 - f_4 - f_7 + f_8 + f_{11} + f_{12} \equiv 0.
   \]
Gracias a estas dos identidades, las 14 ecuaciones imponen sólo **12**
restricciones independientes sobre las 12 coordenadas libres (fijando $p_0=(0,0)$,
$p_1=(1,0)$). El jacobiano $14 \times 12$ tiene **rango máximo exacto $12$** y el
método de Gauss–Newton en precisión arbitraria (`Decimal` de 110 dígitos) converge
cuadráticamente hasta cero máquina de 105+ dígitos
($10^{-14} \to 10^{-26} \to 10^{-53} \to 10^{-105} \to 10^{-109}$):
```
p0 = ( 0,                                    0                                   )
p1 = ( 1,                                    0                                   )
p2 = ( 1.21359704043972918281662375644540,   2.97054170712119297201666924785179  )
p3 = (-5.97085479208418268588267612568315,   3.29361662663343174215469511297885  )
p4 = ( 0.36201403128098073133513313752683,   0.19580139002382034173632657187007  )
p5 = ( 0.42228087180282095105024731126583,   1.53599893145247013184435103924577  )
p6 = (-2.11533298031085959037680149646462,   1.71846625964751203867343780406158  )
p7 = (-2.11533298031085959037680149646462,  -3.83479545257606763196096869956568  )
```
con márgenes holgados (`min_h = 0.0118`, `min_c = 0.0467`), **`A_90 = 0`**,
**`D_T = 56 = n(n-1)` ($T = 0$)** y **`d = 28 = C(8,2)`**.

---

## 3. Familias infinitas que rompen $A_{90}(P) \ge \tfrac14 n^2$ (finita y asintóticamente)

### 3.1 Reducción exacta de `scaled 4-fold` y ajuste de fase/radios (`PROVEN` + `VERIFIED`)

Sea $\Phi_\lambda(S) := S \cup (\lambda i S) \cup (-\lambda^2 S) \cup (-\lambda^3 i S)$
con $|S|=m$, $n=4m$ y $\lambda > 1$. De las $\binom{4m}{2} = 8m^2 - 2m$ aristas:
- Las $2m^2 - 2m$ aristas intra-copia ($d=0$) y las $2m^2$ aristas entre copias
  opuestas ($|d|=2$) se emparejan $1$-a-$1$ a $90^\circ$ idénticamente.
- De las $3m^2$ aristas entre copias adyacentes ($|d|=1$), $2m^2$ se emparejan
  contra la copia intermedia $(1,2)$, quedando exactamente $m^2$ vectores
  excedentes $U_1(a,b) = \lambda i s_b - s_a$ ($0 \le a,b < m$).
- Las $m^2$ aristas entre las copias extremas ($|d|=3$) aportan $m^2$ vectores
  excedentes $U_3(a,b) = -\lambda^3 i s_b - s_a$ ($0 \le a,b < m$).

Por tanto, si $\Phi_\lambda(S)$ no tiene 3 colineales,
\[
A_{90}\bigl(\Phi_\lambda(S)\bigr) = 4m^2 - 4 M_{\mathrm{red}}(S,\lambda),
\]
donde $M_{\mathrm{red}}(S,\lambda)$ es el máximo emparejamiento ortogonal entre los
$2m^2$ vectores $\{U_1(a,b), U_3(a,b)\}$ (una colisión de un vector excedente con
una clase ya balanceada cambia $|k-k|=0$ a $|(k+1)-k|=1$, sin reducir $A_{90}$).

- **Familia analítica con ajuste de fase (`PROVEN` para todo $n = 4m \ge 8$):**
  eligiendo $\arg(s_{k+1}) - \arg(s_k) = \Delta\phi(\lambda) := \arg(-\lambda^3 i - 1) - \arg(\lambda i - 1) + \pi/2 \pmod\pi$
  (con $\lambda > 1$ tal que $\Delta\phi(\lambda)/\pi \notin \mathbb{Q}$) y radios
  $|s_0|,\dots,|s_{m-1}| > 0$ en posición general inductiva, se garantiza
  `col = 0`, `conc = 0` y $U_1(k+1,k+1) \perp U_3(k,k)$ para $k=0,\dots,m-2$,
  probando para **todo $n = 4m \ge 8$**:
  \[
  A_{90}(P) \le 4m^2 - 4(m-1) = \frac{1}{4}n^2 - n + 4 < \frac{1}{4}n^2.
  \]
- **Ajuste completo de los $2m-1$ grados de libertad de $(S,\lambda)$ (`VERIFIED`):**
  optimizando también los $m-1$ cocientes de radios y $\lambda$ se cancelan
  $2m-1$ pares (y $2m$ pares en $m=3,4$ vía una sizigia antisimétrica
  $\mathrm{Re}(s_c/s_0) = -\mathrm{Re}(s_a/s_0)$), obteniendo
  $A_{90} = 4(m-1)^2 = \tfrac14 n^2 - 2n + 4$ para $n=20,24$ ($64$ y $100$) y
  $4(m-1)^2 - 4$ para $n=12,16$ ($12$ y $32$). Estas reducciones de parámetros
  libres son $O(n)$, por lo que $\tfrac{(n-4)^2}{4n^2} \to \tfrac14$.

### 3.2 Teorema de mezcla multi-ventana: $A_{90}(P) = \tfrac{7}{32} n^2$ exacto para todo $n = 16k$ (`PROVEN`)

**Teorema (`PROVEN`).** *Para todo entero $k \ge 1$ existe un conjunto $P$ de
$n = 16k$ puntos en $\mathbb{R}^2$ sin 3 colineales y sin 4 concíclicos tal que*
\[
A_{90}(P) = 56 k^2 = \frac{7}{32}\,n^2 = 0.21875\,n^2,
\qquad D_T(P) = n(n-1), \qquad d(P) = \binom{n}{2}.
\]

*Demostración.* Sea $T(z) = \lambda i z$. Definimos dos tipos de ventanas de
tamaño $4$:
\[
I^{(1)} = \{0,1,2,3\} = E_1 \cup O_1, \qquad
I^{(2)} = \{0,1,4,5\} = E_2 \cup O_2,
\]
con $E_1=\{0,2\}$, $O_1=\{1,3\}$, $E_2=\{0,4\}$, $O_2=\{1,5\}$. Elegimos
$3k$ semillas $s_1,\dots,s_{3k} \in \mathbb{C}^\times$ con ventana $I^{(1)}$,
$k$ semillas $t_1,\dots,t_k \in \mathbb{C}^\times$ con ventana $I^{(2)}$, y
$\lambda > 1$ algebraicamente independiente sobre las coordenadas reales de las
$4k$ semillas (con las $8k$ rectas por $0$ de direcciones $\arg(s_a), \arg(is_a), \arg(t_b), \arg(it_b)$ distintas).

1. **Sin 3 colineales y sin 4 concíclicos:** cada recta por $0$ contiene a lo sumo
   $2$ puntos de $P$ ($|E_u|=|O_u|=2$). Dentro de cada órbita $u \in \{1,2\}$,
   los dos puntos sobre $L_z$ tienen producto signado $-\lambda^2|z|^2$ (tipo 1)
   o $+\lambda^4|z|^2$ (tipo 2), mientras que sobre $L_{iz} \perp L_z$ tienen
   producto $-\lambda^4|z|^2$ (tipo 1) o $+\lambda^6|z|^2$ (tipo 2); como
   $\lambda > 1$, por potencia del punto $0$ ninguna órbita es concíclica. Para
   semillas y $\lambda$ genéricos (fuera de una unión finita de hipersuperficies
   algebraicas propias), no hay 3 colineales ni 4 concíclicos entre órbitas
   distintas, y además todas las distancias $|p-q|^2$ son distintas entre sí
   (comparando el grado máximo en $\lambda$ de $|(\lambda i)^{r_1}z_a - (\lambda i)^{r_2}z_b|^2$ con módulos $|z_a|$ distintos), luego $d(P)=\binom{n}{2}$ y $T(P)=0$,
   $D_T(P)=n(n-1)$.
2. **Conteo exacto de $A_{90}(P)$:** por genericidad de las semillas, las
   direcciones entre pares no ordenados de órbitas distintas no colisionan entre
   sí. Para un par de órbitas con ventanas $I_a = E_a \cup O_a$ e
   $I_b = E_b \cup O_b$ ($O_u = E_u + 1$), las diferencias pares satisfacen
   $E_b - E_a = O_b - O_a$ (desequilibrio $0$), mientras que las diferencias
   impares dan $O_b - E_a$ frente a $E_b - O_a$:
   - **Tipo 1 $\times$ Tipo 1:** $O_1 - E_1 = \{-1,1,1,3\}$ frente a
     $E_1 - O_1 = \{-3,-1,-1,1\}$: coinciden $2$ de $4$ ($6/8$ pares totales),
     aportando $2(16 - 12) = 8$ a $A_{90}$ por cada uno de los $\binom{3k}{2}$
     pares, más $4$ por cada una de las $3k$ órbitas individuales:
     $8\binom{3k}{2} + 12k = 36k^2$.
   - **Tipo 2 $\times$ Tipo 2:** $O_2 - E_2 = \{-3,1,1,5\}$ frente a
     $E_2 - O_2 = \{-5,-1,-1,3\}$: coinciden $0$ de $4$ ($4/8$ pares totales),
     aportando $2(16 - 8) = 16$ por cada uno de los $\binom{k}{2}$ pares, más
     $8$ por cada una de las $k$ órbitas individuales:
     $16\binom{k}{2} + 8k = 8k^2$.
   - **Tipo 1 $\times$ Tipo 2:** $O_2 - E_1 = \{-1,1,3,5\}$ frente a
     $E_2 - O_1 = \{-3,-1,1,3\}$: **coinciden $3$ de $4$** ($\{-1,1,3\}$, es decir
     **$7$ de $8$ pares totales entre las 16 aristas cruzadas**), aportando sólo
     $2(16 - 14) = 4$ por cada uno de los $(3k)(k) = 3k^2$ pares cruzados:
     $4 \cdot 3k^2 = 12k^2$.

Sumando las tres contribuciones (los términos lineales en $k$ se cancelan
idénticamente):
\[
A_{90}(P) = (36 + 8 + 12)k^2 = 56k^2 = \frac{56}{256}(16k)^2 = \frac{7}{32}\,n^2. \qquad \square
\]
Verificado numéricamente en `scripts/verify_a90.py` para $k=1,2,3,4$ ($n=16,32,48,64$),
dando $A_{90} = 56, 224, 504, 896$ exactos.

---

## 4. Teoremas de obstrucción y el muro exacto en Objetivo 2

### 4.1 Cota de órbita por rayos y optimalidad universal SOS de $\tfrac{7}{32}$ (`PROVEN`)

1. **Lema de órbita de semejanza a $90^\circ$ (`PROVEN`).** Sea $T(z) = \pm \lambda i z + c$
   ($\lambda > 0$) cualquier semejanza directa con giro de $\pm 90^\circ$, y sea
   $z_*$ su único punto fijo. Si $P$ no tiene 3 colineales ni 4 concíclicos:
   - Si $\lambda = 1$, toda $T$-órbita de $z \ne z_*$ es un cuadrado (4 puntos
     concíclicos), luego $|P \cap \{T^r(z)\}| \le 3$.
   - Si $\lambda \ne 1$, entonces $T^2(z) - z_* = -\lambda^2(z - z_*)$, por lo que
     toda la órbita infinita $\{T^r(z) : r \in \mathbb{Z}\}$ yace en la unión de
     **dos** rectas perpendiculares $L_1 \cup L_2$ por $z_*$. Como no hay 3
     colineales, $|P \cap L_1| \le 2$ (índices pares) y $|P \cap L_2| \le 2$
     (índices impares), luego **toda $T$-órbita corta a $P$ en a lo sumo $4$
     puntos**.

2. **Teorema del piso universal $\tfrac{7}{32}$ para mezclas de ventanas acopladas (`PROVEN`).**
   Consideremos cualquier familia genérica $P = \bigsqcup_{a=1}^m \{T^r(s_a) : r \in E_a \cup (E_a+1)\}$
   con $E_a = \{2i_a, 2i_a + 2\Delta_a\}$ ($\Delta_a \in \mathbb{Z}_{\ge 1}$ de
   **rango arbitrariamente grande**, $n = 4m$). Para cualquier par de huecos
   $1 \le x \le y$, el multiconjunto normalizado de diferencias es
   $S(x,y) = \{-x, 0, y-x, y\}$, y su desequilibrio
   $\mathrm{imb}(x,y) = \sum_{k\in\mathbb{Z}} |S(k)-S(k+1)|$ vale exactamente:
   - $\mathrm{imb}(1,1) = 4$; $\mathrm{imb}(1,2) = 2$; $\mathrm{imb}(1,y) = 4$ ($y \ge 3$);
   - $\mathrm{imb}(x,x) = 8$ ($x \ge 2$); $\mathrm{imb}(x,x+1) = 6$ ($x \ge 2$);
     $\mathrm{imb}(x,y) = 8$ ($2 \le x, y,\ |x-y| \ge 2$).

   Sea $p = (p_1, p_2, p_3, \dots)$ la distribución de frecuencias de los huecos
   $\Delta_a \ge 1$ ($\sum_{x\ge 1} p_x = 1$), y pongamos $r := \sum_{x \ge 3} p_x = 1 - p_1 - p_2 \ge 0$.
   Usando $\sum_{x \ge 2} p_x p_{x+1} \le p_2 r + \tfrac14 r^2$, se obtiene para
   toda distribución $p$:
   \[
   \begin{aligned}
   \frac{A_{90}(P)}{n^2}
   &= \frac{1}{16} \sum_{x,y \ge 1} \mathrm{imb}(x,y)\,p_x p_y \\
   &\ge \frac14 p_1^2 + \frac14 p_1 p_2 + \frac12 p_1 r + \frac12(p_2+r)^2 - \frac14 p_2 r - \frac{1}{16}r^2 \\
   &= \frac{7}{32} + \frac{1}{2}\Bigl(p_2 - \frac{1}{4}\Bigr)^2 + \frac{1}{2}\,p_2 r + \frac{3}{16}\,r^2
   \ \ge\ \frac{7}{32},
   \end{aligned}
   \]
   con igualdad **única** en $p_1 = 3/4,\ p_2 = 1/4,\ r = 0$ (precisamente la
   familia del §3.2). *(La búsqueda numérica multi-arranque sobre ventanas
   desacopladas $(E_a, O_a)$ con $O_a \ne E_a + 1$ tampoco baja de $7/32$.)*

### 4.2 Mediatrices reales bajo “sin 4 concíclicos” y por qué el muro persiste (`PROVEN` parcial + `FAILED`)

1. **Identidad exacta de defecto de isósceles bajo $r_{p,j} \le 3$ (`PROVEN`).**
   Para todo entero $r \in \{0,1,2,3\}$ se cumple $\binom{r}{2} = r - \mathbf{1}_{r \in \{1,2\}}$.
   Como “sin 4 concíclicos” fuerza $r_{p,j} \le 3$ para todo $p \in P$ y toda
   distancia $j \le d$, sumando sobre $(p,j)$ resulta la identidad exacta:
   \[
   D_T(P) = n(n-1) - T(P) = \#\bigl\{(p,j) : r_{p,j} \in \{1,2\}\bigr\}.
   \]
   En particular, $D_T(P) = 0$ obligaría a $r_{p,j} \in \{0,3\}$ para todo $(p,j)$,
   incluida la columna del diámetro $a_p = r_{p,d} \in \{0,3\}$, imposible porque
   en el grafo plano del diámetro $\sum_{a_p>0} a_p = 2m_\Delta \le 2\#\{p:a_p>0\}$
   (además $D_T \ge B_{\mathrm{bad}} = N_0 \ge h \ge 3$ porque ninguna de las $h$
   aristas del casco convexo puede bisecar un par de $P$). Esto **descarta
   rigurosamente $D_T = 0$** para todo $n \ge 3$ bajo `no 3 col, no 4 conc`, pero
   sólo da $D_T \ge \Omega(h)$ (lineal en el peor caso), no $\Omega(n^2)$.

2. **Dónde queda exactamente el muro (`FAILED`):**
   - **No existe aún contraejemplo con $A_{90}(P) = o(n^2)$:** todas las familias
     infinitas construidas (espirales, `scaled 4-fold`, mezclas multi-ventana,
     productos multiescala `ortho4 + ε·ortho4`) chocan contra un piso cuadrático
     positivo ($\ge \tfrac{7}{32}n^2 - O(n)$), y las sizigias tensoriales en
     $\mathrm{Sym}^2(\mathbb{R}^n)$ sólo ahorran $O(n)$ grados de libertad frente a
     $\binom{n}{2} = \Theta(n^2)$ pares.
   - **Tampoco se obtuvo prueba incondicional de $A_{90}(P) \ge c n^2 - O(n)$ ni de
     $D_T(P) \ge c n^2 - O(n)$:** pasar del piso $\tfrac{7}{32}$ dentro del ansatz
     de semejanzas espirales a un conjunto arbitrario $P$ requiere un teorema de
     estructura inverso (“si $A_{90}(P) = o(n^2)$, entonces una fracción positiva
     de $P$ proviene aproximadamente de una transformación conforme/espiral o de
     una red invariante por giro de $90^\circ$, forzando $\Omega(n^2)$ ternas
     colineales o cuádruplas concíclicas”). Además, para atacar el LDC sin “sin 4
     concíclicos” sigue siendo indispensable controlar simultáneamente $S_r$ y las
     colisiones $k_L \ge 2$ (`H8` tiene $A_{90}=0$ y $D_T=0$, pagando su defecto en
     $S_r = 88$ y cuadrados concíclicos).

---

## 5. Puntos débiles a auditar primero

1. **Separación entre $A_{90}=0$ en $n \in \{4,5,8\}$ y comportamiento asintótico:**
   en $n=8$ y $n=12,16$ las sizigias polinomiales reducen drásticamente $A_{90}/n^2$
   ($0$, $1/12$, $1/8$), y luego en $n=20,24$ el buscador sube a $0.1600, 0.1736$.
   Conviene auditar si para $n=12$ o $n=16$ existen sizigias libres adicionales
   fuera de la cuenca de `scaled 4-fold` que permitan $A_{90}=0$ en $n=12$, o si
   puede probarse por dimensión de la variedad de rango $2$ en
   $\mathrm{Sym}^2(\mathbb{R}^n)$ que $A_{90}=0$ es imposible para $n \ge n_0$.
2. **Márgenes de posición general en $n=12,16,20,24$:** aunque `verify_a90.py`
   certifica todos los candidatos con `min_h` y `min_c` entre $300\times$ y
   $10^5\times$ por encima de los umbrales $10^{-6}$/$10^{-7}$ (y el pulido
   `Decimal` de 100 dígitos confirma que las perpendicularidades son ceros
   algebraicos exactos, no artefactos flotantes), para $n=8$ la solución se da con
   105 dígitos decimales + verificación simbólica de las 2 sizigias, no mediante un
   polinomio mínimo cerrado en $\mathbb{Q}[x]$ (a diferencia de $n=5$, que sí está
   cerrado exactamente en $\mathbb{Z}[\sqrt{5}]^2$).
3. **Alcance del piso $\tfrac{7}{32}$:** la prueba SOS de $\tfrac{7}{32}n^2$ cubre
   exactamente mezclas genéricas de ventanas acopladas $E_a \cup (E_a+1)$ de una
   única semejanza espiral $T(z)=\lambda i z$. Las ventanas desacopladas se
   verificaron numéricamente hasta rango $8$ (mismo mínimo $7/32$), pero ello **no**
   constituye una cota inferior para configuraciones planas arbitrarias fuera de
   órbitas de $T$.
4. **Reproducibilidad:**
   ```powershell
   cd C:\Users\Mauricio\Downloads\mathmining-lab\problems\erdos-1082\rust
   cargo build --release --bin min_a90
   .\target\release\min_a90.exe 5 ..\results\min_a90_candidates.json
   cd ..
   python scripts\verify_a90.py
   ```
