# CBE 162 — Well-Mixed Blending Vessel: Modeling and Transfer-Function Analysis + Proportional Control of a Stirred-Tank Blending System
<img width="456" height="285" alt="Screenshot 2026-11-29 at 10 34 39 PM" src="https://github.com/user-attachments/assets/ce88b2e9-ef62-4084-9dc8-c27a0dae57c3" />


The project develops mass balances, linearizes a *separately supplied, explicitly incorrect* model, derives a multivariable transfer-function matrix, and interprets its poles, zeros, stability, and response to step inputs.

> Part (a) asks for a physically derived model. Part (b) explicitly instructs the student to linearize a *different (incorrect)* set of equations. Part (c) supplies its **own** state equations, whose sparsity pattern is not identical to the Jacobian of Part (b). Part (d) imposes further hypothetical coefficient assumptions. Each part is handled on its own terms; the models are **not** claimed to be mutually equivalent.

## Contents

1. [Apparatus, variables, and assumptions](#1-apparatus-variables-and-assumptions)
2. [Part (a): Correct nonlinear balances](#2-part-a-correct-nonlinear-balances)
3. [Part (b): Linearize the expressly incorrect model](#3-part-b-linearize-the-expressly-incorrect-model)
4. [Part (c): Transfer-function matrix from its definition](#4-part-c-transfer-function-matrix-from-its-definition)
5. [Characteristic polynomial and matrix inverse](#5-characteristic-polynomial-and-matrix-inverse)
6. [Part (d): Poles, stability, and zeros](#6-part-d-poles-stability-and-zeros)
7. [Run the Python example](#7-run-the-python-example)

## 1. Apparatus, variables, and assumptions

A cylindrical, well-mixed tank receives two pure liquid streams and discharges one mixed stream.

| Symbol | Physical quantity | Unit |
|---|---|---|
| $x(t)$ | Mass fraction of A inside tank and at outlet | dimensionless |
| $h(t)$ | Liquid level | m |
| $A_c$ | Constant tank cross-sectional area | m² |
| $q_1,q_2,q$ | Volumetric inlet 1, inlet 2, and outlet flows | m³/s |
| $\rho_1,\rho_2$ | Densities of pure incoming streams | kg/m³ |
| $\rho(x)=\alpha+\beta x$ | Mixture density | kg/m³ |
| $\alpha,\beta$ | Density-law coefficients | kg/m³ |
| $V=A_ch$ | Liquid volume | m³ |

**States:** $[x,h]^T$. **Independent process inputs:** $[q_1,q_2,q]^T$. **Measured outputs:** $[x,h]^T$. All three flow rates can be manipulated independently according to the problem statement; which are actually used as MVs versus treated as DVs depends on the control configuration.

Assumptions from Part (a): perfectly mixed liquid (outlet composition and density equal tank values); stream 1 is pure A ($x_1=1$); stream 2 is pure B ($x_2=0$); constant cross-sectional area; isothermal operation; no reaction; constant inlet densities; density law $\rho=\alpha+\beta x$. Ignore evaporation or any additional sources/sinks. We assume physically admissible $h>0$ and $\rho>0$.

<img width="2048" height="1423" alt="image" src="https://github.com/user-attachments/assets/8a7df2e3-5ba0-4d79-9dd0-8b953fb601c4" />
<img width="2048" height="1423" alt="image" src="https://github.com/user-attachments/assets/ef086426-a77d-43c9-9f74-6c57101c86bb" />

## 2. Part (a): Correct nonlinear balances

### 2.1 Total mass balance

Conservation of total mass: **accumulation = inlet mass flows − outlet mass flow**.

$$
\frac{d}{dt}(\rho A_ch)=\rho_1q_1+\rho_2q_2-\rho q.
$$

Since $\rho=\alpha+\beta x$, $\dot\rho=\beta\dot x$; using the product rule,

$$
\boxed{A_c\left[(\alpha+\beta x)\dot h+\beta h\dot x\right]
=\rho_1q_1+\rho_2q_2-(\alpha+\beta x)q.}
\tag{A1}
$$

The extra $\beta h\dot x$ term matters: the density changes when composition changes. Equating $\dot V=q_1+q_2-q$ without additional assumptions is generally incorrect for variable-density mixing.

### 2.2 Component A mass balance

The stored mass of A is $m_A=\rho x A_ch$. Stream 1 supplies pure A; stream 2 supplies no A; outlet A mass flow equals $\rho xq$:

$$
\boxed{\frac{d}{dt}(\rho xA_ch)=\rho_1q_1-\rho xq.}
\tag{A2}
$$

Expand using the product rule in the form

$$
\frac{d}{dt}(\rho x A_ch)
=x\frac{d}{dt}(\rho A_ch)+\rho A_ch\dot x.
$$

Substitute (A1). Terms $-x\rho q$ cancel on both sides:

$$
\rho A_ch\dot x=\rho_1q_1(1-x)-\rho_2q_2x.
$$

Hence the physically derived composition model is

$$
\boxed{
\dot x=\frac{\rho_1q_1(1-x)-\rho_2q_2x}
{A_ch(\alpha+\beta x)}.}
\tag{A3}
$$

### 2.3 Level dynamics

Rearrange (A1) to isolate $\dot h$:

$$
\boxed{\dot h=
\frac{\rho_1q_1+\rho_2q_2-(\alpha+\beta x)q}
{A_c(\alpha+\beta x)}
-\frac{\beta h}{\alpha+\beta x}\dot x.}
\tag{A4}
$$

Then substitute (A3) if a model containing only the states and inputs is needed:

$$
\boxed{\dot h=
\frac{\rho_1q_1+\rho_2q_2-\rho q}{A_c\rho}
-\frac{\beta[\rho_1q_1(1-x)-\rho_2q_2x]}{A_c\rho^2},\quad \rho=\alpha+\beta x.}
\tag{A5}
$$

**Check:** If $\beta=0$ (constant mixture density), the density-change correction vanishes; the inlet mass flows still need the correct inlet densities. If all densities coincide, the familiar $\dot h=(q_1+q_2-q)/A_c$ follows.

**Steady state for this *correct* model** (with $h_s>0$):

$$
\rho_1q_{1,s}(1-x_s)=\rho_2q_{2,s}x_s,\qquad
\rho_1q_{1,s}+\rho_2q_{2,s}=\rho(x_s)q_s.
$$

These conditions are **not** the same as those of Part (b)'s stipulated incorrect model.

## 3. Part (b): Linearize the expressly incorrect model
<img width="2048" height="1423" alt="image" src="https://github.com/user-attachments/assets/71bd92f4-ef21-4eb9-93b7-36678828a7bc" />
<img width="2048" height="1423" alt="image" src="https://github.com/user-attachments/assets/b0fd4fd3-c1fc-4078-aa47-397a1285e544" />
<img width="2048" height="1423" alt="image" src="https://github.com/user-attachments/assets/e94de619-5f74-40da-b0ce-0a0c31a51915" />


The exam **explicitly** gives the following equations and asks for their linearization, even though they are labeled incorrect:

$$
\boxed{\dot x=f_1=\frac{q_1-qx}{\beta x A_ch},\qquad
\dot h=f_2=\frac{q_1+q_2-q}{\beta^2x^2A_c}.}
\tag{B1}
$$

Do not replace (B1) with (A3)–(A5) while solving Part (b). For this exercise assume $\beta\ne0$, $x_s>0$, and $h_s>0$.

### 3.1 Steady-state conditions for *these equations*

Set $f_{1,s}=f_{2,s}=0$:

$$
\boxed{q_{1,s}=q_sx_s,\qquad q_{1,s}+q_{2,s}=q_s.}
\tag{B2}
$$

### 3.2 Taylor linearization by definition

For $\mathbf z=[x,h,q_1,q_2,q]^T$ and $f_i(\mathbf z)$, the first-order Taylor approximation about $\mathbf z_s$ is

$$
\boxed{\overline{\dot z_i}\simeq\sum_j
\left.\frac{\partial f_i}{\partial z_j}\right|_s\bar z_j,\qquad
\bar z_j=z_j-z_{j,s}.}
$$

The constant term $f_i(\mathbf z_s)$ is zero because the expansion point is steady. Higher-order deviation products are neglected.

For $f_1=(q_1/x-q)/(\beta A_ch)$:

$$
\begin{aligned}
\left.\frac{\partial f_1}{\partial x}\right|_s
&=-\frac{q_{1,s}}{\beta A_ch_sx_s^2}
=-\frac{q_s}{\beta x_sA_ch_s}=:a_{11},\\
\left.\frac{\partial f_1}{\partial h}\right|_s&=0,\\
\left.\frac{\partial f_1}{\partial q_1}\right|_s&=\frac1{\beta x_sA_ch_s},\\
\left.\frac{\partial f_1}{\partial q_2}\right|_s&=0,\\
\left.\frac{\partial f_1}{\partial q}\right|_s&=-\frac1{\beta A_ch_s}.
\end{aligned}
$$

For $f_2=(q_1+q_2-q)/(\beta^2x^2A_c)$:

$$
\begin{aligned}
\left.\frac{\partial f_2}{\partial x}\right|_s&=0, &
\left.\frac{\partial f_2}{\partial h}\right|_s&=0,\\
\left.\frac{\partial f_2}{\partial q_1}\right|_s&=\frac1{\beta^2x_s^2A_c}, &
\left.\frac{\partial f_2}{\partial q_2}\right|_s&=\frac1{\beta^2x_s^2A_c},\\
\left.\frac{\partial f_2}{\partial q}\right|_s&=-\frac1{\beta^2x_s^2A_c}.
\end{aligned}
$$

The $x$-derivative of $f_2$ is zero **at steady state** because it contains the factor $q_{1,s}+q_{2,s}-q_s=0$; $f_2$ is still nonlinear away from steady state.

### 3.3 Part (b) final linear model

$$
\boxed{
\begin{aligned}
\frac{d\bar x}{dt}
&=-\frac{q_s}{\beta x_sA_ch_s}\bar x
+\frac{1}{\beta x_sA_ch_s}\bar q_1
-\frac{1}{\beta A_ch_s}\bar q,\\
\frac{d\bar h}{dt}
&=\frac{1}{\beta^2x_s^2A_c}(\bar q_1+\bar q_2-\bar q).
\end{aligned}}
\tag{B3}
$$

State-space matrices **for Part (b), exactly as linearized from (B1)**:

$$
A_b=\begin{bmatrix}a_{11}&0\\0&0\end{bmatrix},\qquad
B_b=\begin{bmatrix}
\frac1{\beta x_sA_ch_s}&0&-\frac1{\beta A_ch_s}\\
\frac1{\beta^2x_s^2A_c}&\frac1{\beta^2x_s^2A_c}&-\frac1{\beta^2x_s^2A_c}
\end{bmatrix}.
$$

**Source consistency note:** The supplied text for Part (c) uses $B_{c,11}=B_{c,12}=0$ and $B_{c,23}=0$, unlike Part (b), where $\bar q_1$ directly affects $\dot{\bar x}$ and $\bar q$ directly affects $\dot{\bar h}$. Additionally, Part (d) assumes all nonzero $b_{ij}>0$, while the coefficient of $\bar q$ in Part (b)'s $\dot{\bar x}$ equation is negative when $\beta>0$. **Treat Parts (c) and (d) as independently stipulated questions rather than claiming they follow exactly from (B3).**

## 4. Part (c): Transfer-function matrix from its definition


Part (c) supplies this **separate** state model:

$$
\begin{aligned}
\dot{\bar x}&=a_{11}\bar x+a_{12}\bar h+0\bar q_1+0\bar q_2+b_{14}\bar q,\\
\dot{\bar h}&=a_{21}\bar x+a_{22}\bar h+b_{21}\bar q_1+b_{23}\bar q_2+0\bar q.
\end{aligned}
\tag{C1}
$$

### 4.1 Define states, inputs, and measured outputs explicitly

$$
\mathbf x(t)=\begin{bmatrix}\bar x(t)\\\bar h(t)\end{bmatrix},\qquad
\mathbf u(t)=\begin{bmatrix}\bar q_1(t)\\\bar q_2(t)\\\bar q(t)\end{bmatrix},\qquad
\mathbf y(t)=\begin{bmatrix}\bar x(t)\\\bar h(t)\end{bmatrix}.
$$

The overbar denotes a **deviation from steady state**. Capitalized symbols below denote Laplace transforms **of those deviations**.

Write $\dot{\mathbf x}=A\mathbf x+B\mathbf u$ and $\mathbf y=C\mathbf x+D\mathbf u$:

$$
\boxed{
A=\begin{bmatrix}a_{11}&a_{12}\\a_{21}&a_{22}\end{bmatrix},\quad
B=\begin{bmatrix}0&0&b_{14}\\b_{21}&b_{23}&0\end{bmatrix},\quad
C=I_2,\quad D=0_{2\times3}.}
$$

### 4.2 Derive the vector transfer-function definition

For **one** input and output, $G(s)=Y(s)/U(s)$, i.e. $Y(s)=G(s)U(s)$. For multiple inputs and outputs, the corresponding definition is

$$
\boxed{\mathbf Y(s)=G(s)\mathbf U(s),\quad G(s)\text{ is }2\times3.}
$$

Each scalar channel $G_{ij}(s)=Y_i(s)/U_j(s)$ is obtained with **all other independent input deviations zero**.

Take the Laplace transform of $\dot{\mathbf x}=A\mathbf x+B\mathbf u$ with **zero initial state deviations**:

$$
s\mathbf X(s)=A\mathbf X(s)+B\mathbf U(s).
$$

Since $s\mathbf X=sI\mathbf X$,

$$
(sI-A)\mathbf X(s)=B\mathbf U(s),\qquad
\mathbf X(s)=(sI-A)^{-1}B\mathbf U(s).
$$

Use $\mathbf Y=C\mathbf X+D\mathbf U$:

$$
\mathbf Y(s)=[C(sI-A)^{-1}B+D]\mathbf U(s).
$$

Compare with $\mathbf Y(s)=G(s)\mathbf U(s)$:

$$
\boxed{G(s)=C(sI-A)^{-1}B+D.}
$$

Here $C=I$ and $D=0$, hence $\boxed{G(s)=(sI-A)^{-1}B}$.

## 5. Characteristic polynomial and matrix inverse

### 5.1 Characteristic polynomial: definition and purpose

$$
\boxed{p(s)=\det(sI-A).}
$$

Its roots are the **eigenvalues of $A$**, which determine the natural modes and internal stability. To see why, set inputs to zero, $\dot{\mathbf x}=A\mathbf x$, and try $\mathbf x(t)=\mathbf v e^{\lambda t}$, $\mathbf v\ne0$. This implies $(\lambda I-A)\mathbf v=0$; a nonzero $\mathbf v$ exists only if $\det(\lambda I-A)=0$.

For this two-state model:

$$
sI-A=\begin{bmatrix}s-a_{11}&-a_{12}\\-a_{21}&s-a_{22}\end{bmatrix}.
$$

By $\det\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)=ad-bc$:

$$
\boxed{p(s)=(s-a_{11})(s-a_{22})-a_{12}a_{21}}
$$

$$
\boxed{p(s)=s^2-(a_{11}+a_{22})s+(a_{11}a_{22}-a_{12}a_{21}).}
$$

### 5.2 Invert $sI-A$

The $2\times2$ inverse identity is

$$
\begin{bmatrix}a&b\\c&d\end{bmatrix}^{-1}=
\frac1{ad-bc}\begin{bmatrix}d&-b\\-c&a\end{bmatrix}.
$$

Thus

$$
\boxed{(sI-A)^{-1}=\frac1{p(s)}
\begin{bmatrix}s-a_{22}&a_{12}\\a_{21}&s-a_{11}\end{bmatrix}.}
$$

Multiply by the specified input matrix $B$:

$$
\begin{aligned}
G(s)&=\frac1{p(s)}
\begin{bmatrix}s-a_{22}&a_{12}\\a_{21}&s-a_{11}\end{bmatrix}
\begin{bmatrix}0&0&b_{14}\\b_{21}&b_{23}&0\end{bmatrix}\\[3pt]
&=\boxed{\frac1{p(s)}
\begin{bmatrix}
a_{12}b_{21}&a_{12}b_{23}&(s-a_{22})b_{14}\\
(s-a_{11})b_{21}&(s-a_{11})b_{23}&a_{21}b_{14}
\end{bmatrix}}.
\end{aligned}
$$

Read rows as outputs $X,H$ and columns as inputs $Q_1,Q_2,Q$. For example, with the other inputs set to zero:

$$
G_{X,q_1}(s)=\frac{X(s)}{Q_1(s)}=\frac{a_{12}b_{21}}{p(s)}.
$$

This is the scalar **output/input** definition applied to one entry of the matrix. A zero element means **no input-output path**; it is not a right-half-plane zero of a nonzero scalar channel.

## 6. Part (d): Poles, stability, and zeros

Part (d) further stipulates $a_{11}<0$, $a_{12}=a_{21}=a_{22}=0$, with **all nonzero $b_{ij}$ positive**. These assumptions apply to the **Part (c) model**.

### 6.1 Find poles from the characteristic polynomial

$$
A=\begin{bmatrix}a_{11}&0\\0&0\end{bmatrix}
\quad\Rightarrow\quad
\boxed{p(s)=\det(sI-A)=s(s-a_{11}).}
$$

Set $p(s)=0$: $\boxed{s_1=a_{11}<0,\ s_2=0}$. These are the **state eigenvalues**. An individual channel may show only some of them after cancellation.

### 6.2 Reduce each input-output channel before discussing zeros

$$
G(s)=\frac1{s(s-a_{11})}
\begin{bmatrix}0&0&sb_{14}\\(s-a_{11})b_{21}&(s-a_{11})b_{23}&0\end{bmatrix}
=\boxed{\begin{bmatrix}
0&0&\frac{b_{14}}{s-a_{11}}\\
\frac{b_{21}}s&\frac{b_{23}}s&0
\end{bmatrix}}.
$$

| Channel | Reduced transfer function | Pole(s) | Finite numerator zero(s) |
|---|---|---|---|
| $q\to x$ | $b_{14}/(s-a_{11})$ | $a_{11}<0$ | none |
| $q_1\to h$ | $b_{21}/s$ | $0$ | none |
| $q_2\to h$ | $b_{23}/s$ | $0$ | none |

The apparent numerator factors $s$ or $(s-a_{11})$ in the **unreduced** matrix cancel the same factors in the common denominator. Hence they are not zeros of the **reduced scalar channels**.

### 6.3 Stability: BIBO versus marginal (unforced)

The $x$ channel has a negative pole $a_{11}$ and is **asymptotically stable**. The $h$ channels have a pole at zero and integrate a flow imbalance. For $\bar q_1(t)=M$ (step of magnitude $M$) and the other input deviations zero:

$$
H(s)=\frac{b_{21}}s\frac Ms=\frac{b_{21}M}{s^2}
\quad\Rightarrow\quad
\boxed{\bar h(t)=b_{21}Mt}.
$$

A bounded step produces an unbounded mathematical ramp. **The complete input-output system is not BIBO stable**. Its homogeneous state dynamics, with one simple zero eigenvalue and one negative eigenvalue, are **marginally stable** (not asymptotically stable). The ramp only applies while the linear model and physical tank remain valid.

### 6.4 Inverse response and zeros

For a **nonzero scalar transfer function** $G_{ij}(s)=N_{ij}(s)/D_{ij}(s)$, first cancel common factors and then solve $N_{ij}(s)=0$ for its finite zeros. A **right-half-plane zero** can produce inverse response. Here all nonzero reduced numerators are nonzero constants, so **none has a finite right-half-plane zero**: no inverse response of the type tested in this question.

**Advanced distinction:** The MIMO matrix's *transmission zeros* are not found by making every matrix entry zero. They require a rank-based definition (or a Rosenbrock system matrix). This exam analyzes the individual scalar channels, not a general MIMO zero-finding problem.

## 7. Run theexample

![mixing_part_d_step_responses.png](mixing_part_d_step_responses.png)

The script:

- Symbolically derives the correct Part (a) balances and checks conservation identities.
- Computes and prints every Jacobian entry for Part (b), including its $q$-coefficient in the level equation.
- Constructs **a separate** Part (c) $A,B,C,D$ model; calculates $p(s)$, $(sI-A)^{-1}$, and $G(s)$.
- Imposes Part (d)'s assumptions, simplifies each scalar channel, finds eigenvalues, and checks inverse-response claims.
- Simulates illustrative Part (d) step responses and saves `mixing_part_d_step_responses.png`.

All numerical constants are **illustrative**, not measurements from the exam.

---

### Exam recap

$$
\boxed{
\begin{gathered}
\text{SISO: }G_{ij}(s)=Y_i(s)/U_j(s)\quad\text{(all other input deviations }=0),\\
\text{MIMO: }\mathbf Y(s)=G(s)\mathbf U(s),\\
G(s)=C(sI-A)^{-1}B+D,\\
p(s)=\det(sI-A),\\
\text{Internal stability: check all state eigenvalues},\\
\text{Scalar channel zeros: simplify }G_{ij}(s)\text{, then solve its numerator }=0.
\end{gathered}}
$$

# CBE 162 — Four Transfer Functions: Step Responses and First-Order Approximation

 understand how poles, zeros, gain, time constants, and damping ratio explain the **unit-step response**, and when a standard first-order model is a useful approximation.

> **Answer key:** (a) Yes — critically damped; (b) No — lead–lag with a large instantaneous overshoot; (c) Yes — overdamped with a dominant slow pole; (d) No — underdamped. These are the source's qualitative judgments; a first-order approximation is not mathematically exact for (a) or (c).

## 1. Problem statement

For the following process transfer functions, compare their responses to a positive unit step and assess whether a **standard zero-free first-order transfer function** adequately captures the response:

| Case | Process transfer function | Key behavior | Key's first-order approximation verdict |
|---|---|---|---|
| (a) | $G_1(s)=\dfrac{K}{(10s+1)(10s+1)}$ | Critically damped, two repeated real poles | **Yes (qualitative)** |
| (b) | $G_2(s)=K\dfrac{20s+1}{10s+1}$ | Lead–lag; jumps above the final value | **No** |
| (c) | $G_3(s)=K\dfrac{0.5s+1}{(10s+1)(s+1)}$ | Overdamped; one slow dominant pole | **Yes** |
| (d) | $G_4(s)=\dfrac{K}{100s^2+10s+1}$ | Underdamped; oscillatory overshoot | **No** |

We choose **$K=1$** for plotting. All four transfer functions have the same DC gain $G_i(0)=1$, so their different responses arise from their dynamics, not different final values. Time is in the units implicit in the given coefficients.

## 2. Theory: from transfer function to step response

For a linear time-invariant process with **zero initial deviations**:

$$
G(s) = \frac{Y(s)}{U(s)} \quad \Rightarrow \quad Y(s) = G(s)U(s).
$$

A unit step $u(t) = 1$ for $t \geq 0$ has transform $U(s) = 1/s$. Thus:

$$
\boxed{Y(s) = \frac{G(s)}{s}}, \qquad y(t) = \mathcal{L}^{-1}\left\lbrace\frac{G(s)}{s}\right\rbrace.
$$

For stable processes, the final value theorem gives:

$$y(\infty)=\lim_{s\to0}sY(s)=G(0)=K.$$

The initial value theorem gives:

$$y(0^+)=\lim_{s\to\infty}sY(s)=\lim_{s\to\infty}G(s),$$

where the limit is applicable. In particular, if numerator and denominator have the same degree, a nonzero direct-feedthrough term may cause an **instantaneous jump** at $t=0^+$.

### Standard forms and definitions

**Zero-free first-order process:**

$$G_{\mathrm{FO}}(s)=\frac{K}{\tau s+1},\qquad y_{\mathrm{FO}}(t)=K(1-e^{-t/\tau}).$$

For $\tau>0$, its response is monotonic. At $t=\tau$, it has completed about $63.2\%$ of its change.

**Second-order process without a numerator zero:**

$$G_{\mathrm{SO}}(s)=\frac{K\omega_n^2}{s^2+2\zeta\omega_ns+\omega_n^2}.$$

- $\omega_n$: natural frequency; $\zeta$: dimensionless damping ratio.
- $\zeta=1$: critically damped (repeated real pole).
- $\zeta>1$: overdamped (distinct real negative poles).
- $0<\zeta<1$: underdamped (complex-conjugate poles, damped oscillations).

**Lead–lag process:**

$$G(s)=K\frac{\tau_zs+1}{\tau_ps+1}.$$

The zero influences the transient, and equal numerator/denominator degree yields a direct-feedthrough path. It may not behave like a standard zero-free first-order model even if its denominator is first degree.

## 3. Case (a) — Critically damped

$$G_1(s)=\frac{K}{(10s+1)^2}=\frac{K}{100s^2+20s+1}.$$

Normalize the denominator by 100:

$$s^2+0.2s+0.01.$$

Compare with $s^2+2\zeta\omega_ns+\omega_n^2$:

$$\omega_n=0.1,\qquad 2\zeta\omega_n=0.2 \quad\Rightarrow\quad \boxed{\zeta=1}.$$

The repeated poles are $s=-0.1,-0.1$. For a unit step:

$$Y_1(s)=\frac{K}{s(10s+1)^2}.$$

Inverse Laplace gives:

$$\boxed{y_1(t)=K\left[1-\left(1+\frac{t}{10}\right)e^{-t/10}\right]}.$$

Checks: $y_1(0^+)=0$ and $y_1(\infty)=K$. The response has no oscillation or overshoot, so the **supplied key accepts a qualitative first-order approximation**. **Caution:** repeated poles mean the response is genuinely second order, with zero initial slope; a zero-free first-order model cannot match that early-time curvature exactly.

## 4. Case (b) — Lead–lag with instantaneous jump

$$G_2(s)=K\frac{20s+1}{10s+1}.$$

The normalized parameters are $\tau_z=20$ and $\tau_p=10$, giving a **zero** at $s=-0.05$ and a **pole** at $s=-0.1$. Both are in the left half-plane: the process is stable and minimum-phase.

For a unit step:

$$\frac{Y_2(s)}K=\frac{20s+1}{s(10s+1)}=\frac1s+\frac1{s+0.1}.$$

Thus:

$$\boxed{y_2(t)=K(1+e^{-0.1t}),\quad t\geq0}.$$

Initial and final values:

$$y_2(0^+)=2K,\qquad y_2(\infty)=K.$$

The output **jumps immediately from 0 to $2K$**, then decays monotonically to $K$. For $K>0$, this is a 100% overshoot relative to the final change, caused by direct feedthrough and the numerator zero, **not** by complex poles. A standard zero-free first-order model begins at zero and cannot reproduce the jump or this overshoot. **Answer: No.**

> Note: "Lead–lag" is a family of first-degree numerator/denominator transfer functions; the specific lag/lead classification depends on the relative time constants. Here the numerator time constant exceeds the denominator time constant.

## 5. Case (c) — Overdamped with a dominant pole

$$G_3(s)=K\frac{0.5s+1}{(10s+1)(s+1)}=K\frac{0.5s+1}{10s^2+11s+1}.$$

Divide the denominator by 10 to match standard form:

$$s^2+1.1s+0.1.$$

Therefore:

$$\omega_n=\sqrt{0.1}\approx0.3162,\qquad
\zeta=\frac{1.1}{2\sqrt{0.1}}\approx\boxed{1.739}>1.$$

Poles and zero:

$$p_1=-0.1\;(\tau=10),\qquad p_2=-1\;(\tau=1),\qquad z=-2\;(\tau_z=0.5).$$

For a unit step, partial fractions give:

$$\frac{Y_3(s)}K=\frac1s-\frac{19}{18}\frac1{s+0.1}+\frac1{18}\frac1{s+1}.$$

Hence:

$$\boxed{y_3(t)=K\left(1-\frac{19}{18}e^{-0.1t}+\frac1{18}e^{-t}\right)}.$$

There is no step jump or overshoot. The fast term $e^{-t}$ dies out much sooner than the slow term $e^{-0.1t}$. Since the slow pole dominates, the simplified model

$$\boxed{G_{3,\mathrm{approx}}(s)=\frac{K}{10s+1}}$$

is often useful at longer time scales. It is **not exact** and will differ during the initial transient. **Answer: Yes.**

## 6. Case (d) — Underdamped oscillatory response

$$G_4(s)=\frac{K}{100s^2+10s+1}.$$

Normalize:

$$G_4(s)=\frac{K/100}{s^2+0.1s+0.01}.$$

Match $s^2+2\zeta\omega_ns+\omega_n^2$:

$$\omega_n=0.1,\qquad 2\zeta(0.1)=0.1\quad\Rightarrow\quad\boxed{\zeta=0.5}.$$

Its poles are:

$$\boxed{s=-0.05\pm j0.08660}.$$

The damped natural frequency is:

$$\omega_d=\omega_n\sqrt{1-\zeta^2}\approx0.08660.$$

The exact unit-step response is:

$$\boxed{y_4(t)=K\left[1-e^{-0.05t}\left(\cos(\omega_dt)+\frac{0.05}{\omega_d}\sin(\omega_dt)\right)\right]}.$$

The maximum fractional overshoot is:

$$
M_p = \exp\left[-\frac{\pi\zeta}{\sqrt{1-\zeta^2}}\right] \approx \boxed{0.163\;(16.3\%)}.
$$

The oscillatory overshoot cannot be represented by a stable, zero-free first-order process. **Answer: No.**

## 7.plot all four unit-step responses



```python
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal

K = 1.0
T_END = 150.0
t = np.linspace(0, T_END, 3001)

systems = {
    "(a) Critically damped": signal.TransferFunction([K], [100, 20, 1]),
    "(b) Lead–lag": signal.TransferFunction([20*K, K], [10, 1]),
    "(c) Overdamped": signal.TransferFunction([0.5*K, K], [10, 11, 1]),
    "(d) Underdamped": signal.TransferFunction([K], [100, 10, 1]),
}

fig, ax = plt.subplots(figsize=(11, 6))
for label, system in systems.items():
    time, response = signal.step(system, T=t)
    ax.plot(time, response, linewidth=2, label=label)

ax.axhline(K, linestyle="--", alpha=0.6, label="Final value K=1")
ax.set(xlabel="Time (model units)", ylabel="Output deviation y(t)",
       title="CBE 162 — Unit-Step Responses", xlim=(0, T_END))
ax.legend()
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(Path(__file__).with_name("four_step_responses.png"), dpi=180)
plt.show()
```

![Four unit-step responses](four_step_responses.png)

**Reading the figure:** (a) and (c) rise without overshoot; (b) jumps immediately to 2 then decays to 1; (d) overshoots and oscillates before settling at 1.

## 8. Exam comparison and takeaways

| Feature | (a) | (b) | (c) | (d) |
|---|---|---|---|---|
| Characteristic poles | $-0.1,-0.1$ | $-0.1$ | $-0.1,-1$ | $-0.05\pm j0.0866$ |
| Finite zero | None | $-0.05$ | $-2$ | None |
| $y(0^+)$ for unit step, $K=1$ | 0 | 2 | 0 | 0 |
| $y(\infty)$, $K=1$ | 1 | 1 | 1 | 1 |
| Oscillation | No | No | No | Yes |
| Overshoot | No | Yes, instantaneous | No | Yes, ≈16.3% |
| Key's first-order approximation verdict | Yes | No | Yes | No |

**Critical distinctions:**

1. **Order** is determined by the poles of the reduced transfer function, not merely by whether a response looks smooth.
2. **Damping** describes the second-order denominator's poles, but numerator zeros can affect overshoot independently.
3. A **first-order approximation** means replacing the dynamic behavior with $K/(\tau s+1)$; it may be useful even when the true model is second order, but it must be validated against the desired accuracy.
4. A **right-half-plane zero** can cause inverse response, but none of these four examples has a right-half-plane zero.
5. The plot distinguishes the four shapes more effectively than their identical steady-state gain $K$.



The formulas in this document use the given transfer functions and the supplied answer-key classifications. The detailed inverse Laplace responses, pole/zero calculations, and approximation caveats are supplementary derivations.


