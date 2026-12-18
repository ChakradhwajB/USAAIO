# Chapter 12 — Convexity and Gradient Descent

**What this chapter is for.** Convexity is the property that makes optimization reliable: a convex function bends upward everywhere, so every local minimum is a global minimum and first-order conditions are sufficient. **Gradient descent** is the algorithm that follows $-\nabla f$ downhill. This chapter defines convex sets and convex functions, proves the first- and second-order tests for convexity, proves Jensen's inequality, establishes optimality conditions, and proves convergence rates for gradient descent — including the $O(1/k)$ rate for smooth convex functions and linear convergence for quadratics.

**What you need from earlier chapters.** Chapter 8 (gradients, Hessians, Taylor's theorem), Chapter 5 (eigenvalues, positive semidefinite matrices, spectral theorem), Chapter 7 (Taylor's theorem and the Mean Value Theorem).

---

## 12.1 Convex sets

> **Definition 12.1 (Convex set).** A set $C\subseteq\mathbb{R}^n$ is **convex** if for every $x,y\in C$ and every $\theta\in[0,1]$,
> $$(1-\theta)x+\theta y\in C.$$
> In words: the line segment between any two points of $C$ stays entirely inside $C$.

```
   Convex sets                     Nonconvex sets
   ------------                    ---------------
     ____                            ____
    /    \                          /    \
   |  C   |   any two points        |  C   |   segment leaves C
    \____/    segment inside         \____/    (crescent/annulus etc.)
     disk                            crescent

   Halfspace: one side of a line    Two disjoint blobs
   +----------------------          +----+     +----+
   |  C (shaded side)     |     C   | C  |     | C  |
   +----------------------          +----+     +----+
```

**Examples and non-examples.**

- A line segment, a line, a subspace, and $\mathbb{R}^n$ itself are convex.
- A **ball** $B(a,r)=\{x:\|x-a\|\le r\}$ is convex.
- A **halfspace** $\{x:a^\top x\le b\}$ is convex (and so is $\{x:a^\top x\ge b\}$).
- The **positive orthant** $\{x\in\mathbb{R}^n:x_i\ge0\text{ for all }i\}$ is convex.
- The boundary of a circle (a circle, not a disk) is **not** convex: two points on opposite sides have a chord through the interior, outside the circle.
- The set $\{(x,y):y\ge x^2\}$ (above a parabola) is convex; the set $\{(x,y):y\le x^2\}$ below is not.

**Theorem 12.2 (Balls are convex).** For any $a\in\mathbb{R}^n$ and $r\ge0$, $B(a,r)$ is convex.

**Proof.** Let $x,y\in B(a,r)$ and $\theta\in[0,1]$. Put $z=(1-\theta)x+\theta y$. Then
$$z-a=(1-\theta)(x-a)+\theta(y-a).$$
By the triangle inequality and homogeneity of the norm (Chapter 1),
$$\|z-a\|\le(1-\theta)\|x-a\|+\theta\|y-a\|\le(1-\theta)r+\theta r=r,$$
so $z\in B(a,r)$. $\square$

**Theorem 12.3 (Halfspaces are convex).** For any $a\in\mathbb{R}^n$ and $b\in\mathbb{R}$, the set $H=\{x:a^\top x\le b\}$ is convex.

**Proof.** Let $x,y\in H$ and $\theta\in[0,1]$. Using linearity of the dot product,
$$a^\top\big((1-\theta)x+\theta y\big)=(1-\theta)a^\top x+\theta a^\top y\le(1-\theta)b+\theta b=b,$$
so the convex combination lies in $H$. $\square$

**Theorem 12.4 (Intersections of convex sets are convex).** If $C_1,\dots,C_m$ are convex sets, then $\bigcap_{i=1}^m C_i$ is convex. (The same holds for any collection, finite or infinite.)

**Proof.** Let $x,y\in\bigcap_i C_i$ and $\theta\in[0,1]$. For each $i$, $x,y\in C_i$, so $(1-\theta)x+\theta y\in C_i$ by convexity of $C_i$. Since this holds for every $i$, the combination lies in the intersection. $\square$

**Convex hull.** The **convex hull** of a set $S$ is the intersection of all convex sets containing $S$, equivalently the set of all finite convex combinations $\sum_{i=1}^k\theta_i x_i$ with $x_i\in S$, $\theta_i\ge0$, $\sum_i\theta_i=1$. It is the smallest convex set containing $S$. (The equivalence can be proved by checking that the set of finite convex combinations is convex and contains $S$, and is contained in every convex set containing $S$; the intersection description is therefore equal to it.)

---

## 12.2 Convex functions

> **Definition 12.5 (Convex function).** Let $C\subseteq\mathbb{R}^n$ be a convex set. A function $f:C\to\mathbb{R}$ is **convex** if for all $x,y\in C$ and all $\theta\in[0,1]$,
> $$f\big((1-\theta)x+\theta y\big)\le(1-\theta)f(x)+\theta f(y).$$
> The function is **strictly convex** if the inequality is strict for all $x\neq y$ and all $\theta\in(0,1)$.

**Geometric meaning.** The graph of a convex function lies **below** the chord between any two of its points. In one dimension, the secant line between $(x,f(x))$ and $(y,f(y))$ lies above the graph.

```
   Convex: f(θx+(1-θ)y) ≤ θf(x)+(1-θ)f(y)      Nonconvex: graph above chord
        |            ___                            |        ___
        |         __/   \__                         |      _/   \_
        |       _/  chord  \_                       |    _/  chord \_
        |     _/    (above)  \_                     |  _/  (below)   \_
        +----+---------+------+-->                  +----------------+-->
             x       midpoint   y                         x          y
   graph below chord                                graph above chord
```

**Examples of convex functions.**

1. **Affine functions** $f(x)=a^\top x+b$ are convex (with equality in the definition):
   $$f((1-\theta)x+\theta y)=a^\top((1-\theta)x+\theta y)+b=(1-\theta)(a^\top x+b)+\theta(a^\top y+b).$$
2. **Norms** $f(x)=\|x\|$ are convex, by the triangle inequality and homogeneity:
   $$\|(1-\theta)x+\theta y\|\le(1-\theta)\|x\|+\theta\|y\|.$$
3. **Squared norm** $f(x)=\|x\|^2=x^\top x$ is convex (its Hessian is $2I$, positive definite; the second-order test below proves it).
4. **Exponential** $f(x)=e^x$ is convex (its second derivative $e^x>0$; see below).
5. **Pointwise maximum** of convex functions is convex. If $f_1,\dots,f_m$ are convex, $f(x)=\max_i f_i(x)$ satisfies, for $z=(1-\theta)x+\theta y$,
   $$f(z)=\max_i f_i(z)\le\max_i\big((1-\theta)f_i(x)+\theta f_i(y)\big)\le(1-\theta)\max_i f_i(x)+\theta\max_i f_i(y),$$
   using monotonicity of max for the last step. So $f$ is convex.
6. **Composition with an affine map:** if $f$ is convex and $A$ is any matrix, $g(x)=f(Ax+b)$ is convex. Indeed, $A((1-\theta)x+\theta y)+b=(1-\theta)(Ax+b)+\theta(Ay+b)$, so the convexity definition for $f$ applied to $Ax+b$ and $Ay+b$ gives it.
7. **Sum of convex functions** is convex: apply the inequalities term by term; weights $\alpha_i\ge0$ also preserve convexity.
8. The function $f(x,y)=x^2+y^2$ is convex, while $f(x,y)=xy$ is not (its Hessian has eigenvalues $1$ and $-1$, so it is indefinite; check $f((1,0)+(0,1))/2$ vs average).

### First-order characterization of convexity

> **Theorem 12.6 (Tangent planes lie below the graph).** Let $f$ be differentiable on an open convex set $C$. Then $f$ is convex if and only if, for all $x,y\in C$,
> $$f(y)\ge f(x)+\nabla f(x)^\top(y-x). \tag{12.1}$$
> In words: a convex function lies above every tangent plane (the first-order Taylor approximation is a global lower bound).

**Proof.** (⇒) Suppose $f$ is convex. Fix $x,y\in C$ and let $d=y-x$. For $\theta\in(0,1]$, convexity applied to $x+\theta d=(1-\theta)x+\theta y$ gives
$$f(x+\theta d)\le(1-\theta)f(x)+\theta f(y)=f(x)+\theta\big(f(y)-f(x)\big).$$
Rearrange and divide by $\theta>0$:
$$\frac{f(x+\theta d)-f(x)}{\theta}\le f(y)-f(x).$$
Let $\theta\to0^+$. The left side tends to the directional derivative $\nabla f(x)^\top d$ (Theorem 8.7 and the definition of the derivative along a line). Hence
$$\nabla f(x)^\top(y-x)\le f(y)-f(x),$$
which rearranges to (12.1).

(⇐) Suppose (12.1) holds for all $x,y\in C$. Fix $x,y\in C$ and $\theta\in[0,1]$, and let $z=(1-\theta)x+\theta y=\theta y+(1-\theta)x$. Apply (12.1) with base point $z$ to the point $x$, and separately to $y$:
$$f(x)\ge f(z)+\nabla f(z)^\top(x-z),\qquad f(y)\ge f(z)+\nabla f(z)^\top(y-z).$$
Multiply the first by $1-\theta$, the second by $\theta$, and add:
$$(1-\theta)f(x)+\theta f(y)\ge f(z)+\nabla f(z)^\top\big((1-\theta)(x-z)+\theta(y-z)\big).$$
But $z=(1-\theta)x+\theta y$, so $(1-\theta)(x-z)+\theta(y-z)=z-z=0$. Hence
$$f(z)\le(1-\theta)f(x)+\theta f(y),$$
so $f$ is convex. $\square$

**Consequence (first-order optimality preview).** If $f$ is convex and differentiable and $\nabla f(x^*)=0$, then (12.1) gives $f(y)\ge f(x^*)$ for every $y$: any critical point is a global minimum.

### Second-order characterization of convexity

**Lemma 12.7 (One-dimensional test).** Let $g$ be twice differentiable on an interval $I\subseteq\mathbb{R}$. Then $g$ is convex if and only if $g''(t)\ge0$ for all $t\in I$.

**Proof.** (⇒) Suppose $g$ is convex. By Theorem 12.6 in one dimension, for any $u<v$,
$$g(v)\ge g(u)+g'(u)(v-u),\qquad g(u)\ge g(v)+g'(v)(u-v).$$
Rearranging the second: $g(v)-g(u)\le g'(v)(v-u)$. Rearranging the first: $g(v)-g(u)\ge g'(u)(v-u)$. Since $v-u>0$,
$$g'(u)\le\frac{g(v)-g(u)}{v-u}\le g'(v).$$
So $g'$ is nondecreasing. Then for $h>0$, $g''(u)=\lim_{h\to0}\frac{g'(u+h)-g'(u)}{h}\ge0$ because the numerator is $\ge0$.

(⇐) Suppose $g''(t)\ge0$ for all $t$. Then $g'$ is nondecreasing: for $u<v$, by the Mean Value Theorem (Theorem 0.11) applied to $g'$, $g'(v)-g'(u)=g''(c)(v-u)\ge0$. Fix $x,y\in I$ and $z=(1-\theta)x+\theta y$. Apply the second-order Taylor formula (Theorem 7.24) to $g$ around $z$ with increment $x-z$: there exists $c_1$ between $z$ and $x$ with
$$g(x)=g(z)+g'(z)(x-z)+\frac12 g''(c_1)(x-z)^2\ge g(z)+g'(z)(x-z).$$
Similarly around $z$ with increment $y-z$: $g(y)\ge g(z)+g'(z)(y-z)$. Taking the convex combination $(1-\theta)$ of the first and $\theta$ of the second gives
$$(1-\theta)g(x)+\theta g(y)\ge g(z)+g'(z)\big((1-\theta)(x-z)+\theta(y-z)\big)=g(z),$$
so $g$ is convex. $\square$

> **Theorem 12.8 (Hessian test for convexity).** Let $f$ be twice continuously differentiable on an open convex set $C\subseteq\mathbb{R}^n$. Then $f$ is convex if and only if its Hessian $H_f(x)$ is **positive semidefinite** at every $x\in C$: $v^\top H_f(x)v\ge0$ for all $v\in\mathbb{R}^n$.

**Proof.** For each fixed $x\in C$ and direction $d\in\mathbb{R}^n$, consider the one-variable function $g(t)=f(x+td)$ on an interval of $t$ values for which $x+td\in C$ (an interval because $C$ is convex). By the chain rule (Corollary 8.15 and its second derivative formula in Theorem 8.20),
$$g''(t)=d^\top H_f(x+td)\,d.$$

(⇒) If $f$ is convex, then for any $x_1,x_2\in C$, writing $x_1=x+td$, $x_2=x+sd$ and using convexity of $f$,
$$g((1-\theta)t+\theta s)=f\big((1-\theta)(x+td)+\theta(x+sd)\big)\le(1-\theta)g(t)+\theta g(s),$$
so $g$ is convex. By Lemma 12.7, $g''(0)\ge0$, i.e. $d^\top H_f(x)d\ge0$. Since $d$ was arbitrary, $H_f(x)$ is positive semidefinite.

(⇐) Suppose $H_f(x)$ is positive semidefinite for every $x$. Fix $x\in C$ and $d$; then for every $t$ with $x+td\in C$, $g''(t)=d^\top H_f(x+td)d\ge0$. By Lemma 12.7, $g$ is convex. Taking $x_1,x_2\in C$ and $d=x_2-x_1$, the point $(1-\theta)x_1+\theta x_2=x_1+\theta d$ gives
$$f\big((1-\theta)x_1+\theta x_2\big)=g(\theta)\le(1-\theta)g(0)+\theta g(1)=(1-\theta)f(x_1)+\theta f(x_2),$$
so $f$ is convex. $\square$

**Examples using the Hessian test.**

- $f(x)=\frac12 x^\top A x+b^\top x+c$ with $A$ symmetric has $H_f=A$; it is convex iff $A$ is positive semidefinite. If $A$ is positive definite, $f$ is strictly convex.
- $f(x)=\|Ax-b\|^2$ has Hessian $2A^\top A$, which is always positive semidefinite because $v^\top(2A^\top A)v=2\|Av\|^2\ge0$. So least squares is a convex optimization problem.
- $f(x)=\log(1+e^{a^\top x})$ (logistic loss for one example) is convex: its Hessian is $\sigma(a^\top x)(1-\sigma(a^\top x))aa^\top$, a nonnegative scalar times $aa^\top$, PSD. (Derivative: $\nabla f=\sigma(a^\top x)a$; differentiate again with $\sigma'=\sigma(1-\sigma)$ from Theorem 8.27.)
- $f(x_1,x_2)=x_1^2-x_2^2$ has Hessian $\operatorname{diag}(2,-2)$, indefinite, so not convex (it is a saddle).

### Jensen's inequality

> **Theorem 12.9 (Jensen's inequality).** Let $f$ be convex and differentiable on an open convex set $C$, and let $X$ be a random variable taking values in $C$ with finite expectation $\mathbb{E}[X]\in C$. Then
> $$f\big(\mathbb{E}[X]\big)\le\mathbb{E}\big[f(X)\big].$$

**Proof.** Let $\mu=\mathbb{E}[X]$. Apply the first-order characterization (Theorem 12.6) with base point $\mu$ and $y=X$: for every outcome,
$$f(X)\ge f(\mu)+\nabla f(\mu)^\top(X-\mu).$$
Take expectations of both sides. The left side gives $\mathbb{E}[f(X)]$. On the right,
$$\mathbb{E}\big[f(\mu)+\nabla f(\mu)^\top(X-\mu)\big]=f(\mu)+\nabla f(\mu)^\top\big(\mathbb{E}[X]-\mu\big)=f(\mu)+0=f(\mu),$$
by linearity of expectation and $\mathbb{E}[X]=\mu$. Hence $\mathbb{E}[f(X)]\ge f(\mu)$. $\square$

**Examples.**

- $f(x)=x^2$: $\mathbb{E}[X^2]\ge(\mathbb{E}[X])^2$, recovering $\operatorname{Var}(X)\ge0$.
- $f(x)=-\ln x$ on $x>0$ is convex ($f''=1/x^2>0$): $-\ln(\mathbb{E}[X])\le\mathbb{E}[-\ln X]$, i.e. $\mathbb{E}[\ln X]\le\ln\mathbb{E}[X]$.
- $f(x)=e^{tx}$: $e^{t\mathbb{E}[X]}\le\mathbb{E}[e^{tX}]$, i.e. $M_X(t)\ge e^{t\mathbb{E}[X]}$ (a simple lower bound on the MGF).

---

## 12.3 Convex optimization and optimality conditions

A **convex optimization problem** is
$$\min_{x\in C}\;f(x),$$
where $C\subseteq\mathbb{R}^n$ is a convex set and $f:C\to\mathbb{R}$ is convex. The central fact: no spurious local minima.

**Theorem 12.10 (Local minima are global; strict convexity gives uniqueness).** Let $f$ be convex on a convex set $C$.

1. Every local minimizer of $f$ on $C$ is a global minimizer.
2. If $f$ is strictly convex, the global minimizer is unique.

**Proof.** (1) Let $x^*$ be a local minimizer: there is $\delta>0$ such that $f(x)\ge f(x^*)$ for all $x\in C$ with $\|x-x^*\|<\delta$. Suppose for contradiction that some $y\in C$ has $f(y)<f(x^*)$. For small $\theta\in(0,1)$, the point $z_\theta=(1-\theta)x^*+\theta y$ lies in $C$ (convexity of $C$) and is within $\delta$ of $x^*$. By convexity of $f$,
$$f(z_\theta)\le(1-\theta)f(x^*)+\theta f(y)<(1-\theta)f(x^*)+\theta f(x^*)=f(x^*).$$
This contradicts $x^*$ being a local minimizer (for small $\theta$, $z_\theta$ is close to $x^*$ yet has lower value). Hence no such $y$ exists: $x^*$ is global.

(2) Suppose $x\neq y$ both attain the minimum $f^*$. By strict convexity, $f\big(\frac12 x+\frac12 y\big)<\frac12 f(x)+\frac12 f(y)=f^*$, contradicting that $f^*$ is the minimum. $\square$

**Theorem 12.11 (First-order optimality conditions for convex problems).** Let $f$ be differentiable and convex on a convex set $C$.

1. **(Unconstrained)** If $C=\mathbb{R}^n$, then $x^*$ is a global minimizer if and only if $\nabla f(x^*)=0$.
2. **(Constrained)** For general convex $C$, $x^*$ is a global minimizer if and only if
   $$\nabla f(x^*)^\top(y-x^*)\ge0\qquad\text{for all }y\in C. \tag{12.2}$$

**Proof.** (1) If $x^*$ is a global minimizer, it is in particular a local minimizer, so $\nabla f(x^*)=0$ by Problem 8.12 (Fermat's theorem in several variables). Conversely, if $\nabla f(x^*)=0$, then the first-order convexity inequality (Theorem 12.6) gives $f(y)\ge f(x^*)+0=f(x^*)$ for all $y$, so $x^*$ is global.

(2) (⇒) Suppose $x^*$ is optimal and fix $y\in C$. For $t\in(0,1]$, convexity of $C$ gives $x^*+t(y-x^*)\in C$, so optimality gives
$$f\big(x^*+t(y-x^*)\big)-f(x^*)\ge0.$$
Divide by $t>0$ and let $t\to0^+$: the limit is the directional derivative $\nabla f(x^*)^\top(y-x^*)$ (Theorem 8.7), so $\nabla f(x^*)^\top(y-x^*)\ge0$.

(⇐) Suppose (12.2) holds. For any $y\in C$, the first-order characterization of convexity (Theorem 12.6) gives
$$f(y)\ge f(x^*)+\nabla f(x^*)^\top(y-x^*)\ge f(x^*),$$
so $x^*$ minimizes $f$ over $C$. $\square$

```
   Geometric view of the constrained condition

         level sets of f (oval curves)
              ___----___
            /     C      \
           |   x*         |    C is the shaded convex region
           |  -∇f(x*)    |    At optimum x*, the direction of steepest
            \___       __/    descent -∇f(x*) points outside C:
                -----         ∇f(x*)^T (y - x*) ≥ 0 for all y ∈ C
```

**Example 12.12 (Constraint active at the boundary).** Minimize $f(x)=(x-2)^2$ over $C=[0,1]$. The unconstrained minimizer is $x=2$, which is outside $C$. Since $f'(x)=2(x-2)<0$ on $[0,1]$, $f$ is decreasing there; the constrained minimum is $x^*=1$. Verify (12.2): $f'(1)=2(1-2)=-2$, and for every $y\in[0,1]$, $y-1\le0$, so $f'(1)(y-1)=(-2)(y-1)\ge0$. The condition holds. At $x^*=1$ the gradient is not zero; the constraint is **active** and blocks further descent. $\checkmark$

**Example 12.13 (Least squares is convex optimization).** For $f(x)=\frac12\|Ax-b\|^2$, the Hessian is $A^\top A$, positive semidefinite (Theorem 12.8). By Theorem 12.8, $f$ is convex. By Theorem 12.11(1), any $x$ satisfying $A^\top(Ax-b)=0$ — the normal equations (Chapter 6) — is a global minimizer. $\checkmark$

---

## 12.4 Gradient descent

**Algorithm.** Start at $x_0\in\mathbb{R}^n$ and repeat
$$x_{k+1}=x_k-\eta\nabla f(x_k),\qquad k=0,1,2,\dots,$$
where $\eta>0$ is the **step size** (learning rate). Each step moves in the direction of steepest descent (Theorem 8.8).

To prove convergence we assume $f$ is **$L$-smooth**: differentiable and
$$\|\nabla f(x)-\nabla f(y)\|\le L\|x-y\|\qquad\text{for all }x,y. \tag{12.3}$$
For twice differentiable functions, an equivalent sufficient condition is that all eigenvalues of $H_f(x)$ are at most $L$ for all $x$ (by the Mean Value Theorem along lines; e.g., quadratic $f=\frac12x^\top Ax$ has $L=\lambda_{\max}(A)$).

**Lemma 12.14 (Descent lemma).** If $f$ is differentiable and $L$-smooth, then for all $x,y$,
$$f(y)\le f(x)+\nabla f(x)^\top(y-x)+\frac{L}{2}\|y-x\|^2. \tag{12.4}$$

**Proof.** Fix $x,y$ and let $d=y-x$. Define $h(t)=f(x+td)$ for $t\in[0,1]$. By the scalar chain rule (Corollary 8.15), $h'(t)=\nabla f(x+td)^\top d$, which is continuous in $t$ because $L$-smoothness implies $\nabla f$ is continuous. By the Fundamental Theorem of Calculus (Theorem 10.3(2)),
$$f(y)-f(x)=h(1)-h(0)=\int_0^1 h'(t)\,dt=h'(0)+\int_0^1\big(h'(t)-h'(0)\big)\,dt.$$
Here $h'(0)=\nabla f(x)^\top d$. For each $t\in[0,1]$, by Cauchy–Schwarz and $L$-smoothness,
$$h'(t)-h'(0)=\big(\nabla f(x+td)-\nabla f(x)\big)^\top d\le\|\nabla f(x+td)-\nabla f(x)\|\,\|d\|\le L\|td\|\,\|d\|=Lt\|d\|^2.$$
Integrating from $0$ to $1$ gives
$$f(y)-f(x)-\nabla f(x)^\top d\le\int_0^1 Lt\|d\|^2\,dt=\frac{L}{2}\|d\|^2,$$
which rearranges to (12.4). $\square$

**Theorem 12.15 (One step of gradient descent decreases $f$).** Suppose $f$ is $L$-smooth and $x_{k+1}=x_k-\eta g_k$ where $g_k=\nabla f(x_k)$. Then
$$f(x_{k+1})\le f(x_k)-\eta\left(1-\frac{L\eta}{2}\right)\|g_k\|^2. \tag{12.5}$$
If $0<\eta\le1/L$, then
$$f(x_{k+1})\le f(x_k)-\frac{\eta}{2}\|g_k\|^2; \tag{12.6}$$
in particular with $\eta=1/L$, $f(x_{k+1})\le f(x_k)-\frac{1}{2L}\|g_k\|^2$. If $\eta>2/L$, the coefficient $1-L\eta/2$ is negative and the bound allows $f$ to increase (and divergence is possible).

**Proof.** Apply the descent lemma (12.4) with $x=x_k$, $y=x_{k+1}$, so $y-x=-\eta g_k$:
$$f(x_{k+1})\le f(x_k)+g_k^\top(-\eta g_k)+\frac{L}{2}\|-\eta g_k\|^2=f(x_k)-\eta\|g_k\|^2+\frac{L\eta^2}{2}\|g_k\|^2,$$
which factors to (12.5). If $\eta\le1/L$, then $L\eta/2\le1/2$, so $1-L\eta/2\ge1/2$; hence the decrease is at least $\frac{\eta}{2}\|g_k\|^2$. Setting $\eta=1/L$ gives $\eta/2=1/(2L)$. $\square$

**Theorem 12.16 ($O(1/T)$ convergence of gradient descent for convex smooth $f$).** Let $f$ be convex and $L$-smooth, let $x^*$ be a global minimizer, and run gradient descent with step size $\eta=1/L$: $x_{k+1}=x_k-\frac1L\nabla f(x_k)$. Then for every $T\ge1$,
$$f(x_T)-f(x^*)\le\frac{L\|x_0-x^*\|^2}{2T}.$$

**Proof.** Let $g_k=\nabla f(x_k)$. By convexity (Theorem 12.6), $f(x_k)-f(x^*)\le g_k^\top(x_k-x^*)$. By (12.6),
$$f(x_{k+1})-f(x^*)\le f(x_k)-f(x^*)-\frac{1}{2L}\|g_k\|^2\le g_k^\top(x_k-x^*)-\frac{1}{2L}\|g_k\|^2. \tag{12.7}$$
Using $x_{k+1}=x_k-\frac1L g_k$, expand the squared distance to $x^*$:
$$\|x_{k+1}-x^*\|^2=\left\|x_k-x^*-\frac1L g_k\right\|^2=\|x_k-x^*\|^2-\frac{2}{L}g_k^\top(x_k-x^*)+\frac{1}{L^2}\|g_k\|^2.$$
Multiply by $L/2$ and rearrange:
$$g_k^\top(x_k-x^*)-\frac{1}{2L}\|g_k\|^2=\frac{L}{2}\big(\|x_k-x^*\|^2-\|x_{k+1}-x^*\|^2\big).$$
Substituting into (12.7),
$$f(x_{k+1})-f(x^*)\le\frac{L}{2}\big(\|x_k-x^*\|^2-\|x_{k+1}-x^*\|^2\big). \tag{12.8}$$
Sum (12.8) for $k=0,1,\dots,T-1$; the right side telescopes:
$$\sum_{k=1}^{T}\big(f(x_k)-f(x^*)\big)\le\frac{L}{2}\big(\|x_0-x^*\|^2-\|x_T-x^*\|^2\big)\le\frac{L}{2}\|x_0-x^*\|^2. \tag{12.9}$$
By (12.6), $f(x_k)$ is nonincreasing, so $f(x_T)\le f(x_k)$ for $k=1,\dots,T$, hence $T(f(x_T)-f(x^*))\le\sum_{k=1}^T(f(x_k)-f(x^*))$. Combining with (12.9) gives $f(x_T)-f(x^*)\le\frac{L}{2T}\|x_0-x^*\|^2$. $\square$

**Interpretation.** The average excess loss after $T$ steps is at most $L\|x_0-x^*\|^2/(2T)$. To reduce the objective error by a factor of $1000$, gradient descent needs roughly $1000$ times more iterations (typical of black-box first-order methods on general convex smooth functions).

**Theorem 12.17 (Gradient norm convergence, including nonconvex functions).** Let $f$ be $L$-smooth and bounded below by $f_{\inf}=\inf_x f(x)$ (not necessarily convex). Run gradient descent with $\eta=1/L$. Then
$$\min_{0\le k<T}\|\nabla f(x_k)\|^2\le\frac{2L(f(x_0)-f_{\inf})}{T}.$$
In particular, if $f$ is bounded below, $\|\nabla f(x_k)\|\to0$ along the sequence (the sum of squared gradients is finite).

**Proof.** From (12.6) with $\eta=1/L$, $\frac{1}{2L}\|g_k\|^2\le f(x_k)-f(x_{k+1})$. Sum $k=0,\dots,T-1$:
$$\frac{1}{2L}\sum_{k=0}^{T-1}\|g_k\|^2\le f(x_0)-f(x_T)\le f(x_0)-f_{\inf}.$$
Hence $\sum_{k=0}^{T-1}\|g_k\|^2\le2L(f(x_0)-f_{\inf})$, and the minimum term is at most the average: $\min_{0\le k<T}\|g_k\|^2\le\frac1T\sum_{k=0}^{T-1}\|g_k\|^2$. Also the series $\sum_{k=0}^\infty\|g_k\|^2$ has bounded partial sums and nonnegative terms, so it converges, forcing $\|g_k\|^2\to0$. $\square$

**Warning.** For nonconvex functions, $\|\nabla f\|=0$ only gives a stationary point, which could be a saddle or local maximum; Theorem 12.17 is the best general guarantee. For convex functions, every stationary point is global (Theorem 12.11).

### Linear convergence for quadratics

**Theorem 12.18 (Gradient descent on a strongly convex quadratic).** Let
$$f(x)=\frac12x^\top Ax-b^\top x,$$
where $A$ is symmetric positive definite with eigenvalues $0<\lambda_{\min}=m\le\lambda_i\le L=\lambda_{\max}$. Let $x^*=A^{-1}b$ be the unique minimizer and run gradient descent with $\eta=1/L$: $x_{k+1}=x_k-\frac1L(Ax_k-b)$. Then with $\kappa=L/m$ (the condition number),
$$
\|x_k-x^*\|^2\le\left(1-\frac1\kappa\right)^{2k}\|x_0-x^*\|^2,
$$
$$
f(x_k)-f(x^*)\le\frac{L}{2}\left(1-\frac1\kappa\right)^{2k}\|x_0-x^*\|^2.
$$

**Proof.** First, $\nabla f(x)=Ax-b=A(x-x^*)$, so $\nabla f(x^*)=0$; since $A$ is positive definite, $f$ is convex, and $x^*$ is the global minimizer by Theorem 12.11. Let $u_k=x_k-x^*$. Then
$$u_{k+1}=x_k-\frac1L A(x_k-x^*)-x^*=u_k-\frac1L Au_k=\left(I-\frac{A}{L}\right)u_k.$$
By the spectral theorem (Theorem 5.18), $A=Q\Lambda Q^\top$ with $Q$ orthogonal and $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$. Then $I-A/L=Q\operatorname{diag}(1-\lambda_i/L)Q^\top$, and by induction
$$u_k=\left(I-\frac{A}{L}\right)^k u_0=Q\operatorname{diag}\!\left(\left(1-\frac{\lambda_i}{L}\right)^k\right)Q^\top u_0.$$
Since $m\le\lambda_i\le L$, each factor satisfies $0\le1-\lambda_i/L\le1-m/L=1-1/\kappa$. Therefore, writing $c=Q^\top u_0$,
$$\|u_k\|^2=\sum_{i=1}^n\left(1-\frac{\lambda_i}{L}\right)^{2k}c_i^2\le\left(1-\frac1\kappa\right)^{2k}\sum_i c_i^2=\left(1-\frac1\kappa\right)^{2k}\|u_0\|^2,$$
since $Q$ is orthogonal ($\|Q^\top u_0\|=\|u_0\|$). Finally,
$$f(x_k)-f(x^*)=\frac12 u_k^\top A u_k\le\frac{L}{2}\|u_k\|^2,$$
because $u^\top Au\le L\|u\|^2$ (Rayleigh–Ritz, Theorem 5.19). Substituting the norm bound gives the objective bound. $\square$

**What the condition number means.** If $\kappa$ is large (the quadratic is stretched differently in different directions), $1-1/\kappa$ is close to $1$ and convergence is slow. For $f(x)=\frac12(x_1^2+100x_2^2)$, $m=1$, $L=100$, $\kappa=100$, so each step shrinks the error by at most $0.99$ in the worst direction: thousands of iterations are needed. Preconditioning and adaptive optimizers (Adam, etc.) aim to reduce this effective conditioning.

**Example 12.19 (One explicit quadratic step).** Minimize $f(x)=\frac12(x_1^2+4x_2^2)$ (so $A=\operatorname{diag}(1,4)$, $b=0$, $x^*=0$, $L=4$, $m=1$). Gradient descent with $\eta=1/L=1/4$: $\nabla f=(x_1,4x_2)$, so
$$x_{k+1}=(x_{k,1},x_{k,2})-\frac14(x_{k,1},4x_{k,2})=\left(\frac34 x_{k,1},\;0\right).$$
The second coordinate becomes $0$ in one step, while the first is multiplied by $3/4$ each step, matching the factor $1-m/L=1-1/4=3/4$. Thus $f(x_k)-f(0)=\frac12(3/4)^{2k}x_{0,1}^2$. $\checkmark$

---

## 12.5 Common mistakes

1. **Checking the Hessian at only one point or one direction.** Convexity requires $H_f(x)$ PSD at **every** $x$ in the convex domain (or the definition for all pairs). Checking a single direction $v^\top H_f v\ge0$ only proves convexity along that line.
2. **Forgetting the domain must be convex.** The Hessian test assumes an open convex domain. A convex-looking formula restricted to a nonconvex domain is not a convex optimization problem.
3. **Thinking positive definite Hessian is necessary for strict convexity.** $f(x)=x^4$ is strictly convex on $\mathbb{R}$ yet $f''(0)=0$. PD everywhere is sufficient; not necessary.
4. **Using the Hessian test with a non-symmetric matrix.** Hessians of smooth functions are symmetric by Clairaut's theorem; for an arbitrary symmetric $A$, PSD means $A$'s eigenvalues are $\ge0$ (equivalently all principal minors $\ge0$; for $2\times2$: $a\ge0$, $c\ge0$, $ac-b^2\ge0$ for $\begin{bmatrix}a&b\\b&c\end{bmatrix}$? More carefully, $a\ge0$ and $ac-b^2\ge0$ suffices, which forces $c\ge0$ when $a>0$; if $a=0$, need $b=0$ and $c\ge0$).
5. **Claiming every local minimum is global without convexity.** In general nonconvex functions can have local minima that are not global (e.g., $x^4-x^2$ has local minima near $\pm1$ with different values? Actually symmetric same values; use $f(x)=x^2+2\sin x$ or a double-well with different depths). The theorem needs convex $f$ and convex $C$.
6. **Expecting $\nabla f(x^*)=0$ at a constrained optimum.** Example 12.12: at the boundary $x^*=1$, $f'(1)=-2\ne0$. For constraints use the sign condition $\nabla f(x^*)^\top(y-x^*)\ge0$ for all $y\in C$, not equality.
7. **Flipping the sign in optimality/descent.** Gradient descent is $x_{k+1}=x_k-\eta\nabla f(x_k)$; $+\eta\nabla f$ is gradient ascent. The constrained condition is $\nabla f(x^*)^\top(y-x^*)\ge0$ (not $\le0$).
8. **Wrong step size.** Descent is guaranteed for $0<\eta<2/L$ from the one-step bound, and the clean theory uses $\eta=1/L$. If $\eta>2/L$ the bound in (12.5) is negative and divergence is possible (Example: $f(x)=\frac12\cdot4x^2$, $L=4$, $\eta=0.6>2/L=0.5$ gives multiplier $1-4(0.6)=-1.4$).
9. **Confusing $L$ with the smallest eigenvalue or forgetting the factor $L$.** $L$ is the largest curvature (max eigenvalue of $H_f$, or Lipschitz constant of $\nabla f$). In the quadratic rate, $\kappa=L/m$ is large when the problem is ill-conditioned; the factor is $1-1/\kappa$, and the bound for $f$ has the **square** $(1-1/\kappa)^{2k}$ because it bounds squared distance.
10. **Applying the $O(1/T)$ objective bound to nonconvex functions.** For nonconvex $L$-smooth $f$, Theorem 12.17 only gives $\min_{k<T}\|\nabla f(x_k)\|^2=O(1/T)$; the objective itself need not approach a global minimum.
11. **Reversing Jensen's inequality.** For convex $f$, $\mathbb{E}[f(X)]\ge f(\mathbb{E}[X])$; the reverse holds for concave $f$ (e.g., $\ln$).
12. **Dropping the initial distance or using $T$ vs $T-1$ inconsistently.** The bound is $f(x_T)-f(x^*)\le\frac{L\|x_0-x^*\|^2}{2T}$; it scales with initial squared distance and $L$, and decays like $1/T$.
13. **Confusing convexity with having a minimum.** A convex function may have no minimizer on an open set (e.g., $f(x)=e^x$ on $\mathbb{R}$ has infimum $0$ not attained); existence needs extra conditions (e.g., coercivity/closed domain), while the theorems here assume a minimizer $x^*$ exists.

---

## 12.6 Check yourself

**Problem 12.1.** Is $f(x,y)=x^2+2xy+3y^2$ convex? Strictly convex? Prove using the Hessian test.

**Problem 12.2.** Is $f(x,y)=x^4+y^4-4xy$ convex on $\mathbb{R}^2$? Justify.

**Problem 12.3.** Let $f(x)=\frac12x^\top Ax+c^\top x$ with $A=\begin{bmatrix}2&1\\1&2\end{bmatrix}$ and $c=(-1,2)^\top$. Find the global minimizer and minimum value, and prove global optimality.

**Problem 12.4.** Minimize $f(x)=(x-3)^2$ over $C=[0,2]$. Verify the constrained optimality condition (12.2) at the minimizer.

**Problem 12.5.** Use Jensen's inequality with $f(x)=-\ln x$ to prove the AM–GM inequality for positive numbers $x_1,\dots,x_n$:
$$\sqrt[n]{x_1x_2\cdots x_n}\le\frac{x_1+\cdots+x_n}{n}.$$

**Problem 12.6 (Proof).** Let $f$ be differentiable on an open convex set $C\subseteq\mathbb{R}^n$. Prove that $f$ is convex if and only if its gradient is monotone:
$$\big(\nabla f(x)-\nabla f(y)\big)^\top(x-y)\ge0\qquad\text{for all }x,y\in C.$$

**Problem 12.7.** Let $f(x,y)=x^2+10y^2$. Run one gradient descent step from $(x_0,y_0)=(10,-10)$ with step size $\eta=1/L$, where $L=20$. Compute the new point and verify $f$ decreased. What happens with $\eta=0.2$?

**Problem 12.8.** A convex $L$-smooth function has $L=10$ and starting distance $\|x_0-x^*\|=2$. Use Theorem 12.16 to bound $f(x_T)-f(x^*)$ for $T=100$.

**Problem 12.9.** An $L=5$ smooth function bounded below by $f_{\inf}=2$ starts at $f(x_0)=10$. Use Theorem 12.17 to bound $\min_{0\le k<100}\|\nabla f(x_k)\|$.

**Problem 12.10.** For $f(x)=\frac12(x_1^2+25x_2^2)$, gradient descent uses $\eta=1/L=1/25$. What are $m$, $L$, and $\kappa$? Using the bound in Theorem 12.18, how many iterations guarantee $f(x_k)-f(x^*)\le0.01\cdot f(x_0)-f(x^*)$? (Assume $x_0$ has a nonzero component in the worst direction so the bound is relevant; solve $(1-1/\kappa)^{2k}\le0.01$.)

**Problem 12.11 (Proof).** Show that $f(x)=x^4$ is strictly convex on $\mathbb{R}$, even though $f''(0)=0$. (Thus positive definiteness of the Hessian is sufficient but not necessary for strict convexity.)

**Problem 12.12 (Proof).** Prove that if $f$ is twice continuously differentiable on an open convex set $C$ and $H_f(x)$ is positive definite for every $x\in C$, then $f$ is strictly convex on $C$.

---

### Solutions

**Solution 12.1.** $f_x=2x+2y$, $f_y=2x+6y$, so
$$H_f=\begin{bmatrix}2&2\\2&6\end{bmatrix}.$$
It is constant; $a=2>0$ and $ac-b^2=12-4=8>0$, so $H_f$ is positive definite (Corollary 8.22). By Theorem 12.8, $f$ is convex; since $H_f$ is positive definite, $f$ is strictly convex (e.g., Problem 12.12).

**Solution 12.2.** $f_x=4x^3-4y$, $f_y=4y^3-4x$. Hessian:
$$H_f(x,y)=\begin{bmatrix}12x^2&-4\\-4&12y^2\end{bmatrix}.$$
At $(0,0)$, $H_f=\begin{bmatrix}0&-4\\-4&0\end{bmatrix}$, which has determinant $-16<0$ and eigenvalues $\pm4$, so it is indefinite. By Theorem 12.8, $f$ is **not** convex on $\mathbb{R}^2$. Indeed, $f(1,1)=1+1-4=-2<f(0,0)=0$, while $f(1,-1)=1+1+4=6>f(0,0)$, so $(0,0)$ is a saddle point.

**Solution 12.3.** $\nabla f=Ax+c$, so critical point solves $Ax=-c=(1,-2)^\top$:
$$\begin{bmatrix}2&1\\1&2\end{bmatrix}\begin{bmatrix}x_1\\x_2\end{bmatrix}=\begin{bmatrix}1\\-2\end{bmatrix}.$$
Subtract equations? Solve: from first $x_2=1-2x_1$; substitute $x_1+2(1-2x_1)=-2\Rightarrow -3x_1=-4\Rightarrow x_1=4/3$, $x_2=1-8/3=-5/3$. The Hessian is $A$, which is positive definite ($a=2>0$, $\det=3>0$), so $f$ is convex (strictly) and by Theorem 12.11 the critical point is the unique global minimizer. Minimum value: compute $f(x^*)=\frac12 (x^*)^\top A x^*+c^\top x^*$. Since $Ax^*=-c$, $(x^*)^\top A x^*=-(x^*)^\top c=-(4/3\cdot(-1)+(-5/3)\cdot2)= -(-4/3-10/3)=14/3$. So $f^*=\frac12\cdot\frac{14}{3}+c^\top x^*=\frac73+( -4/3-10/3)=\frac73-\frac{14}{3}=-\frac73$. Check: $c^\top x^*=(-1)(4/3)+2(-5/3)=-14/3$; $\frac12(x^*)^TAx^*=7/3$; sum $=-7/3$. $\checkmark$

**Solution 12.4.** $f'(x)=2(x-3)<0$ for $x\in[0,2]$, so $f$ is strictly decreasing on $[0,2]$. Minimum at $x^*=2$, value $(2-3)^2=1$. Check (12.2): $f'(2)=2(2-3)=-2$; for any $y\in[0,2]$, $y-2\le0$, so $f'(2)(y-2)=(-2)(y-2)\ge0$. Holds.

**Solution 12.5.** Let $X$ be uniform on $\{x_1,\dots,x_n\}$ (or any random variable taking these values). $f(x)=-\ln x$ has $f''(x)=1/x^2>0$, so it is convex on $(0,\infty)$. Jensen (Theorem 12.9):
$$-\ln\!\left(\frac{x_1+\cdots+x_n}{n}\right)\le\frac1n\sum_{i=1}^n(-\ln x_i)=-\ln\big((x_1\cdots x_n)^{1/n}\big).$$
Multiply by $-1$ (reversing the inequality): $\ln\big(\frac{x_1+\cdots+x_n}{n}\big)\ge\ln\big((x_1\cdots x_n)^{1/n}\big)$. Since $\ln$ is strictly increasing, exponentiate: $\frac{x_1+\cdots+x_n}{n}\ge(x_1\cdots x_n)^{1/n}$.

**Solution 12.6.** (⇒) Suppose $f$ is convex. By Theorem 12.6, for all $x,y$,
$$f(y)\ge f(x)+\nabla f(x)^\top(y-x),\qquad f(x)\ge f(y)+\nabla f(y)^\top(x-y).$$
Add the two inequalities (the left sides sum to $f(x)+f(y)$ on both sides, cancel):
$$0\ge\nabla f(x)^\top(y-x)+\nabla f(y)^\top(x-y)=\big(\nabla f(x)-\nabla f(y)\big)^\top(y-x).$$
Multiplying by $-1$ gives $(\nabla f(x)-\nabla f(y))^\top(x-y)\ge0$.

(⇐) Suppose the gradient is monotone. Fix $x,y\in C$ and let $d=y-x$. Define $g(t)=f(x+td)$ for $t\in[0,1]$ (well-defined because $C$ is convex). Then $g'(t)=\nabla f(x+td)^\top d$ by the chain rule. By the Fundamental Theorem of Calculus (Theorem 10.3),
$$g(1)-g(0)=\int_0^1 g'(t)\,dt=g'(0)+\int_0^1\big(g'(t)-g'(0)\big)\,dt.$$
For each $t\in[0,1]$, monotonicity applied to $x+td$ and $x$ gives
$$g'(t)-g'(0)=\big(\nabla f(x+td)-\nabla f(x)\big)^\top d=\frac1t\big(\nabla f(x+td)-\nabla f(x)\big)^\top(td)\ge0\quad(t>0),$$
and at $t=0$ it is $0$. Hence $\int_0^1(g'(t)-g'(0))dt\ge0$, so $f(y)-f(x)-\nabla f(x)^\top(y-x)\ge0$. Since $x,y$ were arbitrary, (12.1) holds, so $f$ is convex by Theorem 12.6.

**Solution 12.7.** $\nabla f=(2x,20y)$ and $L=20$ (Hessian $\operatorname{diag}(2,20)$ has largest eigenvalue $20$). Step: $(x_1,y_1)=(10,-10)-\frac1{20}(20,-200)=(10,-10)-(1,-10)=(9,0)$. $f(10,-10)=100+10(100)=1100$; $f(9,0)=81<1100$. With $\eta=0.2$, $y$-update: $y_1=y_0-0.2\cdot20y_0=-3y_0$, so $|y|$ triples each step and diverges: $\eta=0.2>2/L=0.1$ is too large.

**Solution 12.8.** $f(x_T)-f(x^*)\le\frac{L\|x_0-x^*\|^2}{2T}=\frac{10\cdot4}{200}=0.2$.

**Solution 12.9.** $\min_{0\le k<100}\|g_k\|^2\le\frac{2L(f(x_0)-f_{\inf})}{T}=\frac{2\cdot5\cdot(10-2)}{100}=0.8$. Taking square roots, $\min_{0\le k<100}\|g_k\|\le\sqrt{0.8}\approx0.894$.

**Solution 12.10.** $A=\operatorname{diag}(1,25)$, so $m=1$, $L=25$, $\kappa=25$, and $1-1/\kappa=24/25=0.96$. Need $(0.96)^{2k}\le0.01$. Take logs: $2k\ln(0.96)\le\ln(0.01)$. Since $\ln(0.96)<0$, dividing reverses: $k\ge\frac{\ln(0.01)}{2\ln(0.96)}=\frac{-4.6052}{2(-0.04082)}\approx56.4$. Thus $k=57$ iterations guarantee the bound.

**Solution 12.11.** $f'(x)=4x^3$ is strictly increasing on $\mathbb{R}$ (if $u<v$, then $u^3<v^3$), even though $f''(0)=0$. Let $x<y$, $\theta\in(0,1)$, and $z=(1-\theta)x+\theta y\in(x,y)$. By the Mean Value Theorem, there exist $c_1\in(x,z)$ and $c_2\in(z,y)$ with
$$f(x)-f(z)=f'(c_1)(x-z),\qquad f(y)-f(z)=f'(c_2)(y-z).$$
Then
$$(1-\theta)f(x)+\theta f(y)-f(z)=(1-\theta)f'(c_1)(x-z)+\theta f'(c_2)(y-z).$$
Now $x-z=-\theta(y-x)$ and $y-z=(1-\theta)(y-x)$, so this equals
$$\theta(1-\theta)(y-x)\big(f'(c_2)-f'(c_1)\big)>0,$$
because $c_1<z<c_2$ and $f'$ is strictly increasing. Hence $(1-\theta)f(x)+\theta f(y)>f(z)$: $f$ is strictly convex. $\checkmark$

**Solution 12.12.** Fix distinct $x,y\in C$ and $\theta\in(0,1)$; let $z=(1-\theta)x+\theta y\in C$. Apply the second-order Taylor theorem (Theorem 8.20) to $f$ at $z$ with increment $x-z$: there exists $s_1$ on the segment from $z$ to $x$ with
$$f(x)=f(z)+\nabla f(z)^\top(x-z)+\frac12(x-z)^\top H_f(s_1)(x-z).$$
Since $x\ne z$ and $H_f(s_1)$ is positive definite, the quadratic term is $>0$, so $f(x)>f(z)+\nabla f(z)^\top(x-z)$. Similarly, using the increment $y-z$ and some $s_2$ on the segment from $z$ to $y$ (also $y\ne z$),
$$f(y)>f(z)+\nabla f(z)^\top(y-z).$$
Take the convex combination with weights $1-\theta$ and $\theta$:
$$(1-\theta)f(x)+\theta f(y)>f(z)+\nabla f(z)^\top\big((1-\theta)(x-z)+\theta(y-z)\big)=f(z),$$
because $(1-\theta)(x-z)+\theta(y-z)=0$. Hence $f$ is strictly convex. $\square$

---

## Chapter 12 recap

- **Convex sets:** closed under line segments; balls, halfspaces, subspaces are convex; intersections and convex hulls preserve convexity (Theorems 12.2–12.4).
- **Convex functions:** $f((1-\theta)x+\theta y)\le(1-\theta)f(x)+\theta f(y)$; sums, nonnegative multiples, pointwise maxima, and affine compositions preserve convexity.
- **First-order test:** differentiable $f$ is convex iff $f(y)\ge f(x)+\nabla f(x)^\top(y-x)$ for all $x,y$ (Theorem 12.6).
- **Second-order test:** twice differentiable $f$ on open convex $C$ is convex iff $H_f(x)$ is positive semidefinite for all $x\in C$ (Theorem 12.8), via the 1D test $g''\ge0$ (Lemma 12.7).
- **Jensen:** convex $f$ gives $f(\mathbb{E}X)\le\mathbb{E}f(X)$ (Theorem 12.9).
- **Optimality:** for convex $f$ on convex $C$, local minima are global (strict convexity gives uniqueness, Theorem 12.10); unconstrained $\nabla f(x^*)=0$; constrained $\nabla f(x^*)^\top(y-x^*)\ge0$ for all $y\in C$ (Theorem 12.11).
- **Gradient descent:** $x_{k+1}=x_k-\eta\nabla f(x_k)$; with $L$-smoothness, descent lemma (12.4) gives $f(x_{k+1})\le f(x_k)-\frac{\eta}{2}\|\nabla f(x_k)\|^2$ for $\eta\le1/L$ (Theorem 12.15). With $\eta=1/L$: convex $f$ has $f(x_T)-f(x^*)\le\frac{L\|x_0-x^*\|^2}{2T}$ (Theorem 12.16); nonconvex bounded-below $f$ has $\min_{k<T}\|\nabla f(x_k)\|^2\le\frac{2L(f(x_0)-f_{\inf})}{T}$ (Theorem 12.17); quadratic with condition number $\kappa=L/m$ has linear convergence $(1-1/\kappa)^{2k}$ (Theorem 12.18).

**Next:** Chapter 13 introduces optimization with constraints via Lagrangians and duality: weak duality, strong duality and Slater's condition, supporting hyperplanes, and the KKT conditions with necessity and sufficiency proofs.

