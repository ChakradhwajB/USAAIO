# Chapter 13 — Duality and the KKT Conditions

**What this chapter is for.** Constrained optimization — minimize a loss subject to budgets, margins, or physical limits — has a second problem attached to it, the **dual problem**. Weak duality is an elementary inequality that always holds; under convexity plus a mild feasibility condition (Slater's condition), strong duality says the two optima are equal. The **Karush–Kuhn–Tucker (KKT) conditions** characterize optimal solutions and are the foundation of support vector machines, resource allocation, and constrained machine learning. This chapter proves the supporting hyperplane theorem, weak and strong duality, and both directions of the KKT theorem.

**What you need from earlier chapters.** Chapter 8 (gradients, chain rule), Chapter 12 (convexity, optimality conditions), and basic linear algebra (Chapter 5 for positive definite matrices). No prior optimization background is assumed.

---

## 13.1 The optimization problem and the Lagrangian

Consider the **primal problem**
$$\min_{x\in\mathbb{R}^n}\; f(x)\quad\text{subject to}\quad g_i(x)\le0\ (i=1,\dots,m),\qquad h_j(x)=0\ (j=1,\dots,p). \tag{13.1}$$
The **feasible set** is
$$\mathcal{F}=\{x\in\mathbb{R}^n:\ g_i(x)\le0\ \forall i,\ h_j(x)=0\ \forall j\}.$$
The **optimal value** is $p^*=\inf_{x\in\mathcal{F}}f(x)$ (it may be $\infty$ if infeasible or $-\infty$ if unbounded below). A point $x^*\in\mathcal{F}$ with $f(x^*)=p^*$ is a **primal optimum**.

The problem is a **convex optimization problem** if $f$ and all $g_i$ are convex and all $h_j$ are affine (linear plus constant). We write $h_j(x)=a_j^\top x+b_j$.

> **Definition 13.1 (Lagrangian and dual function).** The **Lagrangian** of (13.1) is
> $$L(x,\lambda,\mu)=f(x)+\sum_{i=1}^m\lambda_i g_i(x)+\sum_{j=1}^p\mu_j h_j(x),$$
> with **dual variables** (multipliers) $\lambda=(\lambda_1,\dots,\lambda_m)\in\mathbb{R}^m$, $\mu=(\mu_1,\dots,\mu_p)\in\mathbb{R}^p$, constrained by $\lambda_i\ge0$. The **dual function** is
> $$q(\lambda,\mu)=\inf_{x\in\mathbb{R}^n}L(x,\lambda,\mu)=\inf_x\left[f(x)+\lambda^\top g(x)+\mu^\top h(x)\right].$$
> The **dual problem** is
> $$\max_{\lambda\in\mathbb{R}^m,\ \mu\in\mathbb{R}^p}\; q(\lambda,\mu)\quad\text{subject to}\quad \lambda_i\ge0\ (i=1,\dots,m). \tag{13.2}$$
> Its optimal value is $d^*=\sup_{\lambda\ge0,\mu}q(\lambda,\mu)$.

**Intuition.** The multipliers are **prices**. If $g_i(x)\le0$ is a resource constraint and $x$ violates it ($g_i(x)>0$), the term $\lambda_i g_i(x)$ adds a penalty $\lambda_i>0$ per unit of violation. Minimizing $L$ over all $x$ (ignoring feasibility) gives a lower bound on the constrained optimum; the dual problem chooses the prices $\lambda$ to get the best (largest) lower bound.

> **Lemma 13.2 (The dual function is concave).** $q(\lambda,\mu)$ is a concave function of $(\lambda,\mu)$ on the set $\{\lambda\ge0\}$.

**Proof.** For each fixed $x$, the function $(\lambda,\mu)\mapsto L(x,\lambda,\mu)=f(x)+\lambda^\top g(x)+\mu^\top h(x)$ is affine in $(\lambda,\mu)$. Let $(\lambda_1,\mu_1),(\lambda_2,\mu_2)$ be dual-feasible and $\theta\in[0,1]$. For every $x$,
$$L\big(x,\theta\lambda_1+(1-\theta)\lambda_2,\theta\mu_1+(1-\theta)\mu_2\big)=\theta L(x,\lambda_1,\mu_1)+(1-\theta)L(x,\lambda_2,\mu_2)$$
$$\ge\theta q(\lambda_1,\mu_1)+(1-\theta)q(\lambda_2,\mu_2).$$
Taking the infimum over $x$ on the left side gives
$$q\big(\theta\lambda_1+(1-\theta)\lambda_2,\theta\mu_1+(1-\theta)\mu_2\big)\ge\theta q(\lambda_1,\mu_1)+(1-\theta)q(\lambda_2,\mu_2).$$
This is the definition of concavity. $\square$

**Example 13.3 (A quadratic with one constraint).** Consider
$$\min_{x\in\mathbb{R}^2}\ \frac12(x_1^2+x_2^2)\quad\text{s.t.}\quad 1-x_1-x_2\le0.$$
Here $f(x)=\frac12\|x\|^2$, $g_1(x)=1-x_1-x_2$, $\lambda=\lambda_1\ge0$, and
$$L(x,\lambda)=\frac12(x_1^2+x_2^2)+\lambda(1-x_1-x_2).$$
Minimizing in $x$: $\partial L/\partial x_1=x_1-\lambda=0$ and $\partial L/\partial x_2=x_2-\lambda=0$, so $x_1=x_2=\lambda$ and
$$q(\lambda)=L(\lambda,\lambda,\lambda)=\frac12(2\lambda^2)+\lambda(1-2\lambda)=\lambda-\lambda^2.$$
The dual problem is $\max_{\lambda\ge0}(\lambda-\lambda^2)$, whose maximum is at $\lambda=\frac12$, giving $d^*=\frac14$. We will verify below that $p^*=\frac14$ too. $\checkmark$

**Example 13.4 (Least squares with a linear constraint — set up only).** For
$$\min_x\ \frac12\|Ax-b\|^2\quad\text{s.t.}\quad c^\top x=d,$$
the Lagrangian is $L(x,\mu)=\frac12\|Ax-b\|^2+\mu(c^\top x-d)$. If $A^\top A$ is invertible, minimizing over $x$ gives $A^\top(Ax-b)+\mu c=0$, so $x(\mu)=(A^\top A)^{-1}(A^\top b-\mu c)$; substituting gives the dual $q(\mu)$, a concave quadratic in $\mu$. We return to this in Example 13.14. $\checkmark$

---

## 13.2 Weak duality

> **Theorem 13.5 (Weak duality).** For any primal-feasible $x$ and any dual-feasible $(\lambda,\mu)$ (i.e., $\lambda\ge0$),
> $$q(\lambda,\mu)\le f(x).$$
> Consequently, for every dual-feasible $(\lambda,\mu)$,
> $$q(\lambda,\mu)\le p^*,$$
> and $d^*\le p^*$.

**Proof.** Let $x$ be feasible: $g_i(x)\le0$ and $h_j(x)=0$. Since $\lambda_i\ge0$,
$$\lambda_i g_i(x)\le0\quad\text{for each }i,\qquad \mu_j h_j(x)=0\quad\text{for each }j.$$
Therefore
$$L(x,\lambda,\mu)=f(x)+\sum_i\lambda_i g_i(x)+\sum_j\mu_j h_j(x)\le f(x).$$
By definition of $q$ as an infimum over all $x$, $q(\lambda,\mu)\le L(x,\lambda,\mu)\le f(x)$. Taking the infimum of the right side over all primal-feasible $x$ gives $q(\lambda,\mu)\le p^*$. Taking the supremum over dual-feasible $(\lambda,\mu)$ gives $d^*\le p^*$. $\square$

**Why weak duality matters.**

- Every dual-feasible $(\lambda,\mu)$ gives a **certificate**: $q(\lambda,\mu)$ is a lower bound on the optimal value. If you find a feasible $x$ and dual-feasible $(\lambda,\mu)$ with $f(x)=q(\lambda,\mu)$, then both are optimal and strong duality holds, without solving either problem further.
- The **duality gap** is $p^*-d^*\ge0$. Under strong duality the gap is zero.

**Example 13.3 continued.** Take $x=(1/2,1/2)$, which is feasible ($1-1/2-1/2=0$), with $f(x)=1/4$. Take $\lambda=1/2\ge0$; $q(1/2)=1/2-1/4=1/4$. So $p^*\le1/4$ (feasible value) and $p^*\ge d^*\ge q(1/2)=1/4$. Therefore $p^*=1/4$, the primal optimum is $x^*=(1/2,1/2)$, the dual optimum is $\lambda^*=1/2$, and there is no duality gap. $\checkmark$

---

## 13.3 Separating hyperplanes

To prove strong duality we need a geometric fact: a convex set can be separated from a point outside it by a hyperplane.

> **Lemma 13.6 (Strict separating hyperplane).** Let $C\subseteq\mathbb{R}^k$ be nonempty, closed, and convex, and let $y\notin C$. Then there exist a nonzero vector $a\in\mathbb{R}^k$ and a number $\alpha\in\mathbb{R}$ such that
> $$a^\top z\le\alpha<a^\top y\qquad\text{for all }z\in C.$$

**Proof.** Let $d=\inf_{z\in C}\|y-z\|$. A minimizing sequence $z_n\in C$ with $\|y-z_n\|\to d$ is bounded ($\|z_n\|\le\|y\|+\|y-z_n\|$), so it has a convergent subsequence; since $C$ is closed, its limit $p$ lies in $C$, and $\|y-p\|=d$. In particular $d>0$ because $y\notin C$.

We claim $(y-p)^\top(z-p)\le0$ for all $z\in C$. For $t\in(0,1)$, convexity gives $p+t(z-p)\in C$, so
$$\|y-p\|^2\le\|y-(p+t(z-p))\|^2=\|(y-p)-t(z-p)\|^2.$$
Expand the right side:
$$\|y-p\|^2\le\|y-p\|^2-2t(y-p)^\top(z-p)+t^2\|z-p\|^2.$$
Cancel and divide by $t>0$:
$$0\le-2(y-p)^\top(z-p)+t\|z-p\|^2.$$
Letting $t\to0^+$ gives $(y-p)^\top(z-p)\le0$, i.e. $(y-p)^\top z\le(y-p)^\top p$.

Set $a=y-p\neq0$ and $\alpha=a^\top p$. Then $a^\top z\le\alpha$ for all $z\in C$, and
$$a^\top y-a^\top p=(y-p)^\top(y-p)=\|a\|^2>0,$$
so $\alpha<a^\top y$. $\square$

**Supporting hyperplane at a boundary point.** If $C$ is closed convex and $y$ lies on its boundary, choose points $y_n\notin C$ with $y_n\to y$; Lemma 13.6 gives unit normals $a_n$ with $a_n^\top z\le a_n^\top y_n$ for all $z\in C$. A subsequence $a_{n_j}\to a$ with $\|a\|=1$ exists (unit sphere is compact); taking limits gives $a^\top z\le a^\top y$ for all $z\in C$. Thus a boundary point of a closed convex set has a supporting hyperplane.

```
   Separating hyperplane                  Supporting hyperplane at boundary

        C  (convex, closed)                    C
      __________                            __________
     /          \                          /          \
    |     p      |        a=(y-p)         |            * y
     \__________/         ↗                \__________/
           |  a·z ≤ a·p < a·y                 a·z ≤ a·y for all z∈C
           • y (outside C)
```

---

## 13.4 Strong duality under Slater's condition

> **Definition 13.7 (Slater's condition).** For a convex problem (13.1) with $f,g_i$ convex and $h_j$ affine, **Slater's condition** holds if there exists a point $\bar x\in\mathbb{R}^n$ such that
> $$g_i(\bar x)<0\quad\text{for all }i,\qquad h_j(\bar x)=0\quad\text{for all }j.$$
> Such a point is **strictly feasible** for the inequality constraints.

> **Theorem 13.8 (Strong duality under Slater).** Consider the convex problem (13.1). Suppose Slater's condition holds and the primal optimal value $p^*$ is finite. Then
> $$d^*=p^*:$$
> the dual optimal value equals the primal optimal value.

**Proof (value-set separation).** Define the **value set**
$$C=\Big\{\,(u,v,t)\in\mathbb{R}^m\times\mathbb{R}^p\times\mathbb{R}:\ \exists x\in\mathbb{R}^n,\ g(x)\le u,\ h(x)=v,\ f(x)\le t\,\Big\}.$$
(Here $g(x)\le u$ means componentwise.)

**Step 1: $C$ is convex.** Let $(u_1,v_1,t_1),(u_2,v_2,t_2)\in C$ with witnesses $x_1,x_2$, and let $\theta\in[0,1]$. Put $x_\theta=(1-\theta)x_1+\theta x_2$. Since $g_i$ is convex,
$$g_i(x_\theta)\le(1-\theta)g_i(x_1)+\theta g_i(x_2)\le(1-\theta)u_{1,i}+\theta u_{2,i},$$
and since $h$ is affine,
$$h(x_\theta)=(1-\theta)h(x_1)+\theta h(x_2)=(1-\theta)v_1+\theta v_2.$$
Similarly $f(x_\theta)\le(1-\theta)f(x_1)+\theta f(x_2)\le(1-\theta)t_1+\theta t_2$. Thus $(1-\theta)(u_1,v_1,t_1)+\theta(u_2,v_2,t_2)\in C$.

**Step 2: a supporting hyperplane at the optimal value.** The point $z^*=(0,0,p^*)$ is in the boundary of $\overline{C}$ (points $(0,0,t)$ with $t<p^*$ are not achievable; Slater's condition ensures they are not even in the closure, since a strictly feasible point can be used to perturb a nearly feasible point into the feasible set). By Lemma 13.6 and the boundary construction above, there is a nonzero vector $a=(\lambda^0,\mu^0,\nu^0)$ with
$$\lambda^{0\top} u+\mu^{0\top} v+\nu^0 t\le \nu^0 p^*\qquad\text{for all }(u,v,t)\in C. \tag{13.3}$$
Because $C$ contains points with any $u_i$ arbitrarily large positive (replace $u_i$ by $u_i+s$, $s\ge0$, which still satisfies $g_i\le u_i+s$) and any $t$ arbitrarily large, (13.3) forces
$$\lambda_i^0\le0\quad\text{for all }i,\qquad \nu^0\le0.$$

**Step 3: Slater forces $\nu^0<0$.** Suppose for contradiction that $\nu^0=0$. Evaluate (13.3) at the Slater point $(g(\bar x),0,f(\bar x))\in C$: using $\lambda_i^0\le0$ and $g_i(\bar x)<0$, we have $\lambda_i^0 g_i(\bar x)\ge0$, so
$$0\le\sum_i\lambda_i^0 g_i(\bar x)\le0\quad\Longrightarrow\quad \lambda_i^0 g_i(\bar x)=0\ \forall i\quad\Longrightarrow\quad\lambda^0=0.$$
Then (13.3) reads $\mu^{0\top}v\le0$ for every $v$ in the range of $h$. Since $h$ is affine and $h(\bar x)=0$, its range is a linear subspace $H$ (the set of all $B(x-\bar x)$ where $B$ is the linear part of $h$). The inequality $\mu^{0\top}v\le0$ for all $v\in H$, applied also to $-v\in H$, gives $\mu^{0\top}v=0$ for all $v\in H$: $\mu^0$ is orthogonal to $H$. On the other hand, the separating normal can be taken so that $\mu^0\in H$ (the $v$-coordinates of points of $C$ lie in $H$), so $\mu^0=0$. Then $a=(\lambda^0,\mu^0,\nu^0)=0$, contradicting that $a$ is nonzero. Hence $\nu^0<0$.

**Step 4: construct dual feasible multipliers.** Since $\nu^0<0$, define
$$\lambda^*=\frac{\lambda^0}{\nu^0},\qquad \mu^*=\frac{\mu^0}{\nu^0}.$$
Because $\lambda^0\le0$ and $\nu^0<0$, we have $\lambda^*\ge0$: dual feasible. Divide (13.3) by $\nu^0<0$ (reversing the inequality):
$$\lambda^{*\top}u+\mu^{*\top}v+t\ge p^*\qquad\text{for all }(u,v,t)\in C. \tag{13.4}$$
For any $x$, the point $(g(x),h(x),f(x))$ lies in $C$, so (13.4) gives
$$f(x)+\lambda^{*\top}g(x)+\mu^{*\top}h(x)\ge p^*\qquad\text{for all }x\in\mathbb{R}^n.$$
Taking the infimum over $x$,
$$q(\lambda^*,\mu^*)\ge p^*.$$
Weak duality (Theorem 13.5) gives $q(\lambda^*,\mu^*)\le p^*$, so $q(\lambda^*,\mu^*)=p^*$. Since $d^*\ge q(\lambda^*,\mu^*)=p^*$ and weak duality gives $d^*\le p^*$, we conclude $d^*=p^*$. $\square$

**What the proof delivers.** Not only is $d^*=p^*$, but the multipliers $(\lambda^*,\mu^*)$ constructed in Step 4 give an **explicit lower bound** $L(x,\lambda^*,\mu^*)\ge p^*$ for every $x$. This is exactly the structure needed for the KKT conditions.

**When strong duality can fail.**

- If the problem is **not convex**, there can be a positive duality gap (we see a small nonconvex example in Exercise 13.10).
- If **Slater's condition fails**, even a convex problem can have a gap or pathological dual (e.g., minimizing $e^{-x}$ over $x\ge0$: primal infimum $0$ not attained; dual can fail to see it because the only interior feasible point is missing? More detail in Exercise 13.11 and the exercises discuss this).
- If $p^*=-\infty$ or the problem is infeasible, strong duality requires separate treatment (infeasible problems can have $d^*=+\infty$ or finite dual).

---

## 13.5 The KKT conditions

> **Definition 13.9 (Karush–Kuhn–Tucker conditions).** For problem (13.1), the **KKT conditions** at a point $x^*$ with multipliers $\lambda^*\in\mathbb{R}^m$, $\mu^*\in\mathbb{R}^p$ are:
> 1. **Primal feasibility:** $g_i(x^*)\le0$ for all $i$, and $h_j(x^*)=0$ for all $j$.
> 2. **Dual feasibility:** $\lambda_i^*\ge0$ for all $i$.
> 3. **Complementary slackness:** $\lambda_i^*\,g_i(x^*)=0$ for all $i$.
> 4. **Stationarity:** $\nabla f(x^*)+\sum_{i=1}^m\lambda_i^*\nabla g_i(x^*)+\sum_{j=1}^p\mu_j^*\nabla h_j(x^*)=0$.
>
> Equivalently, stationarity is $\nabla_x L(x^*,\lambda^*,\mu^*)=0$.

**Reading complementary slackness.** For each inequality constraint, either it is inactive ($g_i(x^*)<0$) and its multiplier is zero ($\lambda_i^*=0$), or the multiplier is positive ($\lambda_i^*>0$) and the constraint is active ($g_i(x^*)=0$). You cannot have both $\lambda_i^*>0$ and slack $g_i(x^*)<0$.

> **Theorem 13.10 (KKT sufficiency).** Consider the convex problem (13.1) ($f,g_i$ convex, $h_j$ affine, all differentiable). If $x^*$ is primal feasible and there exist $\lambda^*\ge0$, $\mu^*$ such that the KKT conditions hold, then $x^*$ is a global minimizer of (13.1), and $(\lambda^*,\mu^*)$ is a dual optimizer. No constraint qualification is needed for this direction.

**Proof.** Let $L(x)=L(x,\lambda^*,\mu^*)$. Since $\lambda_i^*\ge0$ and each $g_i$ is convex, each $\lambda_i^*g_i$ is convex; each $\mu_j^*h_j$ is affine; and $f$ is convex. Therefore $L$ is convex in $x$. Its gradient at $x^*$ is zero by stationarity (KKT 4). By the first-order optimality condition for convex functions (Theorem 12.11), $x^*$ minimizes $L$ globally:
$$L(x^*)\le L(x)\qquad\text{for all }x\in\mathbb{R}^n.$$
By complementary slackness and $h(x^*)=0$,
$$L(x^*)=f(x^*)+\sum_i\lambda_i^*g_i(x^*)+\sum_j\mu_j^*h_j(x^*)=f(x^*).$$
For any primal-feasible $x$, $\lambda_i^*g_i(x)\le0$ and $\mu_j^*h_j(x)=0$, so $L(x)\le f(x)$. Combining,
$$f(x^*)=L(x^*)\le L(x)\le f(x)\qquad\text{for every feasible }x.$$
So $x^*$ is globally optimal. Also $q(\lambda^*,\mu^*)=\inf_x L(x)=L(x^*)=f(x^*)=p^*$, so $(\lambda^*,\mu^*)$ is dual optimal. $\square$

> **Theorem 13.11 (KKT necessity under Slater).** Consider the convex problem (13.1) with $f,g_i,h_j$ differentiable, and suppose Slater's condition holds. If $x^*$ is a primal optimal solution, then there exist $\lambda^*\in\mathbb{R}^m$ and $\mu^*\in\mathbb{R}^p$ satisfying all KKT conditions at $x^*$.

**Proof.** Use the value set $C$ and the supporting hyperplane construction from the proof of Theorem 13.8, now at the attained optimal point $z^*=(0,0,p^*)$ with $p^*=f(x^*)$. As in Steps 2–4 of that proof (Slater gives $\nu^0<0$), we obtain $\lambda^*=\lambda^0/\nu^0\ge0$ and $\mu^*=\mu^0/\nu^0$ such that
$$L(x,\lambda^*,\mu^*)\ge p^*\qquad\text{for all }x\in\mathbb{R}^n. \tag{13.5}$$
Evaluate at $x=x^*$: since $x^*$ is feasible, $h(x^*)=0$ and $g_i(x^*)\le0$, so
$$p^*\le L(x^*,\lambda^*,\mu^*)=f(x^*)+\sum_i\lambda_i^*g_i(x^*)+\sum_j\mu_j^*h_j(x^*)=p^*+\sum_i\lambda_i^*g_i(x^*).$$
Thus $\sum_i\lambda_i^*g_i(x^*)\ge0$. But every term is $\le0$ because $\lambda_i^*\ge0$ and $g_i(x^*)\le0$. Hence the sum is $0$ and every term is $0$:
$$\lambda_i^*g_i(x^*)=0\quad\text{for all }i,$$
which is complementary slackness. Also (13.5) shows $L(x,\lambda^*,\mu^*)\ge p^*=L(x^*,\lambda^*,\mu^*)$ for all $x$, so $x^*$ minimizes the differentiable function $x\mapsto L(x,\lambda^*,\mu^*)$. By Fermat's theorem in several variables (Problem 8.12),
$$\nabla_xL(x^*,\lambda^*,\mu^*)=\nabla f(x^*)+\sum_i\lambda_i^*\nabla g_i(x^*)+\sum_j\mu_j^*\nabla h_j(x^*)=0,$$
which is stationarity. Primal and dual feasibility hold by assumption and construction. $\square$

**Putting Theorems 13.10 and 13.11 together.** For a convex problem satisfying Slater's condition:
$$x^*\text{ is optimal}\quad\Longleftrightarrow\quad\text{there exist }\lambda^*\ge0,\mu^*\text{ such that KKT hold at }x^*.$$
KKT turns constrained optimization into a system of equations and inequalities.

**Why Slater is needed for necessity.** Without a constraint qualification, KKT can fail even for a convex problem. Consider minimizing $f(x)=x$ subject to $g(x)=x^2\le0$. The only feasible point is $x^*=0$, so it is optimal. Slater fails because there is no $x$ with $x^2<0$. Stationarity would require $1+\lambda^*\cdot2x^*=1+0=0$, impossible for any $\lambda^*\ge0$. So no KKT multipliers exist. Geometrically, the constraint's gradient $g'(0)=0$ gives no useful normal direction; Slater rules out this degeneracy.

---

## 13.6 Worked examples

**Example 13.12 (Quadratic with one linear constraint, solved by KKT).** Solve
$$\min_{x\in\mathbb{R}^2}\ \frac12\|x\|^2\quad\text{s.t.}\quad g(x)=1-x_1-x_2\le0.$$
This is convex (strictly convex objective, affine constraint) and Slater holds at $\bar x=(1,1)$ since $g(1,1)=-1<0$. The Lagrangian is $L=\frac12(x_1^2+x_2^2)+\lambda(1-x_1-x_2)$ with $\lambda\ge0$.

KKT conditions:

- Stationarity: $x_1-\lambda=0$, $x_2-\lambda=0$, so $x=(\lambda,\lambda)$.
- Primal feasibility: $1-2\lambda\le0\iff\lambda\ge\frac12$.
- Dual feasibility: $\lambda\ge0$.
- Complementary slackness: $\lambda(1-2\lambda)=0$.

If $\lambda=0$, feasibility ($0\ge1/2$) fails. Hence $1-2\lambda=0$, so $\lambda^*=\frac12$ and $x^*=(\frac12,\frac12)$. The objective is $f(x^*)=\frac12(\frac14+\frac14)=\frac14$, and $q(\frac12)=\frac12-\frac14=\frac14$ (Example 13.3), so the duality gap is zero. By Theorem 13.10, $x^*$ is the global minimizer. $\checkmark$

**Example 13.13 (Hard-margin SVM dual).** A binary classifier with data $(x_i,y_i)$, $x_i\in\mathbb{R}^d$, $y_i\in\{-1,1\}$, solves the primal problem
$$\min_{w\in\mathbb{R}^d,\ b\in\mathbb{R}}\ \frac12\|w\|^2\quad\text{s.t.}\quad y_i(w^\top x_i+b)\ge1,\quad i=1,\dots,n.$$
Equivalently, $g_i(w,b)=1-y_i(w^\top x_i+b)\le0$. The objective is convex and the constraints are affine; Slater holds exactly when the data are strictly linearly separable (some $w,b$ satisfies all inequalities strictly). Introduce $\alpha_i\ge0$:
$$L(w,b,\alpha)=\frac12\|w\|^2+\sum_{i=1}^n\alpha_i\big(1-y_i(w^\top x_i+b)\big).$$
Minimize over $w$ and $b$:
$$\nabla_w L=w-\sum_i\alpha_i y_i x_i=0\ \Longrightarrow\ w=\sum_i\alpha_i y_i x_i,$$
$$\frac{\partial L}{\partial b}=-\sum_i\alpha_i y_i=0\ \Longrightarrow\ \sum_i\alpha_i y_i=0.$$
(If $\sum_i\alpha_i y_i\ne0$, $L$ is unbounded below as $b\to\pm\infty$, so $q(\alpha)=-\infty$; only $\alpha$ with $\sum_i\alpha_i y_i=0$ can be optimal.) Substituting $w=\sum_i\alpha_i y_i x_i$ and $\sum_i\alpha_i y_i=0$:
$$L=\frac12\|w\|^2+\sum_i\alpha_i-\sum_i\alpha_i y_i\,w^\top x_i=\frac12\|w\|^2+\sum_i\alpha_i-\|w\|^2=\sum_i\alpha_i-\frac12\|w\|^2.$$
Writing $\|w\|^2=\sum_{i,j}\alpha_i\alpha_jy_iy_j\,x_i^\top x_j$, the dual problem is
$$\max_{\alpha\in\mathbb{R}^n}\ \sum_{i=1}^n\alpha_i-\frac12\sum_{i,j=1}^n\alpha_i\alpha_jy_iy_j\,x_i^\top x_j\quad\text{s.t.}\quad \alpha_i\ge0,\quad \sum_{i=1}^n\alpha_i y_i=0.$$
The KKT conditions say: $w^*=\sum_i\alpha_i^*y_ix_i$, $\sum_i\alpha_i^*y_i=0$, and $\alpha_i^*[1-y_i((w^*)^\top x_i+b^*)]=0$. Data points with $\alpha_i^*>0$ are the **support vectors**; they lie on the margin $y_i((w^*)^\top x_i+b^*)=1$. Under strict separability, strong duality holds and the dual/support-vector solution equals the primal one. $\checkmark$

**Example 13.14 (Least squares with an equality constraint).** Minimize
$$\frac12\|Ax-b\|^2\quad\text{s.t.}\quad c^\top x=d,$$
where $A$ has full column rank (so $A^\top A$ is positive definite and invertible). The Lagrangian is $L(x,\mu)=\frac12\|Ax-b\|^2+\mu(c^\top x-d)$, with $\mu\in\mathbb{R}$.

Stationarity:
$$\nabla_xL=A^\top(Ax-b)+\mu c=0\ \Longrightarrow\ x(\mu)=(A^\top A)^{-1}(A^\top b-\mu c).$$
Impose the constraint $c^\top x(\mu)=d$:
$$c^\top(A^\top A)^{-1}(A^\top b-\mu c)=d\ \Longrightarrow\ \mu^*=\frac{c^\top(A^\top A)^{-1}A^\top b-d}{c^\top(A^\top A)^{-1}c},$$
provided $c\ne0$ (the denominator is positive because $(A^\top A)^{-1}$ is positive definite). Then
$$x^*=(A^\top A)^{-1}A^\top b-\mu^*(A^\top A)^{-1}c.$$
The objective is convex ($H=A^\top A\succ0$) and the constraint is affine; if the equality constraint is feasible (it always is when $c\ne0$: choose $x=dc/\|c\|^2$), KKT gives the unique global minimizer. The multiplier $\mu^*$ has the interpretation of the shadow price of the constraint $c^\top x=d$: changing $d$ by $\delta$ changes the optimal value at rate $-\mu^*$ to first order (envelope theorem intuition). $\checkmark$

**Example 13.15 (Linear programming duality from the Lagrangian).** Consider the standard-form LP
$$\min_{x\in\mathbb{R}^n}\ c^\top x\quad\text{s.t.}\quad Ax=b,\quad x\ge0,$$
with $A\in\mathbb{R}^{m\times n}$, $b\in\mathbb{R}^m$. Write $x\ge0$ as $-x_i\le0$ with multipliers $\mu_i\ge0$, and let $\lambda\in\mathbb{R}^m$ multiply $Ax-b=0$:
$$L(x,\lambda,\mu)=c^\top x+\lambda^\top(Ax-b)-\mu^\top x=(c+A^\top\lambda-\mu)^\top x-b^\top\lambda.$$
The infimum over $x\in\mathbb{R}^n$ is finite only if $c+A^\top\lambda-\mu=0$ (otherwise take $x$ along the direction that makes the linear term $-\infty$); in that case $q(\lambda,\mu)=-b^\top\lambda$. The dual problem is therefore
$$\max_{\lambda\in\mathbb{R}^m,\ \mu\ge0}\ -b^\top\lambda\quad\text{s.t.}\quad A^\top\lambda+\mu=c.$$
Setting $y=-\lambda$, this is
$$\max_{y\in\mathbb{R}^m}\ b^\top y\quad\text{s.t.}\quad A^\top y\le c.$$
For any primal-feasible $x$ and dual-feasible $y$, weak duality is the direct inequality
$$c^\top x\ge(A^\top y)^\top x=y^\top(Ax)=y^\top b.$$
If both primal and dual are feasible, the LP duality theorem says the optimal values are equal (the LP version of strong duality; it follows from Slater's theorem via a limiting argument if strict feasible points are missing). $\checkmark$

**Example 13.16 (KKT in machine learning: L2-regularized hinge loss / soft-margin SVM, setup).** Soft-margin SVM minimizes
$$\frac12\|w\|^2+C\sum_{i=1}^n\xi_i\quad\text{s.t.}\quad y_i(w^\top x_i+b)\ge1-\xi_i,\ \xi_i\ge0,$$
with $C>0$. It is convex and strictly feasible (take $w=0,b=0,\xi_i=2$). KKT multipliers $\alpha_i\ge0$ for the margin constraints and $\beta_i\ge0$ for $\xi_i\ge0$ satisfy
$$w=\sum_i\alpha_i y_i x_i,\quad \sum_i\alpha_i y_i=0,\quad \alpha_i+\beta_i=C,\quad \alpha_i\big(1-\xi_i-y_i(w^\top x_i+b)\big)=0,\quad \beta_i\xi_i=0.$$
Thus $0\le\alpha_i\le C$; points with $\alpha_i=C$ are margin violators (slack $\xi_i>0$), points with $0<\alpha_i<C$ lie on the margin, and points with $\alpha_i=0$ are irrelevant. This is the dual coordinate view used by the SMO algorithm. $\checkmark$

**Envelope/shadow price remark.** In Example 13.14, if the right-hand side $d$ is perturbed to $d+\delta$, the optimal value changes by $-\mu^*\delta+o(\delta)$. More generally, in the Lagrangian $L=f+\lambda^\top g+\mu^\top h$, when strong duality holds and the multipliers are unique/differentiable, $\mu_j^*$ measures the sensitivity of the optimal value to relaxing the $j$-th equality constraint: $\partial p^*/\partial h_j=-\mu_j^*$, and $\lambda_i^*$ measures sensitivity to relaxing $g_i\le0$: $\partial p^*/\partial b_i=-\lambda_i^*$ when the constraint is written $g_i(x)\le b_i$. This is used in economics (prices) and ML (constrained resource allocation).

---

## 13.7 Common mistakes

1. **Wrong multiplier sign for inequalities.** With constraints written $g_i(x)\le0$, the Lagrangian uses $+\lambda_i g_i(x)$ with $\lambda_i\ge0$. Writing $-\lambda_i g_i$ with $\lambda_i\ge0$ flips the sign convention; be consistent.
2. **Wrong stationarity sign.** Stationarity is $\nabla f(x^*)+\sum_i\lambda_i^*\nabla g_i(x^*)+\sum_j\mu_j^*\nabla h_j(x^*)=0$. A sign error turns a minimum condition into a maximum condition.
3. **Making equality multipliers nonnegative.** Inequality multipliers satisfy $\lambda_i^*\ge0$; equality multipliers $\mu_j^*$ are unrestricted in sign.
4. **Using the dual function with $x$ restricted to the feasible set.** $q(\lambda,\mu)=\inf_{x\in\mathbb{R}^n}L(x,\lambda,\mu)$ minimizes over **all** $x$. Restricting to feasible $x$ destroys the lower-bound property and weak duality.
5. **Forgetting complementary slackness.** Each inequality must satisfy $\lambda_i^*g_i(x^*)=0$ individually: inactive constraints have zero multiplier, positive multipliers occur only at active constraints. (For equalities there is no such condition since $h_j(x^*)=0$ already.)
6. **Reversing weak duality.** Always $q(\lambda,\mu)\le p^*$; the dual problem **maximizes** $q$. Strong duality is $d^*=p^*$; a positive gap $p^*-d^*$ is possible for nonconvex problems or without constraint qualifications.
7. **Thinking Slater is needed for sufficiency.** KKT sufficiency (Theorem 13.10) only needs convexity and differentiability; Slater is needed for **necessity** of KKT and strong duality.
8. **Checking Slater incorrectly.** Slater requires a single point $\bar x$ with $g_i(\bar x)<0$ for **all** inequality constraints simultaneously and $h_j(\bar x)=0$ for all equalities. Strict feasibility for each constraint separately at different points is not enough.
9. **Ignoring the unconstrained behavior of the dual.** When minimizing $L$ over $x$, some directions may make $L\to-\infty$ unless a constraint on the multipliers holds (e.g., $\sum_i\alpha_i y_i=0$ in the SVM dual, or $A^\top y\le c$ in LP). Include these conditions in the dual.
10. **SVM sign errors.** The margin constraint is $y_i(w^\top x_i+b)\ge1$; equivalently $g_i=1-y_i(w^\top x_i+b)\le0$. The dual must include $\alpha_i\ge0$ and $\sum_i\alpha_i y_i=0$, and $w=\sum_i\alpha_i y_i x_i$. Support vectors have $\alpha_i>0$ and lie on the margin $y_i(w^\top x_i+b)=1$.
11. **LP dual sign errors.** For $\min c^\top x$ s.t. $Ax=b$, $x\ge0$, the dual is $\max b^\top y$ s.t. $A^\top y\le c$ with $y$ free. Equality constraints give free dual variables; primal nonnegativity gives $\le$ constraints.
12. **Using KKT as a sufficient condition for nonconvex problems.** After finding KKT points of a nonconvex problem, each could be a local minimum, maximum, or saddle; additional analysis is needed. KKT sufficiency requires convexity.
13. **Misreading shadow prices/signs.** In $L=f+\mu(h)$ with $h(x)=0$ and constraint form $h(x)=0$, $\partial p^*/\partial d=-\mu^*$ when the right-hand side $d$ is perturbed; sign conventions vary with how constraints are written.
14. **Forgetting to check primal feasibility and nonnegativity.** A KKT solution is only valid if $x^*$ satisfies all constraints, $\lambda^*\ge0$, and the feasibility/domain conditions (e.g., $c\ne0$ in Example 13.14, $A^\top A$ invertible in least squares).

---

## 13.8 Check yourself

**Problem 13.1.** For $\min_x x^2$ subject to $x\ge2$ (write $g(x)=2-x\le0$), compute the Lagrangian, dual function, and dual optimum. Verify $d^*=p^*$ and weak duality at an arbitrary feasible $x$.

**Problem 13.2.** Solve by KKT: $\min_{x,y} x^2+y^2$ subject to $x+y\ge2$.

**Problem 13.3.** Solve by KKT: $\min_{x,y} (x-1)^2+(y-1)^2$ subject to $x+y\le1$.

**Problem 13.4.** Solve by KKT: $\min_{x,y} x^2+y^2$ subject to $x+y\le3$. Which constraint is active? What is the multiplier?

**Problem 13.5.** For $\min_x x^2$ subject to $x\ge1$: verify Slater's condition, solve by KKT, and check complementary slackness.

**Problem 13.6 (SVM dual on two points).** Data: $x_1=1,y_1=+1$ and $x_2=-1,y_2=-1$ (one-dimensional). Write the primal hard-margin SVM, derive the dual, solve for $\alpha$, and recover $w,b$. Verify the primal and dual optimal values.

**Problem 13.7.** Solve $\min_{x_1,x_2} \frac12[(x_1-1)^2+(x_2-2)^2]$ subject to $x_1+x_2=1$ by KKT. Verify the multiplier and primal value.

**Problem 13.8 (LP dual).** Primal: $\min 2x_1+3x_2$ subject to $x_1+x_2=4$, $x_1,x_2\ge0$. Derive the dual, solve both, and verify complementary slackness.

**Problem 13.9.** Solve by KKT: $\min_x\|x\|^2$ subject to $a^\top x=b$, where $a\in\mathbb{R}^n$, $a\neq0$, $b\in\mathbb{R}$. Express the minimum value in terms of $a,b$.

**Problem 13.10 (Nonconvex duality gap).** Consider $\min_x x$ subject to $(x-1)^2=1$. List the feasible points and find $p^*$. Write the Lagrangian with multiplier $\mu\in\mathbb{R}$, compute $q(\mu)$, find $d^*$, and verify that $p^*>d^*$.

**Problem 13.11 (Slater failure).** Consider $\min_x x$ subject to $x^2\le0$. Verify that the feasible set is $\{0\}$, that Slater's condition fails, and that no KKT multiplier exists. Does strong duality still hold in value?

**Problem 13.12 (Sufficiency fails without convexity).** Give a counterexample showing that satisfying the KKT conditions does not imply optimality for a nonconvex problem. Explain what fails in the proof of Theorem 13.10.

---

### Solutions

**Solution 13.1.** $L(x,\lambda)=x^2+\lambda(2-x)=x^2-\lambda x+2\lambda$, $\lambda\ge0$. Minimize over $x$: $2x-\lambda=0\Rightarrow x=\lambda/2$, and
$$q(\lambda)=\frac{\lambda^2}{4}-\frac{\lambda^2}{2}+2\lambda=2\lambda-\frac{\lambda^2}{4}.$$
Maximize for $\lambda\ge0$: $q'(\lambda)=2-\lambda/2=0\Rightarrow\lambda=4$; $q(4)=8-4=4$, and $q''<0$, so $d^*=4$. Primal: $x\ge2$ and $x^2$ increasing on $x\ge2$, so $p^*=f(2)=4$ (at $x^*=2$, $\lambda^*=4$). Weak duality check: for any feasible $x\ge2$ and $\lambda\ge0$, $L(x,\lambda)=x^2+\lambda(2-x)\le x^2$ since $2-x\le0$; thus $q(\lambda)=\inf_xL\le L(x,\lambda)\le x^2=f(x)$, with equality at $x=2,\lambda=4$.

**Solution 13.2.** Constraint $g=2-x-y\le0$, $\lambda\ge0$, $L=x^2+y^2+\lambda(2-x-y)$. Stationarity: $2x-\lambda=0$, $2y-\lambda=0\Rightarrow x=y=\lambda/2$. Feasibility: $2-\lambda\le0\Rightarrow\lambda\ge2$. Complementary slackness: $\lambda(2-\lambda)=0$. Since $\lambda\ge2$, $\lambda=2$, so $x^*=y^*=1$, $p^*=2$. Check objective $=1+1=2$. (Check via Slater / convexity: $x=y=1$ minimizes; yes.)

**Solution 13.3.** $g=x+y-1\le0$, $\lambda\ge0$, $L=(x-1)^2+(y-1)^2+\lambda(x+y-1)$. Stationarity: $2(x-1)+\lambda=0\Rightarrow x=1-\lambda/2$; similarly $y=1-\lambda/2$. Feasibility: $2-\lambda\le1\Rightarrow\lambda\ge1$. Complementary slackness: $\lambda(x+y-1)=0$; if $\lambda>0$ then $x+y=1\Rightarrow2-\lambda=1\Rightarrow\lambda=1$, $x=y=1/2$. Check $\lambda=0$ gives $x+y=2>1$ infeasible. So $x^*=y^*=1/2$, $\lambda^*=1$, $p^*=2(1/2)^2=1/2$; $L$ at $(1/2,1/2)$ with $\lambda=1$ is $1/2+0=1/2$.

**Solution 13.4.** $g=x+y-3\le0$, $L=x^2+y^2+\lambda(x+y-3)$, $\lambda\ge0$. Unconstrained minimum $(0,0)$ is feasible ($0\le3$), so try $\lambda=0$: stationarity $2x=0,2y=0$ gives $(0,0)$; feasibility holds; complementary slackness $\lambda g=0$ holds; KKT satisfied. By convexity, $(0,0)$ is optimal, $p^*=0$. The constraint is inactive ($g(0,0)=-3<0$) and $\lambda^*=0$.

**Solution 13.5.** Constraint $g=1-x\le0$. Slater: choose $\bar x=2$, $g(2)=-1<0$: holds. $L=x^2+\lambda(1-x)$, $\lambda\ge0$. Stationarity $2x-\lambda=0\Rightarrow x=\lambda/2$. Feasibility $1-\lambda/2\le0\Rightarrow\lambda\ge2$. Complementary slackness $\lambda(1-\lambda/2)=0$; since $\lambda\ge2$, $\lambda=2$ and $x^*=1$. Check comp slackness: $\lambda^*(1-x^*)=2\cdot0=0$. $p^*=1$, dual $q(\lambda)=?$ minimizing $x^2-\lambda x+\lambda$ at $x=\lambda/2$ gives $q=\lambda-\lambda^2/4$; max for $\lambda\ge0$ at $\lambda=2$: $q=2-1=1=d^*=p^*$.

**Solution 13.6.** Primal: $\min_{w,b}\frac12w^2$ subject to $w+b\ge1$ (from $y_1(wx_1+b)=w+b\ge1$) and $w-b\ge1$ (from $y_2(wx_2+b)=(-1)(-w+b)=w-b\ge1$). Thus $g_1=1-w-b\le0$, $g_2=1-w+b\le0$. The Lagrangian with $\alpha_1,\alpha_2\ge0$ is
$$L=\frac12w^2+\alpha_1(1-w-b)+\alpha_2(1-w+b).$$
Minimize: $\partial_wL=w-\alpha_1-\alpha_2=0\Rightarrow w=\alpha_1+\alpha_2$; $\partial_bL=-\alpha_1+\alpha_2=0\Rightarrow\alpha_1=\alpha_2=:\alpha$. Then $w=2\alpha$, and substituting into $L$ gives
$$q(\alpha)=\frac12(4\alpha^2)+\alpha(1-2\alpha)+\alpha(1-2\alpha)=\frac12(4\alpha^2)+2\alpha-4\alpha^2=2\alpha-2\alpha^2.$$
Maximize $\alpha\ge0$: $2-4\alpha=0\Rightarrow\alpha=1/2$, $q=1-\frac12=\frac12$. Thus $w=\alpha_1+\alpha_2=1$; from the support point $x_1=1,y_1=1$ on the margin: $y_1(wx_1+b)=1(1+b)=1\Rightarrow b=0$. Primal optimal value $\frac12 w^2=\frac12$ equals dual. Support vectors: both points ($\alpha_i=1/2>0$). $\checkmark$

**Solution 13.7.** $f(x)=\frac12[(x_1-1)^2+(x_2-2)^2]$, constraint $h=x_1+x_2-1=0$, multiplier $\mu\in\mathbb{R}$. Stationarity: $x_1-1+\mu=0$, $x_2-2+\mu=0\Rightarrow x_1=1-\mu$, $x_2=2-\mu$. Constraint: $(1-\mu)+(2-\mu)=1\Rightarrow3-2\mu=1\Rightarrow\mu=1$. So $x^*=(0,1)$, $f(x^*)=\frac12(1+1)=1$. Check stationarity: $\nabla f(x^*)=(-1,-1)=-\mu(1,1)$ ✓.

**Solution 13.8.** With $x\ge0$ multipliers $\mu_i\ge0$ and equality multiplier $\lambda$ free, the LP dual derived in Example 13.15 is $\max 4y$ s.t. $y\le2$, $y\le3$ (since $A^\top y\le c$ with $A$ column vector $(1,1)^\top$: $y\le2$, $y\le3$). Thus $y\le2$, max at $y^*=2$, $d^*=8$. Primal: $x_1+x_2=4,x_i\ge0$, minimize $2x_1+3x_2$; cheapest use $x_1$ as much as possible: $x^*=(4,0)$, $p^*=8$. Complementary slackness: dual constraints $y\le2$ (active, slack 0) corresponds to $x_1^*=4>0$ allowed; $y\le3$ has slack $3-2=1>0$ forces $x_2^*=0$ ✓. Duality gap 0.

**Solution 13.9.** $L=\|x\|^2+\mu(a^\top x-b)$; stationarity $2x+\mu a=0\Rightarrow x=-(\mu/2)a$. Constraint: $a^\top x=-(\mu/2)\|a\|^2=b\Rightarrow\mu^*=-2b/\|a\|^2$. Hence $x^*=(b/\|a\|^2)a$. Minimum value $\|x^*\|^2=b^2/\|a\|^2$. Convexity ensures global optimality (KKT satisfies with equality multiplier free; Slater: equality feasible since $a\ne0$).

**Solution 13.10.** $(x-1)^2=1\iff x-1=\pm1\iff x=0$ or $x=2$. $p^*=\min(0,2)=0$, attained at $x=0$. $L(x,\mu)=x+\mu((x-1)^2-1)=x+\mu(x^2-2x)=\mu x^2+(1-2\mu)x$. This is linear in $x$ if $\mu=0$, so $q(0)=-\infty$. If $\mu<0$, the quadratic opens downward, so $\inf_x L=-\infty$. If $\mu>0$, minimum at $x=(2\mu-1)/(2\mu)=1-1/(2\mu)$ and
$$q(\mu)=-\mu-\frac{(1-2\mu)^2}{4\mu}= -\mu-\frac{1-4\mu+4\mu^2}{4\mu}=1-2\mu-\frac{1}{4\mu}.$$
Maximize over $\mu>0$: $q'(\mu)=-2+\frac{1}{4\mu^2}=0\Rightarrow\mu^2=\frac18\Rightarrow\mu=\frac{1}{2\sqrt2}$, and $q''=-\frac{1}{2\mu^3}<0$, so maximum; value
$$d^*=1-\frac{2}{2\sqrt2}-\frac{2\sqrt2}{4}=1-\frac1{\sqrt2}-\frac{\sqrt2}{2}=1-\sqrt2\approx-0.414.$$
Indeed $q(\mu)=1-2\mu-\frac1{4\mu}\le1-2\sqrt{2\mu\cdot\frac1{4\mu}}=1-\sqrt2$ by AM–GM (or calculus). So $p^*=0>1-\sqrt2=d^*$: duality gap $\sqrt2-1\approx0.414$. The problem is nonconvex (equality constraint is quadratic, not affine); Slater's theorem does not apply.

**Solution 13.11.** $x^2\le0$ with real $x$ forces $x=0$; feasible set $\{0\}$. $p^*=f(0)=0$. Slater for the single inequality $g(x)=x^2\le0$ would require some $x$ with $x^2<0$, impossible; Slater fails. KKT stationarity: $f'(x)+\lambda g'(x)=1+\lambda(2x)=1$ at $x=0$, for every $\lambda$; it cannot equal $0$ with $\lambda\ge0$. So no KKT multiplier exists (even though $x^*=0$ is optimal). Interestingly, strong duality in value still holds: $L(x,\lambda)=x+\lambda x^2$, $\lambda\ge0$. For $\lambda=0$, $q(0)=\inf_x x=-\infty$; for $\lambda>0$, minimum at $x=-1/(2\lambda)$, $q(\lambda)=-1/(2\lambda)+\lambda/(4\lambda^2)=-1/(4\lambda)$. As $\lambda\to\infty$, $q(\lambda)\to0$, so $d^*=\sup_{\lambda\ge0}q(\lambda)=0=p^*$, though the dual supremum is not attained. This shows Slater can fail while values still coincide; KKT/attainment can fail.

**Solution 13.12.** Example: minimize $f(x)=x^3$ over $x\in\mathbb{R}$ (no constraints). At $x^*=0$, $\nabla f(0)=0$, so the KKT conditions hold with no multipliers (or multiplier $0$). Yet $0$ is not a local minimum: $f(-\varepsilon)=-\varepsilon^3<0=f(0)$ for every $\varepsilon>0$. In the proof of Theorem 13.10, convexity was used to conclude that $\nabla L(x^*)=0$ implies $x^*$ minimizes $L$ globally; for nonconvex $L$, a zero gradient only gives a stationary point, which may be a saddle, a local maximum, or (as here) an inflection/saddle-like point. $\checkmark$

---

## Chapter 13 recap

- **Primal problem:** $\min f(x)$ s.t. $g_i(x)\le0$, $h_j(x)=0$; convex if $f,g_i$ convex and $h_j$ affine.
- **Lagrangian & dual:** $L=f+\lambda^\top g+\mu^\top h$ with $\lambda\ge0$; $q(\lambda,\mu)=\inf_xL$ is concave (Lemma 13.2); dual is $\max_{\lambda\ge0,\mu}q(\lambda,\mu)$.
- **Weak duality:** $q(\lambda,\mu)\le f(x)$ for feasible $x$, so $d^*\le p^*$ (Theorem 13.5).
- **Supporting hyperplane:** a point outside a closed convex set is strictly separated from it (Lemma 13.6); boundary points have supporting hyperplanes.
- **Slater:** exists $\bar x$ with all $g_i(\bar x)<0$ and all $h_j(\bar x)=0$ (Definition 13.7).
- **Strong duality:** for convex problems with Slater and finite $p^*$, $d^*=p^*$ (Theorem 13.8); proof via the convex value set and a supporting hyperplane whose $t$-coefficient is negative.
- **KKT conditions:** primal feasibility, dual feasibility ($\lambda^*\ge0$), complementary slackness $\lambda_i^*g_i(x^*)=0$, stationarity $\nabla f+\sum\lambda_i^*\nabla g_i+\sum\mu_j^*\nabla h_j=0$ (Definition 13.9).
- **KKT sufficiency:** for convex problems, KKT $\Rightarrow$ global optimality and dual optimality, no Slater needed (Theorem 13.10).
- **KKT necessity:** for convex problems with Slater, optimal $x^*$ $\Rightarrow$ there exist multipliers satisfying KKT (Theorem 13.11); complementary slackness and stationarity follow from minimizing the Lagrangian. Without convexity or constraint qualification, KKT may not be sufficient or necessary.
- **Applications:** quadratic constraint example, hard-margin SVM dual ($\max\sum\alpha_i-\frac12\|\sum\alpha_i y_ix_i\|^2$ s.t. $\alpha_i\ge0$, $\sum\alpha_i y_i=0$), equality-constrained least squares, LP duality ($\min c^\top x, Ax=b,x\ge0$ dual to $\max b^\top y, A^\top y\le c$), soft-margin SVM multipliers $0\le\alpha_i\le C$.

**Next:** Chapter 14 is the Round 1 training arena: a timed mock exam in USAAIO style, full solutions, an error log, and a final strategy checklist built on everything from Chapters 0–13.

