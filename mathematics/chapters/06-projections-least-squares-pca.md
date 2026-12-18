# Chapter 6 — Orthogonal Projections, Least Squares, and PCA

**What this chapter is for.** Given a subspace and a vector outside it, what is the closest point in the subspace? The answer — the **orthogonal projection** — lets us solve overdetermined systems in the best possible way (**least squares**) and lets us compress data by finding the directions with the most variation (**PCA**, Principal Component Analysis). This is the most frequently tested chapter in USAAIO Round 1 math.

**What you need from earlier chapters.** Chapter 1 (dot product, projection onto a vector, orthogonality), Chapter 2 (bases, orthogonal complements, Gram–Schmidt), Chapter 5 (Spectral Theorem, Rayleigh–Ritz, SVD, pseudoinverse).

> **Interactive demos.** [`visuals/projection.html`](../visuals/projection.html) for Sections 6.1–6.2; [`visuals/pca.html`](../visuals/pca.html) for Section 6.4.

---

## 6.1 Orthogonal projection onto a subspace

In Chapter 1 we projected one vector onto a line $\operatorname{span}(\mathbf{a})$. Now we project onto any subspace.

> **Definition 6.1 (Orthogonal projection onto a subspace).** Let $W\subseteq\mathbb{R}^n$ be a subspace with orthonormal basis $\mathbf{q}_1,\dots,\mathbf{q}_k$. For $\mathbf{x}\in\mathbb{R}^n$, the **orthogonal projection** of $\mathbf{x}$ onto $W$ is
> $$\operatorname{proj}_W(\mathbf{x})=\sum_{i=1}^k(\mathbf{q}_i\cdot\mathbf{x})\,\mathbf{q}_i.$$
> If $Q=[\mathbf{q}_1\ \cdots\ \mathbf{q}_k]$ is the $n\times k$ matrix with the basis as columns ($Q^\top Q=I_k$), this is
> $$\operatorname{proj}_W(\mathbf{x})=QQ^\top\mathbf{x}.$$

**Why the definition does not depend on the choice of orthonormal basis.** Any orthonormal basis of $W$ gives the same projection; this follows from the characterization in Theorem 6.2 below (the projection is the unique vector $\mathbf{p}\in W$ such that $\mathbf{x}-\mathbf{p}\perp W$). We use orthonormal bases only to compute it easily.

**Visual picture (2D subspace in 3D).**

```
                x
               /|
              / |
             /  |  residual x - p  (orthogonal to the plane W)
            /   |
        ---+----+--------  plane W
              p = proj_W(x)

   p is the unique closest point of W to x.
```

**Theorem 6.2 (Properties of the orthogonal projection).** Let $W\subseteq\mathbb{R}^n$ be a subspace, $P=QQ^\top$ for an orthonormal basis matrix $Q$ of $W$ ($Q^\top Q=I$). Then the vector $\mathbf{p}=P\mathbf{x}$ satisfies:

1. **$\mathbf{p}\in W$** and **residual orthogonal:** $\mathbf{x}-\mathbf{p}\in W^\perp$; equivalently $\mathbf{x}-\mathbf{p}$ is orthogonal to every vector of $W$.
2. **Closest point:** among all $\mathbf{w}\in W$, the distance $\|\mathbf{x}-\mathbf{w}\|$ is minimized uniquely at $\mathbf{w}=\mathbf{p}$. The minimum squared distance is $\|\mathbf{x}-\mathbf{p}\|^2$.
3. **Pythagoras decomposition:** $\mathbf{x}=\mathbf{p}+(\mathbf{x}-\mathbf{p})$ with $\mathbf{p}\in W$ and $\mathbf{x}-\mathbf{p}\in W^\perp$, so $\|\mathbf{x}\|^2=\|\mathbf{p}\|^2+\|\mathbf{x}-\mathbf{p}\|^2$.
4. **Matrix properties:** $P^\top=P$, $P^2=P$, $\operatorname{rank}(P)=k$, $\operatorname{range}(P)=W$, $\operatorname{null}(P)=W^\perp$, and $I-P$ is the orthogonal projection onto $W^\perp$.

**Proof.** (1) $\mathbf{p}=QQ^\top\mathbf{x}=\sum_i(\mathbf{q}_i\cdot\mathbf{x})\mathbf{q}_i$ is a linear combination of the $\mathbf{q}_i$, hence lies in $W$. For each basis vector $\mathbf{q}_j$,
$$(\mathbf{x}-\mathbf{p})\cdot\mathbf{q}_j=\mathbf{x}\cdot\mathbf{q}_j-(\mathbf{q}_j\cdot\mathbf{x})(\mathbf{q}_j\cdot\mathbf{q}_j)-\sum_{i\neq j}(\mathbf{q}_i\cdot\mathbf{x})\underbrace{(\mathbf{q}_i\cdot\mathbf{q}_j)}_{0}=\mathbf{x}\cdot\mathbf{q}_j-\mathbf{x}\cdot\mathbf{q}_j=0.$$
Since any $\mathbf{w}\in W$ is a combination of the $\mathbf{q}_j$, the residual is orthogonal to all of $W$.

(2) For any $\mathbf{w}\in W$, write $\mathbf{x}-\mathbf{w}=(\mathbf{x}-\mathbf{p})+(\mathbf{p}-\mathbf{w})$. The vector $\mathbf{p}-\mathbf{w}$ lies in $W$; the vector $\mathbf{x}-\mathbf{p}$ lies in $W^\perp$ by (1). They are orthogonal, so by Pythagoras (Theorem 1.14),
$$\|\mathbf{x}-\mathbf{w}\|^2=\|\mathbf{x}-\mathbf{p}\|^2+\|\mathbf{p}-\mathbf{w}\|^2\ge\|\mathbf{x}-\mathbf{p}\|^2,$$
with equality exactly when $\mathbf{p}-\mathbf{w}=\mathbf{0}$, i.e. $\mathbf{w}=\mathbf{p}$.

(3) This is the same decomposition with $W$ and $W^\perp$ orthogonal; apply Theorem 1.14.

(4) Symmetry: $P^\top=(QQ^\top)^\top=(Q^\top)^\top Q^\top=QQ^\top$ (using $(Q^\top Q)^\top=Q^\top Q$? Let's check: $P^\top=(QQ^\top)^\top=(Q^\top)^\top Q^\top=QQ^\top$ because $(Q^\top)^\top=Q$; yes, we did not need $QQ^\top=I$, only transpose reversal). Idempotence: $P^2=QQ^\top QQ^\top=Q(Q^\top Q)Q^\top=QQ^\top=P$. The range equals $W$: $P\mathbf{x}\in W$ always, and if $\mathbf{x}\in W$, then $\mathbf{x}=\sum_i c_i\mathbf{q}_i$ and $P\mathbf{x}=\sum_i(\mathbf{q}_i\cdot\mathbf{x})\mathbf{q}_i=\mathbf{x}$ by Theorem 2.35, so every vector of $W$ is in the range. Nullspace: $P\mathbf{x}=\mathbf{0}$ iff $\mathbf{x}\in W^\perp$ (if $P\mathbf{x}=0$ then $\mathbf{x}=(\mathbf{x}-P\mathbf{x})\in W^\perp$ by (1); if $\mathbf{x}\in W^\perp$ then all $\mathbf{q}_i\cdot\mathbf{x}=0$). Rank $=k$ since the columns of $Q$ are independent and $P=QQ^\top$ has the same rank as $Q$ (or because $\dim W=k$). Finally, $I-P$ is symmetric and idempotent (check: $(I-P)^2=I-2P+P^2=I-P$), maps into $W^\perp$ by (1), and fixes $W^\perp$ (if $\mathbf{x}\in W^\perp$ then $P\mathbf{x}=0$ so $(I-P)\mathbf{x}=\mathbf{x}$); so it is the orthogonal projection onto $W^\perp$. $\square$

**Formula using a non-orthonormal basis.** Suppose $W=\operatorname{col}(A)$ where the columns of $A\in\mathbb{R}^{n\times k}$ are linearly independent (a basis of $W$, not necessarily orthonormal). Then the projection matrix is

$$P=A(A^\top A)^{-1}A^\top.$$

**Proof.** Take the QR decomposition $A=QR$ (Theorem 2.43), with $Q$ having orthonormal columns and $R$ invertible ($k\times k$, since $A$ has independent columns and $\det A^\top A = (\det R)^2\det Q^\top Q$ is nonzero? More directly $A^\top A=R^\top Q^\top QR=R^\top R$ and $R$ is upper triangular with positive diagonal, hence invertible). The orthogonal projection onto $\operatorname{col}(A)=\operatorname{col}(Q)$ is $QQ^\top$. Now
$$A(A^\top A)^{-1}A^\top=QR(R^\top R)^{-1}R^\top Q^\top=Q RR^{-1}(R^\top)^{-1}R^\top Q^\top=QQ^\top,$$
using $(R^\top R)^{-1}=R^{-1}(R^\top)^{-1}$ (Theorem 4.6(3)). $\square$

**Worked example 6.3 (Projection onto a line in $\mathbb{R}^2$).** Let $W=\operatorname{span}\{(1,2)^\top\}$. A unit vector is $\mathbf{q}=\frac1{\sqrt5}(1,2)^\top$, so
$$P=\mathbf{q}\mathbf{q}^\top=\frac15\begin{bmatrix}1\\2\end{bmatrix}\begin{bmatrix}1&2\end{bmatrix}=\frac15\begin{bmatrix}1&2\\2&4\end{bmatrix}.$$
Projecting $\mathbf{x}=(3,4)^\top$ gives $P\mathbf{x}=\frac15(11,22)^\top=(2.2,4.4)^\top$, matching Worked example 1.18. $\checkmark$

**Worked example 6.4 (Projection onto a plane in $\mathbb{R}^3$).** Let $A=\begin{bmatrix}1&0\\0&1\\1&1\end{bmatrix}$, so $W=\operatorname{col}(A)=\operatorname{span}\{(1,0,1)^\top,(0,1,1)^\top\}$. We have
$$A^\top A=\begin{bmatrix}2&1\\1&2\end{bmatrix},\qquad (A^\top A)^{-1}=\frac13\begin{bmatrix}2&-1\\-1&2\end{bmatrix},$$
so
$$P=A(A^\top A)^{-1}A^\top=\frac13\begin{bmatrix}2&-1&1\\-1&2&1\\1&1&2\end{bmatrix}.$$
Check that $P$ is symmetric and $P^2=P$ (multiply it out), and that $P\mathbf{e}_1=\frac13(2,-1,1)^\top$ is orthogonal to the normal $\mathbf{n}=(1,1,-1)$: $2-1-1=0$. So $W$ is the plane $x+y-z=0$. $\checkmark$

**Projection of a matrix onto a subspace.** The same formula applies to each column at once: $PX$ projects every column of $X$ onto $W$. In particular $P$ maps a data matrix onto the column space of $A$.

---

## 6.2 Least squares

**The problem.** Given $A\in\mathbb{R}^{m\times n}$ and $\mathbf{b}\in\mathbb{R}^m$, the system $A\mathbf{x}=\mathbf{b}$ may have no solution (more equations than unknowns). Instead of solving exactly, we look for the $\mathbf{x}$ that makes the error $\|A\mathbf{x}-\mathbf{b}\|$ as small as possible:

$$\hat{\mathbf{x}}=\arg\min_{\mathbf{x}\in\mathbb{R}^n}\|A\mathbf{x}-\mathbf{b}\|^2.$$

**Geometric idea.** As $\mathbf{x}$ ranges over $\mathbb{R}^n$, the vector $A\mathbf{x}$ ranges over $\operatorname{col}(A)$ (by (3.1)). So we are asking: *which point of the subspace $\operatorname{col}(A)$ is closest to $\mathbf{b}$?* By Theorem 6.2, the answer is the orthogonal projection of $\mathbf{b}$ onto $\operatorname{col}(A)$:

$$A\hat{\mathbf{x}}=\operatorname{proj}_{\operatorname{col}(A)}(\mathbf{b}).$$

**Theorem 6.5 (Normal equations).** A vector $\hat{\mathbf{x}}\in\mathbb{R}^n$ minimizes $\|A\mathbf{x}-\mathbf{b}\|^2$ if and only if

$$A^\top A\hat{\mathbf{x}}=A^\top\mathbf{b}.\qquad\text{(normal equations)}$$

If the columns of $A$ are linearly independent, $A^\top A$ is invertible and the minimizer is unique:

$$\hat{\mathbf{x}}=(A^\top A)^{-1}A^\top\mathbf{b}.$$

**Proof.** Let $\mathbf{r}(\mathbf{x})=\mathbf{b}-A\mathbf{x}$ be the residual. By Theorem 6.2(2), $A\hat{\mathbf{x}}$ is the closest point of $\operatorname{col}(A)$ to $\mathbf{b}$ iff the residual $\mathbf{b}-A\hat{\mathbf{x}}$ is orthogonal to every vector in $\operatorname{col}(A)$, iff it is orthogonal to every column $\mathbf{a}_j$ of $A$. Orthogonality to all columns is exactly the vector equation

$$A^\top(\mathbf{b}-A\hat{\mathbf{x}})=\mathbf{0}\iff A^\top A\hat{\mathbf{x}}=A^\top\mathbf{b}.$$

So the minimizers are exactly the solutions of the normal equations.

If the columns of $A$ are independent, then $A^\top A$ is invertible: for any $\mathbf{z}$, $A^\top A\mathbf{z}=\mathbf{0}\implies \mathbf{z}^\top A^\top A\mathbf{z}=\|A\mathbf{z}\|^2=0\implies A\mathbf{z}=\mathbf{0}\implies\mathbf{z}=\mathbf{0}$ (independent columns, Theorem 4.7), so $A^\top A$ has trivial nullspace and is invertible by Theorem 4.7. Hence the solution is unique and equals $(A^\top A)^{-1}A^\top\mathbf{b}$. $\square$

**Theorem 6.6 (Fitted values, projection matrix, and error).** Let $A$ have linearly independent columns. With $\hat{\mathbf{x}}$ as above:

1. The fitted vector is $\hat{\mathbf{b}}=A\hat{\mathbf{x}}=P\mathbf{b}$, where $P=A(A^\top A)^{-1}A^\top$ is the orthogonal projection onto $\operatorname{col}(A)$.
2. The residual $\mathbf{r}=\mathbf{b}-A\hat{\mathbf{x}}=(I-P)\mathbf{b}$ is orthogonal to every column of $A$, and $\|\mathbf{r}\|$ is the minimum possible error.
3. The error satisfies
   $$\|\mathbf{b}\|^2=\|A\hat{\mathbf{x}}\|^2+\|\mathbf{b}-A\hat{\mathbf{x}}\|^2.$$

**Proof.** (1) $A(A^\top A)^{-1}A^\top\mathbf{b}=A\hat{\mathbf{x}}$ by Theorem 6.5; this is the projection formula from Section 6.1. (2) is Theorem 6.5 and Theorem 6.2(1)–(2). (3) is Pythagoras: $\hat{\mathbf{b}}\in\operatorname{col}(A)$ and $\mathbf{r}\perp\operatorname{col}(A)$, so $\hat{\mathbf{b}}\perp\mathbf{r}$. $\square$

**Connection to the pseudoinverse.** Since $\hat{\mathbf{x}}=(A^\top A)^{-1}A^\top\mathbf{b}=A^+\mathbf{b}$ when $A$ has full column rank (Theorem 5.36), and even when $A$ has dependent columns the pseudoinverse gives the minimum-norm least-squares solution (Theorem 5.37), the pseudoinverse is the general-purpose least-squares solver.

**Worked example 6.7 (Fitting a line to data).** Fit a line $y=c+dx$ to the three points $(1,1)$, $(2,2)$, $(3,2)$ in the least-squares sense.

We want $c+d\cdot1\approx1$, $c+2d\approx2$, $c+3d\approx2$. Write $A\mathbf{x}\approx\mathbf{b}$ with $\mathbf{x}=(c,d)^\top$:
$$A=\begin{bmatrix}1&1\\1&2\\1&3\end{bmatrix},\qquad \mathbf{b}=\begin{bmatrix}1\\2\\2\end{bmatrix}.$$
Compute
$$A^\top A=\begin{bmatrix}1&1&1\\1&2&3\end{bmatrix}\begin{bmatrix}1&1\\1&2\\1&3\end{bmatrix}=\begin{bmatrix}3&6\\6&14\end{bmatrix},\qquad
A^\top\mathbf{b}=\begin{bmatrix}1&1&1\\1&2&3\end{bmatrix}\begin{bmatrix}1\\2\\2\end{bmatrix}=\begin{bmatrix}5\\11\end{bmatrix}.$$
The determinant is $3\cdot14-6\cdot6=6$, so
$$(A^\top A)^{-1}=\frac16\begin{bmatrix}14&-6\\-6&3\end{bmatrix},\qquad
\hat{\mathbf{x}}=\frac16\begin{bmatrix}14&-6\\-6&3\end{bmatrix}\begin{bmatrix}5\\11\end{bmatrix}=\frac16\begin{bmatrix}70-66\\-30+33\end{bmatrix}=\begin{bmatrix}2/3\\1/2\end{bmatrix}.$$
So the least-squares line is
$$y=\frac23+\frac12x.$$
Predictions at $x=1,2,3$: $\frac76,\frac53,\frac{13}6$. Residuals $y-\hat y$: $-\frac16,\frac13,-\frac16$. Check orthogonality to the columns of $A$: sum of residuals $=-\frac16+\frac13-\frac16=0$ (orthogonal to the column of ones), and $1(-\frac16)+2(\frac13)+3(-\frac16)=-\frac16+\frac23-\frac12=0$ (orthogonal to the $x$ column). $\checkmark$ Sum of squared errors: $\frac1{36}+\frac19+\frac1{36}=\frac16$.

```
   y
   ^
 2 |              * (3,2)
   |          *     <-- (2,2) lies above the line by 1/3
 1 |  *
   |     /  least-squares line: y = 2/3 + x/2
 0 +----+----+----+---> x
   0    1    2    3
```

**Worked example 6.8 (Projection check via the residual).** For the same data, $P=A(A^\top A)^{-1}A^\top$ and $\hat{\mathbf{b}}=A\hat{\mathbf{x}}=(\frac76,\frac53,\frac{13}{6})^\top$. Check $P\mathbf{b}=\hat{\mathbf{b}}$ by direct multiplication:
$$A\hat{\mathbf{x}}=\begin{bmatrix}1&1\\1&2\\1&3\end{bmatrix}\begin{bmatrix}2/3\\1/2\end{bmatrix}=\begin{bmatrix}7/6\\5/3\\13/6\end{bmatrix}. \checkmark$$

**Why "least squares"?** Minimizing the Euclidean norm $\|A\mathbf{x}-\mathbf{b}\|$ is the same as minimizing its square $\|A\mathbf{x}-\mathbf{b}\|^2=\sum_i(\text{residual}_i)^2$, the sum of squared residuals.

**A note on the calculus route.** Differentiating $f(\mathbf{x})=\|A\mathbf{x}-\mathbf{b}\|^2$ and setting the gradient to zero gives the same normal equations (we prove this with matrix calculus in Chapter 8, Example 8.15). The geometric proof above is cleaner and works without differentiability.

---

## 6.3 Data, mean, covariance

PCA is about a cloud of data points. Write $N$ data points with $d$ features each as rows of an $N\times d$ **data matrix**
$$X=\begin{bmatrix}-\mathbf{x}_1^\top-\\-\mathbf{x}_2^\top-\\ \vdots\\-\mathbf{x}_N^\top-\end{bmatrix},\qquad \mathbf{x}_i\in\mathbb{R}^d.$$

> **Definition 6.9 (Mean, centered data, covariance).** The **sample mean** is
> $$\boldsymbol{\mu}=\frac1N\sum_{i=1}^N\mathbf{x}_i\in\mathbb{R}^d.$$
> The **centered data matrix** has rows $\mathbf{x}_i^\top-\boldsymbol{\mu}^\top$:
> $$X_c=X-\mathbf{1}_N\boldsymbol{\mu}^\top,$$
> where $\mathbf{1}_N=(1,\dots,1)^\top\in\mathbb{R}^N$. The **sample covariance matrix** is
> $$S=\frac{1}{N-1}X_c^\top X_c=\frac{1}{N-1}\sum_{i=1}^N(\mathbf{x}_i-\boldsymbol{\mu})(\mathbf{x}_i-\boldsymbol{\mu})^\top\in\mathbb{R}^{d\times d}.$$

**Meaning of the entries.** If $\mathbf{y}_i=\mathbf{x}_i-\boldsymbol{\mu}$, then
$$(X_c^\top X_c)_{jk}=\sum_{i=1}^N y_{ij}y_{ik},$$
so $S_{jj}=\frac{1}{N-1}\sum_i y_{ij}^2$ is the sample variance of feature $j$, and for $j\neq k$, $S_{jk}=\frac{1}{N-1}\sum_i y_{ij}y_{ik}$ is the sample covariance between features $j$ and $k$. In particular $S$ is symmetric. The diagonal of $S$ records the spread of individual features; the off-diagonal entries record how features vary together.

> **Convention note.** Some books and libraries divide by $N$ instead of $N-1$ (population covariance versus unbiased sample covariance). This changes $S$ by a positive scalar, so the **eigenvectors (principal directions) are identical** and the eigenvalues are simply rescaled. We use $N-1$ throughout; all statements about directions and variance ratios are unchanged.

**Theorem 6.10 (Covariance is symmetric positive semidefinite).** For any centered data matrix $X_c$, the matrix $S=\frac{1}{N-1}X_c^\top X_c$ satisfies $S^\top=S$ and $\mathbf{w}^\top S\mathbf{w}\ge0$ for all $\mathbf{w}\in\mathbb{R}^d$. Consequently, $S$ has an orthonormal eigenbasis with real eigenvalues $\lambda_1\ge\cdots\ge\lambda_d\ge0$.

**Proof.** Symmetry: $(X_c^\top X_c)^\top=X_c^\top X_c$. For any $\mathbf{w}$,
$$\mathbf{w}^\top S\mathbf{w}=\frac{1}{N-1}\mathbf{w}^\top X_c^\top X_c\mathbf{w}=\frac{1}{N-1}\|X_c\mathbf{w}\|^2\ge0.$$
The Spectral Theorem (Theorem 5.18) gives an orthonormal eigenbasis with real eigenvalues; nonnegativity of $\mathbf{w}^\top S\mathbf{w}$ forces each eigenvalue $\lambda_i=\mathbf{q}_i^\top S\mathbf{q}_i\ge0$. Sort them in decreasing order. $\square$

**Variance along a direction.** Let $\mathbf{w}\in\mathbb{R}^d$ be a unit vector. The scalar projection of data point $\mathbf{x}_i$ onto the line through $\mathbf{w}$ is $\mathbf{w}\cdot\mathbf{x}_i$; its deviation from the mean is $\mathbf{w}\cdot(\mathbf{x}_i-\boldsymbol{\mu})$. The **sample variance** of these projections is
$$\frac{1}{N-1}\sum_{i=1}^N\big(\mathbf{w}\cdot(\mathbf{x}_i-\boldsymbol{\mu})\big)^2
=\frac{1}{N-1}\sum_{i=1}^N\mathbf{w}^\top(\mathbf{x}_i-\boldsymbol{\mu})(\mathbf{x}_i-\boldsymbol{\mu})^\top\mathbf{w}
=\mathbf{w}^\top S\mathbf{w}. \tag{6.1}$$

**Total variance.** Since the trace of $S$ is the sum of the variances of the $d$ features,
$$\operatorname{tr}(S)=\sum_{j=1}^d S_{jj}=\frac{1}{N-1}\sum_{i=1}^N\|\mathbf{x}_i-\boldsymbol{\mu}\|^2=\sum_{j=1}^d\lambda_j.$$
The last equality uses that the trace equals the sum of the eigenvalues (Theorem 5.9, or directly $\operatorname{tr}(S)=\operatorname{tr}(Q\Lambda Q^\top)=\operatorname{tr}(\Lambda)$). So $\operatorname{tr}(S)$ is the total spread of the centered data around its mean, and the eigenvalues split that spread into orthogonal directions.

---

## 6.4 PCA by maximum variance

> **Definition 6.11 (Principal components).** The **first principal component** is the unit direction $\mathbf{w}$ that maximizes the variance $\mathbf{w}^\top S\mathbf{w}$ of the projected data. The **second principal component** is the unit direction orthogonal to the first that maximizes the remaining variance, and so on. The **scores** of the data on the first $k$ principal directions $W=[\mathbf{w}_1\ \cdots\ \mathbf{w}_k]$ are $Z=X_cW\in\mathbb{R}^{N\times k}$.

**Theorem 6.12 (First PCA direction).** Let $S=Q\Lambda Q^\top$ with $Q$ orthogonal and $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_d)$, $\lambda_1\ge\cdots\ge\lambda_d\ge0$. Then
$$\max_{\|\mathbf{w}\|=1}\mathbf{w}^\top S\mathbf{w}=\lambda_1,$$
attained at $\mathbf{w}=\pm\mathbf{q}_1$ (the first column of $Q$, up to sign). The variance explained by this component is $\lambda_1$.

**Proof.** By the Rayleigh–Ritz theorem (Theorem 5.19), for every unit $\mathbf{w}$, $\mathbf{w}^\top S\mathbf{w}\le\lambda_1$ with equality at $\mathbf{w}=\mathbf{q}_1$. By (6.1), this equals the variance of projected data. The sign of $\mathbf{w}$ does not change $\mathbf{w}\mathbf{w}^\top$ or the variance (it only flips the sign of the scores), so both $\pm\mathbf{q}_1$ work. $\square$

**Theorem 6.13 (Best $k$-dimensional projection by variance).** Let $S$ be symmetric with eigenvalues $\lambda_1\ge\cdots\ge\lambda_d\ge0$ and orthonormal eigenbasis $\mathbf{q}_1,\dots,\mathbf{q}_d$. For any matrix $W\in\mathbb{R}^{d\times k}$ with orthonormal columns ($W^\top W=I_k$), the total variance of the projections onto the columns of $W$ is
$$\operatorname{tr}(W^\top S W)=\sum_{j=1}^k\mathbf{w}_j^\top S\mathbf{w}_j\le\sum_{i=1}^k\lambda_i,$$
with equality when $W=[\mathbf{q}_1\ \cdots\ \mathbf{q}_k]$ (or any orthonormal basis of the top-$k$ eigenspace when eigenvalues tie).

**Proof.** Let $Q=[\mathbf{q}_1\ \cdots\ \mathbf{q}_d]$ and set $A=Q^\top W\in\mathbb{R}^{d\times k}$. Then $A^\top A=W^\top QQ^\top W=W^\top W=I_k$. Let $\mathbf{r}_i^\top$ be row $i$ of $A$ and $c_i=\|\mathbf{r}_i\|^2$. Then
$$\sum_{i=1}^d c_i=\operatorname{tr}(A^\top A)=\operatorname{tr}(I_k)=k,$$
and each $c_i\le1$: since $WW^\top$ is an orthogonal projection (because $W^\top W=I_k$), $c_i=\mathbf{q}_i^\top WW^\top\mathbf{q}_i=\|WW^\top\mathbf{q}_i\|^2\le\|\mathbf{q}_i\|^2=1$ (projections never increase norm, Theorem 6.2(3)). Also
$$\operatorname{tr}(W^\top S W)=\operatorname{tr}(W^\top Q\Lambda Q^\top W)=\operatorname{tr}(A^\top\Lambda A)=\sum_{i=1}^d\lambda_i c_i.$$
If $k=d$, this equals $\sum_i\lambda_i$ because $\sum c_i=d$ and $c_i\le1$ force all $c_i=1$. For $k<d$, write
$$\sum_{i=1}^d\lambda_i c_i=\sum_{i=1}^d(\lambda_i-\lambda_{k+1})c_i+\lambda_{k+1}\sum_{i=1}^d c_i.$$
For $i>k$, $\lambda_i-\lambda_{k+1}\le0$ and $c_i\ge0$, so those terms are $\le0$. For $i\le k$, $0\le\lambda_i-\lambda_{k+1}$ and $c_i\le1$, so those terms are $\le\lambda_i-\lambda_{k+1}$. Therefore
$$\sum_i\lambda_i c_i\le\sum_{i=1}^k(\lambda_i-\lambda_{k+1})+\lambda_{k+1}k=\sum_{i=1}^k\lambda_i.$$
Equality is attained at $W=[\mathbf{q}_1\ \cdots\ \mathbf{q}_k]$, where $A=[I_k;\,0]$. $\square$

**Explained variance.** With the optimal $W=Q_k=[\mathbf{q}_1\ \cdots\ \mathbf{q}_k]$, the scores are $Z=X_cQ_k$. Their sample covariance is
$$\frac{1}{N-1}Z^\top Z=\frac{1}{N-1}Q_k^\top X_c^\top X_c Q_k=Q_k^\top S Q_k=\operatorname{diag}(\lambda_1,\dots,\lambda_k),$$
because $Q$ diagonalizes $S$. So the scores on different principal components are **uncorrelated**, and component $i$ has sample variance $\lambda_i$. The **fraction of variance explained** by the first $k$ components is
$$\frac{\sum_{i=1}^k\lambda_i}{\sum_{j=1}^d\lambda_j}=\frac{\sum_{i=1}^k\lambda_i}{\operatorname{tr}(S)}.$$

> **Interactive demo.** Open [`visuals/pca.html`](../visuals/pca.html) and drag the candidate direction: the projected dots spread along that axis, and the variance $\mathbf{w}^\top S\mathbf{w}$ changes. It is largest when the direction lines up with the first eigenvector of $S$.

---

## 6.5 PCA by minimum reconstruction error

There is a second, equivalent way to define PCA: choose the $k$-dimensional subspace that loses the least information when you project the data onto it and reconstruct back.

Given $W\in\mathbb{R}^{d\times k}$ with orthonormal columns, the **projection** of a data point $\mathbf{x}_i$ onto the subspace $\operatorname{span}(W)$ is
$$\hat{\mathbf{x}}_i=\boldsymbol{\mu}+WW^\top(\mathbf{x}_i-\boldsymbol{\mu}).$$
(Subtract the mean, apply the projection matrix $WW^\top$ to the centered point as in Theorem 6.2, then add the mean back.) The **reconstruction error** is the total squared distance from each point to its reconstruction:
$$E(W)=\sum_{i=1}^N\|\mathbf{x}_i-\hat{\mathbf{x}}_i\|^2=\sum_{i=1}^N\big\|(I-WW^\top)(\mathbf{x}_i-\boldsymbol{\mu})\big\|^2.$$

**Theorem 6.14 (Minimum reconstruction error gives the same subspace).** For any $W$ with $W^\top W=I_k$,
$$E(W)=(N-1)\Big(\operatorname{tr}(S)-\operatorname{tr}(W^\top S W)\Big)=(N-1)\sum_{i=1}^d\lambda_i-(N-1)\operatorname{tr}(W^\top S W).$$
Hence $E(W)$ is minimized exactly when $\operatorname{tr}(W^\top S W)$ is maximized, i.e. when the columns of $W$ span the top-$k$ eigenspace of $S$ (Theorem 6.13). The minimum reconstruction error is
$$\min_{W^\top W=I_k}E(W)=(N-1)\sum_{i=k+1}^d\lambda_i.$$

**Proof.** Write $\mathbf{y}_i=\mathbf{x}_i-\boldsymbol{\mu}$. Since $P_W=WW^\top$ is an orthogonal projection and $I-P_W$ is the projection onto its orthogonal complement, $\mathbf{y}_i=P_W\mathbf{y}_i+(I-P_W)\mathbf{y}_i$ is an orthogonal decomposition. Pythagoras gives
$$\|\mathbf{y}_i\|^2=\|P_W\mathbf{y}_i\|^2+\|(I-P_W)\mathbf{y}_i\|^2,$$
and $\|P_W\mathbf{y}_i\|^2=\mathbf{y}_i^\top W W^\top W W^\top\mathbf{y}_i=\mathbf{y}_i^\top WW^\top\mathbf{y}_i=\|W^\top\mathbf{y}_i\|^2$. Therefore
$$E(W)=\sum_i\|\mathbf{y}_i\|^2-\sum_i\|W^\top\mathbf{y}_i\|^2.$$
The first sum is $\sum_i\|\mathbf{y}_i\|^2=(N-1)\operatorname{tr}(S)$ (Section 6.3). For the second sum, collect $W^\top\mathbf{y}_i=(\mathbf{y}_i^\top W)^\top$ as the rows of the matrix $X_cW$; its squared Frobenius norm is
$$\sum_i\|W^\top\mathbf{y}_i\|^2=\|X_cW\|_F^2=\operatorname{tr}(W^\top X_c^\top X_c W)=(N-1)\operatorname{tr}(W^\top S W).$$
Substituting gives the formula for $E(W)$. By Theorem 6.13, this is minimized at $W=Q_k$, with value $(N-1)(\operatorname{tr}(S)-\sum_{i\le k}\lambda_i)=(N-1)\sum_{i>k}\lambda_i$. $\square$

**Plain English.** Maximizing projected variance and minimizing reconstruction error are two views of the same optimization. Keeping $k$ components keeps variance $\sum_{i\le k}\lambda_i$ and discards variance $\sum_{i>k}\lambda_i$; the total squared reconstruction error is $(N-1)$ times the discarded variance.

---

## 6.6 PCA via the SVD

In practice PCA is computed from the SVD of the centered data matrix, which avoids forming $X_c^\top X_c$ (squaring can amplify numerical error).

**Theorem 6.15 (PCA and SVD).** Let $X_c\in\mathbb{R}^{N\times d}$ have SVD
$$X_c=U\Sigma V^\top,$$
with $U$ $N\times N$ orthogonal, $V$ $d\times d$ orthogonal, and $\Sigma$ $N\times d$ diagonal with entries $\sigma_1\ge\cdots\ge\sigma_{\min(N,d)}\ge0$. Then

1. The sample covariance matrix satisfies
   $$S=\frac{1}{N-1}X_c^\top X_c=\frac{1}{N-1}V(\Sigma^\top\Sigma)V^\top.$$
   Hence the eigenvalues of $S$ are $\lambda_i=\sigma_i^2/(N-1)$ (for $i\le\min(N,d)$, with zeros beyond), and an orthonormal eigenbasis of $S$ is given by the columns of $V$.
2. The first $k$ principal directions are the first $k$ columns of $V$ (the right singular vectors of $X_c$).
3. The first $k$ score columns $(X_cV_k)$ equal $U_k\Sigma_k$ (so the scores are the left singular vectors scaled by the singular values).
4. The rank of $X_c$ is at most $\min(N-1,d)$ because each column of $X_c$ sums to $0$ (every feature has zero mean), so the columns lie in the $(N-1)$-dimensional subspace $\{\mathbf{y}\in\mathbb{R}^N:\sum_i y_i=0\}$; hence $S$ has at most $N-1$ nonzero eigenvalues.

**Proof.** (1) $X_c^\top X_c=(U\Sigma V^\top)^\top(U\Sigma V^\top)=V\Sigma^\top U^\top U\Sigma V^\top=V(\Sigma^\top\Sigma)V^\top$. Since $\Sigma^\top\Sigma=\operatorname{diag}(\sigma_1^2,\dots)$ is diagonal, this is an eigendecomposition of $X_c^\top X_c$, and dividing by $N-1$ scales eigenvalues. (2) By definition principal directions are eigenvectors of $S$, i.e. columns of $V$; sorted by $\lambda_i=\sigma_i^2/(N-1)$. (3) $X_cV_k=U\Sigma V^\top V_k=U\Sigma\begin{bmatrix}I_k\\0\end{bmatrix}=U_k\Sigma_k$ (where $V^\top V_k$ selects the first $k$ columns of $I_d$). (4) Each column of $X_c$ has sum $0$, so the columns lie in the $(N-1)$-dimensional subspace $\{\mathbf{y}:\sum_i y_i=0\}$; rank is at most $N-1$, and also at most $d$. By Theorem 5.25(1), the number of positive singular values (hence nonzero $\lambda_i$) is at most $\min(N-1,d)$. $\square$

**Worked example 6.16 (Full PCA on three points).** Let the data be the three points in $\mathbb{R}^2$:
$$\mathbf{x}_1=(-1,-1),\qquad \mathbf{x}_2=(0,0),\qquad \mathbf{x}_3=(1,1).$$
The mean is $\boldsymbol{\mu}=(0,0)$, so $X_c$ has rows $(-1,-1),(0,0),(1,1)$ and
$$X_c^\top X_c=\begin{bmatrix}-1&0&1\\-1&0&1\end{bmatrix}\begin{bmatrix}-1&-1\\0&0\\1&1\end{bmatrix}=\begin{bmatrix}2&2\\2&2\end{bmatrix},\qquad S=\frac12\begin{bmatrix}2&2\\2&2\end{bmatrix}=\begin{bmatrix}1&1\\1&1\end{bmatrix}.$$
Eigenvalues of $S$: $\det(S-\lambda I)=(1-\lambda)^2-1=\lambda^2-2\lambda=\lambda(\lambda-2)$, so $\lambda_1=2$, $\lambda_2=0$. Eigenvectors: for $2$, $\mathbf{q}_1=\frac1{\sqrt2}(1,1)^\top$; for $0$, $\mathbf{q}_2=\frac1{\sqrt2}(1,-1)^\top$.

- **PC1:** direction $(1,1)/\sqrt2$; variance $\lambda_1=2=100\%$ of total variance ($\operatorname{tr}S=2$).
- **Scores on PC1:** $Z=X_c\mathbf{q}_1=(-\sqrt2,0,\sqrt2)^\top$.
- **Reconstruction with $k=1$:** $\hat{\mathbf{x}}_i=Z_i\mathbf{q}_1$ gives $(-1,-1),(0,0),(1,1)$ back exactly (the points were already on the line $y=x$). Residual error $=(N-1)\lambda_2=2\cdot0=0$.

By the SVD check: $X_c$ has singular values $\sigma_1=2$, $\sigma_2=0$, and $\lambda_1=\sigma_1^2/(N-1)=4/2=2$. $\checkmark$

**PCA algorithm (recipe).**

1. **Center:** compute $\boldsymbol{\mu}$ and $X_c=X-\mathbf{1}_N\boldsymbol{\mu}^\top$ (never skip this step).
2. **Covariance or SVD:** form $S=\frac{1}{N-1}X_c^\top X_c$, or compute the SVD $X_c=U\Sigma V^\top$ (preferred for large data).
3. **Eigendecompose:** $S=Q\Lambda Q^\top$ with eigenvalues sorted $\lambda_1\ge\cdots\ge\lambda_d\ge0$; or take $Q=V$ and $\lambda_i=\sigma_i^2/(N-1)$.
4. **Choose $k$:** by explained variance ratio $\sum_{i\le k}\lambda_i/\sum_i\lambda_i$, a scree plot, or a target dimension.
5. **Project:** $W=Q_k$, scores $Z=X_cW$ ($N\times k$).
6. **Reconstruct (optional):** $\hat X=\mathbf{1}_N\boldsymbol{\mu}^\top+ZW^\top$.

---

## 6.7 Common mistakes

1. **Forgetting to center the data.** Without subtracting the mean, the "first component" may just point from the origin to the data cloud's center, not along its spread. Always center first.
2. **Confusing the covariance matrix with $X^\top X$ of uncentered data.** $X^\top X$ has noisy second moments around the origin; only $X_c^\top X_c$ measures variation around the mean.
3. **Forgetting the $1/(N-1)$ or $1/N$ factor.** It does not change eigenvectors, but it scales eigenvalues and variances, so your "variance explained" numbers and comparisons with other formulas will be off by that factor.
4. **Assuming principal components are original features.** Each PC is a linear combination of all features; it rarely equals a single coordinate axis.
5. **Sign ambiguity.** The eigenvectors $\mathbf{q}_i$ and $-\mathbf{q}_i$ are both valid; PCA directions are defined only up to sign. Scores flip sign accordingly.
6. **Thinking PCA uses labels.** PCA is unsupervised: it only looks at $X_c$, never at a target $y$. A high-variance direction need not be predictive of a label.
7. **Believing PCA is always the best dimensionality reduction.** PCA is linear; nonlinear structure (e.g. a Swiss roll) is not captured by linear projections. Also PCA is sensitive to feature scaling, so standardize features first when they are measured in different units (unless intentional).
8. **Maximizing variance over all $W$ without the orthonormality constraint.** Without $W^\top W=I_k$, you could scale the columns to make variance arbitrarily large; the constraint is part of the problem.
9. **Mixing up the SVD scalings.** $\lambda_i=\sigma_i^2/(N-1)$ for the covariance; forgetting the square or dividing by $N-1$ twice gives wrong eigenvalues.
10. **Confusing PCA with SVD of the uncentered matrix.** They coincide only if the data is already centered; in general PCA is the SVD of the **centered** data matrix.
11. **Assuming $k$ components reconstruct the data exactly.** Reconstruction error is $(N-1)\sum_{i>k}\lambda_i$; it is zero only if the discarded eigenvalues are zero (data lies in a $k$-dimensional subspace).
12. **Using $W^\top W=I_k$ versus $WW^\top=I_d$.** For $k<d$, $W^\top W=I_k$ is possible (columns orthonormal) but $WW^\top$ is a projection, not the $d\times d$ identity.

---

## 6.8 Check yourself

**Problem 6.1.** Project $\mathbf{b}=(1,2,3)^\top$ onto $W=\operatorname{span}\{(1,1,0)^\top,(1,-1,2)^\top\}$ in $\mathbb{R}^3$. Find the residual and verify it is orthogonal to both spanning vectors.

**Problem 6.2.** Find the orthogonal projection matrix onto $W=\operatorname{span}\{(1,0,0)^\top,(0,1,1)^\top\}\subseteq\mathbb{R}^3$, and use it to project $\mathbf{b}=(2,1,3)^\top$.

**Problem 6.3.** Fit a least-squares line $y=c+dx$ to the points $(0,1),(1,1),(2,3)$. Compute the coefficients, the residuals, and the sum of squared errors.

**Problem 6.4.** Let $X_c$ have rows $(2,0),(0,2),(-2,0),(0,-2)$ (already centered). Compute $S$, its eigenvalues and eigenvectors, and the fraction of variance explained by the first principal component. What is special about this dataset?

**Problem 6.5.** Compute the covariance matrix, principal direction, first score vector, and explained variance ratio for the centered data points $(-1,-2),(0,0),(1,2)$.

**Problem 6.6.** A dataset has $N=11$ points in $\mathbb{R}^2$ with sample covariance $S=\operatorname{diag}(9,1)$. Find the fraction of variance explained by PC1, the direction of PC1, and the minimum squared reconstruction error with $k=1$.

**Problem 6.7.** Centered data with $N=6$ samples and $d=3$ features has singular values $\sigma_1=4,\sigma_2=2,\sigma_3=1$. Find the eigenvalues of $S$, the explained variance ratio for $k=2$, and the reconstruction error $(N-1)\sum_{i>2}\lambda_i$.

**Problem 6.8.** Consider the points $(10,0),(10,1),(10,2)$. Compute the centered covariance $S$. Compare with the uncentered second-moment matrix $\frac1N X^\top X$ and explain why centering matters.

**Problem 6.9.** Let $\mathbf{q}_i$ and $\mathbf{q}_j$ be eigenvectors of $S$ with distinct eigenvalues $\lambda_i\neq\lambda_j$, and let $\mathbf{y}_n=\mathbf{x}_n-\boldsymbol{\mu}$. Prove that the scores have zero sample covariance:
$$\frac{1}{N-1}\sum_{n=1}^N(\mathbf{q}_i\cdot\mathbf{y}_n)(\mathbf{q}_j\cdot\mathbf{y}_n)=0.$$

**Problem 6.10.** Centered data with $N=5$ samples and $d=2$ features has SVD $X_c=U\Sigma V^\top$ with singular values $\sigma_1=6$, $\sigma_2=2$. Find the eigenvalues of $S$, the explained variance ratio for $k=1$, the covariance of the score matrix $Z=X_cV_2$, and describe the principal directions in terms of the SVD.

**Problem 6.11.** Let $A=\begin{bmatrix}1&1\\1&0\\0&1\end{bmatrix}$ and $W=\operatorname{col}(A)$. Compute $P=A(A^\top A)^{-1}A^\top$, verify $P^2=P$, and project $\mathbf{b}=(1,1,1)^\top$ onto $W$. Check that the residual is orthogonal to both columns of $A$.

**Problem 6.12.** Let $W\in\mathbb{R}^{d\times k}$ have orthonormal columns, and let $P=WW^\top$. Prove that $P$ is symmetric and idempotent (an orthogonal projection), and that $\operatorname{tr}(W^\top S W)=\operatorname{tr}(SP)$.

---

### Solutions

**Solution 6.1.** The two spanning vectors are orthogonal: $(1,1,0)\cdot(1,-1,2)=1-1+0=0$. Their norms are $\sqrt2$ and $\sqrt6$, so $\mathbf{q}_1=\frac1{\sqrt2}(1,1,0)$, $\mathbf{q}_2=\frac1{\sqrt6}(1,-1,2)$. Dot products with $\mathbf{b}$: $\mathbf{q}_1\cdot\mathbf{b}=(1+2)/\sqrt2=3/\sqrt2$; $\mathbf{q}_2\cdot\mathbf{b}=(1-2+6)/\sqrt6=5/\sqrt6$. Hence
$$\mathbf{p}=\frac{3}{\sqrt2}\mathbf{q}_1+\frac{5}{\sqrt6}\mathbf{q}_2=\frac32(1,1,0)+\frac56(1,-1,2)=\left(\frac{7}{3},\frac23,\frac53\right).$$
Residual: $\mathbf{b}-\mathbf{p}=(-\frac43,\frac43,\frac43)$. Check: $(-\frac43)(1)+(\frac43)(1)=0$; $(-\frac43)(1)+(\frac43)(-1)+(\frac43)(2)=-\frac83+\frac83=0$. $\checkmark$

**Solution 6.2.** The spanning vectors $\mathbf{e}_1=(1,0,0)$ and $\mathbf{q}=\frac1{\sqrt2}(0,1,1)$ are orthonormal. So
$$P=\mathbf{e}_1\mathbf{e}_1^\top+\mathbf{q}\mathbf{q}^\top=\begin{bmatrix}1&0&0\\0&0&0\\0&0&0\end{bmatrix}+\frac12\begin{bmatrix}0&0&0\\0&1&1\\0&1&1\end{bmatrix}=\begin{bmatrix}1&0&0\\0&\frac12&\frac12\\0&\frac12&\frac12\end{bmatrix}.$$
Project $\mathbf{b}=(2,1,3)^\top$: $P\mathbf{b}=(2,\frac12(1+3),\frac12(1+3))^\top=(2,2,2)^\top$.

**Solution 6.3.** $A=\begin{bmatrix}1&0\\1&1\\1&2\end{bmatrix}$, $\mathbf{b}=\begin{bmatrix}1\\1\\3\end{bmatrix}$. Then $A^\top A=\begin{bmatrix}3&3\\3&5\end{bmatrix}$, $A^\top\mathbf{b}=\begin{bmatrix}5\\0+1+6\end{bmatrix}=\begin{bmatrix}5\\7\end{bmatrix}$. $\det(A^\top A)=15-9=6$, so
$$\hat{\mathbf{x}}=\frac16\begin{bmatrix}5&-3\\-3&3\end{bmatrix}\begin{bmatrix}5\\7\end{bmatrix}=\frac16\begin{bmatrix}25-21\\-15+21\end{bmatrix}=\begin{bmatrix}2/3\\1\end{bmatrix}.$$
Line: $y=\frac23+x$. Predictions: $\frac23,\frac53,\frac83$. Residuals $\mathbf{b}-A\hat{\mathbf{x}}$: $\frac13,-\frac23,\frac13$. Check sum $=0$ and dot with $(0,1,2)$: $0-\frac23+\frac23=0$. $\checkmark$ SSE $=\frac19+\frac49+\frac19=\frac23$.

**Solution 6.4.** Rows are $(2,0),(0,2),(-2,0),(0,-2)$; columns $\mathbf{c}_1=(2,0,-2,0)^\top$, $\mathbf{c}_2=(0,2,0,-2)^\top$, orthogonal with $\|\mathbf{c}_1\|^2=\|\mathbf{c}_2\|^2=8$. So
$$S=\frac{1}{4-1}\begin{bmatrix}8&0\\0&8\end{bmatrix}=\frac83 I_2.$$
Eigenvalues $\frac83,\frac83$ (both); every unit vector is an eigenvector, every orthogonal pair is a principal basis. Projected variance in any direction is $\frac83$; fraction explained by one component is $\frac{8/3}{16/3}=\frac12$. The data is **isotropic** (circularly symmetric around the mean), so PCA has no preferred direction and cannot compress it.

**Solution 6.5.** $N=3$; $X_c^\top X_c=\begin{bmatrix}-1&0&1\\-2&0&2\end{bmatrix}\begin{bmatrix}-1&-2\\0&0\\1&2\end{bmatrix}=\begin{bmatrix}2&4\\4&8\end{bmatrix}$, so $S=\frac12\begin{bmatrix}2&4\\4&8\end{bmatrix}=\begin{bmatrix}1&2\\2&4\end{bmatrix}$. Eigenvalues: trace $=5$, det $=4-4=0$, so $\lambda_1=5,\lambda_2=0$. For $\lambda_1=5$: $S-5I=\begin{bmatrix}-4&2\\2&-1\end{bmatrix}$, giving $\mathbf{q}_1=\frac1{\sqrt5}(1,2)^\top$. Scores $Z=X_c\mathbf{q}_1=(-\sqrt5,0,\sqrt5)^\top$. Variance explained ratio $=5/(5+0)=1$ (the points lie on the line in direction $(1,2)$). Reconstruction with $k=1$ is exact.

**Solution 6.6.** Eigenvalues $\lambda_1=9$ (direction $\mathbf{q}_1=\mathbf{e}_1$) and $\lambda_2=1$. PC1 ratio $=9/(9+1)=\frac9{10}=90\%$. With $k=1$, minimum squared reconstruction error $=(N-1)\lambda_2=10\cdot1=10$.

**Solution 6.7.** $\lambda_i=\sigma_i^2/(N-1)=\sigma_i^2/5$: $\lambda_1=16/5$, $\lambda_2=4/5$, $\lambda_3=1/5$. Ratio for $k=2$: $(16/5+4/5)/(16/5+4/5+1/5)=20/21\approx95.2\%$. Reconstruction error $=(N-1)\lambda_3=5\cdot(1/5)=1$.

**Solution 6.8.** Mean: $\boldsymbol{\mu}=(10,1)$. Centered points: $(0,-1),(0,0),(0,1)$. Then $X_c^\top X_c=\begin{bmatrix}0&0\\0&2\end{bmatrix}$, so $S=\frac12\begin{bmatrix}0&0\\0&2\end{bmatrix}=\begin{bmatrix}0&0\\0&1\end{bmatrix}$. PC1 is the **$y$-direction** with variance $1$. The uncentered matrix is
$$\frac13X^\top X=\frac13\sum_{i=1}^3\mathbf{x}_i\mathbf{x}_i^\top=\frac13\left(\begin{bmatrix}100&0\\0&0\end{bmatrix}+\begin{bmatrix}100&10\\10&1\end{bmatrix}+\begin{bmatrix}100&20\\20&4\end{bmatrix}\right)=\begin{bmatrix}100&10\\10&5/3\end{bmatrix}.$$
Its largest eigenvalue is about $101$, with eigenvector nearly $(1,0.1)^\top$, pointing from the origin toward the far-away mean. That direction reflects the **offset of the location** ($x=10$), not the variation of the data (which is exactly zero in $x$). Centering removes the offset.

**Solution 6.9.** $\mathbf{q}_i^\top S\mathbf{q}_j=\mathbf{q}_i^\top(\lambda_j\mathbf{q}_j)=\lambda_j(\mathbf{q}_i\cdot\mathbf{q}_j)=0$ because eigenvectors for distinct eigenvalues of the symmetric matrix $S$ are orthogonal. On the other hand, by definition of $S$,
$$\mathbf{q}_i^\top S\mathbf{q}_j=\frac{1}{N-1}\sum_{n=1}^N(\mathbf{q}_i\cdot\mathbf{y}_n)(\mathbf{q}_j\cdot\mathbf{y}_n),$$
so the covariance is zero.

**Solution 6.10.** $\lambda_1=\sigma_1^2/(N-1)=36/4=9$, $\lambda_2=\sigma_2^2/4=4/4=1$. Ratio for $k=1$: $9/10=90\%$. $Z=X_cV_2$ has sample covariance $\frac{1}{N-1}Z^\top Z=\operatorname{diag}(\lambda_1,\lambda_2)=\operatorname{diag}(9,1)$ (Theorem 6.15). Principal directions are the columns of $V$ (right singular vectors of $X_c$); the first column of $V$ corresponds to $\sigma_1=6$ and $\lambda_1=9$.

**Solution 6.11.** $A^\top A=\begin{bmatrix}2&1\\1&2\end{bmatrix}$, $(A^\top A)^{-1}=\frac13\begin{bmatrix}2&-1\\-1&2\end{bmatrix}$. Then
$$P=A(A^\top A)^{-1}A^\top=\frac13\begin{bmatrix}2&1&1\\1&2&-1\\1&-1&2\end{bmatrix}.$$
Let $M=\begin{bmatrix}2&1&1\\1&2&-1\\1&-1&2\end{bmatrix}$; direct multiplication gives $M^2=3M$ (each diagonal entry of $M^2$ is $6$, each off-diagonal is $3$ with signs matching $M$), so $P^2=\frac19M^2=\frac13M=P$. $\checkmark$ Projection of $\mathbf{b}$: $P\mathbf{b}=\frac13(4,2,2)^\top=(\frac43,\frac23,\frac23)^\top$. Residual $\mathbf{b}-P\mathbf{b}=(-\frac13,\frac13,\frac13)^\top$. Check against columns of $A$: $(-\frac13)(1)+(\frac13)(1)=0$; $(-\frac13)(1)+(\frac13)(0)+(\frac13)(1)=0$. $\checkmark$

**Solution 6.12.** Symmetry: $P^\top=(WW^\top)^\top=WW^\top=P$. Idempotence: $P^2=WW^\top WW^\top=W(W^\top W)W^\top=WI_kW^\top=P$. By the cyclic property of trace (Theorem 3.12),
$$\operatorname{tr}(W^\top S W)=\operatorname{tr}((SW)W^\top)=\operatorname{tr}(S(WW^\top))=\operatorname{tr}(SP).$$

---

## Chapter 6 recap

- **Orthogonal projection onto $W$:** with orthonormal basis matrix $Q$, $\operatorname{proj}_W(\mathbf{x})=QQ^\top\mathbf{x}$; with any basis matrix $A$, $P=A(A^\top A)^{-1}A^\top$. Properties: $P^\top=P$, $P^2=P$, $\operatorname{range}(P)=W$, $\operatorname{null}(P)=W^\perp$, residual $\mathbf{x}-P\mathbf{x}\perp W$, and $P\mathbf{x}$ is the unique closest point of $W$ to $\mathbf{x}$ (Theorems 6.2, 6.3).
- **Least squares:** minimizers of $\|A\mathbf{x}-\mathbf{b}\|^2$ solve the normal equations $A^\top A\hat{\mathbf{x}}=A^\top\mathbf{b}$; if columns are independent, $\hat{\mathbf{x}}=(A^\top A)^{-1}A^\top\mathbf{b}=A^+\mathbf{b}$, fitted vector $A\hat{\mathbf{x}}=P\mathbf{b}$, residual orthogonal to $\operatorname{col}(A)$ (Theorems 6.5–6.6).
- **PCA setup:** center $X_c=X-\mathbf{1}\boldsymbol{\mu}^\top$; covariance $S=\frac{1}{N-1}X_c^\top X_c$ is symmetric PSD; variance along unit $\mathbf{w}$ is $\mathbf{w}^\top S\mathbf{w}$.
- **Max variance:** PC directions are eigenvectors of $S$ with largest eigenvalues; for $k$ directions, $W^\top W=I_k$ maximizes $\operatorname{tr}(W^\top SW)$ at $W=Q_k$, value $\sum_{i\le k}\lambda_i$ (Theorems 6.12–6.13).
- **Min reconstruction error:** $E(W)=(N-1)(\operatorname{tr}S-\operatorname{tr}(W^\top SW))$, minimized by the same top-$k$ eigenspace, with value $(N-1)\sum_{i>k}\lambda_i$ (Theorem 6.14).
- **PCA via SVD:** $S=\frac{1}{N-1}V\Sigma^\top\Sigma V^\top$; principal directions = columns of $V$; scores $=U_k\Sigma_k$; explained ratio $=\sum_{i\le k}\lambda_i/\sum_i\lambda_i$ (Theorem 6.15).

**Next:** Part II turns to calculus. Chapter 7 builds derivatives from the definition, with every differentiation rule proved, before Chapter 8 generalizes to gradients, Jacobians, Hessians, and the chain rule.

