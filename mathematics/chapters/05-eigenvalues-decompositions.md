# Chapter 5 — Eigenvalues, Eigenvectors, and Matrix Decompositions

**What this chapter is for.** Most vectors change direction when a matrix acts on them. A few special vectors only get stretched or flipped. Those special directions are the **eigenvectors**, the stretch factors are the **eigenvalues**, and they unlock almost everything in applied linear algebra: matrix powers, the spectral theorem for symmetric matrices, the singular value decomposition (SVD), the pseudoinverse, and — in Chapter 6 — PCA.

**What you need from earlier chapters.** Chapter 2 (independence, basis, orthogonal complements, dimension), Chapter 3 (matrices, transpose, trace, linear maps, orthogonal matrices), Chapter 4 (determinants, invertibility, triangular matrices).

> **Interactive demo.** Open [`visuals/eigenvectors.html`](../visuals/eigenvectors.html) while reading Section 5.1: drag $\mathbf{v}$ and watch $A\mathbf{v}$; the vectors that do not change direction are the eigenvectors.

---

## 5.1 Eigenvalues and eigenvectors

> **Definition 5.1 (Eigenvalue and eigenvector).** Let $A$ be a real $n\times n$ matrix. A nonzero vector $\mathbf{v}\in\mathbb{R}^n$ is an **eigenvector** of $A$ if there is a scalar $\lambda\in\mathbb{R}$ with
> $$A\mathbf{v}=\lambda\mathbf{v}.$$
> The scalar $\lambda$ is the **eigenvalue** belonging to $\mathbf{v}$. The word *eigen* is German for "own": an eigenvector has its *own* direction under $A$.

**Geometric picture.** For a nonzero $\mathbf{v}$, the vector $A\mathbf{v}$ has the same direction as $\mathbf{v}$ exactly when $A\mathbf{v}=\lambda\mathbf{v}$ for some $\lambda$: scaling by $\lambda>0$ keeps the arrow pointing the same way, $\lambda<0$ reverses it, $\lambda=0$ crushes it to zero.

```
   A stretches v by λ = 2:           A rotates a generic w:
       Av                                w
       ^                                  ^
       |                                  |   Aw (different direction)
       v  (same line)                     |  /
       |                                  | /  w
       |                                --*---------->
  -----*-------->                    -----*---------->
       O                                  O
```

**Example 5.2.** Let $A=\begin{bmatrix}3&1\\0&2\end{bmatrix}$.

- $\mathbf{v}_1=\begin{bmatrix}1\\0\end{bmatrix}$: $A\mathbf{v}_1=\begin{bmatrix}3\\0\end{bmatrix}=3\mathbf{v}_1$, so $\mathbf{v}_1$ is an eigenvector with eigenvalue $3$.
- $\mathbf{v}_2=\begin{bmatrix}1\\1\end{bmatrix}$: $A\mathbf{v}_2=\begin{bmatrix}4\\2\end{bmatrix}=2\begin{bmatrix}2\\1\end{bmatrix}$, not a multiple of $\mathbf{v}_2$; so $\mathbf{v}_2$ is not an eigenvector.
- $\mathbf{v}_3=\begin{bmatrix}-1\\1\end{bmatrix}$: $A\mathbf{v}_3=\begin{bmatrix}-2\\2\end{bmatrix}=2\mathbf{v}_3$, so $\mathbf{v}_3$ is an eigenvector with eigenvalue $2$.
- The diagonal entries of this upper-triangular matrix are $3,2$, and indeed its eigenvalues are $3$ and $2$.

**Zero is never an eigenvector.** The definition requires $\mathbf{v}\neq\mathbf{0}$; otherwise $A\mathbf{0}=\lambda\mathbf{0}$ would hold for every $\lambda$ and eigenvalues would be meaningless. Eigenvalue $0$ is allowed: $A\mathbf{v}=0\cdot\mathbf{v}=\mathbf{0}$ says $\mathbf{v}$ lies in the nullspace, i.e. $A$ crushes that direction completely.

### The characteristic equation

How do we find the eigenvalues? Rewrite $A\mathbf{v}=\lambda\mathbf{v}$:

$$A\mathbf{v}=\lambda\mathbf{v}\iff A\mathbf{v}-\lambda\mathbf{v}=\mathbf{0}\iff (A-\lambda I)\mathbf{v}=\mathbf{0}.$$

So an eigenvector for $\lambda$ is exactly a **nonzero vector in the nullspace of $A-\lambda I$**.

**Theorem 5.3 (Characteristic equation).** A scalar $\lambda$ is an eigenvalue of $A$ if and only if
$$\det(A-\lambda I)=0.$$
The polynomial $p_A(\lambda)=\det(A-\lambda I)$ (of degree $n$) is the **characteristic polynomial** of $A$.

**Proof.** By Theorem 4.7, the square matrix $A-\lambda I$ has a nonzero nullspace vector if and only if it is not invertible, which by Theorem 4.19 holds if and only if $\det(A-\lambda I)=0$. $\square$

**Solving routine for small matrices.**

1. Compute $p(\lambda)=\det(A-\lambda I)$ and set it equal to $0$.
2. Solve for the eigenvalues $\lambda$.
3. For each $\lambda$, solve $(A-\lambda I)\mathbf{v}=\mathbf{0}$; the nonzero solutions are the eigenvectors. The set of all solutions (including $\mathbf{0}$) is the **eigenspace** $E_\lambda=\operatorname{null}(A-\lambda I)$, a subspace of $\mathbb{R}^n$.

**Example 5.4 (2×2).** For $A=\begin{bmatrix}3&1\\0&2\end{bmatrix}$,
$$A-\lambda I=\begin{bmatrix}3-\lambda&1\\0&2-\lambda\end{bmatrix},\qquad
\det(A-\lambda I)=(3-\lambda)(2-\lambda).$$
Setting this to $0$ gives $\lambda=3$ and $\lambda=2$.

- For $\lambda=3$: $A-3I=\begin{bmatrix}0&1\\0&-1\end{bmatrix}$. Solve $y=0$; $x$ is free. Eigenspace $E_3=\operatorname{span}\{(1,0)^\top\}$.
- For $\lambda=2$: $A-2I=\begin{bmatrix}1&1\\0&0\end{bmatrix}$. Solve $x+y=0$, so $x=-y$; eigenspace $E_2=\operatorname{span}\{(-1,1)^\top\}$.

This matches Example 5.2 and $\mathbf{v}_3=(-1,1)$ is the same direction as $(1,-1)$.

**Example 5.5 (Symmetric 2×2).** For $A=\begin{bmatrix}4&2\\2&3\end{bmatrix}$,
$$A-\lambda I=\begin{bmatrix}4-\lambda&2\\2&3-\lambda\end{bmatrix},\qquad
\det=(4-\lambda)(3-\lambda)-4=\lambda^2-7\lambda+8.$$
The roots are $\lambda=\frac{7\pm\sqrt{49-32}}{2}=\frac{7\pm\sqrt{17}}{2}$. We leave them in exact form; numerically $\lambda_1\approx5.56$ and $\lambda_2\approx1.44$. For each one, solve $(A-\lambda I)\mathbf{v}=\mathbf{0}$ to get the eigenvector. (For symmetric matrices, the two eigenspaces are always perpendicular — we prove this in Section 5.3.)

**Example 5.6 (Triangular matrices).** If $A$ is upper or lower triangular, then $A-\lambda I$ is also triangular, and by Theorem 4.22 its determinant is $\prod_{i=1}^n(a_{ii}-\lambda)$. Its roots are exactly the diagonal entries $a_{11},\dots,a_{nn}$. So **the eigenvalues of a triangular (in particular diagonal) matrix are its diagonal entries**.

**Example 5.7 (Rotation has no real eigenvectors).** Let $R=\begin{bmatrix}0&-1\\1&0\end{bmatrix}$ (rotation by $90^\circ$). Then $\det(R-\lambda I)=\lambda^2+1$, which has no real roots. Geometrically, a quarter turn moves every nonzero vector off its line, so a real eigenvector cannot exist. Over the complex numbers the eigenvalues would be $\pm i$, but we work over $\mathbb{R}$ in this book.

### Eigenvectors for different eigenvalues are independent

**Theorem 5.8.** Let $A$ be $n\times n$ and let $\mathbf{v}_1,\dots,\mathbf{v}_k$ be eigenvectors belonging to **distinct** eigenvalues $\lambda_1,\dots,\lambda_k$. Then $\mathbf{v}_1,\dots,\mathbf{v}_k$ are linearly independent.

**Proof by induction on $k$.** For $k=1$, a single eigenvector is nonzero, so it is independent. Assume the claim for $k-1$ distinct eigenvalues, and suppose
$$c_1\mathbf{v}_1+\cdots+c_{k-1}\mathbf{v}_{k-1}+c_k\mathbf{v}_k=\mathbf{0}. \tag{5.1}$$
Apply $A$ to both sides, using $A\mathbf{v}_i=\lambda_i\mathbf{v}_i$:
$$c_1\lambda_1\mathbf{v}_1+\cdots+c_k\lambda_k\mathbf{v}_k=\mathbf{0}. \tag{5.2}$$
Multiply (5.1) by $\lambda_k$ and subtract from (5.2):
$$c_1(\lambda_1-\lambda_k)\mathbf{v}_1+\cdots+c_{k-1}(\lambda_{k-1}-\lambda_k)\mathbf{v}_{k-1}=\mathbf{0}.$$
By the induction hypothesis $\mathbf{v}_1,\dots,\mathbf{v}_{k-1}$ are independent, so $c_i(\lambda_i-\lambda_k)=0$ for $i<k$. Since $\lambda_i\neq\lambda_k$, we get $c_1=\cdots=c_{k-1}=0$. Substituting into (5.1) gives $c_k\mathbf{v}_k=\mathbf{0}$; since $\mathbf{v}_k\neq\mathbf{0}$, $c_k=0$. So all coefficients are zero. $\square$

**Consequences.**

- An $n\times n$ matrix has at most $n$ distinct eigenvalues.
- If an $n\times n$ matrix has $n$ distinct real eigenvalues, their eigenvectors are automatically a basis of $\mathbb{R}^n$.

### Trace and determinant from the eigenvalues

**Theorem 5.9 (Sum and product of eigenvalues).** Suppose $A\in\mathbb{R}^{n\times n}$ has $n$ real eigenvalues $\lambda_1,\dots,\lambda_n$, counted with repetition (i.e. the characteristic polynomial factors completely over $\mathbb{R}$ as $\prod_{i=1}^n(\lambda-\lambda_i)$). Then

$$\operatorname{tr}(A)=\sum_{i=1}^n\lambda_i,\qquad \det(A)=\prod_{i=1}^n\lambda_i.$$

**Proof.** Write $p(\lambda)=\det(A-\lambda I)$, viewed as a polynomial in $\lambda$. In the Leibniz formula, a term for permutation $\sigma$ equals $\operatorname{sgn}(\sigma)\prod_{i=1}^n(a_{i,\sigma(i)}-\lambda\delta_{i,\sigma(i)})$.

- For $\sigma=\mathrm{id}$ (the identity permutation), the term is $\prod_{i=1}^n(a_{ii}-\lambda)=(-\lambda)^n+\left(\sum_i a_{ii}\right)(-\lambda)^{n-1}+\cdots$ (expand by choosing $\lambda$ or $a_{ii}$ from each factor; the coefficient of $(-\lambda)^{n-1}$ is $\sum_i a_{ii}$).
- Any $\sigma\neq\mathrm{id}$ has at most $n-2$ fixed points (if it fixed $n-1$ points it would have to fix the last one too). So at most $n-2$ factors contain $\lambda$; such a term has degree at most $n-2$ in $\lambda$.

Therefore the coefficient of $\lambda^{n-1}$ in $p$ comes only from the identity term: it equals $(-1)^{n-1}\operatorname{tr}(A)$. Also the constant term is $p(0)=\det(A)$.

On the other hand, $p$ has degree $n$, leading coefficient $(-1)^n$ (from the term $(-\lambda)^n$), and the $n$ real roots $\lambda_1,\dots,\lambda_n$ counted with repetition, so $p(\lambda)=(-1)^n\prod_{i=1}^n(\lambda-\lambda_i)$. Expanding this product, the coefficient of $\lambda^{n-1}$ is $(-1)^n\left(-\sum_i\lambda_i\right)=(-1)^{n-1}\sum_i\lambda_i$, and the constant term is $(-1)^n\cdot(-1)^n\prod_i\lambda_i=\prod_i\lambda_i$. Comparing the coefficient of $\lambda^{n-1}$ with $(-1)^{n-1}\operatorname{tr}(A)$ gives $\operatorname{tr}(A)=\sum_i\lambda_i$, and comparing constant terms with $p(0)=\det(A)$ gives $\det(A)=\prod_i\lambda_i$. $\square$

**Example 5.10.** For $A=\begin{bmatrix}3&1\\0&2\end{bmatrix}$, $\operatorname{tr}(A)=5=3+2$ and $\det(A)=6=3\cdot2$. For a $2\times2$ rotation $R_\theta$, $\operatorname{tr}(R_\theta)=2\cos\theta$ and $\det(R_\theta)=1$; the characteristic equation is $\lambda^2-(2\cos\theta)\lambda+1=0$.

---

## 5.2 Diagonalization and matrix powers

A diagonal matrix is the simplest kind of matrix: it just scales each coordinate separately. Diagonalizing $A$ means finding a basis in which the action of $A$ is diagonal.

> **Definition 5.11 (Diagonalizable).** An $n\times n$ matrix $A$ is **diagonalizable** if there exist an invertible $n\times n$ matrix $P$ and a diagonal matrix $\Lambda$ such that
> $$A=P\Lambda P^{-1}.$$
> Equivalently, $A=Q\Lambda Q^{-1}$ where the columns of $Q$ are eigenvectors of $A$: then $Q^{-1}AQ=D$ is diagonal.

**Theorem 5.12 (Eigenbasis criterion).** An $n\times n$ matrix $A$ is diagonalizable if and only if it has $n$ linearly independent eigenvectors. In that case, with $Q=[\mathbf{q}_1\ \cdots\ \mathbf{q}_n]$ and $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$,
$$A=Q\Lambda Q^{-1},\qquad\text{equivalently}\qquad A\mathbf{q}_i=\lambda_i\mathbf{q}_i\ \text{ for every }i.$$

**Proof.** ($\implies$) Suppose $A=Q\Lambda Q^{-1}$ with $Q$ invertible and $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$. Multiplying on the right by $Q$ gives $AQ=Q\Lambda$. Compare column $i$ of both sides: the $i$-th column of $AQ$ is $A\mathbf{q}_i$; the $i$-th column of $Q\Lambda$ is $\lambda_i\mathbf{q}_i$. So $A\mathbf{q}_i=\lambda_i\mathbf{q}_i$. Since $Q$ is invertible, its columns are linearly independent (Theorem 4.7). Thus $A$ has $n$ independent eigenvectors.

($\impliedby$) Suppose $A$ has $n$ linearly independent eigenvectors $\mathbf{q}_1,\dots,\mathbf{q}_n$ with eigenvalues $\lambda_1,\dots,\lambda_n$. Let $Q=[\mathbf{q}_1\ \cdots\ \mathbf{q}_n]$ and $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$. The same column comparison shows $AQ=Q\Lambda$. Since the columns of $Q$ are independent, $Q$ is invertible (Theorem 4.7). Multiplying on the right by $Q^{-1}$ gives $A=Q\Lambda Q^{-1}$. $\square$

**Why diagonalization is powerful: powers become trivial.** If $A=Q\Lambda Q^{-1}$, then for every positive integer $k$,
$$A^k=(Q\Lambda Q^{-1})(Q\Lambda Q^{-1})\cdots(Q\Lambda Q^{-1})=Q\Lambda^k Q^{-1},$$
because the interior factors $Q^{-1}Q=I$ cancel. And $\Lambda^k=\operatorname{diag}(\lambda_1^k,\dots,\lambda_n^k)$. So computing $A^k$ costs two matrix multiplications instead of $k$ repeated multiplications, and you can read off growth or decay: $|\lambda_i|>1$ grows, $|\lambda_i|<1$ shrinks, $\lambda_i=0$ vanishes after one step.

**Worked example 5.13.** Let $A=\begin{bmatrix}3&1\\0&2\end{bmatrix}$ from Example 5.4. Eigenvectors: $\mathbf{q}_1=(1,0)^\top$ for $\lambda_1=3$, $\mathbf{q}_2=(-1,1)^\top$ for $\lambda_2=2$. So
$$Q=\begin{bmatrix}1&-1\\0&1\end{bmatrix},\qquad \Lambda=\begin{bmatrix}3&0\\0&2\end{bmatrix},\qquad
Q^{-1}=\begin{bmatrix}1&1\\0&1\end{bmatrix}$$
(check $QQ^{-1}=\begin{bmatrix}1&0\\0&1\end{bmatrix}$). Then
$$A^{10}=Q\Lambda^{10}Q^{-1}=\begin{bmatrix}1&-1\\0&1\end{bmatrix}\begin{bmatrix}3^{10}&0\\0&2^{10}\end{bmatrix}\begin{bmatrix}1&1\\0&1\end{bmatrix}
=\begin{bmatrix}3^{10}&3^{10}-2^{10}\\0&2^{10}\end{bmatrix}.$$
You can verify the pattern for $k=1$: $\begin{bmatrix}3&3-2\\0&2\end{bmatrix}=A$. $\checkmark$

**When diagonalization fails.** Not every matrix has $n$ independent eigenvectors. Take the shear-like matrix
$$J=\begin{bmatrix}1&1\\0&1\end{bmatrix}.$$
It is triangular, so its only eigenvalue is $\lambda=1$. Solving $(J-I)\mathbf{v}=\begin{bmatrix}0&1\\0&0\end{bmatrix}\mathbf{v}=\mathbf{0}$ gives $v_2=0$, so the eigenspace is $\operatorname{span}\{(1,0)^\top\}$, of dimension $1<2$. There is only one independent eigenvector, so $J$ is **not diagonalizable**. (All matrices with a repeated eigenvalue may still be diagonalizable — for instance $I$ has eigenspace $\mathbb{R}^n$ — so having repeated eigenvalues is not itself the problem; the problem is too few independent eigenvectors.)

**Theorem 5.14 (Distinct eigenvalues guarantee diagonalizability).** If an $n\times n$ matrix has $n$ distinct real eigenvalues, then it is diagonalizable.

**Proof.** By Theorem 5.8, eigenvectors for distinct eigenvalues are linearly independent; $n$ of them form a basis; Theorem 5.12 applies. $\square$

**Theorem 5.15 (Eigenvalues of powers and inverses).** Suppose $A$ is diagonalizable with eigenvalues $\lambda_1,\dots,\lambda_n$.

1. $A^k$ has eigenvalues $\lambda_1^k,\dots,\lambda_n^k$ with the same eigenvectors.
2. If $A$ is invertible (all $\lambda_i\neq0$), then $A^{-1}$ has eigenvalues $1/\lambda_1,\dots,1/\lambda_n$ with the same eigenvectors.
3. If $A$ is invertible, $\det(A)=\prod_i\lambda_i\neq0$.

**Proof.** (1) From $A^k=Q\Lambda^k Q^{-1}$, the columns of $Q$ satisfy $A^k\mathbf{q}_i=\lambda_i^k\mathbf{q}_i$. (2) From $A\mathbf{q}_i=\lambda_i\mathbf{q}_i$ with $\lambda_i\neq0$, multiply by $A^{-1}$: $\mathbf{q}_i=A^{-1}\lambda_i\mathbf{q}_i$, so $A^{-1}\mathbf{q}_i=\lambda_i^{-1}\mathbf{q}_i$. (3) By Theorem 5.9 (or multiplicativity along $A=Q\Lambda Q^{-1}$): $\det A=\det Q\det\Lambda\det Q^{-1}=\det\Lambda=\prod_i\lambda_i$, and a product of nonzero numbers is nonzero. $\square$

---

## 5.3 Symmetric matrices and the Spectral Theorem

Symmetric matrices ($A^\top=A$) are special: they can always be diagonalized, by an **orthogonal** matrix, with real eigenvalues. This is the single most important theorem in this chapter.

> **Definition 5.16 (Rayleigh quotient).** For a real symmetric $n\times n$ matrix $A$ and a nonzero vector $\mathbf{x}\in\mathbb{R}^n$, the **Rayleigh quotient** is
> $$R_A(\mathbf{x})=\frac{\mathbf{x}^\top A\mathbf{x}}{\mathbf{x}\cdot\mathbf{x}}=\frac{\mathbf{x}^\top A\mathbf{x}}{\|\mathbf{x}\|^2}.$$

**Lemma 5.17 (Every real symmetric matrix has a real eigenvector).** Let $A$ be real symmetric $n\times n$. Then there exist a unit vector $\mathbf{q}$ and a real number $\lambda$ with $A\mathbf{q}=\lambda\mathbf{q}$. Moreover, $\lambda$ is the largest value of the Rayleigh quotient, i.e. $\lambda=\max_{\|\mathbf{x}\|=1}\mathbf{x}^\top A\mathbf{x}$.

**Proof.** Consider the continuous function $f(\mathbf{x})=\mathbf{x}^\top A\mathbf{x}$ on the **unit sphere** $S=\{\mathbf{x}\in\mathbb{R}^n:\|\mathbf{x}\|=1\}$. The sphere is closed and bounded; by the multivariable version of the Extreme Value Theorem (the same proof as Theorem 0.9, using Bolzano–Weierstrass coordinatewise in $\mathbb{R}^n$), $f$ attains a maximum on $S$. Let $\mathbf{q}\in S$ be a maximizer and let $\lambda=f(\mathbf{q})$.

We show $A\mathbf{q}=\lambda\mathbf{q}$. Take any unit vector $\mathbf{u}$ with $\mathbf{u}\perp\mathbf{q}$. For any real number $t$ with $|t|<1$, the vector $\mathbf{q}+t\mathbf{u}$ is nonzero (its norm squared is $1+t^2$), so we may normalize it:
$$\mathbf{x}(t)=\frac{\mathbf{q}+t\mathbf{u}}{\sqrt{1+t^2}}\in S.$$
Because $\mathbf{q}$ maximizes $f$ on $S$, we have $f(\mathbf{x}(t))\le f(\mathbf{q})=\lambda$ for all such $t$. Multiplying by the positive number $1+t^2$ and using symmetry of $A$ (so $\mathbf{q}\cdot A\mathbf{u}=\mathbf{u}\cdot A\mathbf{q}$):
$$\lambda+2t(\mathbf{u}\cdot A\mathbf{q})+t^2(\mathbf{u}^\top A\mathbf{u})\le\lambda(1+t^2).$$
Rearranging,
$$2ct+dt^2\le0\qquad\text{for all }t\in(-1,1),$$
where $c=\mathbf{u}\cdot A\mathbf{q}$ and $d=\mathbf{u}^\top A\mathbf{u}-\lambda$. We claim $c=0$. If $c>0$, choose $t>0$ so small that $|dt|<c$; then $2ct+dt^2=t(2c+dt)>0$, contradicting the inequality. If $c<0$, choose $t<0$ so small that $|dt|<|c|$; then $2c+dt$ is still negative (close to $2c<0$) and $t<0$, so $t(2c+dt)>0$, again a contradiction. Hence $c=0$. Therefore $\mathbf{u}\cdot A\mathbf{q}=0$ for every unit vector $\mathbf{u}\perp\mathbf{q}$, so $A\mathbf{q}$ is orthogonal to all of $\mathbf{q}^\perp$.

Now by Theorem 2.38, $\mathbb{R}^n=\operatorname{span}(\mathbf{q})\oplus\mathbf{q}^\perp$, so write $A\mathbf{q}=c\mathbf{q}+\mathbf{y}$ with $\mathbf{y}\in\mathbf{q}^\perp$. Taking the dot product with $\mathbf{y}$ gives $0=A\mathbf{q}\cdot\mathbf{y}=\mathbf{y}\cdot\mathbf{y}=\|\mathbf{y}\|^2$, so $\mathbf{y}=\mathbf{0}$. Thus $A\mathbf{q}=c\mathbf{q}$. Dotting with $\mathbf{q}$ gives $c=\mathbf{q}^\top A\mathbf{q}=\lambda$. So $\mathbf{q}$ is an eigenvector with eigenvalue $\lambda=f(\mathbf{q})$, and since $\mathbf{q}$ maximizes $f$, $\lambda$ is the largest value of the Rayleigh quotient on unit vectors. $\square$

**Theorem 5.18 (Spectral Theorem for real symmetric matrices).** Let $A$ be a real symmetric $n\times n$ matrix. Then there exist an orthogonal matrix $Q$ and a diagonal matrix $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$ with real entries such that
$$A=Q\Lambda Q^\top.$$
Equivalently, $\mathbb{R}^n$ has an orthonormal basis consisting of eigenvectors of $A$, and all eigenvalues of $A$ are real. Moreover:

1. eigenvectors belonging to distinct eigenvalues are orthogonal;
2. conversely, if $A=Q\Lambda Q^\top$ with $Q$ orthogonal and $\Lambda$ real diagonal, then $A$ is symmetric.

**Proof by induction on $n$.** **Base $n=1$:** every $1\times1$ matrix is symmetric and already diagonal, with $Q=[1]$.

**Inductive step.** Assume the theorem for $(n-1)\times(n-1)$ symmetric matrices. By Lemma 5.17, pick a unit eigenvector $\mathbf{q}_1$ with $A\mathbf{q}_1=\lambda_1\mathbf{q}_1$, $\lambda_1\in\mathbb{R}$. Let
$$W=\mathbf{q}_1^\perp=\{\mathbf{x}\in\mathbb{R}^n:\mathbf{x}\cdot\mathbf{q}_1=0\}.$$
By Theorem 2.38, $\dim W=n-1$.

**$W$ is invariant under $A$:** if $\mathbf{x}\in W$, then
$$(A\mathbf{x})\cdot\mathbf{q}_1=\mathbf{x}\cdot(A\mathbf{q}_1)=\mathbf{x}\cdot(\lambda_1\mathbf{q}_1)=\lambda_1(\mathbf{x}\cdot\mathbf{q}_1)=0,$$
using symmetry $A^\top=A$ for $(A\mathbf{x})\cdot\mathbf{q}_1=\mathbf{x}\cdot(A\mathbf{q}_1)$. So $A\mathbf{x}\in W$.

**The restriction of $A$ to $W$ is symmetric.** Let $\mathbf{w}_1,\dots,\mathbf{w}_{n-1}$ be an orthonormal basis of $W$ (which exists by basis extension and Gram–Schmidt). Define the $(n-1)\times(n-1)$ matrix $B$ by the entries $B_{ij}=\mathbf{w}_i\cdot A\mathbf{w}_j$ (these are the coordinates of $A\mathbf{w}_j$ in this basis, by Theorem 2.35). Then
$$B_{ji}=\mathbf{w}_j\cdot A\mathbf{w}_i=(A\mathbf{w}_j)\cdot\mathbf{w}_i=\mathbf{w}_i\cdot A\mathbf{w}_j=B_{ij},$$
using symmetry of $A$. So $B$ is symmetric. By the induction hypothesis, $W$ has an orthonormal basis $\mathbf{q}_2,\dots,\mathbf{q}_n$ consisting of eigenvectors of $A$ restricted to $W$, with real eigenvalues $\lambda_2,\dots,\lambda_n$.

Since each $\mathbf{q}_i\in W$ for $i\ge2$, it is orthogonal to $\mathbf{q}_1$, and $A\mathbf{q}_i=\lambda_i\mathbf{q}_i$ in $\mathbb{R}^n$. Therefore $\mathbf{q}_1,\dots,\mathbf{q}_n$ is an orthonormal basis of $\mathbb{R}^n$ consisting of eigenvectors of $A$. Set $Q=[\mathbf{q}_1\ \cdots\ \mathbf{q}_n]$ and $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$. The column comparison as in Theorem 5.12 gives $AQ=Q\Lambda$, and since $Q$ is orthogonal ($Q^{-1}=Q^\top$), multiplying on the right by $Q^\top$ gives $A=Q\Lambda Q^\top$. This completes the induction.

**Distinct eigenvalues are orthogonal.** Let $A\mathbf{v}=\lambda\mathbf{v}$ and $A\mathbf{w}=\mu\mathbf{w}$ with $\lambda\neq\mu$. Then
$$\lambda(\mathbf{v}\cdot\mathbf{w})=(A\mathbf{v})\cdot\mathbf{w}=\mathbf{v}\cdot(A\mathbf{w})=\mu(\mathbf{v}\cdot\mathbf{w}),$$
so $(\lambda-\mu)(\mathbf{v}\cdot\mathbf{w})=0$; since $\lambda\neq\mu$, $\mathbf{v}\cdot\mathbf{w}=0$. (In the spectral theorem, eigenspaces for distinct eigenvalues are orthogonal; within each eigenspace we choose an orthonormal basis, so an orthonormal eigenbasis always exists.)

**Converse.** If $A=Q\Lambda Q^\top$ with $Q^\top Q=I$ and $\Lambda=\Lambda^\top$, then $A^\top=(Q\Lambda Q^\top)^\top=Q\Lambda^\top Q^\top=Q\Lambda Q^\top=A$. $\square$

**Theorem 5.19 (Rayleigh–Ritz bounds).** Let $A$ be symmetric with orthonormal eigenbasis $\mathbf{q}_1,\dots,\mathbf{q}_n$ and eigenvalues ordered $\lambda_1\ge\lambda_2\ge\cdots\ge\lambda_n$. Then for every nonzero $\mathbf{x}\in\mathbb{R}^n$,
$$\lambda_n\le\frac{\mathbf{x}^\top A\mathbf{x}}{\mathbf{x}\cdot\mathbf{x}}\le\lambda_1,$$
with equality $\lambda_1$ at $\mathbf{x}=\mathbf{q}_1$ and equality $\lambda_n$ at $\mathbf{x}=\mathbf{q}_n$. More generally, the largest eigenvalue on the orthogonal complement of $\operatorname{span}(\mathbf{q}_1,\dots,\mathbf{q}_{k-1})$ is $\lambda_k$.

**Proof.** Write $\mathbf{x}=c_1\mathbf{q}_1+\cdots+c_n\mathbf{q}_n$, so $\|\mathbf{x}\|^2=\sum_i c_i^2$. Using orthonormality,
$$\mathbf{x}^\top A\mathbf{x}=\left(\sum_i c_i\mathbf{q}_i\right)\cdot\left(\sum_j c_j\lambda_j\mathbf{q}_j\right)=\sum_{i=1}^n\lambda_i c_i^2.$$
Since $\lambda_n c_i^2\le\lambda_i c_i^2\le\lambda_1 c_i^2$ for every $i$ (as $c_i^2\ge0$), summing gives
$$\lambda_n\sum_i c_i^2\le\mathbf{x}^\top A\mathbf{x}\le\lambda_1\sum_i c_i^2.$$
Divide by $\|\mathbf{x}\|^2=\sum_i c_i^2>0$. Equality at $\mathbf{q}_1$: $\mathbf{q}_1^\top A\mathbf{q}_1=\lambda_1$; at $\mathbf{q}_n$: $\lambda_n$. For the last statement, if $\mathbf{x}\perp\mathbf{q}_1,\dots,\mathbf{q}_{k-1}$, then $c_1=\dots=c_{k-1}=0$ (dot with the $\mathbf{q}_i$), so the sum runs from $i=k$ to $n$ and the same bounds give $\lambda_n\le R_A(\mathbf{x})\le\lambda_k$. $\square$

**Worked example 5.20.** Diagonalize $A=\begin{bmatrix}2&1\\1&2\end{bmatrix}$ orthogonally. Characteristic polynomial: $(2-\lambda)^2-1=\lambda^2-4\lambda+3=(\lambda-1)(\lambda-3)$, so $\lambda_1=3$, $\lambda_2=1$. For $\lambda=3$: $(A-3I)=\begin{bmatrix}-1&1\\1&-1\end{bmatrix}$ gives $\mathbf{v}_1=(1,1)^\top$, normalized $\mathbf{q}_1=\frac1{\sqrt2}(1,1)^\top$. For $\lambda=1$: $A-I=\begin{bmatrix}1&1\\1&1\end{bmatrix}$ gives $\mathbf{v}_2=(1,-1)^\top$, $\mathbf{q}_2=\frac1{\sqrt2}(1,-1)^\top$. Check orthogonality: $\mathbf{q}_1\cdot\mathbf{q}_2=\frac12(1-1)=0$. Then
$$Q=\frac1{\sqrt2}\begin{bmatrix}1&1\\1&-1\end{bmatrix},\qquad \Lambda=\begin{bmatrix}3&0\\0&1\end{bmatrix},\qquad Q\Lambda Q^\top=\frac12\begin{bmatrix}1&1\\1&-1\end{bmatrix}\begin{bmatrix}3&0\\0&1\end{bmatrix}\begin{bmatrix}1&1\\1&-1\end{bmatrix}=\begin{bmatrix}2&1\\1&2\end{bmatrix}. \checkmark$$

---

## 5.4 The power method

How do you find the largest eigenvalue of a big symmetric matrix when the characteristic polynomial is hopeless? Iterate.

> **Algorithm 5.21 (Power method).** Choose a starting vector $\mathbf{b}_0$ with $\|\mathbf{b}_0\|=1$ and repeat for $k=1,2,\dots$:
> $$\mathbf{b}_k=\frac{A\mathbf{b}_{k-1}}{\|A\mathbf{b}_{k-1}\|},\qquad \lambda^{(k)}=\mathbf{b}_k^\top A\mathbf{b}_k\ (\text{Rayleigh quotient}).$$

**Theorem 5.22 (Convergence of the power method).** Let $A$ be real symmetric with eigenvalues satisfying $|\lambda_1|>|\lambda_2|\ge\cdots\ge|\lambda_n|$, and let $\mathbf{q}_1,\dots,\mathbf{q}_n$ be an orthonormal eigenbasis. If $\mathbf{b}_0$ has a nonzero component along $\mathbf{q}_1$ (i.e. $\mathbf{q}_1\cdot\mathbf{b}_0\neq0$), then the normalized iterates satisfy
$$\mathbf{b}_k\to\pm\mathbf{q}_1\quad(\text{the sign may alternate if }\lambda_1<0),\qquad \lambda^{(k)}\to\lambda_1.$$

**Proof.** Write $\mathbf{b}_0=\sum_{i=1}^n c_i\mathbf{q}_i$ with $c_1\neq0$. Since $A\mathbf{q}_i=\lambda_i\mathbf{q}_i$,
$$A^k\mathbf{b}_0=\sum_{i=1}^n c_i\lambda_i^k\mathbf{q}_i=\lambda_1^k\left(c_1\mathbf{q}_1+\sum_{i=2}^n c_i\left(\frac{\lambda_i}{\lambda_1}\right)^k\mathbf{q}_i\right).$$
Let $\rho=\max_{i\ge2}|\lambda_i/\lambda_1|$. By the strict dominance assumption, $0\le\rho<1$. Let $\mathbf{r}_k=\sum_{i=2}^n c_i(\lambda_i/\lambda_1)^k\mathbf{q}_i$. Its norm satisfies $\|\mathbf{r}_k\|\le\rho^k\sqrt{\sum_{i\ge2}c_i^2}\to0$. The normalized iterate $\mathbf{b}_k$ equals $\pm\frac{c_1\mathbf{q}_1+\mathbf{r}_k}{\|c_1\mathbf{q}_1+\mathbf{r}_k\|}$: the scalar $\lambda_1^k$ is positive or negative (at most a sign $(-1)^k$ when $\lambda_1<0$), and normalization removes its magnitude. Since $c_1\neq0$ and $\mathbf{r}_k\to\mathbf{0}$, the denominator tends to $|c_1|$ and the vector tends to $\pm\mathbf{q}_1$. (If $\lambda_1<0$, the overall sign alternates, which is why we write $\pm\mathbf{q}_1$.) Finally, by the Rayleigh–Ritz formula (Theorem 5.19), if $\mathbf{b}_k\to\pm\mathbf{q}_1$ then $\mathbf{b}_k^\top A\mathbf{b}_k\to\mathbf{q}_1^\top A\mathbf{q}_1=\lambda_1$. $\square$

**What can go wrong.** If $|\lambda_1|=|\lambda_2|$ (e.g. a rotation-like pattern with two dominant eigenvalues of opposite sign or equal magnitude), the method may cycle instead of converging. If $\mathbf{b}_0$ happens to be orthogonal to $\mathbf{q}_1$, convergence fails; in practice a random starting vector avoids this with probability $1$. The power method computes only the dominant eigenpair; shifted versions (e.g. iterating on $A-\sigma I$) can target other eigenvalues.

---

## 5.5 Singular values and the SVD

Eigen-decomposition only works for square matrices and needs a full set of eigenvectors. The **Singular Value Decomposition (SVD)** works for **every** matrix, square or rectangular, and uses two different orthonormal bases: one for the input space and one for the output space.

> **Definition 5.23 (Singular value decomposition).** Let $A\in\mathbb{R}^{m\times n}$. A **singular value decomposition** of $A$ is a factorization
> $$A=U\Sigma V^\top,$$
> where $U\in\mathbb{R}^{m\times m}$ is orthogonal ($U^\top U=UU^\top=I_m$), $V\in\mathbb{R}^{n\times n}$ is orthogonal, and $\Sigma\in\mathbb{R}^{m\times n}$ has entries $\Sigma_{ij}=0$ for $i\neq j$ and diagonal entries
> $$\sigma_1\ge\sigma_2\ge\cdots\ge\sigma_r>0,\qquad \sigma_{r+1}=\cdots=\sigma_{\min(m,n)}=0.$$
> The numbers $\sigma_i$ are the **singular values** of $A$; the columns of $U$ are **left singular vectors** and the columns of $V$ are **right singular vectors**. The number $r$ of positive singular values is the **rank** of $A$ (proved in Theorem 5.25).

In columns, the SVD says
$$A=\sum_{i=1}^{r}\sigma_i\mathbf{u}_i\mathbf{v}_i^\top,$$
because multiplying $U\Sigma V^\top$ gives column $i$ of $U$ times row $i$ of $V^\top$ weighted by $\sigma_i$, and only the first $r$ terms are nonzero (View 3 of matrix multiplication). Each term $\sigma_i\mathbf{u}_i\mathbf{v}_i^\top$ is a rank-one matrix.

**The geometric picture.** Any linear map $\mathbf{x}\mapsto A\mathbf{x}$ does three things in order:

1. **$V^\top$ rotates/reflects** the input into the right-singular-vector coordinates;
2. **$\Sigma$ stretches** coordinate $i$ by $\sigma_i$ (and maps unused coordinates to $0$, or pads with zeros if $m>n$);
3. **$U$ rotates/reflects** the result into the output space.

```
   input space                 after V^T              after Sigma            output space
   unit circle         -->     aligned axes     -->   ellipse semi-axes  -->  rotated ellipse
                                                      lengths sigma_1, sigma_2

      (V^T: rotation)              (Sigma: stretch)            (U: rotation)
```

In 2D, the unit circle is sent to an ellipse whose semi-axis lengths are $\sigma_1$ and $\sigma_2$; the directions of those axes in the input are the columns of $V$, and their images are $\sigma_1\mathbf{u}_1$, $\sigma_2\mathbf{u}_2$ in the output. If $\sigma_2=0$, the ellipse collapses to a line segment.

> **Interactive demo.** Open [`visuals/svd.html`](../visuals/svd.html) to watch the unit circle become an ellipse under $V^\top$, then $\Sigma$, then $U$.

**Theorem 5.24 (Existence of the SVD).** Every real $m\times n$ matrix $A$ has a singular value decomposition.

**Proof.** Consider $A^\top A\in\mathbb{R}^{n\times n}$.

- **Symmetric:** $(A^\top A)^\top=A^\top A$.
- **Positive semidefinite:** for every $\mathbf{x}\in\mathbb{R}^n$,
  $$\mathbf{x}^\top A^\top A\mathbf{x}=(A\mathbf{x})\cdot(A\mathbf{x})=\|A\mathbf{x}\|^2\ge0.$$

By the Spectral Theorem (Theorem 5.18), $A^\top A$ has an orthonormal eigenbasis $\mathbf{v}_1,\dots,\mathbf{v}_n$ with real eigenvalues $\lambda_1,\dots,\lambda_n$. Each eigenvalue is nonnegative: if $A^\top A\mathbf{v}_i=\lambda_i\mathbf{v}_i$ with $\|\mathbf{v}_i\|=1$, then
$$\lambda_i=\mathbf{v}_i^\top A^\top A\mathbf{v}_i=\|A\mathbf{v}_i\|^2\ge0.$$
Order the eigenvalues so that $\lambda_1\ge\cdots\ge\lambda_n\ge0$, and define
$$\sigma_i=\sqrt{\lambda_i}\ge0,\qquad r=\#\{i:\sigma_i>0\}.$$

**Step 1: define the left singular vectors.** For $i=1,\dots,r$, set
$$\mathbf{u}_i=\frac{A\mathbf{v}_i}{\sigma_i}\in\mathbb{R}^m.$$
This is legal because $\sigma_i>0$. The vectors $\mathbf{u}_1,\dots,\mathbf{u}_r$ are orthonormal:
$$\mathbf{u}_i\cdot\mathbf{u}_j=\frac{(A\mathbf{v}_i)\cdot(A\mathbf{v}_j)}{\sigma_i\sigma_j}=\frac{\mathbf{v}_i^\top A^\top A\mathbf{v}_j}{\sigma_i\sigma_j}=\frac{\lambda_j(\mathbf{v}_i\cdot\mathbf{v}_j)}{\sigma_i\sigma_j}.$$
If $i\neq j$, then $\mathbf{v}_i\cdot\mathbf{v}_j=0$, so the dot product is $0$. If $i=j$, it is $\lambda_i/\sigma_i^2=\sigma_i^2/\sigma_i^2=1$.

**Step 2: the remaining right singular vectors are killed by $A$.** For $i>r$, $\lambda_i=0$, so
$$\|A\mathbf{v}_i\|^2=\mathbf{v}_i^\top A^\top A\mathbf{v}_i=\lambda_i=0,$$
hence $A\mathbf{v}_i=\mathbf{0}$.

**Step 3: extend to full orthonormal bases.** The orthonormal set $\{\mathbf{u}_1,\dots,\mathbf{u}_r\}$ can be extended to an orthonormal basis $\{\mathbf{u}_1,\dots,\mathbf{u}_m\}$ of $\mathbb{R}^m$: extend it to a basis (Theorem 2.24) and apply Gram–Schmidt (Theorem 2.41); the first $r$ vectors are already orthonormal, so Gram–Schmidt leaves them unchanged. Let
$$U=[\mathbf{u}_1\ \cdots\ \mathbf{u}_m]\in\mathbb{R}^{m\times m},\qquad V=[\mathbf{v}_1\ \cdots\ \mathbf{v}_n]\in\mathbb{R}^{n\times n},$$
and let $\Sigma\in\mathbb{R}^{m\times n}$ be zero off the diagonal, with $\Sigma_{ii}=\sigma_i$ for $i\le r$ (and $\Sigma_{ii}=0$ for $i>r$). Both $U$ and $V$ are orthogonal by Theorem 4.25.

**Step 4: verify $A=U\Sigma V^\top$.** Two matrices are equal if they agree on a basis. For each basis vector $\mathbf{v}_j$ of $\mathbb{R}^n$:
- If $j\le r$: $V^\top\mathbf{v}_j=\mathbf{e}_j$, so $U\Sigma V^\top\mathbf{v}_j=U(\sigma_j\mathbf{e}_j)=\sigma_j\mathbf{u}_j=A\mathbf{v}_j$.
- If $j>r$: $\Sigma\mathbf{e}_j=\mathbf{0}$ (column $j$ of $\Sigma$ is zero), so $U\Sigma V^\top\mathbf{v}_j=\mathbf{0}=A\mathbf{v}_j$.

Hence $U\Sigma V^\top$ and $A$ agree on the basis $\mathbf{v}_1,\dots,\mathbf{v}_n$, so they are equal. $\square$

**Theorem 5.25 (What the SVD tells us).** With the SVD $A=U\Sigma V^\top$ as above:

1. $\operatorname{rank}(A)=r$, the number of positive singular values.
2. $\operatorname{col}(A)=\operatorname{span}(\mathbf{u}_1,\dots,\mathbf{u}_r)$ and $\operatorname{null}(A)=\operatorname{span}(\mathbf{v}_{r+1},\dots,\mathbf{v}_n)$.
3. $A^\top A=V\Sigma^\top\Sigma V^\top$ and $AA^\top=U\Sigma\Sigma^\top U^\top$; the eigenvalues of $A^\top A$ are $\sigma_i^2$ (with $\mathbf{v}_i$ as eigenvectors) and those of $AA^\top$ are the same nonzero $\sigma_i^2$ (with $\mathbf{u}_i$ as eigenvectors).

**Proof.** (1) By (3.1), the column space of $A$ is spanned by $A\mathbf{v}_1,\dots,A\mathbf{v}_n$ (since every $\mathbf{x}=\sum_j x_j\mathbf{v}_j$ gives $A\mathbf{x}=\sum_j x_j A\mathbf{v}_j$). For $j\le r$, $A\mathbf{v}_j=\sigma_j\mathbf{u}_j$; for $j>r$, $A\mathbf{v}_j=\mathbf{0}$. So $\operatorname{col}(A)=\operatorname{span}(\mathbf{u}_1,\dots,\mathbf{u}_r)$, and this set is orthonormal, hence independent, so $\operatorname{rank}(A)=r$.

(2) The first equality is the previous line. For the nullspace: by (3.1), $A\mathbf{x}=\mathbf{0}$ iff all coordinates of $\mathbf{x}$ on the columns $A\mathbf{v}_j$ vanish in the sense that $\sum_{j\le r}x_j\sigma_j\mathbf{u}_j=\mathbf{0}$ (since $\mathbf{x}=\sum_j x_j\mathbf{v}_j$), which by independence of the $\mathbf{u}_j$ forces $x_1=\cdots=x_r=0$. So $\mathbf{x}\in\operatorname{span}(\mathbf{v}_{r+1},\dots,\mathbf{v}_n)$; the converse is clear since those $\mathbf{v}_j$ are killed by $A$.

(3) Multiply: $A^\top A=(U\Sigma V^\top)^\top(U\Sigma V^\top)=V\Sigma^\top U^\top U\Sigma V^\top=V(\Sigma^\top\Sigma)V^\top$, and similarly $AA^\top=U(\Sigma\Sigma^\top)U^\top$. The diagonal entries of $\Sigma^\top\Sigma$ are $\sigma_i^2$ (with zeros), so the eigenvalue statements follow from $A^\top A\mathbf{v}_i=\sigma_i^2\mathbf{v}_i$ and $AA^\top\mathbf{u}_i=\sigma_i^2\mathbf{u}_i$. $\square$

**Worked example 5.26.** Find the SVD of $A=\begin{bmatrix}3&0\\4&0\end{bmatrix}$.

Compute $A^\top A=\begin{bmatrix}3&4\\0&0\end{bmatrix}\begin{bmatrix}3&0\\4&0\end{bmatrix}=\begin{bmatrix}25&0\\0&0\end{bmatrix}$. Its eigenvalues are $25$ and $0$, with eigenvectors $\mathbf{v}_1=(1,0)^\top$ and $\mathbf{v}_2=(0,1)^\top$; so $V=I$ and $\sigma_1=5$, $\sigma_2=0$.

Next, $\mathbf{u}_1=A\mathbf{v}_1/5=\frac15(3,4)^\top=(3/5,4/5)^\top$. A unit vector orthogonal to it is $\mathbf{u}_2=(-4/5,3/5)^\top$. Therefore
$$U=\begin{bmatrix}3/5&-4/5\\4/5&3/5\end{bmatrix},\qquad \Sigma=\begin{bmatrix}5&0\\0&0\end{bmatrix},\qquad V=\begin{bmatrix}1&0\\0&1\end{bmatrix}.$$
Check: $U\Sigma=\begin{bmatrix}3&0\\4&0\end{bmatrix}=A$. $\checkmark$ Geometrically, $A$ maps the $x$-axis to the vector $(3,4)$ of length $5$, and crushes the $y$-axis to zero: the unit circle becomes a line segment of length $10$ along $(3,4)$.

**Worked example 5.27.** For $A=\begin{bmatrix}1&1\\1&1\end{bmatrix}$, $A^\top A=\begin{bmatrix}2&2\\2&2\end{bmatrix}$ has eigenvalues $4$ (eigenvector $\frac1{\sqrt2}(1,1)$) and $0$ (eigenvector $\frac1{\sqrt2}(1,-1)$). So $\sigma_1=2$, $\sigma_2=0$, $V=\frac1{\sqrt2}\begin{bmatrix}1&1\\1&-1\end{bmatrix}$, $\mathbf{u}_1=A\mathbf{v}_1/2=\frac1{\sqrt2}(1,1)^\top$, and we may take $\mathbf{u}_2=\frac1{\sqrt2}(1,-1)^\top$. Hence
$$A=2\,\mathbf{u}_1\mathbf{v}_1^\top=2\cdot\frac12\begin{bmatrix}1&1\\1&1\end{bmatrix}=A. \checkmark$$
This matrix is rank $1$: both columns are the same, so the SVD has only one nonzero singular value.

---

## 5.6 Low-rank approximation and the Eckart–Young theorem

The SVD is not just a factorization; it gives the **best** way to compress a matrix. To say what "best" means we need ways to measure the size of a matrix.

> **Definition 5.28 (Frobenius norm and spectral norm).** For $A\in\mathbb{R}^{m\times n}$,
> $$\|A\|_F=\sqrt{\sum_{i=1}^m\sum_{j=1}^n a_{ij}^2}=\sqrt{\operatorname{tr}(A^\top A)},$$
> $$\|A\|_2=\max_{\|\mathbf{x}\|=1}\|A\mathbf{x}\|\quad(\mathbf{x}\in\mathbb{R}^n).$$
> $\|A\|_F$ is the **Frobenius norm** (the Euclidean length of $A$ viewed as one long vector of $mn$ entries); $\|A\|_2$ is the **spectral norm** (also called the operator norm), the largest possible stretch of a unit vector.

**Lemma 5.29 (Norms through the SVD).** Let $A=U\Sigma V^\top$ be an SVD with singular values $\sigma_1,\dots,\sigma_q$, where $q=\min(m,n)$ (zeros included). Then

1. $\|A\|_F^2=\sum_{i=1}^q\sigma_i^2$;
2. $\|A\|_2=\sigma_1$;
3. for orthogonal $Q$ (sizes compatible), $\|QA\|_F=\|A\|_F$ and $\|AQ\|_F=\|A\|_F$;
4. $\|A\|_F^2=\sum_{i=1}^m\|\text{column }i\text{ of }A\|^2$.

**Proof.** (4) is the definition read column by column. For (3) with $Q$ $m\times m$ orthogonal:
$$\|QA\|_F^2=\operatorname{tr}\big((QA)^\top(QA)\big)=\operatorname{tr}(A^\top Q^\top QA)=\operatorname{tr}(A^\top A)=\|A\|_F^2.$$
For right multiplication by an $n\times n$ orthogonal $Q$, use the cyclic property of trace (Theorem 3.12):
$$\|AQ\|_F^2=\operatorname{tr}(Q^\top A^\top AQ)=\operatorname{tr}(A^\top AQQ^\top)=\operatorname{tr}(A^\top A).$$
(1) Apply (3) twice: $\|U\Sigma V^\top\|_F=\|\Sigma\|_F$, and $\|\Sigma\|_F^2$ is the sum of squares of its diagonal entries $\sigma_i^2$ plus zeros.

(2) Any unit vector $\mathbf{x}$ can be written $\mathbf{x}=V\mathbf{y}$ with $\|\mathbf{y}\|=\|V^\top\mathbf{x}\|=\|\mathbf{x}\|=1$ (orthogonal maps preserve norms, Theorem 4.26). Then
$$\|A\mathbf{x}\|=\|U\Sigma V^\top\mathbf{x}\|=\|\Sigma\mathbf{y}\|\quad\text{(since }U\text{ preserves norms)}.$$
If $\mathbf{y}=(y_1,\dots,y_n)$, then $\|\Sigma\mathbf{y}\|^2=\sum_{i=1}^{q}\sigma_i^2 y_i^2\le\sigma_1^2\sum_{i=1}^{q}y_i^2\le\sigma_1^2\|\mathbf{y}\|^2=\sigma_1^2$, so $\|A\mathbf{x}\|\le\sigma_1$. Equality holds at $\mathbf{x}=\mathbf{v}_1$: $A\mathbf{v}_1=\sigma_1\mathbf{u}_1$ has norm $\sigma_1$. Hence the maximum is $\sigma_1$. $\square$

**Orthogonal projections.** For a subspace $S\subseteq\mathbb{R}^m$ with orthonormal basis $\mathbf{w}_1,\dots,\mathbf{w}_s$, define
$$P=\sum_{i=1}^s\mathbf{w}_i\mathbf{w}_i^\top\in\mathbb{R}^{m\times m}.$$
This matrix is symmetric ($P^\top=P$), idempotent ($P^2=P$, because the orthonormal basis gives $\mathbf{w}_i^\top\mathbf{w}_j=\delta_{ij}$), has $\operatorname{range}(P)=S$, $\operatorname{null}(P)=S^\perp$, and $\operatorname{rank}(P)=s$. Indeed, for any $\mathbf{x}$, $P\mathbf{x}=\sum_i(\mathbf{w}_i\cdot\mathbf{x})\mathbf{w}_i\in S$; if $\mathbf{x}\in S$ then $\mathbf{x}=\sum_i(\mathbf{w}_i\cdot\mathbf{x})\mathbf{w}_i$ by Theorem 2.35 so $P\mathbf{x}=\mathbf{x}$; if $\mathbf{x}\in S^\perp$ then all $\mathbf{w}_i\cdot\mathbf{x}=0$ so $P\mathbf{x}=\mathbf{0}$. Thus $P$ is the **orthogonal projection** onto $S$, and $I-P$ is the orthogonal projection onto $S^\perp$ (its range is $S^\perp$ and it fixes $S^\perp$).

> **Definition 5.30 (Truncated SVD / rank-$k$ approximation).** For $A=U\Sigma V^\top=\sum_{i=1}^r\sigma_i\mathbf{u}_i\mathbf{v}_i^\top$ and any $k\ge0$, the **rank-$k$ truncation** is
> $$A_k=\sum_{i=1}^{k}\sigma_i\mathbf{u}_i\mathbf{v}_i^\top=U_k\Sigma_kV_k^\top,$$
> where terms with $i>r$ are taken as zero; $U_k,V_k$ contain the first $k$ columns and $\Sigma_k$ the top-left $k\times k$ block. If $k\ge r$, then $A_k=A$.

**Lemma 5.31 (A weighted selection bound).** Let $w_1\ge w_2\ge\cdots\ge w_N\ge0$ and let $0\le q_i\le1$ satisfy $\sum_{i=1}^N q_i\ge N-k$ for an integer $0\le k\le N$. Then
$$\sum_{i=1}^N w_iq_i\ge\sum_{i=k+1}^N w_i.$$

**Proof.** Start from any feasible $\mathbf{q}=(q_1,\dots,q_N)$ and consider the target $\mathbf{q}^*$ with $q_i^*=0$ for $i\le k$ and $q_i^*=1$ for $i>k$. While there is some $j\le k$ with $q_j>0$ and some $i>k$ with $q_i<1$, transfer $\delta=\min(q_j,1-q_i)$ from $q_j$ to $q_i$: set $q_j'=q_j-\delta$, $q_i'=q_i+\delta$. This keeps all entries in $[0,1]$ and keeps the total sum unchanged, and changes the objective by $\delta(w_i-w_j)\le0$ (since $i>k\ge j$ and the weights are nonincreasing). Repeating stops with no such pair. At that point, if some $i>k$ still had $q_i<1$, then all $q_j$ for $j\le k$ would be $0$, so the total sum would be $<N-k$, contradicting feasibility. Hence at the end $q_i=1$ for all $i>k$, and the remaining mass (if any) sits on indices $j\le k$ with nonnegative weights, so the final objective is at least $\sum_{i=k+1}^N w_i$. Since each transfer did not increase the objective, the original objective is $\ge$ the final one $\ge\sum_{i=k+1}^N w_i$. $\square$

**Theorem 5.32 (Eckart–Young–Mirsky, Frobenius norm).** Let $A\in\mathbb{R}^{m\times n}$ have singular values $\sigma_1\ge\cdots\ge\sigma_r>0$ (and zeros beyond). For every integer $0\le k\le\min(m,n)$,
$$\min_{\operatorname{rank}(B)\le k}\|A-B\|_F^2=\sum_{i=k+1}^{r}\sigma_i^2,$$
and the minimum is attained by the truncation $A_k$. In particular, $A_k$ is a best rank-$k$ approximation of $A$ in the Frobenius norm.

**Proof.** Let $B$ be **any** $m\times n$ matrix with $\operatorname{rank}(B)\le k$ (write $s=\operatorname{rank}(B)\le k$). Let $P$ be the orthogonal projection onto $\operatorname{col}(B)$ (dimension $s$). Then $PB=B$, so $(I-P)B=0$, and
$$A-B=(I-P)A+P(A-B).$$
The columns of $(I-P)A$ lie in $\operatorname{col}(B)^\perp$ (because $I-P$ is symmetric and projects onto $\operatorname{col}(B)^\perp$), while the columns of $P(A-B)$ lie in $\operatorname{col}(B)$. Therefore the two matrices have orthogonal columns: their Frobenius inner product is $\operatorname{tr}\big(((I-P)A)^\top P(A-B)\big)=0$. By the Frobenius version of Pythagoras (expand $\operatorname{tr}((X+Y)^\top(X+Y))$; the cross term vanishes),
$$\|A-B\|_F^2=\|(I-P)A\|_F^2+\|P(A-B)\|_F^2\ge\|(I-P)A\|_F^2.$$
Now write the SVD $A=U\Sigma V^\top$. Since right multiplication by $V^\top$ preserves the Frobenius norm (Lemma 5.29(3)), and $U^\top$ is orthogonal, setting $Q=U^\top(I-P)U$ gives
$$\|(I-P)A\|_F^2=\|(I-P)U\Sigma V^\top\|_F^2=\|(I-P)U\Sigma\|_F^2=\|U^\top(I-P)U\Sigma\|_F^2=\|Q\Sigma\|_F^2.$$
Because $I-P$ is an orthogonal projection, $Q$ is also symmetric and idempotent, with $\operatorname{rank}(Q)=\operatorname{rank}(I-P)=m-s\ge m-k$. Its diagonal entries satisfy $0\le Q_{ii}\le1$ (they are squared lengths of projections of basis vectors: $Q_{ii}=\mathbf{e}_i^\top Q\mathbf{e}_i=\|Q\mathbf{e}_i\|^2\le\|\mathbf{e}_i\|^2=1$, using idempotence and symmetry) and $\sum_{i=1}^m Q_{ii}=\operatorname{tr}(Q)=\operatorname{rank}(Q)\ge m-k$ (the trace of a projection equals its rank: choose an orthonormal basis of its range and use $\operatorname{tr}(\sum \mathbf{w}_i\mathbf{w}_i^\top)=\sum\|\mathbf{w}_i\|^2$).

A direct computation with the diagonal $\Sigma$ gives
$$\|Q\Sigma\|_F^2=\operatorname{tr}(\Sigma^\top Q\Sigma)=\sum_{i=1}^{N}\sigma_i^2 Q_{ii},$$
where $N=\min(m,n)$ and $\sigma_i=0$ for $i>r$. Now apply Lemma 5.31. If $m\le n$, take $N=m$ and the hypotheses hold as stated. If $m>n$, then $Q_{n+1,n+1},\dots,Q_{mm}\le1$, so $\sum_{i=1}^{n}Q_{ii}\ge m-k-(m-n)=n-k$; take $N=n$. In both cases with $N=\min(m,n)$ (and assuming $k\le N$; if $k>N$, the desired lower bound is $0$ and trivial),
$$\|(I-P)A\|_F^2=\sum_{i=1}^{N}\sigma_i^2 Q_{ii}\ge\sum_{i=k+1}^{N}\sigma_i^2=\sum_{i=k+1}^{r}\sigma_i^2.$$
Hence $\|A-B\|_F^2\ge\sum_{i=k+1}^r\sigma_i^2$ for every $B$ of rank $\le k$.

Finally, the truncation $A_k$ has rank at most $k$ (it is a sum of $k$ rank-one matrices, or its column space is contained in $\operatorname{span}(\mathbf{u}_1,\dots,\mathbf{u}_k)$) and
$$A-A_k=\sum_{i=k+1}^{r}\sigma_i\mathbf{u}_i\mathbf{v}_i^\top,$$
whose Frobenius norm squared is $\sum_{i=k+1}^r\sigma_i^2$ (its SVD has those singular values). So equality is attained. $\square$

**Theorem 5.33 (Eckart–Young–Mirsky, spectral norm).** With the same notation,
$$\min_{\operatorname{rank}(B)\le k}\|A-B\|_2=\sigma_{k+1}$$
(where $\sigma_{k+1}=0$ if $k\ge\min(m,n)$ or $k\ge r$), attained by $A_k$.

**Proof.** **Lower bound.** Let $\operatorname{rank}(B)\le k$. By rank–nullity (Theorem 2.32), $\dim\operatorname{null}(B)\ge n-k$. Let $W=\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_{k+1})$, of dimension $k+1$ when $k+1\le n$ (if $k\ge n$ the bound is trivial). Since $\dim\operatorname{null}(B)+\dim W\ge(n-k)+(k+1)=n+1>n$, the intersection $\operatorname{null}(B)\cap W$ contains a nonzero vector (if the intersection were $\{\mathbf{0}\}$, the sum of subspaces would have dimension equal to the sum of dimensions $>n$, impossible). Choose a unit vector $\mathbf{x}$ in the intersection, and write $\mathbf{x}=\sum_{i=1}^{k+1}c_i\mathbf{v}_i$ with $\sum c_i^2=1$. Then $B\mathbf{x}=\mathbf{0}$ and
$$\|(A-B)\mathbf{x}\|=\|A\mathbf{x}\|=\left\|\sum_{i=1}^{k+1}c_i\sigma_i\mathbf{u}_i\right\|=\sqrt{\sum_{i=1}^{k+1}c_i^2\sigma_i^2}\ge\sigma_{k+1}\sqrt{\sum_{i=1}^{k+1}c_i^2}=\sigma_{k+1},$$
because $\sigma_i\ge\sigma_{k+1}$ for $i\le k+1$. So $\|A-B\|_2\ge\sigma_{k+1}$.

**Upper bound.** $A-A_k=\sum_{i\ge k+1}\sigma_i\mathbf{u}_i\mathbf{v}_i^\top$. For any unit vector $\mathbf{x}$, writing $y_i=\mathbf{v}_i\cdot\mathbf{x}$,
$$\|(A-A_k)\mathbf{x}\|^2=\sum_{i\ge k+1}\sigma_i^2(\mathbf{v}_i\cdot\mathbf{x})^2\le\sigma_{k+1}^2\sum_{i\ge k+1}(\mathbf{v}_i\cdot\mathbf{x})^2\le\sigma_{k+1}^2\|\mathbf{x}\|^2=\sigma_{k+1}^2,$$
with equality at $\mathbf{x}=\mathbf{v}_{k+1}$. So $\|A-A_k\|_2=\sigma_{k+1}$. $\square$

**What rank-$k$ approximation means in practice.** The singular values tell you how much "energy" each rank-one layer carries: $\sum_{i\le k}\sigma_i^2/\sum_{i\le r}\sigma_i^2$ is the fraction of $\|A\|_F^2$ captured by $A_k$, and $\sigma_{k+1}$ is the worst-case error. This is the mathematical foundation of PCA (Chapter 6), low-rank model compression, and recommender systems.

---

## 5.7 The pseudoinverse

A non-invertible or rectangular matrix has no inverse, but the SVD gives the next best thing: a matrix $A^+$ that acts like an inverse on the directions $A$ does not destroy, and behaves like $0$ on the directions $A$ crushes. It solves least-squares problems (Chapter 6).

> **Definition 5.34 (Moore–Penrose pseudoinverse).** Let $A\in\mathbb{R}^{m\times n}$ have SVD $A=U\Sigma V^\top$. Define $\Sigma^+\in\mathbb{R}^{n\times m}$ by taking the transpose of $\Sigma$ and replacing each positive singular value $\sigma_i$ by $1/\sigma_i$ (zeros stay zeros). The **pseudoinverse** of $A$ is
> $$A^+=V\Sigma^+U^\top.$$

**Theorem 5.35 (Penrose properties).** For every matrix $A$,
$$AA^+A=A,\qquad A^+AA^+=A^+,\qquad (AA^+)^\top=AA^+,\qquad (A^+A)^\top=A^+A.$$
Moreover, $AA^+$ is the orthogonal projection onto $\operatorname{col}(A)$ and $A^+A$ is the orthogonal projection onto $\operatorname{row}(A)=\operatorname{col}(A^\top)$.

**Proof.** Substitute $A=U\Sigma V^\top$ and $A^+=V\Sigma^+U^\top$, using $U^\top U=I$, $V^\top V=I$:
$$AA^+A=U\Sigma V^\top V\Sigma^+U^\top U\Sigma V^\top=U(\Sigma\Sigma^+\Sigma)V^\top=U\Sigma V^\top=A,$$
because on the diagonal $\sigma_i(1/\sigma_i)\sigma_i=\sigma_i$ for $i\le r$, and zeros stay zero. Similarly $A^+AA^+=V(\Sigma^+\Sigma\Sigma^+)U^\top=V\Sigma^+U^\top=A^+$. For the symmetry,
$$AA^+=U(\Sigma\Sigma^+)U^\top,$$
where $\Sigma\Sigma^+\in\mathbb{R}^{m\times m}$ is diagonal with $1$ in positions $1,\dots,r$ and $0$ elsewhere, hence symmetric; conjugating by $U$ preserves symmetry. So $(AA^+)^\top=AA^+$. Likewise $A^+A=V(\Sigma^+\Sigma)V^\top$ is symmetric with $1$ in positions $1,\dots,r$.

The matrices $AA^+=U\operatorname{diag}(1,\dots,1,0,\dots,0)U^\top$ and $A^+A=V\operatorname{diag}(1,\dots,1,0,\dots,0)V^\top$ are orthogonal projections: they are symmetric, idempotent (check squaring the diagonal), their ranges are $\operatorname{span}(\mathbf{u}_1,\dots,\mathbf{u}_r)=\operatorname{col}(A)$ and $\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_r)=\operatorname{col}(A^\top)$ respectively (Theorem 5.25). $\square$

**Theorem 5.36 (Pseudoinverse for full column rank).** If $A\in\mathbb{R}^{m\times n}$ has linearly independent columns (so $r=n\le m$), then $A^\top A$ is invertible and
$$A^+=(A^\top A)^{-1}A^\top.$$

**Proof.** Let $A=U\Sigma V^\top$ with $\Sigma=[D;\ 0]$ where $D=\operatorname{diag}(\sigma_1,\dots,\sigma_n)$ is invertible (all $\sigma_i>0$ because $r=n$). Then
$$A^\top A=V\Sigma^\top\Sigma V^\top=V D^2V^\top,$$
which is invertible with inverse $V D^{-2}V^\top$ (since $VD^2V^\top\,VD^{-2}V^\top=I$). Now
$$(A^\top A)^{-1}A^\top=V D^{-2}V^\top\,V\Sigma^\top U^\top=V D^{-2}\Sigma^\top U^\top.$$
Since $\Sigma^\top=[D\;\ 0]$, $D^{-2}\Sigma^\top=[D^{-1}\;\ 0]=\Sigma^+$, so the product equals $V\Sigma^+U^\top=A^+$. $\square$

**Theorem 5.37 (Least squares via the pseudoinverse).** Let $A\in\mathbb{R}^{m\times n}$ and $\mathbf{b}\in\mathbb{R}^m$. The vector
$$\hat{\mathbf{x}}=A^+\mathbf{b}$$
satisfies $A^\top(A\hat{\mathbf{x}}-\mathbf{b})=\mathbf{0}$ (its residual is orthogonal to every column of $A$), and it is the unique smallest-norm minimizer of $\|A\mathbf{x}-\mathbf{b}\|^2$ among all minimizers (when $A$ has full column rank, it is simply the unique minimizer).

**Proof.** **Residual is orthogonal to the columns:**
$$A^\top\mathbf{b}-A^\top A A^+\mathbf{b}=A^\top(I-AA^+)\mathbf{b}.$$
With $A=U\Sigma V^\top$, $A^\top(I-AA^+)=V\Sigma^\top U^\top\,U(I-\Sigma\Sigma^+)U^\top=V\Sigma^\top(I-\Sigma\Sigma^+)U^\top$. Now $\Sigma^\top(I-\Sigma\Sigma^+)=0$: the diagonal entry in row $i\le r$ is $\sigma_i(1-1)=0$, and rows $i>r$ of $\Sigma^\top$ are zero. So the residual is orthogonal to the columns of $A$.

**Minimizer:** for any $\mathbf{x}\in\mathbb{R}^n$, write $A\mathbf{x}-\mathbf{b}=(A(\mathbf{x}-\hat{\mathbf{x}}))+(A\hat{\mathbf{x}}-\mathbf{b})$. The two terms are orthogonal (the second is orthogonal to every vector in $\operatorname{col}(A)$, which contains the first). By Pythagoras (Theorem 1.14),
$$\|A\mathbf{x}-\mathbf{b}\|^2=\|A(\mathbf{x}-\hat{\mathbf{x}})\|^2+\|A\hat{\mathbf{x}}-\mathbf{b}\|^2\ge\|A\hat{\mathbf{x}}-\mathbf{b}\|^2,$$
with equality iff $A(\mathbf{x}-\hat{\mathbf{x}})=\mathbf{0}$, i.e. $\mathbf{x}-\hat{\mathbf{x}}\in\operatorname{null}(A)=\operatorname{span}(\mathbf{v}_{r+1},\dots,\mathbf{v}_n)$ (Theorem 5.25).

**Smallest norm:** $\hat{\mathbf{x}}=A^+\mathbf{b}=V\Sigma^+U^\top\mathbf{b}$ is a combination of $\mathbf{v}_1,\dots,\mathbf{v}_r$, so it is orthogonal to $\operatorname{null}(A)$. Any other minimizer is $\hat{\mathbf{x}}+\mathbf{z}$ with $\mathbf{z}\in\operatorname{null}(A)$, and then $\|\hat{\mathbf{x}}+\mathbf{z}\|^2=\|\hat{\mathbf{x}}\|^2+\|\mathbf{z}\|^2\ge\|\hat{\mathbf{x}}\|^2$. $\square$

**Example 5.38.** Let $A=\begin{bmatrix}1&2\\2&4\end{bmatrix}$. From Worked example 5.27 (with $\sigma_1=5$, $\mathbf{u}_1=\mathbf{v}_1=\frac1{\sqrt5}(1,2)^\top$),
$$A^+=\frac1{\sigma_1}\mathbf{v}_1\mathbf{u}_1^\top=\frac15\cdot\frac15\begin{bmatrix}1\\2\end{bmatrix}\begin{bmatrix}1&2\end{bmatrix}=\frac1{25}\begin{bmatrix}1&2\\2&4\end{bmatrix}.$$
Check $AA^+A=A$: $AA^+=\frac15\begin{bmatrix}1&2\\2&4\end{bmatrix}=\frac15 A$, so $AA^+A=\frac15A^2=\frac15\cdot5A=A$. $\checkmark$

For a full-column-rank example, $A=\begin{bmatrix}1&0\\0&1\\1&1\end{bmatrix}$ gives
$$A^\top A=\begin{bmatrix}2&1\\1&2\end{bmatrix},\qquad (A^\top A)^{-1}=\frac13\begin{bmatrix}2&-1\\-1&2\end{bmatrix},$$
so $A^+=\frac13\begin{bmatrix}2&-1\\-1&2\end{bmatrix}\begin{bmatrix}1&0&1\\0&1&1\end{bmatrix}=\frac13\begin{bmatrix}2&-1&1\\-1&2&1\end{bmatrix}$. We will see this again as the least-squares solution in Section 6.4.

---

## 5.8 Common mistakes

1. **Using the zero vector as an eigenvector.** The definition requires $\mathbf{v}\neq\mathbf{0}$; eigenvalue $0$ means a nonzero vector in the nullspace, not the zero vector.
2. **Thinking every eigenvalue must be nonzero or every matrix has real eigenvalues.** Rotation by $90^\circ$ has no real eigenvalues; a matrix with eigenvalue $0$ is fine, it simply is not invertible.
3. **Confusing the roots of $\det(A-\lambda I)$ and $\det(\lambda I-A)$.** They are the same eigenvalues; the polynomials differ by a sign $(-1)^n$.
4. **Thinking one eigenvalue gives only one eigenvector.** An eigenspace can have dimension greater than $1$ (e.g. $I$ has eigenspace $\mathbb{R}^n$ for $\lambda=1$).
5. **Assuming every matrix is diagonalizable.** Repeated eigenvalues can come with too few independent eigenvectors (the shear $\begin{bmatrix}1&1\\0&1\end{bmatrix}$). Symmetric matrices are always safe (Spectral Theorem).
6. **Writing $A=Q\Lambda Q^{-1}$ with $Q$ orthogonal for a non-symmetric matrix.** For symmetric matrices you can choose $Q$ orthogonal; for general diagonalizable matrices $Q$ is merely invertible, and its columns must be normalized only if you want to (you cannot assume orthogonality).
7. **Trying to take the SVD of eigenvalues.** Singular values are the square roots of the eigenvalues of $A^\top A$, always $\ge0$; eigenvalues of $A$ itself can be negative or complex and do not exist for rectangular matrices.
8. **Forgetting to sort singular values.** By convention $\sigma_1\ge\sigma_2\ge\cdots$; the columns of $U$ and $V$ must be ordered to match.
9. **Mixing up the singular values of $A$ and $A^\top A$.** $\sigma_i(A)=\sqrt{\lambda_i(A^\top A)}$, not $\lambda_i(A^\top A)$.
10. **Saying $\|A\|_2=\sigma_1$ equals $\|A\|_F$.** In general $\|A\|_F=\sqrt{\sum_i\sigma_i^2}\ge\sigma_1=\|A\|_2$, with equality only when $A$ has rank $\le1$ (at most one nonzero singular value).
11. **Using $(A^\top A)^{-1}A^\top$ when $A$ does not have full column rank.** Then $A^\top A$ is singular. Use the SVD-based pseudoinverse $A^+=V\Sigma^+U^\top$ instead.
12. **Forgetting that rank-$k$ approximation allows rank $\le k$.** In Eckart–Young, the minimum is over all matrices of rank at most $k$; if rank$(A)<k$, then $A_k=A$ and the error is $0$.

---

## 5.9 Check yourself

**Problem 5.1.** Find all eigenvalues and eigenvectors of $A=\begin{bmatrix}2&0\\0&-3\end{bmatrix}$ and $B=\begin{bmatrix}2&-1\\-1&2\end{bmatrix}$.

**Problem 5.2.** Find the eigenvalues of $J=\begin{bmatrix}1&k\\0&1\end{bmatrix}$ and prove that $J$ is not diagonalizable when $k\neq0$.

**Problem 5.3.** Orthogonally diagonalize $A=\begin{bmatrix}3&1\\1&3\end{bmatrix}$: find $Q$ orthogonal and $\Lambda$ diagonal with $A=Q\Lambda Q^\top$, then compute $A^3$ using the decomposition.

**Problem 5.4.** Prove that if $A$ is real symmetric and $A^k=0$ for some integer $k\ge1$, then $A=0$.

**Problem 5.5.** For $A=\begin{bmatrix}2&1\\1&2\end{bmatrix}$, compute the Rayleigh quotient $R_A(\mathbf{x})$ at $\mathbf{x}=(1,0),(1,1),(1,-1)$ and check the Rayleigh–Ritz bounds with the eigenvalues you already know.

**Problem 5.6.** Find an SVD of $A=\begin{bmatrix}2&0\\0&-3\end{bmatrix}$.

**Problem 5.7.** Find an SVD of $A=\begin{bmatrix}1&2\\2&4\end{bmatrix}$. What is the best rank-$1$ approximation error in Frobenius norm?

**Problem 5.8.** A $4\times4$ matrix has singular values $6,3,2,0$. Compute $\|A\|_F$, $\|A\|_2$, the best rank-$2$ approximation error in Frobenius and spectral norm, and the fraction of $\|A\|_F^2$ captured by the best rank-$2$ approximation.

**Problem 5.9.** With $A=\begin{bmatrix}1&2\\2&4\end{bmatrix}$, compute $A^+$ and verify $AA^+A=A$ and $A^+AA^+=A^+$.

**Problem 5.10.** For $A=\begin{bmatrix}2&0\\0&1\end{bmatrix}$ and $\mathbf{b}_0=\frac1{\sqrt2}(1,1)^\top$, compute the power-method iterates $\mathbf{b}_k$ explicitly, find the limit, and compute $\lim_{k\to\infty}\mathbf{b}_k^\top A\mathbf{b}_k$.

**Problem 5.11.** Prove that $\operatorname{rank}(A)=\operatorname{rank}(A^\top A)$ for every real matrix $A$.

**Problem 5.12.** Prove that $A$ and $A^\top$ have the same singular values and the same eigenvalues (with multiplicities).

---

### Solutions

**Solution 5.1.** For $A$: $\det(A-\lambda I)=(2-\lambda)(-3-\lambda)=0$, so $\lambda=2,-3$. For $\lambda=2$: $(A-2I)=\begin{bmatrix}0&0\\0&-5\end{bmatrix}$ gives $y=0$, eigenspace $\operatorname{span}\{(1,0)^\top\}$. For $\lambda=-3$: $(A+3I)=\begin{bmatrix}5&0\\0&0\end{bmatrix}$ gives $x=0$, eigenspace $\operatorname{span}\{(0,1)^\top\}$.

For $B$: $\det(B-\lambda I)=(2-\lambda)^2-1=\lambda^2-4\lambda+3=(\lambda-1)(\lambda-3)$, so $\lambda=3,1$. For $\lambda=3$: $(B-3I)=\begin{bmatrix}-1&-1\\-1&-1\end{bmatrix}$ gives $x+y=0$, eigenspace $\operatorname{span}\{(1,-1)^\top\}$. For $\lambda=1$: $(B-I)=\begin{bmatrix}1&-1\\-1&1\end{bmatrix}$ gives $x=y$, eigenspace $\operatorname{span}\{(1,1)^\top\}$.

**Solution 5.2.** $J$ is upper triangular, so its only eigenvalue is $\lambda=1$ (diagonal entry). For $\lambda=1$, $(J-I)\mathbf{v}=\begin{bmatrix}0&k\\0&0\end{bmatrix}\begin{bmatrix}v_1\\v_2\end{bmatrix}=\begin{bmatrix}kv_2\\0\end{bmatrix}=\mathbf{0}$; since $k\neq0$, $v_2=0$. The eigenspace is $\operatorname{span}\{(1,0)^\top\}$, dimension $1$. A $2\times2$ diagonalizable matrix needs $2$ linearly independent eigenvectors (Theorem 5.12), so $J$ is not diagonalizable.

**Solution 5.3.** $\det(A-\lambda I)=(3-\lambda)^2-1=\lambda^2-6\lambda+8=(\lambda-2)(\lambda-4)$, so eigenvalues $4$ and $2$. For $\lambda=4$: $(A-4I)=\begin{bmatrix}-1&1\\1&-1\end{bmatrix}$ gives $\mathbf{q}_1=\frac1{\sqrt2}(1,1)^\top$. For $\lambda=2$: $(A-2I)=\begin{bmatrix}1&1\\1&1\end{bmatrix}$ gives $\mathbf{q}_2=\frac1{\sqrt2}(1,-1)^\top$. So
$$Q=\frac1{\sqrt2}\begin{bmatrix}1&1\\1&-1\end{bmatrix},\qquad \Lambda=\begin{bmatrix}4&0\\0&2\end{bmatrix}.$$
Then $A^3=Q\Lambda^3Q^\top=Q\operatorname{diag}(64,8)Q^\top=\frac12\begin{bmatrix}1&1\\1&-1\end{bmatrix}\begin{bmatrix}64&0\\0&8\end{bmatrix}\begin{bmatrix}1&1\\1&-1\end{bmatrix}=\begin{bmatrix}36&28\\28&36\end{bmatrix}$. Check directly: $A^2=[[10,6],[6,10]]$, $A^3=A^2A=[[36,28],[28,36]]$. $\checkmark$

**Solution 5.4.** By the Spectral Theorem, $A=Q\Lambda Q^\top$ with $Q$ orthogonal and $\Lambda=\operatorname{diag}(\lambda_1,\dots,\lambda_n)$ real. Then $0=A^k=Q\Lambda^kQ^\top$, so $\Lambda^k=Q^\top 0 Q=0$. Hence every diagonal entry satisfies $\lambda_i^k=0$, which forces $\lambda_i=0$ (over $\mathbb{R}$). Therefore $\Lambda=0$ and $A=Q0Q^\top=0$.

**Solution 5.5.** Eigenvalues of $A$: $(2-\lambda)^2-1=0\Rightarrow\lambda=1,3$, so bounds are $1\le R_A(\mathbf{x})\le3$.
- $\mathbf{x}=(1,0)$: $A\mathbf{x}=(2,1)$, $R=\frac{1\cdot2+0\cdot1}{1}=2$.
- $\mathbf{x}=(1,1)$: $A\mathbf{x}=(3,3)$, $R=\frac{1\cdot3+1\cdot3}{2}=3$ (the maximum, attained at the eigenvector for $3$).
- $\mathbf{x}=(1,-1)$: $A\mathbf{x}=(1,-1)$, $R=\frac{1+1}{2}=1$ (the minimum, at the eigenvector for $1$).
All lie in $[1,3]$. $\checkmark$

**Solution 5.6.** $A^\top A=\begin{bmatrix}2&0\\0&-3\end{bmatrix}\begin{bmatrix}2&0\\0&-3\end{bmatrix}=\begin{bmatrix}4&0\\0&9\end{bmatrix}$. Eigenvalues in decreasing order: $9$ with $\mathbf{v}_1=(0,1)^\top$, and $4$ with $\mathbf{v}_2=(1,0)^\top$. So $\sigma_1=3$, $\sigma_2=2$, $V=\begin{bmatrix}0&1\\1&0\end{bmatrix}$.
Next $\mathbf{u}_1=A\mathbf{v}_1/3=(0,-3)^\top/3=(0,-1)^\top$, $\mathbf{u}_2=A\mathbf{v}_2/2=(2,0)^\top/2=(1,0)^\top$. So
$$U=\begin{bmatrix}0&1\\-1&0\end{bmatrix},\qquad \Sigma=\begin{bmatrix}3&0\\0&2\end{bmatrix},\qquad V=\begin{bmatrix}0&1\\1&0\end{bmatrix}.$$
Check: $U\Sigma V^\top=\begin{bmatrix}0&2\\-3&0\end{bmatrix}\begin{bmatrix}0&1\\1&0\end{bmatrix}=\begin{bmatrix}2&0\\0&-3\end{bmatrix}=A$. $\checkmark$

**Solution 5.7.** $A^\top A=\begin{bmatrix}1&2\\2&4\end{bmatrix}\begin{bmatrix}1&2\\2&4\end{bmatrix}=\begin{bmatrix}5&10\\10&20\end{bmatrix}$. This matrix has trace $25$ and determinant $0$, so eigenvalues $25$ and $0$. Unit eigenvectors: for $25$, solve $(A^\top A-25I)=\begin{bmatrix}-20&10\\10&-20\end{bmatrix}$, giving $\mathbf{v}_1=\frac1{\sqrt5}(1,2)^\top$; for $0$, $\mathbf{v}_2=\frac1{\sqrt5}(2,-1)^\top$. So $\sigma_1=5$, $\sigma_2=0$ and $V=\frac1{\sqrt5}\begin{bmatrix}1&2\\2&-1\end{bmatrix}$. Then $\mathbf{u}_1=A\mathbf{v}_1/5=\frac1{\sqrt5}(1,2)^\top$; take $\mathbf{u}_2=\frac1{\sqrt5}(2,-1)^\top$ orthogonal. Thus $A=5\mathbf{u}_1\mathbf{v}_1^\top=\frac15\cdot5\begin{bmatrix}1&2\\2&4\end{bmatrix}=A$. Since $A$ already has rank $1$, the best rank-$1$ approximation is $A$ itself, with error $0$.

**Solution 5.8.** $\|A\|_F=\sqrt{6^2+3^2+2^2+0^2}=\sqrt{49}=7$. $\|A\|_2=\sigma_1=6$. Best rank-$2$ approximation keeps $\sigma_1,\sigma_2$ and discards $\sigma_3=2,\sigma_4=0$: Frobenius error $\sqrt{2^2+0^2}=2$; spectral error $\sigma_3=2$. Captured fraction of squared Frobenius norm: $(36+9)/49=45/49\approx0.9184$.

**Solution 5.9.** From Solution 5.7, $A$ has one nonzero singular value $\sigma_1=5$ with $\mathbf{u}_1=\mathbf{v}_1=\frac1{\sqrt5}(1,2)^\top$. So
$$A^+=\frac1{5}\mathbf{v}_1\mathbf{u}_1^\top=\frac15\cdot\frac15\begin{bmatrix}1\\2\end{bmatrix}\begin{bmatrix}1&2\end{bmatrix}=\frac1{25}\begin{bmatrix}1&2\\2&4\end{bmatrix}.$$
Then $AA^+=\frac1{25}A^2=\frac1{25}\cdot5A=\frac15A$. Hence $AA^+A=\frac15A^2=A$. Also $A^+A=\frac15A$, so $A^+AA^+=\frac15 A A^+=\frac15\cdot\frac15A=\frac1{25}A=A^+$. $\checkmark$

**Solution 5.10.** $A^k=\begin{bmatrix}2^k&0\\0&1\end{bmatrix}$, so $A^k\mathbf{b}_0=\frac1{\sqrt2}(2^k,1)^\top$, whose norm is $\frac1{\sqrt2}\sqrt{4^k+1}$. Normalizing:
$$\mathbf{b}_k=\frac{1}{\sqrt{4^k+1}}\begin{bmatrix}2^k\\1\end{bmatrix}\to\begin{bmatrix}1\\0\end{bmatrix}=\mathbf{e}_1=\mathbf{q}_1.$$
Rayleigh quotient:
$$\mathbf{b}_k^\top A\mathbf{b}_k=\frac{2\cdot4^k+1}{4^k+1}\to2=\lambda_1.$$
The dominant eigenvalue is $2$, with eigenvector $\mathbf{e}_1$, as the power method predicts (with component $c_1=1/\sqrt2\neq0$).

**Solution 5.11.** Let $A=U\Sigma V^\top$ be an SVD. Then $A^\top A=V\Sigma^\top U^\top U\Sigma V^\top=V(\Sigma^\top\Sigma)V^\top$. The diagonal matrix $\Sigma^\top\Sigma$ has entries $\sigma_i^2$ on the diagonal (for $i\le\min(m,n)$). Therefore the rank of $A^\top A$ (number of independent columns) equals the number of positive $\sigma_i^2$, which is the number $r$ of positive singular values. By Theorem 5.25(1), $r=\operatorname{rank}(A)$. (Alternatively: $\operatorname{null}(A^\top A)=\operatorname{null}(A)$ since $A^\top A\mathbf{x}=0\Rightarrow\|A\mathbf{x}\|^2=\mathbf{x}^\top A^\top A\mathbf{x}=0\Rightarrow A\mathbf{x}=0$, and conversely; then rank–nullity gives the equality.)

**Solution 5.12.** If $A=U\Sigma V^\top$ is an SVD, then $A^\top=V\Sigma^\top U^\top$, which is an SVD of $A^\top$ with the same diagonal singular values (just swapping the roles of $U$ and $V$). So the singular values coincide. For eigenvalues, use $\det(A^\top-\lambda I)=\det((A-\lambda I)^\top)=\det(A-\lambda I)$ (Theorem 4.17), so the characteristic polynomials are identical, hence the eigenvalues (and their multiplicities) are the same.

---

## Chapter 5 recap

- **Eigenpair:** $A\mathbf{v}=\lambda\mathbf{v}$, $\mathbf{v}\neq\mathbf{0}$; eigenvalues solve $\det(A-\lambda I)=0$; eigenspace $E_\lambda=\operatorname{null}(A-\lambda I)$; triangular matrices have eigenvalues on the diagonal.
- Eigenvectors for **distinct** eigenvalues are independent (Theorem 5.8).
- **Diagonalization:** $A=Q\Lambda Q^{-1}$ iff $n$ independent eigenvectors; then $A^k=Q\Lambda^kQ^{-1}$.
- **Trace and determinant:** if $A$ has $n$ real eigenvalues counted with multiplicity, $\operatorname{tr}A=\sum\lambda_i$, $\det A=\prod\lambda_i$ (Theorem 5.9).
- **Spectral Theorem:** real symmetric $A$ has an orthonormal eigenbasis and real eigenvalues: $A=Q\Lambda Q^\top$ (Theorem 5.18). Rayleigh quotient lies between $\lambda_{\min}$ and $\lambda_{\max}$ (Theorem 5.19).
- **SVD:** every $A\in\mathbb{R}^{m\times n}$ factors as $A=U\Sigma V^\top$, $\sigma_i=\sqrt{\lambda_i(A^\top A)}\ge0$; rank $=$ number of positive $\sigma_i$; columns of $U$ span $\operatorname{col}(A)$, kernels from $V$ (Theorems 5.24–5.25).
- **Norms:** $\|A\|_F^2=\sum\sigma_i^2$, $\|A\|_2=\sigma_1$ (Lemma 5.29).
- **Eckart–Young:** truncation $A_k=\sum_{i\le k}\sigma_i\mathbf{u}_i\mathbf{v}_i^\top$ is the best rank-$k$ approximation; errors $\sqrt{\sum_{i>k}\sigma_i^2}$ (Frobenius) and $\sigma_{k+1}$ (spectral) (Theorems 5.32–5.33).
- **Pseudoinverse:** $A^+=V\Sigma^+U^\top$; gives least-squares solution $\hat{\mathbf{x}}=A^+\mathbf{b}$; $A^+=(A^\top A)^{-1}A^\top$ when $A$ has full column rank (Theorems 5.35–5.37).

**Next:** Chapter 6 turns the SVD and the Spectral Theorem into **orthogonal projections**, **least squares**, and **PCA**.

