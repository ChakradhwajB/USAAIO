# Formula Sheet — USAAIO Round 1 Mathematics

Use this sheet for rapid review after working through the chapters. Every formula here was proved in the book; if you forget one, reconstruct it from the one-line idea given in parentheses.

---

## 1. Preliminaries (Chapters 0–1)

- **Sets:** $A\cup B$, $A\cap B$, $A^c$, $A\setminus B$; De Morgan: $(A\cup B)^c=A^c\cap B^c$, $(A\cap B)^c=A^c\cup B^c$.
- **Summation:** $\sum_{i=1}^n 1=n$; $\sum_{i=1}^n i=\frac{n(n+1)}2$; $\sum_{i=1}^n i^2=\frac{n(n+1)(2n+1)}6$; geometric series $\sum_{k=0}^{n-1}r^k=\frac{1-r^n}{1-r}$ ($r\neq1$), $\sum_{k=0}^\infty r^k=\frac1{1-r}$ ($|r|<1$).
- **Binomial theorem:** $(a+b)^n=\sum_{k=0}^n\binom nk a^kb^{n-k}$, $\binom nk=\frac{n!}{k!(n-k)!}$; $\binom nk=\binom n{n-k}$; Pascal $\binom nk=\binom{n-1}{k-1}+\binom{n-1}k$; $\sum_k\binom nk=2^n$.
- **Trig:** $\sin^2\theta+\cos^2\theta=1$; $\sin(\alpha\pm\beta)$, $\cos(\alpha\pm\beta)$; $\sin2\theta=2\sin\theta\cos\theta$, $\cos2\theta=\cos^2\theta-\sin^2\theta$; limits $\lim_{\theta\to0}\frac{\sin\theta}\theta=1$, $\lim_{\theta\to0}\frac{\cos\theta-1}\theta=0$ (radians!).
- **Exponential/log:** $e^{a+b}=e^ae^b$, $\ln(xy)=\ln x+\ln y$, $\ln(x^r)=r\ln x$; $\lim_{h\to0}\frac{e^h-1}{h}=1$; exponential series $\sum_{k=0}^\infty x^k/k!=e^x$.
- **MVT (Ch 0):** if $f$ continuous on $[a,b]$, differentiable on $(a,b)$, then $\exists c\in(a,b)$ with $f'(c)=\frac{f(b)-f(a)}{b-a}$.
- **Vectors:** $\mathbf{u}\cdot\mathbf{v}=\sum_i u_iv_i=\|\mathbf{u}\|\|\mathbf{v}\|\cos\theta$; $\|\mathbf{u}\|=\sqrt{\mathbf{u}\cdot\mathbf{u}}$; **Cauchy–Schwarz** $|\mathbf{u}\cdot\mathbf{v}|\le\|\mathbf{u}\|\|\mathbf{v}\|$; **triangle inequality** $\|\mathbf{u}+\mathbf{v}\|\le\|\mathbf{u}\|+\|\mathbf{v}\|$.
- **Projection of $\mathbf{v}$ onto nonzero $\mathbf{a}$:** $\operatorname{proj}_{\mathbf{a}}\mathbf{v}=\frac{\mathbf{v}\cdot\mathbf{a}}{\mathbf{a}\cdot\mathbf{a}}\mathbf{a}$.
- **Lines/planes:** line $\mathbf{x}=\mathbf{p}+t\mathbf{d}$; plane in $\mathbb{R}^3$: $\mathbf{n}\cdot(\mathbf{x}-\mathbf{p})=0$.

---

## 2. Vector spaces, basis, rank (Chapter 2)

- **Vector space:** nonempty set closed under addition and scalar multiplication (contains $\mathbf{0}$); **subspace:** subset closed under these (or span of vectors).
- **Linear independence:** $\sum c_i\mathbf{v}_i=\mathbf{0}\Rightarrow c_i=0$ all $i$.
- **Span:** all linear combinations. **Basis:** independent spanning set; every vector has a unique coordinate representation.
- **Dimension** $\dim V$ = size of any basis (all bases have the same size; Steinitz exchange).
- **Rank–nullity:** for $A\in\mathbb{R}^{m\times n}$,
  $$\dim\operatorname{col}(A)+\dim\operatorname{null}(A)=n,\qquad \operatorname{rank}(A)=\dim\operatorname{col}(A)=\dim\operatorname{row}(A).$$
- **Fundamental theorem of linear maps:** $\operatorname{rank}(A)+\dim\ker(A)=n$.
- **Orthogonal complement:** $W^\perp=\{\mathbf{x}:\mathbf{x}\cdot\mathbf{w}=0\ \forall\mathbf{w}\in W\}$; $V=W\oplus W^\perp$ for subspaces of $\mathbb{R}^n$; $(W^\perp)^\perp=W$; $\operatorname{null}(A^\top)=(\operatorname{col}A)^\perp$.
- **Orthonormal set:** $\mathbf{q}_i\cdot\mathbf{q}_j=\delta_{ij}$. Coordinates in an orthonormal basis: $c_i=\mathbf{q}_i\cdot\mathbf{v}$.
- **Gram–Schmidt:** given independent $\mathbf{v}_1,\dots,\mathbf{v}_k$:
  $$\mathbf{u}_1=\mathbf{v}_1,\quad \mathbf{q}_1=\frac{\mathbf{u}_1}{\|\mathbf{u}_1\|};$$
  $$\mathbf{u}_j=\mathbf{v}_j-\sum_{i=1}^{j-1}(\mathbf{v}_j\cdot\mathbf{q}_i)\mathbf{q}_i,\quad \mathbf{q}_j=\frac{\mathbf{u}_j}{\|\mathbf{u}_j\|}.$$
- **QR:** $A=QR$ with $Q$ orthonormal columns, $R$ upper triangular; for full column rank, $R$ invertible with positive diagonal (choice of signs).
- **Least squares normal equations preview:** $A^\top A\hat{\mathbf{x}}=A^\top\mathbf{b}$; if columns independent, $\hat{\mathbf{x}}=(A^\top A)^{-1}A^\top\mathbf{b}$.

---

## 3. Matrices and transformations (Chapters 3–4)

- **Matrix multiplication:** $(AB)_{ij}=\sum_k A_{ik}B_{kj}$ = row $i$ of $A$ dotted with column $j$ of $B$; $A(BC)=(AB)C$ but generally $AB\neq BA$.
- **Transpose:** $(A^\top)^\top=A$, $(AB)^\top=B^\top A^\top$, $(A^\top)^{-1}=(A^{-1})^\top$.
- **Trace:** $\operatorname{tr}(A)=\sum_i a_{ii}$; $\operatorname{tr}(AB)=\operatorname{tr}(BA)$; $\operatorname{tr}(A^\top A)=\sum_{ij}a_{ij}^2=\|A\|_F^2$.
- **Linear map:** $T(\mathbf{x})=A\mathbf{x}$; **affine map:** $\mathbf{x}\mapsto A\mathbf{x}+\mathbf{b}$.
- **Homogeneous coordinates in 2D/3D:** $\tilde{\mathbf{x}}=(\mathbf{x},1)^\top$; affine map becomes
  $$\begin{bmatrix}A&\mathbf{b}\\\mathbf{0}^\top&1\end{bmatrix}\begin{bmatrix}\mathbf{x}\\1\end{bmatrix}=\begin{bmatrix}A\mathbf{x}+\mathbf{b}\\1\end{bmatrix}.$$
- **Inverse:** $A^{-1}$ exists iff $\det A\neq0$ iff columns independent iff $\ker A=\{\mathbf{0}\}$. For $2\times2$:
  $$\begin{bmatrix}a&b\\c&d\end{bmatrix}^{-1}=\frac1{ad-bc}\begin{bmatrix}d&-b\\-c&a\end{bmatrix}.$$
- **Determinant properties:** $\det(AB)=\det A\det B$, $\det A^\top=\det A$, $\det A^{-1}=1/\det A$, $\det(cA)=c^n\det A$; row swap flips sign; row addition preserves; triangular/diagonal determinant = product of diagonal entries. $A$ singular iff $\det A=0$.
- **Cofactor/Laplace:** $\det A=\sum_j(-1)^{i+j}a_{ij}M_{ij}$ along row $i$; $A^{-1}=\frac1{\det A}\operatorname{adj}(A)$.
- **Gaussian elimination / LU:** $PA=LU$ (partial pivoting) or $A=LU$ when no row swaps needed; solve $Ly=Pb$, $Ux=y$.
- **Orthogonal matrix:** $Q^\top Q=I$, so $Q^{-1}=Q^\top$ and $\|Q\mathbf{x}\|=\|\mathbf{x}\|$; $\det Q=\pm1$; columns are orthonormal.
- **Symmetric positive definite (PD):** $A=A^\top$ and $\mathbf{x}^\top A\mathbf{x}>0$ for all $\mathbf{x}\neq\mathbf{0}$; equivalent to all eigenvalues $>0$; $2\times2$: $a>0$ and $ac-b^2>0$. **PSD:** $\mathbf{x}^\top A\mathbf{x}\ge0$ all $\mathbf{x}$; eigenvalues $\ge0$; $A^\top A$ is always PSD.

---

## 4. Eigenvalues, SVD, PCA (Chapters 5–6)

- **Eigenpair:** $A\mathbf{v}=\lambda\mathbf{v}$, $\mathbf{v}\neq\mathbf{0}$; eigenvalues solve $\det(A-\lambda I)=0$; $\sum\lambda_i=\operatorname{tr}A$, $\prod\lambda_i=\det A$.
- **Diagonalization:** $A=PDP^{-1}$ with columns of $P$ eigenvectors, $D$ eigenvalues; $A^k=PD^kP^{-1}$.
- **Spectral theorem:** symmetric $A=Q\Lambda Q^\top$, $Q$ orthogonal, $\lambda_i$ real. **Rayleigh–Ritz:** $\lambda_{\min}\|\mathbf{x}\|^2\le\mathbf{x}^\top A\mathbf{x}\le\lambda_{\max}\|\mathbf{x}\|^2$.
- **SVD:** any $A=U\Sigma V^\top$ with $U,V$ orthogonal, $\Sigma$ diagonal with singular values $\sigma_1\ge\cdots\ge\sigma_r>0$; $\sigma_i=\sqrt{\lambda_i(A^\top A)}$; $\operatorname{rank}A=r$.
- **Best rank-$k$ approximation (Eckart–Young):**
  $$A_k=\sum_{i=1}^k\sigma_i\mathbf{u}_i\mathbf{v}_i^\top;$$
  spectral error $\|A-A_k\|_2=\sigma_{k+1}$; Frobenius error $\|A-A_k\|_F=\sqrt{\sum_{i>k}\sigma_i^2}$.
- **Pseudoinverse:** $A^+=V\Sigma^+U^\top$ (reciprocals of nonzero singular values, zeros elsewhere); solves least squares with minimum norm when columns dependent; full column rank: $A^+=(A^\top A)^{-1}A^\top$.
- **Norms:** $\|A\|_F=\sqrt{\sum a_{ij}^2}=\sqrt{\operatorname{tr}(A^\top A)}$; $\|A\|_2=\sigma_{\max}(A)$.
- **Orthogonal projection onto $W$:** with orthonormal basis matrix $Q$, $P=QQ^\top$; with basis $A$ (full column rank), $P=A(A^\top A)^{-1}A^\top$. Properties $P^\top=P=P^2$, $\operatorname{range}(P)=W$, $\ker(P)=W^\perp$, residual $\mathbf{x}-P\mathbf{x}\perp W$.
- **Least squares:** $\min_{\mathbf{x}}\|A\mathbf{x}-\mathbf{b}\|^2$: normal equations $A^\top A\hat{\mathbf{x}}=A^\top\mathbf{b}$; fitted $\hat{\mathbf{b}}=P\mathbf{b}$; residual $\mathbf{b}-\hat{\mathbf{b}}\perp\operatorname{col}(A)$.
- **PCA (data matrix $X\in\mathbb{R}^{N\times d}$, centered $X_c=X-\mathbf{1}_N\mu^\top$):** sample covariance $S=\frac1{N-1}X_c^\top X_c$; principal directions are eigenvectors of $S$; variance along unit $\mathbf{w}$ is $\mathbf{w}^\top S\mathbf{w}$; max is $\lambda_1$ (top eigenvector); top-$k$ reconstruction error $(N-1)\sum_{i>k}\lambda_i$. Via SVD $X_c=U\Sigma V^\top$: directions $V$, $\lambda_i=\sigma_i^2/(N-1)$, scores $X_cV$.

---

## 5. Single- and multivariable calculus (Chapters 7–8)

- **Derivative:** $f'(a)=\lim_{h\to0}\frac{f(a+h)-f(a)}h$; differentiable $\Rightarrow$ continuous. Tangent line $y=f(a)+f'(a)(x-a)$; linear approx $f(a+h)=f(a)+f'(a)h+o(h)$.
- **Rules:** $(c)'=0$, $(x^n)'=nx^{n-1}$, $(e^x)'=e^x$, $(a^x)'=(\ln a)a^x$, $(\ln|x|)'=1/x$ ($x\neq0$), $(\sin x)'=\cos x$, $(\cos x)'=-\sin x$;
  $$(fg)'=f'g+fg',\qquad (f/g)'=\frac{f'g-fg'}{g^2},\qquad \frac d{dx}f(g(x))=f'(g(x))g'(x).$$
- **Second-order Taylor (Lagrange):** $f(a+h)=f(a)+f'(a)h+\frac12f''(c)h^2$ for some $c$ between $a$ and $a+h$; quadratic approximation when $f''$ continuous: $f(a+h)=f(a)+f'(a)h+\frac12f''(a)h^2+o(h^2)$.
- **1D optimization:** interior extremum $\Rightarrow f'=0$; first derivative sign change test; second derivative test ($f'(a)=0$: $f''(a)>0$ local min, $f''(a)<0$ local max, $f''(a)=0$ inconclusive); global extrema on $[a,b]$: check critical points and endpoints.
- **Partial derivative:** differentiate in $x_i$ holding others fixed; **gradient** $\nabla f=(\partial_1f,\dots,\partial_nf)^\top$; **Clairaut:** continuous mixed partials commute, so Hessian symmetric.
- **Directional derivative:** $D_{\mathbf{u}}f(a)=\nabla f(a)\cdot\mathbf{u}$ for unit $\mathbf{u}$ (if differentiable); max $=\|\nabla f\|$ at $\mathbf{u}=\nabla f/\|\nabla f\|$ (steepest ascent); min at $-\nabla f$ (steepest descent); $\nabla f\perp$ level sets.
- **Differentiability:** $f(a+h)=f(a)+\nabla f(a)\cdot h+\varepsilon(h)\|h\|$, $\varepsilon\to0$; continuous partials $\Rightarrow$ differentiability; partials existing alone does not imply differentiability.
- **Jacobian:** $\mathbf{J}_F$ has entries $\partial F_i/\partial x_j$; **chain rule:** $\mathbf{J}_{F\circ G}(x)=\mathbf{J}_F(G(x))\mathbf{J}_G(x)$; gradient form $\nabla_x(L\circ G)=\mathbf{J}_G^\top\nabla L$.
- **Scalar chain rule:** $\frac d{dt}f(x_1(t),\dots,x_n(t))=\sum_i f_{x_i}x_i'$; similarly for partials wrt $s,t$.
- **Hessian:** $H_f=\mathbf{J}_{\nabla f}$, entries $f_{x_ix_j}$; **second-order Taylor:** $f(a+h)=f(a)+\nabla f(a)\cdot h+\frac12h^\top H_f(a+t h)h$ for some $t\in(0,1)$; if $H$ continuous, $+o(\|h\|^2)$ with $H_f(a)$.
- **Second-order test:** at critical point $\nabla f(a)=0$: $H_f(a)$ PD $\Rightarrow$ strict local min; ND $\Rightarrow$ strict local max; indefinite $\Rightarrow$ saddle; singular/semidefinite $\Rightarrow$ inconclusive. $2\times2$: $H=\begin{bmatrix}a&b\\b&c\end{bmatrix}$ PD iff $a>0,ac-b^2>0$; indefinite iff $ac-b^2<0$.
- **Matrix calculus identities:**
  $$\nabla_x(a^\top x)=a,\quad \nabla_x(x^\top x)=2x,\quad \nabla_x(x^\top Ax)=(A+A^\top)x,$$
  $$\nabla_x\|Ax-b\|^2=2A^\top(Ax-b),\qquad \nabla_x\left(\tfrac12\|Ax-b\|^2\right)=A^\top(Ax-b).$$
  Trace: $\nabla_X\operatorname{tr}(A^\top X)=A$, $\nabla_X\operatorname{tr}(X^\top X)=2X$, $\nabla_X\operatorname{tr}(AXB)=A^\top B^\top$, $\nabla_X\operatorname{tr}(X^\top AX)=(A+A^\top)X$.
- **Softmax/cross-entropy:** $p=\operatorname{softmax}(z)$, $p_i=e^{z_i}/\sum_j e^{z_j}$; $\nabla_z\log\sum_j e^{z_j}=p$; $\mathbf{J}_p=\operatorname{diag}(p)-pp^\top$; for $L=-\sum_i y_i\ln p_i$, $\nabla_zL=p-y$ (one-hot class $k$: $p-e_k$).
- **Linear layer backprop:** $z=Wx+b$, $g=\nabla_zL$: $\nabla_WL=gx^\top$, $\nabla_bL=g$, $\nabla_xL=W^\top g$. Batch: $Z=XW^\top+\mathbf{1}b^\top$, $G=\nabla_ZL$: $\nabla_WL=G^\top X$, $\nabla_bL=G^\top\mathbf{1}$, $\nabla_XL=GW$.
- **Sigmoid:** $\sigma(z)=1/(1+e^{-z})$, $\sigma'(z)=\sigma(z)(1-\sigma(z))$.

---

## 6. Probability and Bayes (Chapter 9)

- **Axioms:** $\mathbb{P}(A)\ge0$, $\mathbb{P}(\Omega)=1$, countable additivity for disjoint events. Consequences: $\mathbb{P}(\varnothing)=0$, $\mathbb{P}(A^c)=1-\mathbb{P}(A)$, $A\subseteq B\Rightarrow\mathbb{P}(A)\le\mathbb{P}(B)$, $\mathbb{P}(A\cup B)=\mathbb{P}(A)+\mathbb{P}(B)-\mathbb{P}(A\cap B)$, union bound $\mathbb{P}(\cup_iA_i)\le\sum_i\mathbb{P}(A_i)$.
- **Uniform finite model:** $\mathbb{P}(A)=|A|/|\Omega|$.
- **Conditional probability:** $\mathbb{P}(A\mid B)=\frac{\mathbb{P}(A\cap B)}{\mathbb{P}(B)}$ ($\mathbb{P}(B)>0$); multiplication rule $\mathbb{P}(A\cap B)=\mathbb{P}(A\mid B)\mathbb{P}(B)$; chain rule.
- **Total probability:** for a partition $B_1,\dots,B_n$: $\mathbb{P}(A)=\sum_i\mathbb{P}(A\mid B_i)\mathbb{P}(B_i)$.
- **Independence:** $\mathbb{P}(A\cap B)=\mathbb{P}(A)\mathbb{P}(B)$; equivalently $\mathbb{P}(A\mid B)=\mathbb{P}(A)$ if $\mathbb{P}(B)>0$; complements preserve independence; disjoint with positive probability $\neq$ independent; pairwise independence $\neq$ mutual independence; conditional independence: $\mathbb{P}(A\cap B\mid C)=\mathbb{P}(A\mid C)\mathbb{P}(B\mid C)$.
- **Bayes:** $\mathbb{P}(A\mid B)=\frac{\mathbb{P}(B\mid A)\mathbb{P}(A)}{\mathbb{P}(B)}$; partition version $\mathbb{P}(A_j\mid B)=\frac{\mathbb{P}(B\mid A_j)\mathbb{P}(A_j)}{\sum_i\mathbb{P}(B\mid A_i)\mathbb{P}(A_i)}$; odds form $\frac{\mathbb{P}(A\mid B)}{\mathbb{P}(A^c\mid B)}=\frac{\mathbb{P}(A)}{\mathbb{P}(A^c)}\cdot\frac{\mathbb{P}(B\mid A)}{\mathbb{P}(B\mid A^c)}$.

---

## 7. Random variables, expectation, distributions, MLE (Chapter 10)

- **Discrete RV:** pmf $p(x)=\mathbb{P}(X=x)$, $p\ge0$, $\sum_xp(x)=1$. **Continuous RV:** pdf $f\ge0$, $\int_{-\infty}^\infty f=1$, $\mathbb{P}(a<X\le b)=\int_a^b f$; $\mathbb{P}(X=x)=0$; $F'(x)=f(x)$ where continuous; $F(x)=\mathbb{P}(X\le x)$, $F$ nondecreasing, right-continuous, limits $0,1$, $\mathbb{P}(a<X\le b)=F(b)-F(a)$.
- **Expectation:** $\mathbb{E}[X]=\sum_x xp(x)$ or $\int xf(x)dx$; linearity $\mathbb{E}[aX+bY]=a\mathbb{E}[X]+b\mathbb{E}[Y]$ (always); **LOTUS:** $\mathbb{E}[g(X)]=\sum g(x)p(x)$ or $\int g(x)f(x)dx$; $\mathbb{E}[\mathbf{1}_A]=\mathbb{P}(A)$; $\mathbb{E}[\sum_i\mathbf{1}_{A_i}]=\sum_i\mathbb{P}(A_i)$.
- **Variance:** $\operatorname{Var}(X)=\mathbb{E}[(X-\mathbb{E}X)^2]=\mathbb{E}[X^2]-(\mathbb{E}X)^2$; $\operatorname{Var}(aX+b)=a^2\operatorname{Var}(X)$; $\sigma=\sqrt{\operatorname{Var}}$.
- **Joint/covariance:** $\operatorname{Cov}(X,Y)=\mathbb{E}[(X-\mathbb{E}X)(Y-\mathbb{E}Y)]=\mathbb{E}[XY]-\mathbb{E}X\mathbb{E}Y$; independent $\Rightarrow\operatorname{Cov}=0$ (converse false); $\operatorname{Cov}(aX+b,cY+d)=ac\operatorname{Cov}(X,Y)$; $\operatorname{Var}(X+Y)=\operatorname{Var}X+\operatorname{Var}Y+2\operatorname{Cov}(X,Y)$; independent sum: variances add; $\operatorname{Var}(\bar X)=\sigma^2/n$ for iid.
- **Correlation:** $\rho=\frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y}\in[-1,1]$; $|\rho|=1$ iff $Y=aX+b$ a.s.; $\rho=0$: uncorrelated.
- **CDF/PDF integration tools:** $\int e^{-x^2/2}dx=\sqrt{2\pi}$; $\int_0^\infty x^2e^{-x^2/2}dx=\sqrt{\pi/2}$.
- **Distributions table:**

| Distribution | pmf/pdf | Mean | Variance |
|---|---|---|---|
| Bernoulli($p$) | $\mathbb{P}(1)=p,\ \mathbb{P}(0)=1-p$ | $p$ | $p(1-p)$ |
| Binomial($n,p$) | $\binom nk p^k(1-p)^{n-k}$ | $np$ | $np(1-p)$ |
| Poisson($\lambda$) | $e^{-\lambda}\lambda^k/k!$ | $\lambda$ | $\lambda$ |
| Uniform($a,b$) | $1/(b-a)$ on $[a,b]$ | $(a+b)/2$ | $(b-a)^2/12$ |
| Exponential($\lambda$) | $\lambda e^{-\lambda x}$, $x\ge0$ | $1/\lambda$ | $1/\lambda^2$ |
| Gaussian($\mu,\sigma^2$) | $\frac1{\sqrt{2\pi}\sigma}e^{-(x-\mu)^2/(2\sigma^2)}$ | $\mu$ | $\sigma^2$ |

- **Exponential:** $F(x)=1-e^{-\lambda x}$; memoryless $\mathbb{P}(X>s+t\mid X>s)=\mathbb{P}(X>t)$. **Gaussian:** standardization $Z=(X-\mu)/\sigma\sim\mathcal N(0,1)$; 68–95–99.7 rule approx.
- **Poisson limit:** Binomial$(n,\lambda/n)\to$ Poisson($\lambda$) as $n\to\infty$ (fixed $k$).
- **MLE:** $L(\theta)=\prod_if_\theta(x_i)$, $\ell=\ln L=\sum_i\ln f_\theta(x_i)$, maximize $\ell$.
  - Bernoulli($p$): $\hat p=k/n$.
  - Poisson($\lambda$): $\hat\lambda=\bar x$; Exponential($\lambda$): $\hat\lambda=1/\bar x$.
  - Gaussian($\mu,\sigma^2$): $\hat\mu=\bar x$, $\hat\sigma^2=\frac1n\sum_i(x_i-\bar x)^2$ (divide by $n$, not $n-1$).
  - Uniform$(0,\theta)$: $\hat\theta=\max_i x_i$.
  - Negative log-likelihood links: Gaussian noise $\leftrightarrow$ squared error; categorical/softmax $\leftrightarrow$ cross-entropy; Bernoulli $\leftrightarrow$ logistic loss.

---

## 8. Concentration inequalities (Chapter 11)

- **Markov:** $X\ge0$, $a>0$: $\mathbb{P}(X\ge a)\le\mathbb{E}[X]/a$.
- **Chebyshev:** $\mathbb{P}(|X-\mu|\ge\varepsilon)\le\sigma^2/\varepsilon^2$; equivalently $\mathbb{P}(|X-\mu|\ge k\sigma)\le1/k^2$.
- **WLLN:** iid mean $\mu$, variance $\sigma^2$: $\mathbb{P}(|\bar X_n-\mu|\ge\varepsilon)\le\frac{\sigma^2}{n\varepsilon^2}\to0$.
- **MGF:** $M_X(t)=\mathbb{E}[e^{tX}]$; independent: $M_{X+Y}=M_XM_Y$; $M_{X+c}(t)=e^{ct}M_X(t)$; $M_{aX}(t)=M_X(at)$.
- **Chernoff:** for $t>0$, $\mathbb{P}(X\ge a)\le e^{-ta}M_X(t)$; for $t<0$, $\mathbb{P}(X\le a)\le e^{-ta}M_X(t)$; for $a>0,t>0$: $\mathbb{P}(|X|\ge a)\le e^{-ta}(M_X(t)+M_X(-t))$.
- **Hoeffding's lemma:** if $\mathbb{E}[X]=0$ and $a\le X\le b$, then for all $t$,
  $$\mathbb{E}[e^{tX}]\le\exp\!\left(\frac{t^2(b-a)^2}{8}\right).$$
- **Hoeffding's inequality:** independent $X_i\in[a_i,b_i]$, $S_n=\sum_i(X_i-\mathbb{E}X_i)$, $L^2=\sum_i(b_i-a_i)^2$:
  $$\mathbb{P}(S_n\ge\varepsilon)\le e^{-2\varepsilon^2/L^2},\qquad \mathbb{P}(|S_n|\ge\varepsilon)\le2e^{-2\varepsilon^2/L^2}.$$
  For iid $X_i\in[a,b]$ with mean $\mu$ and sample mean $\bar X$:
  $$\mathbb{P}(|\bar X-\mu|\ge\varepsilon)\le2\exp\!\left(-\frac{2n\varepsilon^2}{(b-a)^2}\right);$$
  Bernoulli($p$) (width $1$): $\mathbb{P}(|\bar X-p|\ge\varepsilon)\le2e^{-2n\varepsilon^2}$.
- **Generalization bound (finite $M$ hypotheses, loss in $[0,1]$):**
  $$\mathbb{P}(\exists h\in\mathcal H:|\widehat R_n(h)-R(h)|\ge\varepsilon)\le2Me^{-2n\varepsilon^2};$$
  with probability $\ge1-\delta$, all $h$ satisfy $|\widehat R_n-R|\le\sqrt{\frac{\ln(2M/\delta)}{2n}}$.

---

## 9. Convexity and gradient descent (Chapter 12)

- **Convex set:** $(1-\theta)x+\theta y\in C$ for all $x,y\in C$, $\theta\in[0,1]$. Balls, halfspaces, subspaces, intersections are convex.
- **Convex function:** $f((1-\theta)x+\theta y)\le(1-\theta)f(x)+\theta f(y)$.
  - First-order: differentiable $f$ convex $\iff f(y)\ge f(x)+\nabla f(x)^\top(y-x)$ for all $x,y$.
  - Second-order: $f$ convex $\iff H_f(x)\succeq0$ for all $x$ in open convex domain (twice differentiable).
  - Sums, nonnegative multiples, maxima, affine compositions preserve convexity; $e^x$ convex; $-\ln x$ convex on $x>0$.
- **Jensen:** $f(\mathbb{E}X)\le\mathbb{E}[f(X)]$ for convex $f$; e.g. $\mathbb{E}[X^2]\ge(\mathbb{E}X)^2$.
- **Optimality:** for convex $f$ on convex $C$: local min $\Rightarrow$ global; strict convexity $\Rightarrow$ unique. Unconstrained: $\nabla f(x^*)=0$. Constrained: $\nabla f(x^*)^\top(y-x^*)\ge0$ for all $y\in C$.
- **Gradient descent:** $x_{k+1}=x_k-\eta\nabla f(x_k)$.
  - **$L$-smooth:** $\|\nabla f(x)-\nabla f(y)\|\le L\|x-y\|$; descent lemma $f(y)\le f(x)+\nabla f(x)^\top(y-x)+\frac L2\|y-x\|^2$.
  - One step: $f(x_{k+1})\le f(x_k)-\eta(1-\frac{L\eta}{2})\|g_k\|^2$; for $0<\eta\le1/L$: $\le f(x_k)-\frac\eta2\|g_k\|^2$; with $\eta=1/L$: $\le f(x_k)-\frac1{2L}\|g_k\|^2$.
  - Convex $L$-smooth, $\eta=1/L$: $f(x_T)-f(x^*)\le\frac{L\|x_0-x^*\|^2}{2T}$.
  - Nonconvex smooth bounded below: $\min_{k<T}\|g_k\|^2\le\frac{2L(f(x_0)-f_{\inf})}{T}$.
  - Quadratic $f=\frac12x^\top Ax-b^\top x$, $0<m=\lambda_{\min}\le\lambda_{\max}=L$, $\kappa=L/m$, $\eta=1/L$: $\|x_k-x^*\|^2\le(1-1/\kappa)^{2k}\|x_0-x^*\|^2$ and $f(x_k)-f^*\le\frac L2(1-1/\kappa)^{2k}\|x_0-x^*\|^2$.

---

## 10. Duality and KKT (Chapter 13)

- **Problem:** $\min f(x)$ s.t. $g_i(x)\le0$ ($i=1,\dots,m$), $h_j(x)=0$ ($j=1,\dots,p$). Convex if $f,g_i$ convex, $h_j$ affine.
- **Lagrangian:** $L(x,\lambda,\mu)=f(x)+\sum_i\lambda_i g_i(x)+\sum_j\mu_jh_j(x)$, $\lambda_i\ge0$, $\mu_j\in\mathbb{R}$.
- **Dual function:** $q(\lambda,\mu)=\inf_xL(x,\lambda,\mu)$ (concave); dual problem $\max_{\lambda\ge0,\mu}q(\lambda,\mu)$, optimal value $d^*$.
- **Weak duality:** $q(\lambda,\mu)\le f(x)$ for any feasible $x$ and $\lambda\ge0$; hence $d^*\le p^*$. Gap $=p^*-d^*\ge0$.
- **Supporting hyperplane:** a point outside a closed convex set is strictly separated from it; boundary points have supporting hyperplanes.
- **Slater:** $\exists\bar x$ with $g_i(\bar x)<0$ for all $i$ and $h_j(\bar x)=0$ for all $j$.
- **Strong duality:** convex problem + Slater + finite $p^*$ $\Rightarrow d^*=p^*$. Proof via value set $C=\{(u,v,t):\exists x,\ g(x)\le u,h(x)=v,f(x)\le t\}$, supporting hyperplane at $(0,0,p^*)$ with normal $(\lambda^0,\mu^0,\nu^0)$; unboundedness gives $\lambda^0\le0,\nu^0\le0$; Slater gives $\nu^0<0$; set $\lambda^*=\lambda^0/\nu^0\ge0$, $\mu^*=\mu^0/\nu^0$, then $L(x,\lambda^*,\mu^*)\ge p^*$ all $x$ and $q(\lambda^*,\mu^*)=p^*$.
- **KKT conditions:**
  1. primal feasibility: $g_i(x^*)\le0$, $h_j(x^*)=0$;
  2. dual feasibility: $\lambda_i^*\ge0$;
  3. complementary slackness: $\lambda_i^*g_i(x^*)=0$ all $i$;
  4. stationarity: $\nabla f(x^*)+\sum_i\lambda_i^*\nabla g_i(x^*)+\sum_j\mu_j^*\nabla h_j(x^*)=0$.
- **KKT sufficiency:** convex problem + KKT $\Rightarrow$ global optimum and dual optimum (no Slater needed).
- **KKT necessity:** convex + Slater + $x^*$ optimal $\Rightarrow$ $\exists\lambda^*\ge0,\mu^*$ satisfying KKT. Without Slater, KKT can fail (e.g., $\min x$ s.t. $x^2\le0$).
- **SVM dual:** hard-margin primal $\min_{w,b}\frac12\|w\|^2$ s.t. $y_i(w^\top x_i+b)\ge1$; dual
  $$\max_{\alpha\ge0}\ \sum_i\alpha_i-\frac12\left\|\sum_i\alpha_i y_i x_i\right\|^2\quad\text{s.t.}\quad\sum_i\alpha_i y_i=0;$$
  $w=\sum_i\alpha_i y_i x_i$; support vectors have $\alpha_i>0$ and $y_i(w^\top x_i+b)=1$. Soft-margin: $0\le\alpha_i\le C$.
- **Equality-constrained least squares:** $\min\frac12\|Ax-b\|^2$ s.t. $c^\top x=d$: $x^*=(A^\top A)^{-1}A^\top b-\mu^*(A^\top A)^{-1}c$, $\mu^*=\frac{c^\top(A^\top A)^{-1}A^\top b-d}{c^\top(A^\top A)^{-1}c}$.
- **LP duality:** $\min c^\top x$ s.t. $Ax=b,x\ge0$ dual to $\max b^\top y$ s.t. $A^\top y\le c$; weak duality $c^\top x\ge b^\top y$ for feasible $x,y$.

---

## Quick exam checklist

- Probabilities in $[0,1]$; variances $\ge0$; correlation in $[-1,1]$.
- $\operatorname{rank}+\operatorname{nullity}=n$; trace = sum of eigenvalues; determinant = product.
- Gradient has the same shape as the variable; Hessian is symmetric; PSD Hessian on convex domain $\Rightarrow$ convex.
- Check primal feasibility, $\lambda\ge0$, and complementary slackness for KKT.
- In Hoeffding, check width $(b-a)^2$, factor $2$ for two-sided, and $n$ in the exponent.
- In Bayes, condition on the evidence: $\mathbb{P}(A\mid B)=\mathbb{P}(A\cap B)/\mathbb{P}(B)$.
- In Gaussian MLE divide by $n$, not $n-1$; in uniform MLE the estimate is the maximum observation.
