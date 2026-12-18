# Chapter 14 — Round 1 Training Arena

**What this chapter is for.** This is your final training ground for **USAAIO Round 1**. It contains a full-length, timed mock exam covering every topic in this book, complete worked solutions, a scoring guide, an error-log template, and a one-page exam-day strategy. The exact format and rules of Round 1 are set by the official organizers each year, so always check the official USAAIO site before the exam; this mock is designed to train the mathematical foundations and problem-solving speed that Round 1 rewards.

**How to use this chapter.**

1. **Do not read the solutions first.** Tear out (or cover) the answer key and solutions sections.
2. Set a timer for **75 minutes** and complete all 25 questions in one sitting, on paper, without notes. Treat it as the real exam: no peeking at the formula sheet.
3. Grade yourself with the answer key, record every mistake in the error log (Section 14.5), and classify each error as **concept**, **algebra**, **careless reading**, or **time**.
4. Re-study the corresponding chapter for each concept error. Redo the questions you missed **two days later** from scratch, without looking at the solutions.
5. Repeat with a fresh sheet of paper one week later. Target: **20/25 or higher**, with no repeated error types.

**Suggested timing.** Each question is designed to take 2–4 minutes; some are quick 1-minute checks, and a few require a short computation or proof. Do a first pass answering everything you can in about 50 minutes, mark anything uncertain, then use the remaining 25 minutes to revisit marked questions and check arithmetic. Never let one problem eat more than 5 minutes on the first pass.

---

## 14.1 Mock exam (25 questions, 75 minutes)

**Instructions.** Answer all questions. Show brief working on scratch paper. Unless stated otherwise, all vectors are columns, matrices are real, and $\|x\|$ is the Euclidean norm. Use $e\approx2.718$, $\ln 2\approx0.693$, $\ln 10\approx2.303$ when a numerical approximation is needed; exact answers are preferred where possible.

---

**Question 1 (2 marks).** Let
$$V=\{(x,y,z)\in\mathbb{R}^3:\ x+2y-z=0,\quad 2x+4y-2z=0\}.$$
Find $\dim V$ and give a basis of $V$.

**Question 2 (3 marks).** Let
$$\mathbf{u}_1=\frac1{\sqrt2}\begin{bmatrix}1\\1\\0\end{bmatrix},\qquad \mathbf{u}_2=\frac1{\sqrt6}\begin{bmatrix}1\\-1\\2\end{bmatrix}.$$
Verify that $\{\mathbf{u}_1,\mathbf{u}_2\}$ is orthonormal, and compute the orthogonal projection of $\mathbf{v}=(1,0,0)^\top$ onto $W=\operatorname{span}\{\mathbf{u}_1,\mathbf{u}_2\}$.

**Question 3 (3 marks).** Let
$$A=\begin{bmatrix}1&2&3\\4&5&6\\7&8&9\end{bmatrix}.$$
Find $\operatorname{rank}(A)$ and a basis of $\operatorname{null}(A)$.

**Question 4 (3 marks).** Let $A=\begin{bmatrix}2&1\\1&2\end{bmatrix}$. Compute $A^5$.

**Question 5 (2 marks).** Let
$$B=\begin{bmatrix}1&1\\0&1\\1&0\end{bmatrix}.$$
Find the singular values of $B$ and $\operatorname{rank}(B)$.

**Question 6 (3 marks).** A 2D affine transformation rotates points $90^\circ$ counterclockwise about the origin, then translates by $(1,2)$. Write its $3\times3$ homogeneous matrix $T$, and compute the image of $(1,0)$.

**Question 7 (3 marks).** Let $A=\begin{bmatrix}2&1\\1&3\end{bmatrix}$. Solve $A\mathbf{x}=\begin{bmatrix}4\\7\end{bmatrix}$ and compute $\det(A^{-1})$.

**Question 8 (3 marks).** Let $A=\begin{bmatrix}1&2\\0&1\end{bmatrix}$, $\mathbf{b}=\begin{bmatrix}1\\0\end{bmatrix}$, and $f(\mathbf{x})=\frac12\|A\mathbf{x}-\mathbf{b}\|^2$. Compute $\nabla f(\mathbf{0})$ and the Hessian $H_f(\mathbf{x})$.

**Question 9 (3 marks).** Find and classify all critical points of
$$f(x,y)=x^2+y^2+xy-3x-3y,$$
and find the minimum value.

**Question 10 (3 marks).** Use Lagrange multipliers (or KKT with an equality constraint) to minimize $x^2+y^2$ subject to $x+2y=5$. State the minimizer, the minimum value, and the multiplier.

**Question 11 (3 marks).** Let $z=x^2y+y^2$, where $x=t$ and $y=t^2$. Compute $\frac{dz}{dt}$ at $t=1$ using the chain rule.

**Question 12 (3 marks).** Use the linear and quadratic approximations of $(1+x)^{1/2}$ at $x=0$ to estimate $\sqrt{1.02}$. Give both estimates and the error of the quadratic estimate (true value $\approx1.00995049$).

**Question 13 (4 marks).** A continuous random variable $X$ has pdf $f(x)=cx$ for $0\le x\le2$ and $f(x)=0$ otherwise. Find $c$, $\mathbb{E}[X]$, and $\operatorname{Var}(X)$.

**Question 14 (3 marks).** A disease has prevalence $5\%$. A test has sensitivity $90\%$ and specificity $90\%$. A randomly chosen person tests positive. Find the probability they have the disease.

**Question 15 (3 marks).** Roll two fair dice. Given that at least one die shows a $6$, what is the probability that the sum is at least $10$?

**Question 16 (3 marks).** Let $X\sim\operatorname{Binomial}(50,0.2)$. Compute $\mathbb{E}[X]$, $\operatorname{Var}(X)$, and the Chebyshev upper bound on $\mathbb{P}(|X-10|\ge10)$.

**Question 17 (3 marks).** Let $X_1,\dots,X_{400}$ be iid random variables with values in $[0,10]$ and mean $\mu$, and let $\bar X$ be their average. Use Hoeffding's inequality to bound $\mathbb{P}(|\bar X-\mu|\ge2)$.

**Question 18 (2 marks).** A random variable has variance $25$. Using Chebyshev's inequality, find the smallest sample size $n$ such that the average of $n$ iid copies satisfies $\mathbb{P}(|\bar X_n-\mu|\ge1)\le0.05$.

**Question 19 (3 marks).** Data $1,3,5,7$ are modeled as iid $\mathcal{N}(\mu,\sigma^2)$. Compute the maximum likelihood estimates $\hat\mu$ and $\hat\sigma^2$.

**Question 20 (3 marks).** Let $X,Y$ have $\operatorname{Var}(X)=2$, $\operatorname{Var}(Y)=3$, and $\operatorname{Cov}(X,Y)=1$. Compute $\operatorname{Var}(2X-Y)$ and the correlation $\rho_{X,Y}$.

**Question 21 (3 marks).** Find and classify all critical points of
$$f(x,y)=x^3-3x+y^2.$$

**Question 22 (3 marks).** Let $f(\mathbf{x})=\frac12\big(2x_1^2+8x_2^2\big)$ and run one gradient descent step from $\mathbf{x}_0=(4,8)$ with step size $\eta=1/L$, where $L=8$. Compute $\mathbf{x}_1$ and compare $f(\mathbf{x}_1)$ with $f(\mathbf{x}_0)$.

**Question 23 (3 marks).** Solve by KKT:
$$\min_{x,y}\ x^2+y^2\quad\text{subject to}\quad x+y\ge1.$$
State the minimizer, the multiplier, and the optimal value.

**Question 24 (3 marks).** Let $A=\begin{bmatrix}3&0\\0&2\end{bmatrix}$. What are the singular values of $A$? Find the best rank-$1$ approximation $A_1$ in the spectral norm and in the Frobenius norm, and give the corresponding errors.

**Question 25 (5 marks, proof).** Let $A\in\mathbb{R}^{m\times n}$ have orthonormal columns, so $A^\top A=I_n$. Let $W=\operatorname{col}(A)$ and $P=AA^\top$. Prove that $P$ is the orthogonal projection onto $W$, and that for every $\mathbf{x}\in\mathbb{R}^m$,
$$\|\mathbf{x}\|^2=\|P\mathbf{x}\|^2+\|\mathbf{x}-P\mathbf{x}\|^2.$$

---

## 14.2 Answer key

| Q | Answer | Q | Answer |
|---|---|---|---|
| 1 | $\dim V=2$; basis $\{(1,0,1)^\top,(0,1,2)^\top\}$ | 14 | $9/28\approx0.3214$ |
| 2 | orthonormal; $\operatorname{proj}_W(\mathbf{v})=(\tfrac23,\tfrac13,\tfrac13)^\top$ | 15 | $5/11$ |
| 3 | $\operatorname{rank}=2$; null basis $\{(1,-2,1)^\top\}$ | 16 | $\mathbb{E}[X]=10$, $\operatorname{Var}(X)=8$, bound $0.08$ |
| 4 | $\begin{bmatrix}122&121\\121&122\end{bmatrix}$ | 17 | $2e^{-32}\approx2.53\times10^{-14}$ |
| 5 | $\sigma_1=\sqrt3$, $\sigma_2=1$, rank $2$ | 18 | $n=500$ |
| 6 | $T=\begin{bmatrix}0&-1&1\\1&0&2\\0&0&1\end{bmatrix}$; image $(1,3)$ | 19 | $\hat\mu=4$, $\hat\sigma^2=5$ |
| 7 | $\mathbf{x}=(1,2)^\top$; $\det(A^{-1})=1/5$ | 20 | $\operatorname{Var}(2X-Y)=7$; $\rho=1/\sqrt6\approx0.408$ |
| 8 | $\nabla f(\mathbf{0})=(-1,-2)^\top$; $H_f=\begin{bmatrix}1&2\\2&5\end{bmatrix}$ | 21 | $(1,0)$ local min ($-2$); $(-1,0)$ saddle ($2$) |
| 9 | $(1,1)$, local min, value $-3$ | 22 | $\mathbf{x}_1=(3,0)^\top$; $f$ drops $272\to9$ |
| 10 | $(1,2)$, min $5$, multiplier $\lambda=-2$ | 23 | $(\tfrac12,\tfrac12)$, $\lambda=1$, value $\tfrac12$ |
| 11 | $8$ | 24 | $3,2$; $A_1=\operatorname{diag}(3,0)$; errors $2,2$ |
| 12 | linear $1.01$; quadratic $1.00995$; error $\approx5\times10^{-7}$ | 25 | proof in solutions |

---

## 14.3 Full solutions

**Solution 1.** The second equation is $2$ times the first: $2x+4y-2z=2(x+2y-z)=0$, so it adds no restriction. The solution set is the plane $z=x+2y$, which can be parametrized by $x,y$:
$$(x,y,z)=(x,y,x+2y)=x(1,0,1)+y(0,1,2).$$
The vectors $(1,0,1)$ and $(0,1,2)$ are linearly independent (neither is a multiple of the other), and they span $V$. Hence $\dim V=2$ with basis $\{(1,0,1)^\top,(0,1,2)^\top\}$.

**Solution 2.** Check norms and orthogonality:
$$\|\mathbf{u}_1\|^2=\frac{1^2+1^2+0^2}{2}=1,\qquad \|\mathbf{u}_2\|^2=\frac{1^2+(-1)^2+2^2}{6}=1,$$
$$\mathbf{u}_1\cdot\mathbf{u}_2=\frac{1\cdot1+1\cdot(-1)+0\cdot2}{\sqrt{12}}=0.$$
Since they are orthonormal, the projection is
$$\operatorname{proj}_W(\mathbf{v})=(\mathbf{v}\cdot\mathbf{u}_1)\mathbf{u}_1+(\mathbf{v}\cdot\mathbf{u}_2)\mathbf{u}_2=\frac1{\sqrt2}\mathbf{u}_1+\frac1{\sqrt6}\mathbf{u}_2$$
$$=\frac12\begin{bmatrix}1\\1\\0\end{bmatrix}+\frac16\begin{bmatrix}1\\-1\\2\end{bmatrix}=\begin{bmatrix}1/2+1/6\\1/2-1/6\\1/3\end{bmatrix}=\begin{bmatrix}2/3\\1/3\\1/3\end{bmatrix}.$$
Check residual $(1/3,-1/3,-1/3)$ is orthogonal to both $\mathbf{u}_1$ and $\mathbf{u}_2$.

**Solution 3.** Row reduction:
$$A=\begin{bmatrix}1&2&3\\4&5&6\\7&8&9\end{bmatrix}\xrightarrow{R_2-4R_1,\ R_3-7R_1}\begin{bmatrix}1&2&3\\0&-3&-6\\0&-6&-12\end{bmatrix}\xrightarrow{R_3-2R_2}\begin{bmatrix}1&2&3\\0&-3&-6\\0&0&0\end{bmatrix}.$$
There are two pivots (columns 1 and 2), so $\operatorname{rank}(A)=2$. Nullspace: from row 2, $-3y-6z=0\Rightarrow y=-2z$; from row 1, $x+2y+3z=0\Rightarrow x-4z+3z=0\Rightarrow x=z$. So $(x,y,z)=z(1,-2,1)$; a basis of $\operatorname{null}(A)$ is $\{(1,-2,1)^\top\}$. (Check: row 3 $=2$ row 2 $-$ row 1, matching rank $2$.)

**Solution 4.** $A$ has eigenvalues $3$ (eigenvector $(1,1)^\top$) and $1$ (eigenvector $(1,-1)^\top$), with orthogonal eigenbasis. Hence
$$A^5=\frac{3^5}{2}\begin{bmatrix}1&1\\1&1\end{bmatrix}+\frac{1^5}{2}\begin{bmatrix}1&-1\\-1&1\end{bmatrix}=\frac{243}{2}\begin{bmatrix}1&1\\1&1\end{bmatrix}+\frac12\begin{bmatrix}1&-1\\-1&1\end{bmatrix}=\begin{bmatrix}122&121\\121&122\end{bmatrix}.$$
(Alternatively compute $A^2=\begin{bmatrix}5&4\\4&5\end{bmatrix}$ and repeat.)

**Solution 5.** Compute
$$B^\top B=\begin{bmatrix}1&0&1\\1&1&0\end{bmatrix}\begin{bmatrix}1&1\\0&1\\1&0\end{bmatrix}=\begin{bmatrix}2&1\\1&2\end{bmatrix}.$$
This $2\times2$ matrix has eigenvalues $3$ and $1$ (trace $4$, determinant $3$). Singular values are square roots: $\sigma_1=\sqrt3$, $\sigma_2=1$. Both are positive, so $\operatorname{rank}(B)=2$.

**Solution 6.** Rotation by $90^\circ$ counterclockwise: $(x,y)\mapsto(-y,x)$, matrix $R=\begin{bmatrix}0&-1\\1&0\end{bmatrix}$. Translation by $(1,2)$. Homogeneous coordinates:
$$T=\begin{bmatrix}R&\mathbf{t}\\ \mathbf{0}^\top&1\end{bmatrix}=\begin{bmatrix}0&-1&1\\1&0&2\\0&0&1\end{bmatrix}.$$
Apply to $\mathbf{p}=(1,0,1)^\top$:
$$T\mathbf{p}=\begin{bmatrix}0\cdot1-1\cdot0+1\cdot1\\1\cdot1+0\cdot0+2\cdot1\\1\end{bmatrix}=\begin{bmatrix}1\\3\\1\end{bmatrix}.$$
So the image is $(1,3)$. Check: rotating $(1,0)$ gives $(0,1)$, then adding $(1,2)$ gives $(1,3)$.

**Solution 7.** $\det A=2\cdot3-1\cdot1=5$, so
$$A^{-1}=\frac15\begin{bmatrix}3&-1\\-1&2\end{bmatrix}.$$
Then
$$\mathbf{x}=A^{-1}\begin{bmatrix}4\\7\end{bmatrix}=\frac15\begin{bmatrix}12-7\\-4+14\end{bmatrix}=\frac15\begin{bmatrix}5\\10\end{bmatrix}=\begin{bmatrix}1\\2\end{bmatrix}.$$
Check: $2(1)+2=4$ and $1+3(2)=7$. Since $\det(A^{-1})=1/\det A=1/5$.

**Solution 8.** By Theorem 8.24(4), $\nabla f(\mathbf{x})=A^\top(A\mathbf{x}-\mathbf{b})$. At $\mathbf{x}=\mathbf{0}$:
$$A^\top(-\mathbf{b})=\begin{bmatrix}1&0\\2&1\end{bmatrix}\begin{bmatrix}-1\\0\end{bmatrix}=\begin{bmatrix}-1\\-2\end{bmatrix}.$$
The Hessian is $H_f=A^\top A=\begin{bmatrix}1&2\\2&5\end{bmatrix}$, constant in $\mathbf{x}$.

**Solution 9.** $\nabla f=(2x+y-3,\ x+2y-3)$. Setting both components to zero and subtracting gives $x-y=0$, so $x=y$. Then $3x-3=0\Rightarrow x=y=1$: the only critical point is $(1,1)$. Hessian
$$H_f=\begin{bmatrix}2&1\\1&2\end{bmatrix},\qquad a=2>0,\ ac-b^2=4-1=3>0,$$
so $H_f$ is positive definite; by Theorem 8.21, $(1,1)$ is a strict local (and global, by convexity) minimum. Value: $f(1,1)=1+1+1-3-3=-3$.

**Solution 10.** Let $h(x,y)=x+2y-5=0$ with multiplier $\lambda$ and $L=x^2+y^2+\lambda(x+2y-5)$. Stationarity:
$$2x+\lambda=0,\qquad 2y+2\lambda=0\ \Longrightarrow\ x=-\frac\lambda2,\quad y=-\lambda.$$
Constraint: $-\frac\lambda2+2(-\lambda)=5\Rightarrow -\frac{5\lambda}{2}=5\Rightarrow\lambda=-2$. Thus $x=1,y=2$. Minimum value $1^2+2^2=5$. Check geometrically: $(1,2)$ lies on $x+2y=5$ and is parallel to the normal $(1,2)$ from the origin, so it is the closest point on the line. (If you write the constraint as $5-x-2y\le0$ with $\lambda_{\text{ineq}}\ge0$, the multiplier is $+2$; the sign depends on the constraint convention.)

**Solution 11.** With $x=t$, $y=t^2$, at $t=1$ we have $x=1,y=1,x'=1,y'=2t=2$. Here $f_x=2xy=2$, $f_y=x^2+2y=3$. Chain rule:
$$\frac{dz}{dt}=f_x x'+f_y y'=(2)(1)+(3)(2)=8.$$
Check directly: $z=t^2\cdot t^2+(t^2)^2=2t^4$, so $dz/dt=8t^3=8$ at $t=1$.

**Solution 12.** For $(1+x)^r$ with $r=1/2$; derivatives at $0$: $f(0)=1$, $f'(0)=r=1/2$, $f''(0)=r(r-1)=-1/4$.
- Linear: $1+\frac12(0.02)=1.01$.
- Quadratic: $1+\frac12(0.02)+\frac12(-\frac14)(0.02)^2=1.01-\frac{(0.0004)}{8}=1.01-0.00005=1.00995$.
True value $\approx1.00995049$, so the quadratic error is about $4.9\times10^{-7}$ (much smaller than the linear error $\approx4.95\times10^{-5}$).

**Solution 13.** Normalization: $\int_0^2 cx\,dx=c[x^2/2]_0^2=2c=1$, so $c=1/2$ (pdf $f(x)=x/2$ on $[0,2]$). Then
$$\mathbb{E}[X]=\int_0^2 x\cdot\frac x2\,dx=\left[\frac{x^3}{6}\right]_0^2=\frac86=\frac43,$$
$$\mathbb{E}[X^2]=\int_0^2 x^2\cdot\frac x2\,dx=\left[\frac{x^4}{8}\right]_0^2=\frac{16}{8}=2.$$
Thus $\operatorname{Var}(X)=2-(4/3)^2=2-16/9=2/9$.

**Solution 14.** Let $D$ = disease, $+$ = positive test. Given $\mathbb{P}(D)=0.05$, $\mathbb{P}(+|D)=0.90$, $\mathbb{P}(+|D^c)=0.10$. Bayes:
$$\mathbb{P}(D\mid +)=\frac{0.05\cdot0.90}{0.05\cdot0.90+0.95\cdot0.10}=\frac{0.045}{0.045+0.095}=\frac{0.045}{0.14}=\frac{9}{28}\approx0.3214.$$
(Natural frequencies: out of $1000$ people, $50$ sick with $45$ positives; $950$ healthy with $95$ false positives; $45/140=9/28$.)

**Solution 15.** Given at least one $6$, the conditional sample space consists of the $11$ ordered pairs with at least one $6$ (all $36$ pairs minus $5^2=25$ with no $6$). Among these, sum $\ge10$ occurs for $(4,6),(5,6),(6,4),(6,5),(6,6)$: $5$ pairs. Probability $5/11$.

**Solution 16.** For $X\sim\operatorname{Binomial}(n,p)$, $\mathbb{E}[X]=np=50(0.2)=10$ and $\operatorname{Var}(X)=np(1-p)=50(0.2)(0.8)=8$. Chebyshev with $\varepsilon=10$:
$$\mathbb{P}(|X-10|\ge10)\le\frac{8}{10^2}=0.08.$$
(This bound is valid, though the actual probability is smaller.)

**Solution 17.** Each $X_i$ lies in an interval of width $b-a=10$; they are independent with $n=400$ and $\varepsilon=2$. By Hoeffding's inequality for the sample mean (Corollary 11.12):
$$\mathbb{P}(|\bar X-\mu|\ge2)\le2\exp\!\left(-\frac{2n\varepsilon^2}{(b-a)^2}\right)=2\exp\!\left(-\frac{2(400)(4)}{100}\right)=2e^{-32}\approx2.53\times10^{-14}.$$
(One-sided bounds would drop the factor $2$.)

**Solution 18.** Chebyshev for the sample mean: $\mathbb{P}(|\bar X_n-\mu|\ge1)\le\frac{\sigma^2}{n\cdot1^2}=\frac{25}{n}$. Require $\frac{25}{n}\le0.05\Rightarrow n\ge\frac{25}{0.05}=500$. So $n=500$ is the smallest sufficient sample size by this bound.

**Solution 19.** $\bar x=(1+3+5+7)/4=16/4=4$. The MLE for a Gaussian (Example 10.57) is
$$\hat\mu=\bar x=4,\qquad \hat\sigma^2=\frac1n\sum_{i=1}^n(x_i-\bar x)^2.$$
Deviations: $-3,-1,1,3$; squares: $9,1,1,9$; sum $20$. Thus $\hat\sigma^2=20/4=5$. (Note: dividing by $n=4$, not $n-1$; the unbiased estimator would give $20/3$.)

**Solution 20.** Using $\operatorname{Var}(aX+bY)=a^2\operatorname{Var}(X)+b^2\operatorname{Var}(Y)+2ab\operatorname{Cov}(X,Y)$ with $a=2,b=-1$:
$$\operatorname{Var}(2X-Y)=4(2)+1(3)+2(2)(-1)(1)=8+3-4=7.$$
Correlation:
$$\rho_{X,Y}=\frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y}=\frac{1}{\sqrt2\sqrt3}=\frac1{\sqrt6}\approx0.408.$$

**Solution 21.** $\nabla f=(3x^2-3,\ 2y)$, so critical points satisfy $x=\pm1$, $y=0$: $(1,0)$ and $(-1,0)$. Hessian $H_f=\operatorname{diag}(6x,2)$.
- At $(1,0)$: $H=\operatorname{diag}(6,2)$, positive definite $\Rightarrow$ strict local minimum. It is not a global minimum: along the $x$-axis, $f(x,0)=x^3-3x\to-\infty$ as $x\to-\infty$. Value $f(1,0)=1-3=-2$.
- At $(-1,0)$: $H=\operatorname{diag}(-6,2)$, indefinite $\Rightarrow$ saddle point, value $f(-1,0)=-1+3=2$.

**Solution 22.** Here $A=\operatorname{diag}(2,8)$, $L=\lambda_{\max}(A)=8$, $\eta=1/8$, and $\nabla f(\mathbf{x})=A\mathbf{x}=(2x_1,8x_2)$. At $\mathbf{x}_0=(4,8)$: $\nabla f=(8,64)$, so
$$\mathbf{x}_1=\begin{bmatrix}4\\8\end{bmatrix}-\frac18\begin{bmatrix}8\\64\end{bmatrix}=\begin{bmatrix}4\\8\end{bmatrix}-\begin{bmatrix}1\\8\end{bmatrix}=\begin{bmatrix}3\\0\end{bmatrix}.$$
Values: $f(\mathbf{x}_0)=\frac12(2\cdot16+8\cdot64)=\frac12(32+512)=272$; $f(\mathbf{x}_1)=\frac12(2\cdot9+0)=9$. The objective decreases sharply.

**Solution 23.** Constraint $g(x,y)=1-x-y\le0$, multiplier $\lambda\ge0$; $L=x^2+y^2+\lambda(1-x-y)$. Stationarity:
$$2x-\lambda=0,\quad 2y-\lambda=0\ \Longrightarrow\ x=y=\frac\lambda2.$$
Feasibility: $1-\lambda\le0\Rightarrow\lambda\ge1$. Complementary slackness: $\lambda(1-\lambda)=0$. Since $\lambda\ge1$, $\lambda=1$ and $x=y=1/2$. Optimal value $\frac14+\frac14=\frac12$. Dual check: $q(\lambda)=\inf_{x,y}L=\lambda-\lambda^2/2$ (at $x=y=\lambda/2$), maximized at $\lambda=1$ with value $1/2=q(1)=p^*$; Slater holds (e.g. $(1,1)$ gives $g=-1<0$) and the problem is convex.

**Solution 24.** $A=\operatorname{diag}(3,2)$ is symmetric positive definite, so its singular values are its eigenvalues: $\sigma_1=3$, $\sigma_2=2$. The best rank-$1$ approximation is obtained by keeping the largest singular value:
$$A_1=\operatorname{diag}(3,0).$$
By Eckart–Young, the spectral-norm error is $\sigma_2=2$, and the Frobenius-norm error is $\sqrt{\sigma_2^2}=2$ (since only one singular value is dropped).

**Solution 25.** (i) **Symmetry:** $P^\top=(AA^\top)^\top=AA^\top=P$.

(ii) **Idempotence:** $P^2=AA^\top AA^\top=A(A^\top A)A^\top=AI_nA^\top=AA^\top=P$, using $A^\top A=I_n$.

(iii) **Range:** For any $\mathbf{y}\in\mathbb{R}^n$, $P(A\mathbf{y})=A(A^\top A)\mathbf{y}=A\mathbf{y}$, so $\operatorname{range}(P)\subseteq W=\operatorname{col}(A)$. Conversely, if $\mathbf{x}\in W$, then $\mathbf{x}=A\mathbf{y}$ for some $\mathbf{y}$, so $P\mathbf{x}=\mathbf{x}\in\operatorname{range}(P)$. Hence $\operatorname{range}(P)=W$.

(iv) **Orthogonality (kernel):** If $P\mathbf{x}=0$, multiply on the left by $A^\top$: $0=A^\top P\mathbf{x}=A^\top AA^\top\mathbf{x}=A^\top\mathbf{x}$, so $\mathbf{x}\perp\operatorname{col}(A)$ because $\mathbf{x}^\top A\mathbf{z}=(A^\top\mathbf{x})^\top\mathbf{z}=0$ for all $\mathbf{z}$. Conversely, if $\mathbf{x}\perp\operatorname{col}(A)$, then $A^\top\mathbf{x}=0$ and $P\mathbf{x}=A(A^\top\mathbf{x})=0$. Thus $\ker P=W^\perp$.

Properties (i)–(iv) say $P\mathbf{x}\in W$ and $\mathbf{x}-P\mathbf{x}\in\ker P=W^\perp$, so $P$ is the orthogonal projection onto $W$ (Theorem 6.2's characterization: symmetric idempotent with range $W$).

(v) Write $\mathbf{x}=P\mathbf{x}+(\mathbf{x}-P\mathbf{x})$. The two terms are orthogonal: $(P\mathbf{x})^\top(\mathbf{x}-P\mathbf{x})=\mathbf{x}^\top P^\top(I-P)\mathbf{x}=\mathbf{x}^\top(P-P^2)\mathbf{x}=0$ using $P^\top=P$ and $P^2=P$. By the Pythagorean theorem,
$$\|\mathbf{x}\|^2=\|P\mathbf{x}\|^2+\|\mathbf{x}-P\mathbf{x}\|^2. \quad\square$$

---

## 14.4 Scoring and error log

**Scoring.** Count 2–3 marks for each computational question and 5 for the proof. A reasonable target for Round 1 readiness is **at least 20/25 (80%)**. If you score lower, do not panic: use the error log, review the relevant chapters, and retake the mock after two days. Aim for **full accuracy on the computational questions** first; proofs are where partial credit is earned by clear definitions and structure.

**Error log template.** Copy this table into a notebook and fill one row for every missed or guessed question.

| Q | What I did | Correct idea | Error type (concept / algebra / careless / time) | Chapter to review | Redo date | Redo ✔ |
|---|---|---|---|---|---|---|
| | | | | | | |

**Common patterns to look for.**

- **Concept error:** you did not know the definition or theorem (e.g., used $n-1$ for Gaussian MLE; forgot $\Sigma\alpha_i y_i=0$ in SVM; applied Hoeffding without width $(b-a)^2$). Review the chapter's definitions and redo its "Check yourself" problems.
- **Algebra error:** you set up correctly but slipped in arithmetic or signs (e.g., determinant sign, eigenvalue quadratic, gradient transpose). Slow down on the check step; verify by substitution.
- **Careless reading:** you missed "at least one", "conditional", "rank-1", "two-sided", or the sign convention of constraints. Underline keywords before computing.
- **Time error:** you spent too long on a question that should be skipped or approximated. Practice the 50-minute first pass / 25-minute review structure.

---

## 14.5 Final exam-day strategy

**Before the exam.**

1. Memorize the one-page **formula sheet** (`../formula-sheet.md`): dimension/rank-nullity, Gram–Schmidt and QR, determinants, eigen/SVD/pseudoinverse, projection and PCA, derivative rules, Taylor, gradients/Jacobian/Hessian, matrix calculus, Bayes, expectation/variance/covariance, distributions, Markov/Chebyshev/Hoeffding, convexity/KKT. You should be able to reconstruct every formula from its one-line proof.
2. Redo the "Check yourself" problems from Chapters 0–13 that you got wrong; they are the same style as Round 1 questions.
3. Practice under time pressure at least twice: Chapter 14 mock, then the original exercises in `units/02-Mathematical Foundations for AI/exercises/` (if you want extra problems).
4. Get sleep the night before; arithmetic is the first thing to suffer from fatigue.

**During the exam.**

- **Read twice, then write.** Underline the given information, what is asked, and any condition ("at least one", "independent", "bounded", "convex", "orthonormal", "conditional").
- **Do the easy questions first.** Every question is worth the same unless stated; never lose easy marks while stuck on a hard one. Mark and move on after 4–5 minutes.
- **Write the definitions and key formulas.** For proofs, start from the definition (e.g., "Let $x,y\in C$ and $\theta\in[0,1]$..."), name the theorem you use, and end with the conclusion. Partial credit rewards clear setup.
- **Sanity-check every numerical answer.**
  - Probabilities lie in $[0,1]$; variances are $\ge0$; correlation in $[-1,1]$.
  - Rank-nullity: $\operatorname{rank}+\operatorname{nullity}=n$; eigenvalues sum to trace and multiply to determinant; singular values are $\ge0$.
  - Gradient and variable have the same shape; Hessian symmetric; for constrained problems check feasibility and $\lambda\ge0$.
  - In optimization: does the point satisfy the constraint? Is $f$ convex so that KKT/stationary is global?
- **When stuck, try a simpler version.** Test a basis/eigenvector guess, a $2\times2$ or $n=2$ analogue, or plug in the answer choices (if multiple choice) to eliminate.
- **For concentration questions, write the formula before plugging in numbers.** Check: is it one-sided or two-sided (factor 2)? What is the width $b-a$? Is the exponent $\frac{2n\varepsilon^2}{(b-a)^2}$? Are the variables iid/independent?
- **For Bayes questions, use natural frequencies.** Imagine $1000$ or $10{,}000$ people; fill the $2\times2$ table; then divide. This avoids conditional-probability reversal errors.
- **For KKT/duality, write the Lagrangian with the correct sign convention and list all KKT conditions explicitly.** Check primal feasibility, dual feasibility, complementary slackness, and stationarity one by one.
- **Keep units and notation consistent.** Vectors columns unless transposed; probabilities as fractions when exact.

**Topic-by-topic high-yield checklist.**

- **Linear algebra:** rank-nullity, row/column space, orthogonal projection $Q Q^\top$, Gram–Schmidt, normal equations, eigenvalues/eigenvectors, spectral theorem, SVD/Eckart–Young, pseudoinverse, PCA variance $\lambda_i$.
- **Calculus:** derivative definition, product/quotient/chain rule, Taylor with remainder, partials, gradient = steepest ascent, Hessian test, Jacobian chain rule, matrix identities ($\nabla x^\top A x=(A+A^\top)x$, $\nabla\|Ax-b\|^2=2A^\top(Ax-b)$), softmax/cross-entropy $p-y$.
- **Probability/statistics:** axioms, conditional probability, Bayes, independence vs disjoint, expectation linearity, variance/covariance/correlation, standard distributions and moments, MLE (Bernoulli $k/n$, Gaussian $\bar x,S/n$, Uniform max).
- **Concentration:** Markov, Chebyshev, WLLN, Hoeffding lemma & inequality ($2e^{-2n\varepsilon^2/(b-a)^2}$), union-bound generalization bound.
- **Convexity/optimization:** PSD Hessian test, Jensen, optimality conditions, gradient descent step and $O(1/T)$ rate, condition number rate, KKT necessity/sufficiency, Slater, SVM/LP duality.

---

## Chapter 14 recap

- Take the mock under real timing; grade with the answer key; fill the error log; revisit the chapter for every concept error; retake after two days.
- The exam rewards **clear setup + accurate execution + sanity checks**, not just memorized formulas.
- Every result in this book was proved; if you can reconstruct the definitions and main proofs (rank-nullity, spectral/SVD, Taylor/chain rule, Bayes, expectation/variance, Hoeffding, convexity/KKT), you are ready for Round 1 and for the deeper machine-learning work that follows.

**Good luck!**

