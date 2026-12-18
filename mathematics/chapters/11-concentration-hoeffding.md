# Chapter 11 — Concentration Inequalities and Hoeffding's Inequality

**What this chapter is for.** In AI and statistics we estimate unknown quantities (a coin's bias, a model's error, the average height of a population) from averages of random samples. **Concentration inequalities** bound how far such an average can stray from its mean. This chapter proves **Markov's inequality**, **Chebyshev's inequality**, the **weak law of large numbers**, and **Hoeffding's inequality** — the last gives an exponential bound that only needs the variables to be bounded, and is a standard tool in USAAIO Round 1 and in machine-learning theory.

**What you need from earlier chapters.** Expectation, variance, covariance, independence, MGF-like exponential expectations, and the standard distributions from Chapter 10; the union bound from Chapter 9; limits and the geometric/quadratic optimization from Chapter 7.

---

## 11.1 Why concentration?

Let $X_1,\dots,X_n$ be random measurements with common mean $\mu$, and let $\bar X_n=\frac1n\sum_{i=1}^n X_i$ be their average. The average is itself random: a different sample gives a different value. We want a guarantee of the form

$$\mathbb{P}\big(|\bar X_n-\mu|\ge\varepsilon\big)\le \text{small number depending on }n,\varepsilon.$$

As $n$ grows, the bound should shrink to $0$: averaging many independent measurements concentrates around the truth. Chebyshev's inequality gives a polynomial rate ($\sim 1/(n\varepsilon^2)$); Hoeffding's inequality gives an exponential rate ($\sim e^{-2n\varepsilon^2/(b-a)^2}$) when the measurements lie in a bounded interval.

```
   Distribution of sample mean X̄_n as n grows
      n = 5     n = 50     n = 500
      _/\_        /\        /\
     /    \      /  \      /  \      all centered at μ
    /      \    /    \    /    \     spread shrinks like σ/√n
   --------μ--------μ--------μ-------
   More data ⇒ the average is more concentrated near μ.
```

---

## 11.2 Markov's inequality

> **Theorem 11.1 (Markov's inequality).** If $X\ge0$ is a nonnegative random variable and $a>0$, then
> $$\mathbb{P}(X\ge a)\le\frac{\mathbb{E}[X]}{a}.$$

**Proof.** Let $A=\{X\ge a\}$ and consider the indicator $\mathbf{1}_A$. For every outcome:

- if $X\ge a$, then $X\ge a=a\cdot1=a\mathbf{1}_A$;
- if $X<a$, then $X\ge0=a\cdot0=a\mathbf{1}_A$.

So $X\ge a\,\mathbf{1}_A$ everywhere. Taking expectations and using monotonicity of expectation (if $U\le V$ then $\mathbb{E}[U]\le\mathbb{E}[V]$, from LOTUS/linearity) and linearity,
$$\mathbb{E}[X]\ge\mathbb{E}[a\mathbf{1}_A]=a\,\mathbb{E}[\mathbf{1}_A]=a\,\mathbb{P}(A),$$
using $\mathbb{E}[\mathbf{1}_A]=\mathbb{P}(A)$ (Theorem 10.24). Divide by $a>0$: $\mathbb{P}(X\ge a)\le\mathbb{E}[X]/a$. $\square$

**Intuition.** If the average value of a nonnegative quantity is $5$, then at most a fraction $5/a$ of the probability can sit at values $\ge a$; otherwise the average would exceed $5$. If $\mathbb{E}[X]/a\ge1$, the bound is vacuous (it just says $\mathbb{P}\le1$).

**Example 11.2.** A nonnegative random variable has $\mathbb{E}[X]=5$. Then $\mathbb{P}(X\ge20)\le5/20=1/4$ and $\mathbb{P}(X\ge10)\le1/2$. If $X=20$ with probability $1/4$ and $X=0$ otherwise, then $\mathbb{E}[X]=5$ and $\mathbb{P}(X\ge20)=1/4$, so Markov's bound is **tight** in general. $\checkmark$

**Limitation.** Markov uses only the mean; it has no information about variance or tail shape and decays only like $1/a$. Chebyshev applies Markov to a squared deviation and gets a $1/a^2$ rate; Chernoff applies it to an exponential and gets exponential decay.

---

## 11.3 Chebyshev's inequality and the weak law of large numbers

> **Theorem 11.3 (Chebyshev's inequality).** Let $X$ have mean $\mu=\mathbb{E}[X]$ and finite variance $\sigma^2=\operatorname{Var}(X)$. Then for every $\varepsilon>0$,
> $$\mathbb{P}\big(|X-\mu|\ge\varepsilon\big)\le\frac{\sigma^2}{\varepsilon^2}.$$
> Equivalently, for $k>0$, $\mathbb{P}(|X-\mu|\ge k\sigma)\le1/k^2$.

**Proof.** The random variable $Y=(X-\mu)^2$ is nonnegative and has $\mathbb{E}[Y]=\operatorname{Var}(X)=\sigma^2$. The event $\{|X-\mu|\ge\varepsilon\}$ is exactly $\{Y\ge\varepsilon^2\}$. Apply Markov's inequality (Theorem 11.1) to $Y$ with $a=\varepsilon^2$:
$$\mathbb{P}(|X-\mu|\ge\varepsilon)=\mathbb{P}(Y\ge\varepsilon^2)\le\frac{\mathbb{E}[Y]}{\varepsilon^2}=\frac{\sigma^2}{\varepsilon^2}.$$
For the equivalent form, put $\varepsilon=k\sigma$ and note $\sigma^2/(k\sigma)^2=1/k^2$. $\square$

**Interpretation.** At least a fraction $1-1/k^2$ of the probability lies within $k$ standard deviations of the mean. For $k=2$, at least $75\%$ lies within two standard deviations; for $k=3$, at least $8/9\approx88.9\%$. These bounds hold for **every** distribution with finite variance, but they are usually conservative compared with the Gaussian's 95% and 99.7%.

**Example 11.4 (Fair die).** Mean $7/2$, variance $35/12$. The probability that a die roll differs from $3.5$ by at least $2$ (i.e. $|X-3.5|\ge2$, which happens for $X=1,2,5,6$: probability $4/6=2/3$) is bounded by $(35/12)/4=35/48\approx0.729$. The bound $0.729$ is true and close to the actual $0.667$. $\checkmark$

> **Theorem 11.5 (Weak Law of Large Numbers, WLLN).** Let $X_1,\dots,X_n$ be iid random variables with mean $\mu$ and finite variance $\sigma^2$. Let $\bar X_n=\frac1n\sum_{i=1}^n X_i$. Then for every $\varepsilon>0$,
> $$\mathbb{P}\big(|\bar X_n-\mu|\ge\varepsilon\big)\le\frac{\sigma^2}{n\varepsilon^2}\xrightarrow{n\to\infty}0.$$
> In words: the sample mean converges in probability to the true mean. (Using Chebyshev; the finite-variance assumption is sufficient, not necessary for the WLLN.)

**Proof.** By linearity, $\mathbb{E}[\bar X_n]=\frac1n\sum_{i=1}^n\mathbb{E}[X_i]=\mu$. By independence, Corollary 10.38 gives $\operatorname{Var}(\bar X_n)=\sigma^2/n$. Apply Chebyshev's inequality (Theorem 11.3) to $\bar X_n$:
$$\mathbb{P}(|\bar X_n-\mu|\ge\varepsilon)\le\frac{\operatorname{Var}(\bar X_n)}{\varepsilon^2}=\frac{\sigma^2}{n\varepsilon^2}.$$
Since $\sigma^2<\infty$ and $\varepsilon>0$ is fixed, the right side tends to $0$ as $n\to\infty$. $\square$

**Example 11.6 (How many samples? Chebyshev version).** Suppose $\sigma^2=4$ and we want $\mathbb{P}(|\bar X_n-\mu|\ge0.5)\le0.05$. Chebyshev requires
$$\frac{4}{n(0.5)^2}\le0.05\iff\frac{16}{n}\le0.05\iff n\ge 320.$$
So $n=320$ suffices. For a Bernoulli($p$) variable, $\sigma^2=p(1-p)\le1/4$; to estimate $p$ within $\varepsilon=0.03$ with failure probability at most $0.05$, Chebyshev needs $n\ge\frac{1/4}{0.05\cdot(0.03)^2}\approx5556$. Hoeffding will improve this to about $2050$ samples. $\checkmark$

---

## 11.4 Moment generating functions and Chernoff bounds

> **Definition 11.7 (Moment generating function).** The **moment generating function (MGF)** of a random variable $X$ is
> $$M_X(t)=\mathbb{E}\big[e^{tX}\big],$$
> defined for all real $t$ where this expectation is finite.

**Properties.** For random variables with finite MGFs near $0$:

1. $M_X(0)=1$.
2. If $X,Y$ are independent, then $M_{X+Y}(t)=M_X(t)M_Y(t)$.
3. $M_{X+c}(t)=e^{ct}M_X(t)$ and $M_{aX}(t)=M_X(at)$.

**Proof.** (1) $e^0=1$ and $\mathbb{E}[1]=1$. (2) $e^{t(X+Y)}=e^{tX}e^{tY}$; by Theorem 10.32 for independent variables,
$$M_{X+Y}(t)=\mathbb{E}[e^{tX}e^{tY}]=\mathbb{E}[e^{tX}]\,\mathbb{E}[e^{tY}]=M_X(t)M_Y(t).$$
(3) $e^{t(X+c)}=e^{ct}e^{tX}$ and $e^{t(aX)}=e^{(at)X}$; pull out constants and use linearity. $\square$

**Theorem 11.8 (Chernoff bound).** For any random variable $X$, any $a\in\mathbb{R}$, and any $t>0$,
$$\mathbb{P}(X\ge a)\le e^{-ta}\,M_X(t)=\mathbb{E}\big[e^{tX}\big]\,e^{-ta}.$$
For any $t<0$,
$$\mathbb{P}(X\le a)\le e^{-ta}\,M_X(t).$$
Consequently, for any $a>0$ and any $t>0$,
$$\mathbb{P}(|X|\ge a)\le e^{-ta}\big(M_X(t)+M_X(-t)\big).$$

**Proof.** Since $t>0$, the function $u\mapsto e^{tu}$ is strictly increasing. Thus if $X\ge a$, then $e^{tX}\ge e^{ta}$; in set notation, $\{X\ge a\}\subseteq\{e^{tX}\ge e^{ta}\}$. Markov's inequality (Theorem 11.1) applied to the nonnegative variable $Y=e^{tX}$ with threshold $b=e^{ta}>0$ gives
$$\mathbb{P}(X\ge a)\le\mathbb{P}(Y\ge b)\le\frac{\mathbb{E}[Y]}{b}=\frac{M_X(t)}{e^{ta}}=e^{-ta}M_X(t).$$
For $t<0$, the function $u\mapsto e^{tu}$ is decreasing, so $\{X\le a\}\subseteq\{e^{tX}\ge e^{ta}\}$ still holds (multiplying $X\le a$ by the negative number $t$ reverses the inequality), and the same Markov step gives $\mathbb{P}(X\le a)\le e^{-ta}M_X(t)$. For the two-sided bound with $t>0$, split
$$\mathbb{P}(|X|\ge a)=\mathbb{P}(X\ge a)+\mathbb{P}(X\le -a)=\mathbb{P}(X\ge a)+\mathbb{P}(-X\ge a).$$
Apply the upper-tail bound to $X$ and to $-X$, noting $M_{-X}(t)=\mathbb{E}[e^{-tX}]=M_X(-t)$:
$$\mathbb{P}(|X|\ge a)\le e^{-ta}M_X(t)+e^{-ta}M_X(-t)=e^{-ta}\big(M_X(t)+M_X(-t)\big). \quad\square$$

**The Chernoff method.** To bound a tail, pick $t$ (or $t<0$) that makes the right side as small as possible:
$$\mathbb{P}(X\ge a)\le\inf_{t>0}e^{-ta}M_X(t).$$
If $M_X(t)$ behaves like $e^{ct^2}$ (as for bounded centered sums, by Hoeffding's lemma), the exponent $-ta+ct^2$ is minimized at $t=a/(2c)$ and gives $e^{-a^2/(4c)}$ — exponential decay. This is exactly how Hoeffding's inequality is proved.

**Example 11.9 (Chernoff for a sum of Bernoullis).** Let $X=\sum_{i=1}^n Y_i$ with $Y_i$ iid Bernoulli($p$). Then $M_{Y_i}(t)=(1-p)+pe^t$, so by independence
$$M_X(t)=\big((1-p)+pe^t\big)^n.$$
For $p=1/2$, $M_Y(t)=\frac{1+e^t}{2}=e^{t/2}\cosh(t/2)$, since $e^{t/2}(e^{t/2}+e^{-t/2})/2=(e^t+1)/2$. The Chernoff bound then gives $\mathbb{P}(X\ge a)\le e^{-ta}((1+e^t)/2)^n$ for every $t>0$; we can choose $t$ by calculus to make it small. $\checkmark$

---

## 11.5 Hoeffding's lemma

The key technical ingredient is a bound on the MGF of a bounded, centered random variable.

> **Lemma 11.10 (Hoeffding's lemma).** Let $X$ be a random variable with $\mathbb{E}[X]=0$ and $a\le X\le b$ for constants $a<b$. Then for every real $t$,
> $$\mathbb{E}\big[e^{tX}\big]\le\exp\!\left(\frac{t^2(b-a)^2}{8}\right).$$

**Proof.** If $a=0$ or $b=0$, then $X\ge0$ (or $X\le0$) with mean $0$ forces $X=0$ with probability $1$: for every $\varepsilon>0$, Markov's inequality gives $\mathbb{P}(X\ge\varepsilon)\le\mathbb{E}[X]/\varepsilon=0$, and $\{X>0\}=\bigcup_{m\ge1}\{X\ge1/m\}$ has probability $0$ by countable additivity. Then $\mathbb{E}[e^{tX}]=1\le e^{t^2(b-a)^2/8}$, so the bound holds. Assume now $a<0<b$.

**Step 1: bound $e^{tx}$ by the secant line on $[a,b]$.** For any $x\in[a,b]$, write $x=s a+(1-s)b$ with $s=\frac{b-x}{b-a}\in[0,1]$. The exponential function is convex, meaning
$$e^{t(sa+(1-s)b)}\le s\,e^{ta}+(1-s)e^{tb}.$$
(Quick proof: let $u=ta$, $v=tb$, and $H(s)=s e^v+(1-s)e^u-e^{u+s(v-u)}$. Then $H(0)=H(1)=0$ and $H''(s)=-(v-u)^2e^{u+s(v-u)}\le0$, so $H$ is concave and lies above its chord, hence $H(s)\ge0$ for $s\in[0,1]$.) Substituting $s=(b-x)/(b-a)$ and $1-s=(x-a)/(b-a)$,
$$e^{tx}\le\frac{b-x}{b-a}e^{ta}+\frac{x-a}{b-a}e^{tb}.$$
Take expectations and use $\mathbb{E}[X]=0$:
$$\mathbb{E}[e^{tX}]\le\frac{b\,e^{ta}-a\,e^{tb}}{b-a}. \tag{11.1}$$

**Step 2: simplify with $p=-a/(b-a)$.** Since $a<0<b$, we have $p\in(0,1)$, $a=-p(b-a)$, $b=(1-p)(b-a)$. Put $u=t(b-a)$. Then (11.1) becomes
$$\mathbb{E}[e^{tX}]\le (1-p)e^{-pu}+p\,e^{(1-p)u}=:g(u).$$

**Step 3: prove $g(u)\le e^{u^2/8}$.** Define $A=(1-p)e^{-pu}>0$ and $B=p e^{(1-p)u}>0$, so $g=A+B$. Differentiating:
$$A'=-pA,\quad B'=(1-p)B,\quad g'=-pA+(1-p)B,$$
$$A''=p^2A,\quad B''=(1-p)^2B,\quad g''=p^2A+(1-p)^2B.$$
A direct expansion gives
$$g''g-(g')^2=AB. \tag{11.2}$$
(Verify: $(p^2A+(1-p)^2B)(A+B)-(-pA+(1-p)B)^2=(p+(1-p))^2AB=AB$.) Now define
$$\psi(u)=\ln g(u)-\frac{u^2}{8}.$$
Then $\psi$ is twice differentiable and, using (11.2),
$$\psi''(u)=\frac{g''(u)g(u)-(g'(u))^2}{g(u)^2}-\frac14=\frac{AB}{(A+B)^2}-\frac14.$$
Since $(A-B)^2\ge0$ implies $(A+B)^2\ge4AB$, we have $\frac{AB}{(A+B)^2}\le\frac14$, so $\psi''(u)\le0$ for all $u$: $\psi$ is concave. Also $g(0)=(1-p)+p=1$ and $g'(0)=-p(1-p)+(1-p)p=0$, so
$$\psi(0)=\ln1-0=0,\qquad \psi'(0)=\frac{g'(0)}{g(0)}-0=0.$$
Because $\psi'$ is nonincreasing and $\psi'(0)=0$, for $u>0$ we have $\psi'(s)\le0$ on $[0,u]$, so $\psi(u)-\psi(0)=\int_0^u\psi'(s)\,ds\le0$; for $u<0$, $\psi'(s)\ge0$ on $[u,0]$, so $\psi(0)-\psi(u)=\int_u^0\psi'(s)\,ds\ge0$. Thus $\psi(u)\le\psi(0)=0$ for all $u$, meaning $\ln g(u)\le u^2/8$, i.e. $g(u)\le e^{u^2/8}$.

Therefore
$$\mathbb{E}[e^{tX}]\le g(u)\le e^{u^2/8}=\exp\!\left(\frac{t^2(b-a)^2}{8}\right). \quad\square$$

> **Remark (centered version).** If $X$ is not centered but $a\le X\le b$, apply the lemma to $X-\mathbb{E}[X]$, whose range lies inside $[a-\mathbb{E}[X],\,b-\mathbb{E}[X]]$ of the same width $b-a$. Hence
> $$\mathbb{E}\big[e^{t(X-\mathbb{E}[X])}\big]\le\exp\!\left(\frac{t^2(b-a)^2}{8}\right)\qquad\text{for all }t.$$

---

## 11.6 Hoeffding's inequality

> **Theorem 11.11 (Hoeffding's inequality, general form).** Let $X_1,\dots,X_n$ be independent random variables with $a_i\le X_i\le b_i$ for constants $a_i<b_i$. Let
> $$S_n=\sum_{i=1}^n\big(X_i-\mathbb{E}[X_i]\big),\qquad L^2=\sum_{i=1}^n(b_i-a_i)^2.$$
> Then for every $\varepsilon>0$,
> $$\mathbb{P}(S_n\ge\varepsilon)\le\exp\!\left(-\frac{2\varepsilon^2}{L^2}\right),\qquad \mathbb{P}(S_n\le-\varepsilon)\le\exp\!\left(-\frac{2\varepsilon^2}{L^2}\right),$$
> and therefore
> $$\mathbb{P}(|S_n|\ge\varepsilon)\le2\exp\!\left(-\frac{2\varepsilon^2}{L^2}\right).$$

**Proof.** If $L^2=0$, then each $b_i-a_i=0$, so $X_i$ is constant and $S_n=0$; both sides are $0$ for the one-sided bounds when $\varepsilon>0$, and the claim is trivial. Assume $L^2>0$.

**Upper tail.** Fix $t>0$. By the Chernoff bound (Theorem 11.8) and the product property of MGFs for independent variables (Definition 11.7 and its properties), applied repeatedly to $S_n=\sum_i(X_i-\mathbb{E}[X_i])$,
$$\mathbb{P}(S_n\ge\varepsilon)\le e^{-t\varepsilon}\,\mathbb{E}\big[e^{tS_n}\big]=e^{-t\varepsilon}\prod_{i=1}^n\mathbb{E}\big[e^{t(X_i-\mathbb{E}[X_i])}\big].$$
For independent $Y_1,Y_2$, $\mathbb{E}[e^{t(Y_1+Y_2)}]=\mathbb{E}[e^{tY_1}e^{tY_2}]=\mathbb{E}[e^{tY_1}]\mathbb{E}[e^{tY_2}]$ by Theorem 10.32; induction extends this to $n$ factors. Each factor is bounded by Hoeffding's lemma (Lemma 11.10, centered version) applied to $X_i$, whose width is $b_i-a_i$:
$$\mathbb{E}\big[e^{t(X_i-\mathbb{E}[X_i])}\big]\le\exp\!\left(\frac{t^2(b_i-a_i)^2}{8}\right).$$
Multiplying,
$$\mathbb{P}(S_n\ge\varepsilon)\le e^{-t\varepsilon}\exp\!\left(\frac{t^2}{8}\sum_{i=1}^n(b_i-a_i)^2\right)=\exp\!\left(-t\varepsilon+\frac{t^2L^2}{8}\right). \tag{11.3}$$
The right side holds for every $t>0$, so we may choose the $t$ that minimizes the exponent. The quadratic $q(t)=-t\varepsilon+\frac{t^2L^2}{8}$ has derivative $q'(t)=-\varepsilon+\frac{tL^2}{4}$, zero at
$$t^*=\frac{4\varepsilon}{L^2}>0,$$
and $q''(t)=L^2/4>0$, so $t^*$ is the global minimizer. Its value is
$$q(t^*)=-\frac{4\varepsilon^2}{L^2}+\frac{16\varepsilon^2}{L^4}\cdot\frac{L^2}{8}=-\frac{4\varepsilon^2}{L^2}+\frac{2\varepsilon^2}{L^2}=-\frac{2\varepsilon^2}{L^2}.$$
Therefore $\mathbb{P}(S_n\ge\varepsilon)\le\exp(-2\varepsilon^2/L^2)$.

**Lower tail and two-sided.** Apply the upper-tail result to the independent variables $-X_1,\dots,-X_n$. They satisfy $-b_i\le -X_i\le -a_i$, the widths are $(-a_i)-(-b_i)=b_i-a_i$, so the sum of squares is still $L^2$, and $\sum_i(-X_i-\mathbb{E}[-X_i])=-S_n$. Hence
$$\mathbb{P}(S_n\le-\varepsilon)=\mathbb{P}(-S_n\ge\varepsilon)\le\exp\!\left(-\frac{2\varepsilon^2}{L^2}\right).$$
Finally, $\{|S_n|\ge\varepsilon\}=\{S_n\ge\varepsilon\}\cup\{S_n\le-\varepsilon\}$, so the union bound (Theorem 9.3(7)) gives
$$\mathbb{P}(|S_n|\ge\varepsilon)\le\exp\!\left(-\frac{2\varepsilon^2}{L^2}\right)+\exp\!\left(-\frac{2\varepsilon^2}{L^2}\right)=2\exp\!\left(-\frac{2\varepsilon^2}{L^2}\right). \quad\square$$

> **Corollary 11.12 (Hoeffding for an iid sample mean).** If $X_1,\dots,X_n$ are iid with mean $\mu$ and $a\le X_i\le b$ (with probability $1$), then for every $\varepsilon>0$,
> $$\mathbb{P}\big(|\bar X_n-\mu|\ge\varepsilon\big)\le2\exp\!\left(-\frac{2n\varepsilon^2}{(b-a)^2}\right),$$
> and the one-sided bounds have no factor of $2$. In particular, for Bernoulli($p$) variables in $[0,1]$,
> $$\mathbb{P}\big(|\bar X_n-p|\ge\varepsilon\big)\le2e^{-2n\varepsilon^2}.$$

**Proof.** Here $S_n=\sum_i(X_i-\mu)=n(\bar X_n-\mu)$ and $L^2=\sum_i(b-a)^2=n(b-a)^2$. Substitute $\varepsilon'=n\varepsilon$ into Theorem 11.11:
$$\mathbb{P}(|\bar X_n-\mu|\ge\varepsilon)=\mathbb{P}(|S_n|\ge n\varepsilon)\le2\exp\!\left(-\frac{2(n\varepsilon)^2}{n(b-a)^2}\right)=2\exp\!\left(-\frac{2n\varepsilon^2}{(b-a)^2}\right). \quad\square$$

**Why this is powerful.** The bound depends only on the **width** $b-a$ and the number of samples $n$, not on the variance or the shape of the distribution, and it decays **exponentially** in $n$. The price is that the variables must be bounded and independent.

**Example 11.13 (Chebyshev vs Hoeffding).** Flip a fair coin $n=400$ times and let $\bar X$ be the fraction of heads. For $\varepsilon=0.1$:

- Chebyshev: $\operatorname{Var}(\bar X)=\frac{1/4}{400}=\frac{1}{1600}$, so $\mathbb{P}(|\bar X-0.5|\ge0.1)\le\frac{1/1600}{0.01}=\frac{1}{16}=0.0625$.
- Hoeffding: $\mathbb{P}(|\bar X-0.5|\ge0.1)\le2e^{-2(400)(0.1)^2}=2e^{-8}\approx0.000671$.

Hoeffding is about $93$ times smaller here and improves dramatically for smaller $\varepsilon$ or larger $n$. $\checkmark$

**Example 11.14 (Polling sample size).** A poll samples $n$ voters iid; each voter supports a candidate with unknown probability $p\in[0,1]$ (Bernoulli, width $1$). We want the fraction $\bar X$ to be within $\varepsilon=0.03$ of $p$ with probability at least $95\%$, i.e. failure probability at most $0.05$. Hoeffding requires
$$2e^{-2n(0.03)^2}\le0.05.$$
Solve: $e^{-0.0018n}\le0.025$, so $-0.0018n\le\ln(0.025)=-\ln40$, giving
$$n\ge\frac{\ln40}{0.0018}\approx\frac{3.6889}{0.0018}\approx2049.4.$$
Thus $n=2050$ samples suffice (compared with $5556$ from Chebyshev in Example 11.6). This is a worst-case guarantee valid for every $p$; practical polls use similar formulas with better constants. $\checkmark$

### Application to machine learning: generalization bounds

Suppose a learning algorithm chooses a hypothesis $h$ from a finite set $\mathcal{H}$ of $M$ possible hypotheses. For a fixed $h$, the **true risk** is the expected loss over a random example, and the **empirical risk** on $n$ iid examples is
$$R(h)=\mathbb{E}[\ell(h(X),Y)],\qquad \widehat R_n(h)=\frac1n\sum_{i=1}^n\ell\big(h(X_i),Y_i\big).$$
Assume the loss lies in $[0,1]$ (e.g., 0–1 classification error).

**Theorem 11.15 (Uniform convergence via Hoeffding + union bound).** For any fixed $\varepsilon>0$,
$$\mathbb{P}\!\left(\exists h\in\mathcal{H}:\big|\widehat R_n(h)-R(h)\big|\ge\varepsilon\right)\le2M\exp(-2n\varepsilon^2).$$
Equivalently, for any $\delta\in(0,1)$, with probability at least $1-\delta$,
$$\big|\widehat R_n(h)-R(h)\big|\le\sqrt{\frac{\ln(2M/\delta)}{2n}}\qquad\text{for every }h\in\mathcal{H}\text{ simultaneously}.$$

**Proof.** Fix $h$. The losses $Z_i=\ell(h(X_i),Y_i)$ are iid random variables in $[0,1]$ with mean $R(h)$, and $\widehat R_n(h)=\frac1n\sum_i Z_i$. By Hoeffding's inequality (Corollary 11.12 with width $1$),
$$\mathbb{P}\big(|\widehat R_n(h)-R(h)|\ge\varepsilon\big)\le2e^{-2n\varepsilon^2}.$$
The event that **some** hypothesis has large error is the union over $h\in\mathcal{H}$ of these events. The union bound (Theorem 9.3(7)) gives
$$\mathbb{P}\!\left(\bigcup_{h\in\mathcal{H}}\big\{|\widehat R_n(h)-R(h)|\ge\varepsilon\big\}\right)\le\sum_{h\in\mathcal{H}}2e^{-2n\varepsilon^2}=2Me^{-2n\varepsilon^2}.$$
For the second statement, set $\delta=2Me^{-2n\varepsilon^2}$; since the event has probability at most $\delta$, its complement (all hypotheses within $\varepsilon$ simultaneously) has probability at least $1-\delta$. Solve for $\varepsilon$: $e^{-2n\varepsilon^2}=\frac{\delta}{2M}$, so $2n\varepsilon^2=\ln(2M/\delta)$, giving $\varepsilon=\sqrt{\ln(2M/\delta)/(2n)}$. $\square$

**Plain English.** With enough iid data, **every** hypothesis in a finite class has empirical risk close to true risk at once. The required sample size grows only logarithmically in the number of hypotheses $M$ and linearly in $1/\varepsilon^2$; the confidence enters through $\ln(1/\delta)$. This is the basic reason training loss can estimate test loss.

**Example 11.16.** If $M=1000$ and $n=5000$, with $\varepsilon=0.05$ the probability that some hypothesis has $|\widehat R_n(h)-R(h)|\ge0.05$ is at most
$$2(1000)e^{-2(5000)(0.05)^2}=2000e^{-25}\approx2.78\times10^{-8}.$$
The bound is tiny: uniform convergence is extremely likely. $\checkmark$

---

## 11.7 Common mistakes

1. **Applying Markov to a variable that can be negative.** Markov requires $X\ge0$. To bound $|X-\mu|$, apply Markov to $(X-\mu)^2$ (giving Chebyshev) or to $e^{tX}$ (giving Chernoff).
2. **Using the variance of $X$, not of $\bar X$, in Chebyshev for a sample mean.** $\operatorname{Var}(\bar X_n)=\sigma^2/n$, so the bound is $\sigma^2/(n\varepsilon^2)$, not $\sigma^2/\varepsilon^2$.
3. **Reporting a Chebyshev bound larger than $1$.** If $\sigma^2/\varepsilon^2>1$, the bound is vacuous; the true probability is at most $1$. For $k<1$, $1/k^2>1$ gives no information.
4. **Thinking the WLLN says $\bar X_n$ equals $\mu$ eventually.** It says the probability of being more than $\varepsilon$ away tends to $0$ (convergence in probability); it does not say $\bar X_n$ is ever exactly $\mu$ or that convergence is certain for every sequence of outcomes.
5. **Forgetting independence in the WLLN variance step.** $\operatorname{Var}(\bar X_n)=\sigma^2/n$ uses independence (or at least zero covariances); mean linearity alone is not enough.
6. **Choosing the wrong $t$ in Chernoff.** The bound must hold for every $t>0$; then minimize the exponent. For symmetric sums the optimal $t^*$ balances the linear term and the quadratic MGF exponent.
7. **Hoeffding with the wrong exponent.** For iid variables in $[a,b]$: $\mathbb{P}(|\bar X-\mu|\ge\varepsilon)\le2\exp\big(-\frac{2n\varepsilon^2}{(b-a)^2}\big)$. It is not $2e^{-2n\varepsilon^2}$ unless $b-a=1$ (e.g., Bernoulli).
8. **Forgetting the factor of $2$ for two-sided bounds, or adding it for one-sided bounds.** One-sided: $e^{-2\varepsilon^2/L^2}$; two-sided: $2e^{-2\varepsilon^2/L^2}$ via the union bound.
9. **Using widths incorrectly for non-identical ranges.** General form uses $L^2=\sum_i(b_i-a_i)^2$ (squared widths), and $S_n=\sum_i(X_i-\mathbb{E}X_i)$ (centered). A shift of all $X_i$ by a constant does not change the bound.
10. **Applying Hoeffding to dependent or unbounded variables.** Independence is needed to factor the MGF; boundedness is needed in Hoeffding's lemma. Unbounded variables (e.g., Gaussian) can still concentrate, but not by this theorem as stated.
11. **Treating the Hoeffding bound as exact.** It is a guaranteed upper bound, often very conservative; it does not give the exact probability.
12. **Sample-size algebra errors.** When solving $2e^{-2n\varepsilon^2}\le\delta$, take logs carefully: $n\ge\frac{\ln(2/\delta)}{2\varepsilon^2}$, and round **up** to the next integer. For polls with failure probability $\alpha$, use $\delta=\alpha$ (e.g., $0.05$ for 95% confidence).
13. **In the generalization bound, forgetting the union bound or using $\ln(1/\delta)$ instead of $\ln(2M/\delta)$.** The finite-class bound is $2M e^{-2n\varepsilon^2}$; solving gives $\varepsilon=\sqrt{\ln(2M/\delta)/(2n)}$.
14. **Saying $\mathbb{E}[S_n]=0$ means $S_n$ is usually zero.** The expectation is $0$ (centered), but the spread of $S_n$ grows like $\sqrt n$; Hoeffding quantifies the probability of large deviations.

---

## 11.8 Check yourself

**Problem 11.1.** $X\ge0$ has $\mathbb{E}[X]=8$. Bound $\mathbb{P}(X\ge32)$ and $\mathbb{P}(X\ge4)$. Comment on the second bound. Give an example where the first bound is tight.

**Problem 11.2.** $X$ has mean $5$ and variance $4$. Use Chebyshev to bound $\mathbb{P}(|X-5|\ge3)$ and $\mathbb{P}(|X-5|\ge5)$.

**Problem 11.3.** $X_1,\dots,X_n$ are iid with variance $9$. Find the smallest $n$ such that Chebyshev guarantees $\mathbb{P}(|\bar X_n-\mu|\ge0.3)\le0.01$.

**Problem 11.4.** Roll $100$ fair dice and let $\bar X$ be the average of the faces. Bound $\mathbb{P}(|\bar X-3.5|\ge0.5)$ using (a) Chebyshev and (b) Hoeffding. Which is smaller? Are both valid?

**Problem 11.5.** Independent random variables satisfy $X_1\in[0,2]$, $X_2\in[0,4]$, $X_3\in[1,3]$. Let $S=\sum_{i=1}^3(X_i-\mathbb{E}[X_i])$. Bound $\mathbb{P}(S\ge6)$ and $\mathbb{P}(|S|\ge6)$ by Hoeffding.

**Problem 11.6.** A fair coin is flipped $n=10{,}000$ times and $\bar X$ is the fraction of heads. Use Hoeffding to bound $\mathbb{P}(|\bar X-0.5|\ge0.03)$.

**Problem 11.7.** A poll of $n$ iid voters (support probability $p$) should estimate $p$ within $\varepsilon=0.02$ with probability at least $90\%$. Find a sufficient $n$ using Hoeffding.

**Problem 11.8.** A Bernoulli($p$) sample of size $n=500$ gives $\hat p$. Bound $\mathbb{P}(|\hat p-0.4|\ge0.05)$ by Hoeffding (the bound holds for every $p$, in particular $p=0.4$).

**Problem 11.9 (Proof).** Let $X\ge0$ with $\mathbb{E}[X]=0$. Prove that $\mathbb{P}(X=0)=1$.

**Problem 11.10 (Proof).** Let $X,Y$ be independent. Prove $M_{X+Y}(t)=M_X(t)M_Y(t)$ wherever the MGFs are finite. Use this to derive the MGF of $X\sim\operatorname{Binomial}(n,p)$.

**Problem 11.11.** A finite hypothesis class has $M=100$ hypotheses, all losses in $[0,1]$, and $n=10{,}000$ iid samples. Use Theorem 11.15 to bound $\mathbb{P}(\exists h:|\widehat R_n(h)-R(h)|\ge0.02)$.

**Problem 11.12 (Confidence interval).** An estimator averages $n=2500$ iid values in $[0,1]$. Use Theorem 11.15's one-hypothesis bound (or directly Corollary 11.12) to find $\varepsilon$ such that the true mean lies within $\varepsilon$ of the average with probability at least $95\%$.

---

### Solutions

**Solution 11.1.** Markov: $\mathbb{P}(X\ge32)\le8/32=1/4$. $\mathbb{P}(X\ge4)\le8/4=2$, which is vacuous (a probability is already $\le1$), so it gives no information. Tight example for the first: $X=32$ with probability $1/4$ and $X=0$ otherwise; then $\mathbb{E}[X]=8$ and $\mathbb{P}(X\ge32)=1/4$.

**Solution 11.2.** $\mathbb{P}(|X-5|\ge3)\le4/9\approx0.444$; $\mathbb{P}(|X-5|\ge5)\le4/25=0.16$.

**Solution 11.3.** Chebyshev: $\mathbb{P}(|\bar X-\mu|\ge0.3)\le\frac{9}{n(0.3)^2}=\frac{100}{n}$. Need $\frac{100}{n}\le0.01$, so $n\ge10{,}000$. Smallest integer: $n=10{,}000$.

**Solution 11.4.** Each die has variance $35/12$; $\operatorname{Var}(\bar X)=\frac{35/12}{100}=\frac{7}{240}$. (a) Chebyshev: $\frac{7/240}{(0.5)^2}=\frac{7}{60}\approx0.1167$. (b) Hoeffding with width $b-a=6-1=5$: $2\exp\big(-\frac{2(100)(0.5)^2}{5^2}\big)=2e^{-2}\approx0.2707$. Chebyshev's bound is smaller here (both are valid upper bounds; neither is the true probability). Hoeffding is not always tighter for small $n$ or large range relative to $\varepsilon$; its advantage appears for larger $n$/smaller $\varepsilon$.

**Solution 11.5.** Widths: $2,4,2$; $L^2=2^2+4^2+2^2=4+16+4=24$. One-sided: $\mathbb{P}(S\ge6)\le\exp(-2\cdot36/24)=e^{-3}\approx0.0498$. Two-sided: $\le2e^{-3}\approx0.0996$.

**Solution 11.6.** Bernoulli width $1$: $2e^{-2(10000)(0.03)^2}=2e^{-18}\approx2(1.523\times10^{-8})=3.05\times10^{-8}$.

**Solution 11.7.** Need $2e^{-2n(0.02)^2}\le0.10$. So $e^{-0.0008n}\le0.05$, $-0.0008n\le-\ln20$, $n\ge\ln20/0.0008\approx2.9957/0.0008\approx3744.7$. Thus $n=3745$ suffices.

**Solution 11.8.** $\mathbb{P}(|\hat p-0.4|\ge0.05)\le2e^{-2(500)(0.05)^2}=2e^{-2.5}\approx2(0.08208)=0.1642$.

**Solution 11.9.** For every $\varepsilon>0$, Markov's inequality applied to $X\ge0$ with mean $0$ gives $\mathbb{P}(X\ge\varepsilon)\le\mathbb{E}[X]/\varepsilon=0$. Now $\{X>0\}=\bigcup_{m=1}^\infty\{X\ge1/m\}$. By countable additivity (or the union bound plus zero terms), $\mathbb{P}(X>0)\le\sum_{m=1}^\infty\mathbb{P}(X\ge1/m)=0$. Since $X\ge0$, $\mathbb{P}(X=0)=1-\mathbb{P}(X>0)=1$.

**Solution 11.10.** Since $e^{t(X+Y)}=e^{tX}e^{tY}$ and $X,Y$ are independent, Theorem 10.32 gives
$$M_{X+Y}(t)=\mathbb{E}[e^{tX}e^{tY}]=\mathbb{E}[e^{tX}]\,\mathbb{E}[e^{tY}]=M_X(t)M_Y(t).$$
For $X\sim\operatorname{Binomial}(n,p)$, write $X=\sum_{i=1}^n Y_i$ with $Y_i$ iid Bernoulli($p$). Then $M_{Y_i}(t)=(1-p)e^0+p e^t=(1-p)+pe^t$. By independence and induction,
$$M_X(t)=\prod_{i=1}^n M_{Y_i}(t)=\big((1-p)+pe^t\big)^n.$$

**Solution 11.11.** $2Me^{-2n\varepsilon^2}=2(100)e^{-2(10000)(0.02)^2}=200e^{-8}\approx200(0.00033546)=0.0671$.

**Solution 11.12.** For one average in $[0,1]$, Corollary 11.12 gives $\mathbb{P}(|\bar X-\mu|\ge\varepsilon)\le2e^{-2n\varepsilon^2}$. Set $2e^{-2(2500)\varepsilon^2}=0.05$: $e^{-5000\varepsilon^2}=0.025$, so $5000\varepsilon^2=\ln40$, $\varepsilon=\sqrt{\ln40/5000}\approx\sqrt{3.6889/5000}\approx\sqrt{0.0007378}\approx0.0272$. Thus with probability at least $95\%$, $|\bar X-\mu|\le0.0272$.

---

## Chapter 11 recap

- **Markov:** for $X\ge0$, $a>0$, $\mathbb{P}(X\ge a)\le\mathbb{E}[X]/a$ (Theorem 11.1); tight for two-point distributions.
- **Chebyshev:** $\mathbb{P}(|X-\mu|\ge\varepsilon)\le\sigma^2/\varepsilon^2$ (Theorem 11.3), proved by applying Markov to $(X-\mu)^2$.
- **WLLN:** for iid mean $\mu$, variance $\sigma^2$, $\mathbb{P}(|\bar X_n-\mu|\ge\varepsilon)\le\sigma^2/(n\varepsilon^2)\to0$ (Theorem 11.5).
- **MGF and Chernoff:** $M_X(t)=\mathbb{E}[e^{tX}]$; independent sums multiply MGFs; $\mathbb{P}(X\ge a)\le e^{-ta}M_X(t)$ for $t>0$ (Theorem 11.8); optimize over $t$.
- **Hoeffding's lemma:** centered $X\in[a,b]$ has $\mathbb{E}[e^{tX}]\le e^{t^2(b-a)^2/8}$ (Lemma 11.10).
- **Hoeffding's inequality:** independent bounded $X_i\in[a_i,b_i]$, $S_n=\sum(X_i-\mathbb{E}X_i)$, $L^2=\sum(b_i-a_i)^2$: one-sided $\le e^{-2\varepsilon^2/L^2}$, two-sided $\le2e^{-2\varepsilon^2/L^2}$ (Theorem 11.11). For iid bounded width $b-a$: $\mathbb{P}(|\bar X_n-\mu|\ge\varepsilon)\le2e^{-2n\varepsilon^2/(b-a)^2}$ (Corollary 11.12); Bernoulli: $2e^{-2n\varepsilon^2}$.
- **Applications:** polling sample sizes ($n\approx\ln(40)/0.0018\approx2050$ for $\pm3\%$ at 95%); uniform convergence over $M$ hypotheses: $\mathbb{P}(\exists h:|\widehat R-R|\ge\varepsilon)\le2Me^{-2n\varepsilon^2}$, confidence bound $\varepsilon=\sqrt{\ln(2M/\delta)/(2n)}$ (Theorem 11.15).

**Next:** Chapter 12 studies convexity and gradient descent: why convex losses have no bad local minima, and how fast gradient descent converges, with full proofs.

