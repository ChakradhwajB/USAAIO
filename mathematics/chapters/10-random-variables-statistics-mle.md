# Chapter 10 — Random Variables, Expectation, Variance, and MLE

**What this chapter is for.** A **random variable** turns outcomes into numbers (the sum of two dice, the number of heads in ten flips, the height of a random person). This chapter defines discrete and continuous random variables, proves the properties of expectation, variance, and covariance, develops the standard distributions used in AI (Bernoulli, binomial, Poisson, uniform, exponential, Gaussian), and derives **maximum likelihood estimation (MLE)** — the principle behind many loss functions in machine learning.

**What you need from earlier chapters.** Chapter 9 (axioms of probability, conditional probability, independence), Chapter 0 (sums, binomial theorem, sequences), Chapter 7 (derivatives). For continuous distributions we also need integrals, so Section 10.1 is a self-contained integration refresher. No prior statistics is assumed.

---

## 10.1 Integration refresher (for continuous probability)

A continuous random variable assigns probability over intervals using **area under a curve**. This section builds the integral from area, proves the two fundamental theorems, and collects the integration techniques used in this chapter. If you have already studied calculus, this is still worth skimming: every formula used later is proved here.

### Definition as area and Riemann sums

> **Definition 10.1 (Definite integral / Riemann integral).** Let $f$ be a continuous function on $[a,b]$. Split $[a,b]$ into $n$ subintervals with endpoints $a=x_0<x_1<\cdots<x_n=b$, let $\Delta x_i=x_i-x_{i-1}$, and pick any sample point $\xi_i\in[x_{i-1},x_i]$. The **Riemann sum** is $\sum_{i=1}^n f(\xi_i)\Delta x_i$. The **definite integral** is the limit
> $$\int_a^b f(x)\,dx=\lim_{\max_i\Delta x_i\to0}\sum_{i=1}^n f(\xi_i)\Delta x_i.$$
> For continuous $f$ on a closed interval, this limit exists and is independent of the choices of sample points.

**Geometric meaning.** Draw rectangles of width $\Delta x_i$ and height $f(\xi_i)$; as the rectangles get thinner, their total area converges to the area between the graph of $f$ and the $x$-axis, counted positive above the axis and negative below. The integral of a **probability density** will be an area, and areas will be probabilities.

```
      y = f(x)
        |        ___
        |      /     \___        rectangles approximate area
        |    _/          \___
        |  _/  | | | |       \__
        +--+---+---+---+---------+---> x
           a  x1  x2 ...        b
        Each rectangle: height f(ξ_i), width Δx_i.
```

**Basic properties (from the definition).**

1. **Linearity:** $\int_a^b(cf+dg)=c\int_a^b f+d\int_a^b g$ for constants $c,d$. (Riemann sums split term by term and limits preserve sums.)
2. **Additivity:** $\int_a^b f=\int_a^c f+\int_c^b f$ for $a\le c\le b$. (Splitting a partition at $c$ splits the sum.)
3. **Nonnegativity:** if $f(x)\ge0$ on $[a,b]$, then $\int_a^b f\ge0$.
4. **Monotonicity:** if $f(x)\le g(x)$ on $[a,b]$, then $\int_a^b f\le\int_a^b g$ (apply 3 to $g-f$).
5. **Orientation:** $\int_a^a f=0$ and $\int_b^a f=-\int_a^b f$.
6. **Improper integrals:** $\int_a^\infty f(x)\,dx=\lim_{R\to\infty}\int_a^R f(x)\,dx$ when the limit exists; similarly $\int_{-\infty}^\infty=\int_{-\infty}^0+\int_0^\infty$ requires both parts to converge.

### The Fundamental Theorem of Calculus

> **Definition 10.2 (Antiderivative).** A function $F$ is an **antiderivative** of $f$ on an interval if $F'(x)=f(x)$ for all $x$ in the interval.

**Theorem 10.3 (Fundamental Theorem of Calculus, FTC).** Let $f$ be continuous on an interval containing $a,b$.

1. **(Accumulation function)** $A(x)=\int_a^x f(t)\,dt$ is differentiable and $A'(x)=f(x)$.
2. **(Evaluation)** If $F$ is any antiderivative of $f$, then $\int_a^b f(x)\,dx=F(b)-F(a)$.

**Proof.** (1) For $h\neq0$ small,
$$\frac{A(x+h)-A(x)}{h}=\frac{1}{h}\int_x^{x+h}f(t)\,dt.$$
Because $f$ is continuous, it has a minimum $m_h$ and maximum $M_h$ on the tiny interval between $x$ and $x+h$ (Extreme Value Theorem). By monotonicity of the integral (property 4), $\int_x^{x+h}f$ lies between $m_h h$ and $M_h h$ when $h>0$ (and both inequalities reverse when $h<0$). Therefore the difference quotient lies between $m_h$ and $M_h$. As $h\to0$, both endpoints of the tiny interval tend to $x$, so by continuity $m_h\to f(x)$ and $M_h\to f(x)$. The quotient is squeezed between two quantities converging to $f(x)$, hence tends to $f(x)$: $A'(x)=f(x)$. (This is the Mean Value Theorem for integrals in disguise.)

(2) Let $F$ be an antiderivative of $f$. Since $(F-A)'=f-f=0$ on the interval, Problem 7.9 (zero derivative on an interval implies constant) gives $F(x)=A(x)+C$ for some constant $C$. At $x=a$, $A(a)=0$, so $C=F(a)$. At $x=b$, $F(b)=A(b)+F(a)=\int_a^b f(t)\,dt+F(a)$, giving $\int_a^b f=F(b)-F(a)$. $\square$

**Notation.** We write $\int_a^b f(x)\,dx=[F(x)]_a^b=F(b)-F(a)$.

**Theorem 10.4 (Substitution / change of variables).** Suppose $g$ is differentiable with continuous derivative on $[a,b]$, and $f$ is continuous on the range of $g$. Then
$$\int_a^b f(g(t))\,g'(t)\,dt=\int_{g(a)}^{g(b)}f(u)\,du.$$

**Proof.** Let $F$ be an antiderivative of $f$ (for continuous $f$, $F(x)=\int_{c}^x f$ works by FTC). By the chain rule (Theorem 7.16), $\frac d{dt}F(g(t))=F'(g(t))g'(t)=f(g(t))g'(t)$. So $F(g(t))$ is an antiderivative of the integrand on the left. By FTC (Theorem 10.3(2)),
$$\int_a^b f(g(t))g'(t)\,dt=F(g(b))-F(g(a))=\int_{g(a)}^{g(b)}f(u)\,du. \quad\square$$

**Theorem 10.5 (Integration by parts).** If $u,v$ are differentiable with continuous derivatives on $[a,b]$, then
$$\int_a^b u(x)v'(x)\,dx=\big[u(x)v(x)\big]_a^b-\int_a^b u'(x)v(x)\,dx.$$

**Proof.** By the product rule, $\frac d{dx}(uv)=u'v+uv'$, so $u'v+uv'$ has antiderivative $uv$. By FTC, $\int_a^b(u'v+uv')=[uv]_a^b$. Rearranging (linearity of the integral) gives the formula. $\square$

**Standard antiderivatives.** Every line is verified by differentiating the right side (inverse of FTC):

$$\int x^n\,dx=\frac{x^{n+1}}{n+1}\ (n\neq-1),\qquad \int\frac1x\,dx=\ln|x|,\qquad \int e^{ax}\,dx=\frac1a e^{ax},$$
$$\int\sin(ax)\,dx=-\frac1a\cos(ax),\qquad \int\cos(ax)\,dx=\frac1a\sin(ax).$$

---

### The Gaussian integral (needed for the normal distribution)

**Theorem 10.6 (Gaussian integral).** With $I=\int_{-\infty}^{\infty}e^{-x^2/2}\,dx$,
$$I=\sqrt{2\pi}.$$

**Proof.** Because the integrand is positive, $I>0$ and $I^2$ is the iterated integral
$$I^2=\int_{-\infty}^{\infty}\int_{-\infty}^{\infty}e^{-(x^2+y^2)/2}\,dx\,dy.$$
(We use the standard Fubini property: for a nonnegative continuous integrand, the double integral over the plane equals the product of the one-variable integrals.) Compute the double integral using **polar coordinates** $x=r\cos\theta$, $y=r\sin\theta$, where $r\ge0$, $0\le\theta<2\pi$, and the area element is $dx\,dy=r\,dr\,d\theta$ (the extra factor $r$ is the Jacobian of the change of variables). Since $x^2+y^2=r^2$,
$$I^2=\int_0^{2\pi}\int_0^\infty e^{-r^2/2}\,r\,dr\,d\theta.$$
Substitute $u=r^2/2$, $du=r\,dr$: $\int_0^\infty e^{-r^2/2}r\,dr=\int_0^\infty e^{-u}\,du=1$. Hence
$$I^2=\int_0^{2\pi}1\,d\theta=2\pi,$$
and since $I>0$, $I=\sqrt{2\pi}$. $\square$

**More standard integrals (used later).** For $a>0$:

- $\int_0^\infty e^{-ax}\,dx=\frac1a$ (FTC: antiderivative $-e^{-ax}/a$).
- $\int_0^\infty xe^{-ax}\,dx=\frac{1}{a^2}$ (integration by parts with $u=x$, $v'=e^{-ax}$).
- $\int_0^\infty x^2e^{-x^2/2}\,dx=\sqrt{\frac{\pi}{2}}$. Proof: integration by parts with $u=x$, $v'=xe^{-x^2/2}$ gives $[-xe^{-x^2/2}]_0^\infty+\int_0^\infty e^{-x^2/2}\,dx$. The boundary term is $0$ at both ends (at $0$ it is $0$; at $\infty$, $xe^{-x^2/2}\to0$), and the remaining integral is half of the Gaussian integral, $\frac12\sqrt{2\pi}=\sqrt{\pi/2}$. $\square$

With Section 10.1 done, every continuous probability computation in this chapter uses only these verified tools.

---

## 10.2 Random variables and their distributions

> **Definition 10.7 (Random variable).** A **random variable** is a function $X:\Omega\to\mathbb{R}$ that assigns a real number to each outcome of an experiment. For an event/data set $A\subseteq\mathbb{R}$,
> $$\mathbb{P}(X\in A)=\mathbb{P}(\{\omega\in\Omega:X(\omega)\in A\}).$$

**Examples.**

- Roll two dice; $X$ = sum of the two faces. Then $X$ takes values $2,3,\dots,12$, and $\mathbb{P}(X=7)=6/36$.
- Flip $n$ coins; $X$ = number of heads; $\mathbb{P}(X=k)=\binom nk/2^n$ (Example 9.10).
- Pick a random person; $X$ = height in cm (roughly continuous).
- Pick a uniform random number in $[0,1]$; $X$ = that number (continuous).

### Discrete random variables and probability mass functions

> **Definition 10.8 (Discrete random variable and pmf).** $X$ is **discrete** if it takes values in a finite or countably infinite set. Its **probability mass function (pmf)** is
> $$p_X(x)=\mathbb{P}(X=x),\qquad x\in\mathbb{R}.$$
> As a function on all of $\mathbb{R}$, $p_X(x)=0$ for values $x$ not taken by $X$.

**Theorem 10.9 (Properties of a pmf).** A pmf satisfies:

1. $p_X(x)\ge0$ for all $x$;
2. $\sum_{x}p_X(x)=1$, where the sum runs over all values taken by $X$.

**Proof.** Each $p_X(x)$ is a probability, so nonnegative. The events $\{X=x\}$ over the distinct values $x$ of $X$ are pairwise disjoint because $X$ cannot equal two different numbers at once, and their union is $\Omega$ because $X$ always takes some value. Countable additivity (Definition 9.2) gives $\sum_x\mathbb{P}(X=x)=\mathbb{P}(\Omega)=1$. $\square$

**Conversely**, any nonnegative sequence $(p_k)$ summing to $1$ defines a discrete distribution: put $\mathbb{P}(X=x_k)=p_k$ for each value in a finite or countable set $\{x_1,x_2,\dots\}$, and check the probability axioms by summing the $p_k$ over events. (Normalization is $\sum p_k=1$, nonnegativity is given, and disjoint events correspond to disjoint sets of indices, whose sums add.)

**Example 10.10 (Sum of two dice).** With $X=$ sum of two fair dice, the pmf is:

| $x$ | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $p_X(x)$ | 1/36 | 2/36 | 3/36 | 4/36 | 5/36 | 6/36 | 5/36 | 4/36 | 3/36 | 2/36 | 1/36 |

Check: the numerators $1+2+3+4+5+6+5+4+3+2+1=36$, so the probabilities sum to $1$. This is a **triangular** distribution. $\checkmark$

```
  pmf of sum of two dice
   6/36 |           ###
   5/36 |         # ### #
   4/36 |       # # ### # #
   3/36 |     # # # ### # # #
   2/36 |   # # # # ### # # # #
   1/36 | # # # # # ### # # # # #
        +----------------------
         2 3 4 5 6 7 8 9 10 11 12
```

### Cumulative distribution functions

> **Definition 10.11 (CDF).** The **cumulative distribution function (CDF)** of a random variable $X$ is
> $$F_X(x)=\mathbb{P}(X\le x),\qquad x\in\mathbb{R}.$$

**Lemma 10.12 (Continuity of probability).** Let $A_1,A_2,\dots$ be events.

1. If $A_1\subseteq A_2\subseteq\cdots$ and $A=\bigcup_{n=1}^\infty A_n$, then $\mathbb{P}(A_n)\to\mathbb{P}(A)$ as $n\to\infty$.
2. If $A_1\supseteq A_2\supseteq\cdots$ and $A=\bigcap_{n=1}^\infty A_n$, then $\mathbb{P}(A_n)\to\mathbb{P}(A)$.

**Proof.** (1) Define $B_1=A_1$ and $B_k=A_k\setminus A_{k-1}$ for $k\ge2$. The $B_k$ are pairwise disjoint (later points are outside earlier sets), and $\bigcup_{k=1}^\infty B_k=A$ because the $A_n$ are increasing. Also $A_n=\bigcup_{k=1}^n B_k$. Countable additivity gives
$$\mathbb{P}(A)=\sum_{k=1}^\infty\mathbb{P}(B_k)=\lim_{n\to\infty}\sum_{k=1}^n\mathbb{P}(B_k)=\lim_{n\to\infty}\mathbb{P}(A_n),$$
where the middle equality holds because the partial sums $\sum_{k=1}^n\mathbb{P}(B_k)$ are nondecreasing and converge to their supremum, which is the sum of the nonnegative series, and by finite additivity the partial sum equals $\mathbb{P}(A_n)$.

(2) Apply (1) to the complements: $A_1^c\subseteq A_2^c\subseteq\cdots$ and $\bigcup_n A_n^c=(\bigcap_n A_n)^c=A^c$. Part (1) gives $\mathbb{P}(A_n^c)\to\mathbb{P}(A^c)$. Since $\mathbb{P}(A_n)=1-\mathbb{P}(A_n^c)$ and $\mathbb{P}(A)=1-\mathbb{P}(A^c)$ (complement rule), $\mathbb{P}(A_n)\to\mathbb{P}(A)$. $\square$

**Theorem 10.13 (Properties of the CDF).** For any random variable $X$, the CDF $F=F_X$ satisfies:

1. $0\le F(x)\le1$;
2. $F$ is **nondecreasing**: $x\le y\implies F(x)\le F(y)$;
3. $\lim_{x\to-\infty}F(x)=0$ and $\lim_{x\to\infty}F(x)=1$;
4. $F$ is **right-continuous**: $\lim_{h\to0^+}F(x+h)=F(x)$;
5. for $a<b$, $\mathbb{P}(a<X\le b)=F(b)-F(a)$;
6. $\mathbb{P}(X>x)=1-F(x)$.

**Proof.** (1) $F(x)$ is a probability.

(2) If $x\le y$, then $\{X\le x\}\subseteq\{X\le y\}$, so monotonicity of probability (Theorem 9.3(4)) gives $F(x)\le F(y)$.

(3) The events $A_n=\{X\le -n\}$ decrease as $n$ increases, and $\bigcap_n A_n=\varnothing$ because no real number is $\le -n$ for every $n$. By Lemma 10.12(2), $F(-n)=\mathbb{P}(A_n)\to0$. For any $x\to-\infty$, choose integer $n$ with $-n\le x$; then $0\le F(x)\le F(-n)\to0$. Similarly, $B_n=\{X\le n\}$ increase and $\bigcup_n B_n=\Omega$ because every real number is $\le n$ for large enough $n$. Lemma 10.12(1) gives $F(n)\to1$; for $x\ge n$, $1\ge F(x)\ge F(n)\to1$.

(4) Fix $x$ and let $h_m=1/m\downarrow0$. The events $C_m=\{X\le x+1/m\}$ decrease and $\bigcap_m C_m=\{X\le x\}$ (if $X\le x+1/m$ for all $m$ but $X>x$, choose $m$ with $1/m<X-x$ to get a contradiction). Lemma 10.12(2) gives $F(x+1/m)=\mathbb{P}(C_m)\to F(x)$. For general $h\to0^+$, squeeze between multiples of $1/m$ using monotonicity.

(5) The event $\{X\le b\}$ is the disjoint union $\{X\le a\}\cup\{a<X\le b\}$, so $F(b)=F(a)+\mathbb{P}(a<X\le b)$.

(6) $\{X>x\}$ is the complement of $\{X\le x\}$; apply the complement rule. $\square$

**Example 10.14 (CDF of a fair die).** For $X\in\{1,\dots,6\}$ uniform, $F(x)=0$ for $x<1$; $F(x)=k/6$ for $k\le x<k+1$ ($k=1,\dots,5$); $F(x)=1$ for $x\ge6$. This is a step function, jumping by $1/6$ at each integer. The jump at $x$ equals $\mathbb{P}(X=x)$: $F(x)-F(x^-)=\mathbb{P}(X=x)$. $\checkmark$

```
  CDF of a fair die (step function)
   1.0 |                 +--------
   5/6 |             +---+
   4/6 |         +---+
   3/6 |     +---+
   2/6 | +---+
   1/6 | +---+
   0   +-+---+---+---+---+---+---> x
         1   2   3   4   5   6
  Jumps at 1..6; nondecreasing, right-continuous, approaches 0 and 1.
```

### Continuous random variables and probability density functions

> **Definition 10.15 (Continuous random variable and pdf).** $X$ is **continuous** if its CDF can be written as
> $$F_X(x)=\int_{-\infty}^x f_X(t)\,dt$$
> for a function $f_X\ge0$ called the **probability density function (pdf)**, with the normalizing condition
> $$\int_{-\infty}^{\infty}f_X(t)\,dt=1.$$
> Then for $a\le b$,
> $$\mathbb{P}(a<X\le b)=F(b)-F(a)=\int_a^b f_X(t)\,dt,$$
> using additivity of the integral (Section 10.1).

**Key facts.**

1. **Single points have probability zero.** For continuous $X$ and any $x$, $\mathbb{P}(X=x)=\int_x^x f=0$. Consequently $\mathbb{P}(a\le X\le b)=\mathbb{P}(a<X\le b)=\mathbb{P}(a<X<b)=\int_a^b f$; endpoints do not matter.
2. **Density is not probability.** $f_X(x)$ is probability per unit length, not $\mathbb{P}(X=x)$. It can be larger than $1$: for $X$ uniform on $[0,1/2]$, $f=2$ there, and $\mathbb{P}(0.1<X<0.2)=2\cdot0.1=0.2$.
3. **Recovering density from CDF.** If $f$ is continuous at $x$, then $F_X'(x)=f_X(x)$ by the Fundamental Theorem of Calculus (Theorem 10.3(1)).
4. **Zero probability does not mean impossible.** For a continuous distribution, the event $\{X=x\}$ has probability $0$ yet one of its values does occur; probability zero means "negligible area", not "cannot happen".

```
  pdf f(x) and probability as area
        |
        |        /\
   f(x) |      /    \
        |    /        \
        |  /  |   |    \
        +-+---+---+----+--> x
            a       b
   P(a < X < b) = shaded area under the density curve from a to b.
   Total area under the curve over the whole line = 1.
```

**Example 10.16.** Let $X$ have pdf $f(x)=2x$ for $0<x<1$ and $f(x)=0$ otherwise. Check normalization: $\int_0^1 2x\,dx=[x^2]_0^1=1$. The CDF:
$$F(x)=\begin{cases}0,&x<0,\\ x^2,&0\le x<1,\\ 1,&x\ge1.\end{cases}$$
Then $\mathbb{P}(0.5<X\le0.75)=F(0.75)-F(0.5)=0.5625-0.25=0.3125$, or directly $\int_{0.5}^{0.75}2x\,dx=[x^2]_{0.5}^{0.75}=0.3125$. $\checkmark$

---

## 10.3 Expectation and linearity

Expectation is the long-run average value: the weighted average of the possible values, weighted by their probabilities, written as a sum for discrete variables and as an area-weighted integral for continuous ones.

> **Definition 10.17 (Expectation).** 
> - For a discrete random variable $X$ with pmf $p_X$, the **expectation** (mean) is
>   $$\mathbb{E}[X]=\sum_x x\,p_X(x).$$
> - For a continuous random variable $X$ with pdf $f_X$, the **expectation** is
>   $$\mathbb{E}[X]=\int_{-\infty}^{\infty}x\,f_X(x)\,dx.$$
> The expectation **exists** if the sum or integral converges absolutely ($\sum|x|p_X(x)<\infty$ or $\int|x|f_X(x)\,dx<\infty$); otherwise we say the expectation is undefined. All random variables in this book with an expectation have finite absolute moments unless stated otherwise. A random variable is **centered** if $\mathbb{E}[X]=0$.

**Geometric meaning (center of mass).** Imagine the pdf as a wire with mass density $f(x)$ and total mass $1$. The expectation $\int x f(x)\,dx$ is the point where the wire balances.

```
        pdf f(x) (mass density)
             /\
            /  \
           / |  \
  --------+--|-------+------> x
             E[X]
  The balance point (center of mass) is the expectation.
```

**Example 10.18 (Fair die).** $\mathbb{E}[X]=\sum_{k=1}^6 k\cdot\frac16=\frac{1+2+3+4+5+6}{6}=\frac{21}{6}=3.5$. The expectation need not be a possible value: you cannot roll $3.5$. $\checkmark$

**Example 10.19 (Uniform on $[a,b]$).** We will define this pdf formally in Section 10.5; for $f(x)=1/(b-a)$ on $[a,b]$,
$$\mathbb{E}[X]=\int_a^b x\frac{1}{b-a}\,dx=\frac{1}{b-a}\left[\frac{x^2}{2}\right]_a^b=\frac{b^2-a^2}{2(b-a)}=\frac{a+b}{2},$$
where we used $b^2-a^2=(b-a)(b+a)$. The balance point is the midpoint. $\checkmark$

**Theorem 10.20 (Linearity of expectation).** If $X$ and $Y$ have finite expectations and $a,b\in\mathbb{R}$, then
$$\mathbb{E}[aX+bY]=a\,\mathbb{E}[X]+b\,\mathbb{E}[Y].$$
In particular $\mathbb{E}[c]=c$ and $\mathbb{E}[aX+b]=a\mathbb{E}[X]+b$. More generally, for any finite collection $X_1,\dots,X_n$ with finite expectations,
$$\mathbb{E}\!\left[\sum_{i=1}^n a_iX_i\right]=\sum_{i=1}^n a_i\mathbb{E}[X_i].$$
**Linearity holds regardless of whether the variables are independent.**

**Proof (discrete case).** Suppose $X,Y$ are discrete on a finite or countable sample space; let $p(x,y)=\mathbb{P}(X=x,Y=y)$ be their joint pmf (the probability that $X=x$ and $Y=y$ simultaneously). By the law of total probability summed over cases (or direct grouping),
$$\mathbb{E}[aX+bY]=\sum_{x,y}(ax+by)\,p(x,y)=a\sum_{x,y}x\,p(x,y)+b\sum_{x,y}y\,p(x,y).$$
Now $\sum_y p(x,y)=\mathbb{P}(X=x)=p_X(x)$ (summing over all cases for $Y$), so $\sum_{x,y}x p(x,y)=\sum_x x p_X(x)=\mathbb{E}[X]$; similarly the second sum is $\mathbb{E}[Y]$. For the continuous case, the same computation uses the joint density and iterated integrals; or linearity follows directly from linearity of the integral when both are functions of the same variable. Linearity for finitely many variables follows by induction. For the identity $\mathbb{E}[c]=c$, write $c$ as a constant: for discrete, $\sum_x c\,p_X(x)=c\sum_x p_X(x)=c$; for continuous, $\int c f_X(x)\,dx=c\int f_X=c$. $\square$

**Example 10.21 (Sum of two dice without listing $36$ outcomes).** Let $X_1,X_2$ be the faces of two fair dice, each with mean $3.5$. Then $\mathbb{E}[X_1+X_2]=3.5+3.5=7$. We did not need the pmf of the sum or independence. $\checkmark$

**Theorem 10.22 (Expectation of a function of $X$: LOTUS).** For a function $g$ such that $\mathbb{E}[|g(X)|]<\infty$,
$$\mathbb{E}[g(X)]=\sum_x g(x)\,p_X(x)\quad\text{(discrete)},\qquad \mathbb{E}[g(X)]=\int_{-\infty}^{\infty}g(x)\,f_X(x)\,dx\quad\text{(continuous)}.$$
**Proof (discrete).** Let $Y=g(X)$. Group the values of $X$ according to the value $y=g(x)$ they produce:
$$\mathbb{E}[g(X)]=\sum_y y\,\mathbb{P}(Y=y)=\sum_y y\sum_{x:g(x)=y}p_X(x)=\sum_x g(x)\,p_X(x),$$
where the middle equality holds because the events $\{X=x\}$ with $g(x)=y$ are disjoint and their union is $\{Y=y\}$ (finite/countable additivity). For the continuous case, partition the range into small intervals; on each interval $g(x)$ is nearly constant and the sum of probabilities times values converges to $\int g(x)f_X(x)\,dx$. $\square$

**Why LOTUS matters.** To find $\mathbb{E}[X^2]$ you do not need the distribution of $X^2$: just integrate $x^2 f_X(x)$. To find $\mathbb{E}[e^{tX}]$, integrate $e^{tx}f_X(x)$. We use this constantly for variance.

**Definition 10.23 (Indicator variable).** For an event $A$, the **indicator** $\mathbf{1}_A$ is the random variable
$$\mathbf{1}_A=\begin{cases}1,&\text{if }A\text{ occurs},\\0,&\text{if }A\text{ does not occur}.\end{cases}$$

**Theorem 10.24 (Expectation of an indicator).** $\mathbb{E}[\mathbf{1}_A]=\mathbb{P}(A)$, and for events $A_1,\dots,A_n$, the random variable $X=\sum_{i=1}^n\mathbf{1}_{A_i}$ counts how many of the events occur, with
$$\mathbb{E}[X]=\sum_{i=1}^n\mathbb{P}(A_i).$$

**Proof.** $\mathbf{1}_A$ equals $1$ with probability $\mathbb{P}(A)$ and $0$ with probability $1-\mathbb{P}(A)$, so $\mathbb{E}[\mathbf{1}_A]=1\cdot\mathbb{P}(A)+0\cdot(1-\mathbb{P}(A))=\mathbb{P}(A)$. Apply linearity (Theorem 10.20) to the sum. $\square$

**Example 10.25 (Expected number of heads without binomial algebra).** Flip $n$ coins with $\mathbb{P}(\text{head on flip }i)=p_i$. Let $X$ be the total number of heads. Then $X=\sum_{i=1}^n\mathbf{1}_{A_i}$ with $A_i=$ "flip $i$ is heads", so
$$\mathbb{E}[X]=\sum_{i=1}^n\mathbb{P}(A_i)=\sum_{i=1}^n p_i=np\quad\text{when all }p_i=p.$$
No independence was needed. For fair coins ($p=1/2$), $\mathbb{E}[X]=n/2$. $\checkmark$

---

## 10.4 Variance, covariance, and correlation

Expectation locates the center of a distribution; **variance** measures how spread out it is.

> **Definition 10.26 (Variance and standard deviation).** For a random variable $X$ with finite mean $\mu=\mathbb{E}[X]$ and finite second moment,
> $$\operatorname{Var}(X)=\mathbb{E}\big[(X-\mu)^2\big].$$
> The **standard deviation** is $\sigma_X=\sqrt{\operatorname{Var}(X)}$ (in the same units as $X$).

```
   Two distributions with the same mean, different variances
        f                    f
       /\  narrow             /\
      /  \                  /    \
   --/----\---> x        --/------\---> x
       μ                       μ
   small Var(X)              large Var(X)
```

**Theorem 10.27 (Computational formula for variance).**
$$\operatorname{Var}(X)=\mathbb{E}[X^2]-\big(\mathbb{E}[X]\big)^2.$$

**Proof.** Let $\mu=\mathbb{E}[X]$. Expand the square:
$$(X-\mu)^2=X^2-2\mu X+\mu^2.$$
By linearity of expectation (Theorem 10.20) and $\mathbb{E}[\mu^2]=\mu^2$,
$$\operatorname{Var}(X)=\mathbb{E}[X^2]-2\mu\,\mathbb{E}[X]+\mu^2=\mathbb{E}[X^2]-2\mu^2+\mu^2=\mathbb{E}[X^2]-\mu^2. \quad\square$$

**Since $\operatorname{Var}(X)\ge0$**, this formula also proves $\mathbb{E}[X^2]\ge(\mathbb{E}[X])^2$ (a special case of Jensen's inequality; equality iff $X$ is constant).

**Theorem 10.28 (Variance under affine transformations).** For constants $a,b$,
$$\operatorname{Var}(aX+b)=a^2\operatorname{Var}(X).$$
In particular $\operatorname{Var}(X+b)=\operatorname{Var}(X)$ and $\operatorname{Var}(aX)=a^2\operatorname{Var}(X)$. Also $\operatorname{Var}(c)=0$ for a constant $c$.

**Proof.** By linearity, $\mathbb{E}[aX+b]=a\mathbb{E}[X]+b$, so $(aX+b)-\mathbb{E}[aX+b]=a(X-\mathbb{E}[X])$. Hence
$$\operatorname{Var}(aX+b)=\mathbb{E}\big[a^2(X-\mathbb{E}[X])^2\big]=a^2\operatorname{Var}(X).$$
For a constant $c$, $c-\mathbb{E}[c]=0$, so $\operatorname{Var}(c)=0$. $\square$

**Example 10.29 (Fair die).** $\mathbb{E}[X]=7/2$ and $\mathbb{E}[X^2]=\frac{1+4+9+16+25+36}{6}=\frac{91}{6}$. Thus
$$\operatorname{Var}(X)=\frac{91}{6}-\left(\frac72\right)^2=\frac{182-147}{12}=\frac{35}{12}\approx2.917,\qquad \sigma_X=\sqrt{35/12}\approx1.708.$$
$\checkmark$

**Example 10.30 (Uniform on $[a,b]$).** With pdf $1/(b-a)$ on $[a,b]$,
$$\mathbb{E}[X^2]=\frac{1}{b-a}\int_a^b x^2\,dx=\frac{b^3-a^3}{3(b-a)}=\frac{a^2+ab+b^2}{3}.$$
Subtracting $(\mathbb{E}[X])^2=\frac{(a+b)^2}{4}$:
$$\operatorname{Var}(X)=\frac{4(a^2+ab+b^2)-3(a^2+2ab+b^2)}{12}=\frac{a^2-2ab+b^2}{12}=\frac{(b-a)^2}{12}.$$
For the standard uniform on $[0,1]$, mean $1/2$, variance $1/12$. $\checkmark$

### Joint distributions and covariance

For two random variables $X,Y$, the **joint pmf** is $p_{X,Y}(x,y)=\mathbb{P}(X=x,Y=y)$ in the discrete case; in the continuous case a **joint pdf** $f_{X,Y}(x,y)\ge0$ satisfies $\mathbb{P}((X,Y)\in R)=\iint_R f_{X,Y}(x,y)\,dx\,dy$ and $\iint f_{X,Y}=1$. The **marginal** distributions recover the individual variables: $p_X(x)=\sum_y p(x,y)$ and $f_X(x)=\int f_{X,Y}(x,y)\,dy$.

> **Definition 10.31 (Independence of random variables).** $X$ and $Y$ are **independent** if, for all sets $A,B$,
> $$\mathbb{P}(X\in A,\,Y\in B)=\mathbb{P}(X\in A)\,\mathbb{P}(Y\in B).$$
> For discrete variables this is equivalent to $p_{X,Y}(x,y)=p_X(x)p_Y(y)$ for all $x,y$; for continuous variables with densities, to $f_{X,Y}(x,y)=f_X(x)f_Y(y)$ for all $x,y$.

**Theorem 10.32 (Independence makes expectations factor).** If $X,Y$ are independent and $g,h$ are functions with finite expectations, then
$$\mathbb{E}[g(X)h(Y)]=\mathbb{E}[g(X)]\,\mathbb{E}[h(Y)].$$
In particular $\mathbb{E}[XY]=\mathbb{E}[X]\mathbb{E}[Y]$.

**Proof (discrete).** Using the joint pmf and independence,
$$\mathbb{E}[g(X)h(Y)]=\sum_{x,y}g(x)h(y)p_{X,Y}(x,y)=\sum_{x,y}g(x)h(y)p_X(x)p_Y(y)=\left(\sum_x g(x)p_X(x)\right)\left(\sum_y h(y)p_Y(y)\right),$$
which is $\mathbb{E}[g(X)]\mathbb{E}[h(Y)]$ by LOTUS (Theorem 10.22). The continuous case is the same with double integrals, which factor because $f_{X,Y}=f_Xf_Y$. $\square$

> **Definition 10.33 (Covariance).** For $X,Y$ with finite means and variances,
> $$\operatorname{Cov}(X,Y)=\mathbb{E}\big[(X-\mathbb{E}[X])(Y-\mathbb{E}[Y])\big].$$

**Theorem 10.34 (Computational formula).**
$$\operatorname{Cov}(X,Y)=\mathbb{E}[XY]-\mathbb{E}[X]\,\mathbb{E}[Y].$$

**Proof.** Let $\mu_X=\mathbb{E}[X]$, $\mu_Y=\mathbb{E}[Y]$. Expanding,
$$(X-\mu_X)(Y-\mu_Y)=XY-\mu_YX-\mu_XY+\mu_X\mu_Y.$$
Take expectations and use linearity: $\mathbb{E}[XY]-\mu_Y\mu_X-\mu_X\mu_Y+\mu_X\mu_Y=\mathbb{E}[XY]-\mu_X\mu_Y$. $\square$

**Theorem 10.35 (Independent variables are uncorrelated).** If $X,Y$ are independent, then $\operatorname{Cov}(X,Y)=0$. The converse is **false**.

**Proof.** By Theorem 10.32, $\mathbb{E}[XY]=\mathbb{E}[X]\mathbb{E}[Y]$, so the covariance formula gives $0$. For the converse, let $X$ be uniform on $\{-1,0,1\}$ and let $Y=X^2$. Then $\mathbb{E}[X]=0$ and $\mathbb{E}[XY]=\mathbb{E}[X^3]=\frac{-1+0+1}{3}=0$, so $\operatorname{Cov}(X,Y)=0$. But $X$ and $Y$ are dependent: $\mathbb{P}(X=0,Y=1)=0$ whereas $\mathbb{P}(X=0)\mathbb{P}(Y=1)=\frac13\cdot\frac23=\frac29\neq0$. $\square$

**Theorem 10.36 (Properties of covariance).** For random variables with finite variances and constants $a,b,c,d$:

1. $\operatorname{Cov}(X,X)=\operatorname{Var}(X)$;
2. $\operatorname{Cov}(aX+b,\,cY+d)=ac\,\operatorname{Cov}(X,Y)$ (covariance is shift-invariant and scales by the product of slopes);
3. $\operatorname{Cov}(X,Y)=\operatorname{Cov}(Y,X)$;
4. $\operatorname{Var}(X+Y)=\operatorname{Var}(X)+\operatorname{Var}(Y)+2\operatorname{Cov}(X,Y)$;
5. $\operatorname{Var}(aX+bY)=a^2\operatorname{Var}(X)+b^2\operatorname{Var}(Y)+2ab\operatorname{Cov}(X,Y)$.

**Proof.** (1) By definition with $Y=X$, $\operatorname{Cov}(X,X)=\mathbb{E}[(X-\mu_X)^2]=\operatorname{Var}(X)$.

(2) $(aX+b)-\mathbb{E}[aX+b]=a(X-\mathbb{E}[X])$ and $(cY+d)-\mathbb{E}[cY+d]=c(Y-\mathbb{E}[Y])$. Multiply and take expectations: $ac\,\mathbb{E}[(X-\mu_X)(Y-\mu_Y)]=ac\operatorname{Cov}(X,Y)$.

(3) The definition is symmetric in $X,Y$.

(4) Expand around the means: $(X+Y)-\mathbb{E}[X+Y]=(X-\mu_X)+(Y-\mu_Y)$. Squaring and taking expectations,
$$\operatorname{Var}(X+Y)=\mathbb{E}[(X-\mu_X)^2]+\mathbb{E}[(Y-\mu_Y)^2]+2\mathbb{E}[(X-\mu_X)(Y-\mu_Y)],$$
which is $\operatorname{Var}(X)+\operatorname{Var}(Y)+2\operatorname{Cov}(X,Y)$.

(5) Apply (4) to $aX$ and $bY$ and use $\operatorname{Var}(aX)=a^2\operatorname{Var}(X)$ (Theorem 10.28) and $\operatorname{Cov}(aX,bY)=ab\operatorname{Cov}(X,Y)$ from (2). $\square$

**Corollary 10.37 (Variance of a sum).** For random variables $X_1,\dots,X_n$ with finite variances,
$$\operatorname{Var}\!\left(\sum_{i=1}^n X_i\right)=\sum_{i=1}^n\operatorname{Var}(X_i)+2\sum_{1\le i<j\le n}\operatorname{Cov}(X_i,X_j).$$
If the $X_i$ are pairwise independent (in particular if they are mutually independent), all covariances vanish and
$$\operatorname{Var}\!\left(\sum_{i=1}^n X_i\right)=\sum_{i=1}^n\operatorname{Var}(X_i).$$

**Proof.** Expand $\big(\sum_i(X_i-\mathbb{E}X_i)\big)^2=\sum_i(X_i-\mathbb{E}X_i)^2+\sum_{i\neq j}(X_i-\mathbb{E}X_i)(X_j-\mathbb{E}X_j)$ and take expectations. The diagonal terms give $\sum_i\operatorname{Var}(X_i)$; each unordered pair $\{i,j\}$ appears twice (as $(i,j)$ and $(j,i)$), giving $2\sum_{i<j}\operatorname{Cov}(X_i,X_j)$. If the variables are independent, Theorem 10.35 makes every covariance zero. $\square$

**Corollary 10.38 (Variance of the sample mean).** If $X_1,\dots,X_n$ are independent with common variance $\sigma^2$, then the sample mean $\bar X=\frac1n\sum_{i=1}^n X_i$ has
$$\operatorname{Var}(\bar X)=\frac{\sigma^2}{n}.$$
**Proof.** By Theorem 10.28, $\operatorname{Var}(\bar X)=\frac{1}{n^2}\operatorname{Var}(\sum_i X_i)=\frac{1}{n^2}\cdot n\sigma^2=\sigma^2/n$, using Corollary 10.37 for the independent sum. $\square$

**Averaging reduces variance.** The sample mean of $n$ independent measurements has $n$ times smaller variance than a single measurement; this is why averaging and large batches reduce noise. The law of large numbers (Chapter 11) makes this precise.

### Correlation

> **Definition 10.39 (Correlation).** If $\sigma_X>0$ and $\sigma_Y>0$, the **correlation** (Pearson correlation) is
> $$\rho_{X,Y}=\frac{\operatorname{Cov}(X,Y)}{\sigma_X\sigma_Y}\in[-1,1].$$

**Theorem 10.40 (Cauchy–Schwarz for expectations).** If $\mathbb{E}[U^2]<\infty$ and $\mathbb{E}[V^2]<\infty$, then
$$\big|\mathbb{E}[UV]\big|\le\sqrt{\mathbb{E}[U^2]\,\mathbb{E}[V^2]}.$$

**Proof.** If $\mathbb{E}[V^2]=0$, then $\mathbb{E}[(tV)^2]=0$ for all $t$, so the inequality reduces to $0\le0$ (and $V=0$ with probability $1$, so $UV=0$ with probability $1$). Assume $\mathbb{E}[V^2]>0$. For every real $t$, the nonnegative random variable $(U-tV)^2$ has nonnegative expectation:
$$0\le\mathbb{E}[(U-tV)^2]=\mathbb{E}[U^2]-2t\mathbb{E}[UV]+t^2\mathbb{E}[V^2].$$
The right side is a quadratic in $t$ with positive leading coefficient that is never negative, so its discriminant is $\le0$:
$$\big(2\mathbb{E}[UV]\big)^2-4\,\mathbb{E}[U^2]\,\mathbb{E}[V^2]\le0,$$
which rearranges to $\mathbb{E}[UV]^2\le\mathbb{E}[U^2]\mathbb{E}[V^2]$. Taking square roots gives the bound. $\square$

**Theorem 10.41 ($-1\le\rho_{X,Y}\le1$).** Apply Theorem 10.40 to $U=X-\mathbb{E}[X]$, $V=Y-\mathbb{E}[Y]$: then $|\operatorname{Cov}(X,Y)|\le\sigma_X\sigma_Y$, so $|\rho_{X,Y}|\le1$. Moreover $|\rho_{X,Y}|=1$ if and only if $Y=aX+b$ for some constants $a\neq0,b$ (with probability $1$). $\square$ (For the "if" direction, compute directly: $\operatorname{Cov}(X,aX+b)=a\operatorname{Var}(X)$ and $\sigma_Y=|a|\sigma_X$, so $\rho=\operatorname{sign}(a)$. Equality in Cauchy–Schwarz forces $U=tV$ as in the proof, hence $Y$ is an affine function of $X$.)

**Interpretation.** $\rho>0$ means $X$ and $Y$ tend to increase together; $\rho<0$ means one tends to decrease as the other increases; $\rho=0$ means **uncorrelated** (no linear association), which is weaker than independence. Correlation measures only linear relationship and is not causation.

```
   scatter plots
   ρ close to +1          ρ close to -1          ρ close to 0 (dependent!)
     y |    *                y | *                  y |  *    *
       |   *                   |  *                   |     *
       |  *                    | *                    | *    *
       | *                     |*                     |    *
       +------> x              +------> x             +------> x
   points near a line      downward line         cloud / parabola: no linear trend
```

**Example 10.42 (Bernoulli variance and binomial variance via indicators).** Let $X\sim\operatorname{Bernoulli}(p)$ (so $X=1$ with probability $p$, $X=0$ with probability $1-p$). Then $\mathbb{E}[X]=p$ and $\mathbb{E}[X^2]=p$, so
$$\operatorname{Var}(X)=p-p^2=p(1-p).$$
Now flip $n$ independent coins with common head probability $p$, and let $T=\sum_{i=1}^n\mathbf{1}_{A_i}$ be the number of heads. The indicators $\mathbf{1}_{A_i}$ are independent (the flips are independent), each has variance $p(1-p)$, so Corollary 10.37 gives
$$\operatorname{Var}(T)=np(1-p).$$
This is the variance of the binomial distribution. For two dice, $X=X_1+X_2$ with independent faces, $\operatorname{Var}(X)=2\cdot\frac{35}{12}=\frac{35}{6}\approx5.833$. $\checkmark$

---

## 10.5 The standard distributions

This section introduces the distributions that appear most often in AI and in USAAIO Round 1: Bernoulli, binomial, Poisson, uniform, exponential, and Gaussian. For each we give the pmf or pdf, verify it integrates/sums to $1$, and derive the mean and variance.

### Discrete distributions

> **Definition 10.43 (Bernoulli distribution).** $X\sim\operatorname{Bernoulli}(p)$ ($0\le p\le1$) takes only values $1$ and $0$:
> $$\mathbb{P}(X=1)=p,\qquad \mathbb{P}(X=0)=1-p.$$
> It models a single yes/no trial (coin flip, click/no click, spam/not spam).

We proved in Example 10.42: $\mathbb{E}[X]=p$ and $\operatorname{Var}(X)=p(1-p)$.

> **Definition 10.44 (Binomial distribution).** $X\sim\operatorname{Binomial}(n,p)$ is the number of successes in $n$ independent Bernoulli($p$) trials:
> $$\mathbb{P}(X=k)=\binom nk p^k(1-p)^{n-k},\qquad k=0,1,\dots,n.$$

**Theorem 10.45 (Binomial pmf, mean, variance).** The binomial probabilities sum to $1$; moreover
$$\mathbb{E}[X]=np,\qquad \operatorname{Var}(X)=np(1-p).$$

**Proof.** By the binomial theorem (Chapter 0),
$$\sum_{k=0}^n\binom nk p^k(1-p)^{n-k}=(p+(1-p))^n=1.$$
Write $X=\sum_{i=1}^n\mathbf{1}_{A_i}$ where $A_i$ is success on trial $i$. Each indicator is Bernoulli($p$), independent across trials, with mean $p$ and variance $p(1-p)$. By linearity (Theorem 10.24), $\mathbb{E}[X]=np$. By Corollary 10.37 for independent variables, $\operatorname{Var}(X)=\sum_{i=1}^n p(1-p)=np(1-p)$. $\square$

```
  Binomial(10, 0.3) pmf
   0.27 |       ###
   0.24 |       ###
   0.20 |     #######
   0.17 |     #######
   0.12 |   ###########
   0.08 |  #############
   0.04 | #################
   0.00 +----------------------
         0 1 2 3 4 5 6 7 8 9 10
   Center near np = 3; spread ~ sqrt(np(1-p)).
```

> **Definition 10.46 (Poisson distribution).** For $\lambda>0$, $X\sim\operatorname{Poisson}(\lambda)$ takes values $k=0,1,2,\dots$ with
> $$\mathbb{P}(X=k)=e^{-\lambda}\frac{\lambda^k}{k!}.$$
> It models counts of rare events in a fixed interval (emails per hour, typos per page, photons per pixel).

**Lemma 10.47 (Exponential series).** For every real $x$, the series $S(x)=\sum_{k=0}^\infty\frac{x^k}{k!}$ converges, satisfies $S'(x)=S(x)$, $S(0)=1$, and equals $e^x$.

**Proof (sketch).** The ratio of consecutive terms has absolute value $|x|/(k+1)\to0$, so the series converges for all $x$ (ratio test). Power series may be differentiated term by term inside their interval of convergence, giving
$$S'(x)=\sum_{k=1}^\infty\frac{k x^{k-1}}{k!}=\sum_{j=0}^\infty\frac{x^j}{j!}=S(x),$$
with $j=k-1$. Now compute $\frac d{dx}(e^{-x}S(x))$ by the product rule: $e^{-x}(S'(x)-S(x))=0$. So $e^{-x}S(x)=C$ is constant; at $x=0$, $C=e^0S(0)=1$. Hence $S(x)=e^x$. $\square$

**Theorem 10.48 (Poisson normalization, mean, variance).** The Poisson pmf sums to $1$, and
$$\mathbb{E}[X]=\lambda,\qquad \operatorname{Var}(X)=\lambda.$$

**Proof.** Normalization: by Lemma 10.47,
$$\sum_{k=0}^\infty e^{-\lambda}\frac{\lambda^k}{k!}=e^{-\lambda}\sum_{k=0}^\infty\frac{\lambda^k}{k!}=e^{-\lambda}e^\lambda=1.$$
Mean: using the same series with index shift $j=k-1$,
$$\mathbb{E}[X]=\sum_{k=0}^\infty k\,e^{-\lambda}\frac{\lambda^k}{k!}=e^{-\lambda}\sum_{k=1}^\infty\frac{\lambda^k}{(k-1)!}=e^{-\lambda}\lambda\sum_{j=0}^\infty\frac{\lambda^j}{j!}=\lambda.$$
For the variance, use $k^2=k(k-1)+k$. First compute the falling factorial moment:
$$\mathbb{E}[X(X-1)]=\sum_{k=2}^\infty k(k-1)e^{-\lambda}\frac{\lambda^k}{k!}=e^{-\lambda}\sum_{k=2}^\infty\frac{\lambda^k}{(k-2)!}=e^{-\lambda}\lambda^2\sum_{j=0}^\infty\frac{\lambda^j}{j!}=\lambda^2.$$
Hence $\mathbb{E}[X^2]=\mathbb{E}[X(X-1)]+\mathbb{E}[X]=\lambda^2+\lambda$, so $\operatorname{Var}(X)=\mathbb{E}[X^2]-(\mathbb{E}X)^2=\lambda^2+\lambda-\lambda^2=\lambda$. $\square$

**Proposition 10.49 (Poisson as a limit of binomial).** If $X_n\sim\operatorname{Binomial}(n,\lambda/n)$ with fixed $\lambda>0$, then for each fixed $k\ge0$,
$$\mathbb{P}(X_n=k)\longrightarrow e^{-\lambda}\frac{\lambda^k}{k!}.$$

**Proof.** For fixed $k$,
$$\mathbb{P}(X_n=k)=\frac{n(n-1)\cdots(n-k+1)}{k!}\left(\frac{\lambda}{n}\right)^k\left(1-\frac{\lambda}{n}\right)^{n-k}.$$
Write this as
$$\frac{n(n-1)\cdots(n-k+1)}{n^k}\cdot\frac{\lambda^k}{k!}\cdot\left(1-\frac{\lambda}{n}\right)^n\cdot\left(1-\frac{\lambda}{n}\right)^{-k}.$$
As $n\to\infty$: the first factor has $k$ factors each tending to $1$, so it tends to $1$; $\lambda^k/k!$ is constant; $(1-\lambda/n)^n\to e^{-\lambda}$ (taking logarithms, $n\ln(1-\lambda/n)=-\lambda\cdot\frac{\ln(1-\lambda/n)}{-\lambda/n}\to-\lambda$ by the derivative of $\ln$ at $1$ from Theorem 7.21, then exponentiating); and $(1-\lambda/n)^{-k}\to1$. Multiplying limits gives $e^{-\lambda}\lambda^k/k!$. $\square$

**Plain English.** Many independent rare events (each with probability $\lambda/n$ in $n$ trials) look Poisson with rate $\lambda$. This is why Poisson counts "arrivals" (clicks, calls, defects).

### Continuous distributions

> **Definition 10.50 (Uniform distribution on $[a,b]$).** For $a<b$, $X\sim\operatorname{Uniform}(a,b)$ has pdf
> $$f(x)=\begin{cases}\dfrac{1}{b-a},&a\le x\le b,\\0,&\text{otherwise.}\end{cases}$$
> Probability is length divided by total length: $\mathbb{P}(c\le X\le d)=(d-c)/(b-a)$ for $[c,d]\subseteq[a,b]$.

Normalization: $\int_a^b\frac{1}{b-a}dx=1$. We computed in Examples 10.19 and 10.30:
$$\mathbb{E}[X]=\frac{a+b}{2},\qquad \operatorname{Var}(X)=\frac{(b-a)^2}{12}.$$
For $[0,1]$: mean $1/2$, variance $1/12$. $\checkmark$

> **Definition 10.51 (Exponential distribution).** For rate $\lambda>0$, $X\sim\operatorname{Exponential}(\lambda)$ has pdf
> $$f(x)=\begin{cases}\lambda e^{-\lambda x},&x\ge0,\\0,&x<0.\end{cases}$$
> It models waiting times (time until next event in a Poisson process, time between arrivals).

**Theorem 10.52 (Exponential: CDF, moments, memoryless property).** For $X\sim\operatorname{Exponential}(\lambda)$:

1. $F(x)=1-e^{-\lambda x}$ for $x\ge0$ (and $0$ for $x<0$);
2. $\mathbb{E}[X]=1/\lambda$ and $\operatorname{Var}(X)=1/\lambda^2$;
3. **Memoryless:** for $s,t\ge0$, $\mathbb{P}(X>s+t\mid X>s)=\mathbb{P}(X>t)$.

**Proof.** (1) For $x\ge0$, $F(x)=\int_0^x\lambda e^{-\lambda t}dt=[-e^{-\lambda t}]_0^x=1-e^{-\lambda x}$. Normalization: $F(\infty)=1$.

(2) Integration by parts (Theorem 10.5) with $u=x$, $v'(x)=\lambda e^{-\lambda x}$, $v=-e^{-\lambda x}$:
$$\mathbb{E}[X]=\int_0^\infty x\lambda e^{-\lambda x}dx=\big[-xe^{-\lambda x}\big]_0^\infty+\int_0^\infty e^{-\lambda x}dx=0+\frac1\lambda.$$
The boundary term is $0$ at $0$ and vanishes at $\infty$ because exponentials dominate polynomials. For the second moment, the same parts with $u=x^2$, $v=-e^{-\lambda x}$:
$$\mathbb{E}[X^2]=\big[-x^2e^{-\lambda x}\big]_0^\infty+2\int_0^\infty xe^{-\lambda x}dx=0+\frac2\lambda\mathbb{E}[X]=\frac{2}{\lambda^2}.$$
Hence $\operatorname{Var}(X)=\frac{2}{\lambda^2}-\frac{1}{\lambda^2}=\frac{1}{\lambda^2}$.

(3) For $s,t\ge0$, $\mathbb{P}(X>s)=e^{-\lambda s}$ and $\mathbb{P}(X>s+t)=e^{-\lambda(s+t)}$. By conditional probability,
$$\mathbb{P}(X>s+t\mid X>s)=\frac{\mathbb{P}(X>s+t\text{ and }X>s)}{\mathbb{P}(X>s)}=\frac{\mathbb{P}(X>s+t)}{\mathbb{P}(X>s)}=\frac{e^{-\lambda(s+t)}}{e^{-\lambda s}}=e^{-\lambda t}=\mathbb{P}(X>t). \quad\square$$
The memoryless property says: if you have already waited $s$ minutes, the remaining wait has the same distribution as if you had just started. It is the continuous analog of flipping coins until the first head (geometric distribution).

```
  Exponential pdf for λ=1
   1.0 |*
   0.7 | *
   0.5 |   *
   0.3 |      *
   0.2 |          *   *
   0.1 |                 *   *   *
       +--------------------------------> x
        0   1   2   3   4   5   6   7
  Decays quickly; most mass near 0; tail P(X > t) = e^{-λt}.
```

> **Definition 10.53 (Gaussian / normal distribution).** $X\sim\mathcal{N}(\mu,\sigma^2)$ with mean $\mu\in\mathbb{R}$ and variance parameter $\sigma^2>0$ has pdf
> $$f(x)=\frac{1}{\sqrt{2\pi}\,\sigma}\exp\!\left(-\frac{(x-\mu)^2}{2\sigma^2}\right),\qquad x\in\mathbb{R}.$$
> For $\mu=0,\sigma=1$, this is the **standard normal** density $\varphi(x)=\frac{1}{\sqrt{2\pi}}e^{-x^2/2}$.

**Theorem 10.54 (Gaussian pdf, mean, variance, standardization).** The Gaussian density integrates to $1$, and if $X\sim\mathcal{N}(\mu,\sigma^2)$ then
$$\mathbb{E}[X]=\mu,\qquad \operatorname{Var}(X)=\sigma^2.$$
Moreover $Z=(X-\mu)/\sigma$ has the standard normal distribution $\mathcal{N}(0,1)$.

**Proof.** Normalization: substitute $z=(x-\mu)/\sigma$, $dx=\sigma\,dz$:
$$\int_{-\infty}^\infty f(x)\,dx=\frac{1}{\sqrt{2\pi}\sigma}\int_{-\infty}^\infty e^{-z^2/2}\,\sigma\,dz=\frac{1}{\sqrt{2\pi}}\cdot\sqrt{2\pi}=1$$
by the Gaussian integral (Theorem 10.6).

Mean: with the same substitution $x=\mu+\sigma z$,
$$\mathbb{E}[X]=\int_{-\infty}^\infty(\mu+\sigma z)\varphi(z)\,dz=\mu\int_{-\infty}^\infty\varphi(z)\,dz+\sigma\int_{-\infty}^\infty z\varphi(z)\,dz.$$
The first integral is $1$. The second is $0$: $z\varphi(z)$ is an **odd** function ($z\mapsto-z$ negates it), and the integral over symmetric limits of an integrable odd function cancels. Hence $\mathbb{E}[X]=\mu$.

Variance: $\mathbb{E}[(X-\mu)^2]=\sigma^2\mathbb{E}[Z^2]$ where $Z=(X-\mu)/\sigma$. Compute
$$\mathbb{E}[Z^2]=\frac{1}{\sqrt{2\pi}}\int_{-\infty}^\infty z^2e^{-z^2/2}\,dz=\frac{2}{\sqrt{2\pi}}\int_0^\infty z^2e^{-z^2/2}\,dz.$$
From Section 10.1, $\int_0^\infty z^2e^{-z^2/2}\,dz=\sqrt{\pi/2}$. Therefore
$$\mathbb{E}[Z^2]=\frac{2}{\sqrt{2\pi}}\sqrt{\frac\pi2}=\frac{2\sqrt\pi}{\sqrt{2\pi}\sqrt2}=1.$$
So $\operatorname{Var}(X)=\sigma^2\cdot1=\sigma^2$.

Standardization: for any real $z$,
$$\mathbb{P}(Z\le z)=\mathbb{P}\!\left(\frac{X-\mu}{\sigma}\le z\right)=\mathbb{P}(X\le\mu+\sigma z)=\int_{-\infty}^{\mu+\sigma z}f(x)\,dx.$$
Substitute $x=\mu+\sigma u$: the integral becomes $\int_{-\infty}^{z}\frac{1}{\sqrt{2\pi}}e^{-u^2/2}\,du=\int_{-\infty}^z\varphi(u)\,du$, which is the standard normal CDF. $\square$

**Numerical reference (68–95–99.7 rule).** For $Z\sim\mathcal{N}(0,1)$, numerical integration gives $\mathbb{P}(|Z|\le1)\approx0.6827$, $\mathbb{P}(|Z|\le2)\approx0.9545$, $\mathbb{P}(|Z|\le3)\approx0.9973$. These numbers are approximations from evaluating the integral, not exact identities.

```
  Standard normal density φ(z) (bell curve)
            |         _
   0.40 |       /   \
        |      /     \
        |    _/       \_
        |  _/  ~68%    \_
        | /  ~95%        \
        |/  ~99.7%        \
        +----+----+----+----+----> z
           -3  -2  -1   0   1   2   3
  Symmetric around 0; inflection points at ±1; most mass within ±2.
```

### Summary table

| Distribution | pmf / pdf | Mean | Variance |
|---|---|---|---|
| Bernoulli($p$) | $\mathbb{P}(X=1)=p$, $\mathbb{P}(X=0)=1-p$ | $p$ | $p(1-p)$ |
| Binomial($n,p$) | $\binom nk p^k(1-p)^{n-k}$ | $np$ | $np(1-p)$ |
| Poisson($\lambda$) | $e^{-\lambda}\lambda^k/k!$ | $\lambda$ | $\lambda$ |
| Uniform($a,b$) | $\frac{1}{b-a}$ on $[a,b]$ | $\frac{a+b}{2}$ | $\frac{(b-a)^2}{12}$ |
| Exponential($\lambda$) | $\lambda e^{-\lambda x}$, $x\ge0$ | $1/\lambda$ | $1/\lambda^2$ |
| Gaussian($\mu,\sigma^2$) | $\frac{1}{\sqrt{2\pi}\sigma}e^{-(x-\mu)^2/(2\sigma^2)}$ | $\mu$ | $\sigma^2$ |

---

## 10.6 Maximum likelihood estimation

Statisticians and machines learn unknown parameters of a distribution from data. **Maximum likelihood estimation** chooses the parameter values under which the observed data are most probable.

> **Definition 10.55 (IID data and likelihood).** Data $x_1,\dots,x_n$ are **iid** (independent and identically distributed) from a distribution with parameter $\theta$ if they are independent and each has the same pmf or pdf $f_\theta$. The **likelihood** is
> $$L(\theta)=\prod_{i=1}^n f_\theta(x_i),$$
> viewed as a function of $\theta$ with the data fixed. (In the discrete case, $L(\theta)$ is the joint probability of observing the data; in the continuous case, it is the joint density.) The **log-likelihood** is
> $$\ell(\theta)=\ln L(\theta)=\sum_{i=1}^n\ln f_\theta(x_i).$$
> The **maximum likelihood estimate (MLE)** is
> $$\hat\theta=\arg\max_\theta L(\theta)=\arg\max_\theta \ell(\theta).$$

**Why use the log?** $\ln$ is strictly increasing, so it does not change where a positive function is maximized; and $\ln\prod f_\theta(x_i)=\sum_i\ln f_\theta(x_i)$ turns a product into a sum. Also $\ell'(\theta)=\sum_i\frac{f_\theta'(x_i)}{f_\theta(x_i)}=\frac{\partial}{\partial\theta}\ln f_\theta(x_i)$ summed.

**Example 10.56 (Bernoulli MLE).** Toss a coin $n$ times independently with unknown head probability $p$. Data: $x_1,\dots,x_n\in\{0,1\}$ with $k=\sum_i x_i$ heads. The likelihood is
$$L(p)=\prod_{i=1}^n p^{x_i}(1-p)^{1-x_i}=p^k(1-p)^{n-k}.$$
Taking logs: $\ell(p)=k\ln p+(n-k)\ln(1-p)$. For $0<p<1$,
$$\ell'(p)=\frac{k}{p}-\frac{n-k}{1-p}=0\iff k(1-p)=p(n-k)\iff k=np\iff p=\frac{k}{n}.$$
Check it is a maximum: $\ell''(p)=-\frac{k}{p^2}-\frac{n-k}{(1-p)^2}<0$ (for $0<k<n$), so $\ell$ is strictly concave and the critical point is the unique maximizer. If $k=0$, $L(p)=(1-p)^n$ is maximized at $p=0$; if $k=n$, $L(p)=p^n$ is maximized at $p=1$. In all cases,
$$\hat p=\frac{k}{n}.$$
So the MLE of a Bernoulli probability is the empirical fraction of successes. $\checkmark$

**Example 10.57 (Gaussian MLE).** Data $x_1,\dots,x_n$ are iid $\mathcal{N}(\mu,\sigma^2)$, with both parameters unknown. Let $S=\sum_{i=1}^n(x_i-\bar x)^2$ where $\bar x=\frac1n\sum_i x_i$. The log-likelihood is
$$\ell(\mu,v)=-\frac n2\ln(2\pi)-\frac n2\ln v-\frac{1}{2v}\sum_{i=1}^n(x_i-\mu)^2,$$
where $v=\sigma^2>0$.

**Step 1: maximize over $\mu$ for fixed $v$.**
$$\frac{\partial\ell}{\partial\mu}=\frac1v\sum_{i=1}^n(x_i-\mu)=\frac1v\left(\sum_i x_i-n\mu\right)=0\iff\mu=\bar x.$$
The second derivative is $-n/v<0$, so this is the unique maximum in $\mu$.

**Step 2: substitute $\mu=\bar x$ and maximize over $v$.** Using $\sum_i(x_i-\bar x)^2=S$,
$$\ell(\bar x,v)=-\frac n2\ln(2\pi)-\frac n2\ln v-\frac{S}{2v}.$$
Differentiate in $v$:
$$\frac{\partial\ell}{\partial v}=-\frac{n}{2v}+\frac{S}{2v^2}=0\iff \frac{S}{2v^2}=\frac{n}{2v}\iff v=\frac{S}{n}.$$
At $v=S/n$, the second derivative is
$$\frac{\partial^2\ell}{\partial v^2}=\frac{n}{2v^2}-\frac{S}{v^3}\Big|_{v=S/n}=\frac{n^3}{2S^2}-\frac{n^3}{S^2}=-\frac{n^3}{2S^2}<0,$$
and $\ell\to-\infty$ as $v\to0^+$ or $v\to\infty$, so $v=S/n$ is the unique global maximum (assuming $S>0$, i.e. not all data equal). Therefore
$$\hat\mu=\bar x=\frac1n\sum_{i=1}^n x_i,\qquad \hat\sigma^2=\frac1n\sum_{i=1}^n(x_i-\bar x)^2.$$
**Note:** the denominator is $n$, not $n-1$. The MLE variance is the average squared deviation from the sample mean; the unbiased estimator divides by $n-1$ (Chapter 11 discusses unbiasedness). $\checkmark$

**Example 10.58 (Uniform MLE — a boundary maximum).** Data $x_1,\dots,x_n$ are iid $\operatorname{Uniform}(0,\theta)$ with $\theta>0$ unknown. For each $x_i$, $f_\theta(x_i)=1/\theta$ if $0\le x_i\le\theta$, and $0$ otherwise. Hence
$$L(\theta)=\begin{cases}\theta^{-n},&\theta\ge M=\max_i x_i,\\0,&\theta<M.\end{cases}$$
On $[M,\infty)$, $\theta^{-n}$ is strictly decreasing in $\theta$ (since $n>0$), so its maximum occurs at the left endpoint $\theta=M$. Thus
$$\hat\theta=\max_{1\le i\le n}x_i.$$
The derivative method fails here: the maximum sits at the boundary where the support cuts off, and the likelihood is not differentiable there. Always check the boundary and support constraints. $\checkmark$

**Example 10.59 (Poisson and exponential MLE).** 

- Poisson($\lambda$): $\ell(\lambda)=\sum_i(-\lambda+x_i\ln\lambda-\ln(x_i!))=-n\lambda+\left(\sum_i x_i\right)\ln\lambda+\text{const}$. $\ell'(\lambda)=-n+\frac{\sum x_i}{\lambda}=0\iff\hat\lambda=\bar x$. $\ell''(\lambda)=-\frac{\sum x_i}{\lambda^2}<0$, so it is a maximum (assuming $\sum x_i>0$; if all $x_i=0$, $\hat\lambda=0$ on the boundary).
- Exponential($\lambda$): $\ell(\lambda)=n\ln\lambda-\lambda\sum_i x_i$. $\ell'(\lambda)=\frac n\lambda-\sum x_i=0\iff\hat\lambda=\frac{1}{\bar x}$. $\ell''(\lambda)=-\frac{n}{\lambda^2}<0$, so it is a maximum. $\checkmark$

**Connection to machine learning losses.** Minimizing a loss is often maximizing a likelihood:

- **Gaussian noise + least squares:** If $y_i=\mathbf{w}^\top\mathbf{x}_i+\varepsilon_i$ with $\varepsilon_i\sim\mathcal{N}(0,\sigma^2)$ iid, the negative log-likelihood for $\mathbf{w}$ is (up to constants) $\frac{1}{2\sigma^2}\sum_i(y_i-\mathbf{w}^\top\mathbf{x}_i)^2$, exactly squared-error loss (Example 8.30's mean squared error).
- **Categorical output + cross-entropy:** For a model predicting class probabilities $\mathbf{p}=\operatorname{softmax}(\mathbf{z})$ with one-hot target $\mathbf{y}$, the negative log-likelihood of the observed class is $-\ln p_k=-\sum_i y_i\ln p_i$, the cross-entropy loss of Theorem 8.28, whose gradient is $\mathbf{p}-\mathbf{y}$.
- **Bernoulli output + logistic loss:** With $p=\sigma(z)$ from the sigmoid (Definition 8.26), the negative log-likelihood for label $y\in\{0,1\}$ is $-y\ln\sigma(z)-(1-y)\ln(1-\sigma(z))$, minimized by pushing $z$ toward the correct label.

So maximum likelihood is not an abstract statistics topic: the standard losses of regression and classification are negative log-likelihoods.

---

## 10.7 Common mistakes

1. **Treating a pdf value as a probability.** $f_X(x)$ is density; only integrals over intervals are probabilities. $f_X(x)$ can exceed $1$, and for continuous $X$, $\mathbb{P}(X=x)=0$ for every $x$.
2. **Saying $\mathbb{P}(X=x)=0$ means $X=x$ is impossible.** Continuous variables have probability zero at every single point, yet take some value. Endpoints do not matter for continuous probabilities: $\mathbb{P}(a\le X\le b)=\mathbb{P}(a<X<b)$.
3. **Using a sum where an integral is needed (or vice versa).** Check whether the distribution is discrete (pmf) or continuous (pdf).
4. **Forgetting support and normalization.** A valid pmf must be nonnegative and sum to $1$; a valid pdf must be nonnegative and integrate to $1$ over its support (e.g., $f=0$ outside $[a,b]$).
5. **Variance formula sign mistakes.** $\operatorname{Var}(X)=\mathbb{E}[X^2]-(\mathbb{E}[X])^2$, not $\mathbb{E}[X^2]-\mathbb{E}[X^2]$ or $\mathbb{E}[X]^2-\mathbb{E}[X^2]$.
6. **Confusing variance and standard deviation units.** $\operatorname{Var}(aX)=a^2\operatorname{Var}(X)$ and $\sigma_{aX}=|a|\sigma_X$ (not $a\sigma_X$ for negative $a$).
7. **Adding variances of dependent variables.** $\operatorname{Var}(X+Y)=\operatorname{Var}(X)+\operatorname{Var}(Y)+2\operatorname{Cov}(X,Y)$; dropping the covariance is valid only when $X,Y$ are uncorrelated (e.g., independent).
8. **Assuming zero covariance means independence.** Uncorrelated means no linear trend; $Y=X^2$ with symmetric $X$ has covariance $0$ but is completely dependent (Theorem 10.35).
9. **Expectation linearity needs no independence, but variance additivity does.** $\mathbb{E}[X+Y]=\mathbb{E}[X]+\mathbb{E}[Y]$ always; $\operatorname{Var}(X+Y)=\operatorname{Var}X+\operatorname{Var}Y$ needs zero covariance.
10. **Confusing $\rho$ with slope or causation.** Correlation is scale-free, symmetric, measures only linear association, and lies in $[-1,1]$; two variables can be strongly correlated without one causing the other.
11. **In the Gaussian MLE, using $n-1$ or forgetting to optimize $\mu$ first.** The MLE divides $S$ by $n$; it comes from maximizing $\ell(\mu,v)$ jointly, giving $\hat\mu=\bar x$ and $\hat\sigma^2=S/n$.
12. **Setting a derivative to zero and declaring a maximum without checking.** Check second derivative or boundary; Example 10.58 (uniform) has its maximum at the boundary $\theta=\max x_i$ where the likelihood is discontinuous/non-differentiable.
13. **MLE for rate vs mean.** For Exponential($\lambda$) the MLE of the rate is $1/\bar x$; the MLE of the mean $1/\lambda$ is $\bar x$ (by the invariance property of MLEs: the MLE of $g(\theta)$ is $g(\hat\theta)$).
14. **Using $\ln$ of a zero likelihood.** If the model assigns probability $0$ to an observed value, $L=0$ and $\ell=-\infty$; such parameters cannot be MLEs. Keep logs of valid positive densities only.

---

## 10.8 Check yourself

**Problem 10.1.** $X$ takes values $-1,0,2$ with probabilities $0.2,0.5,0.3$. Verify the pmf is valid and compute $\mathbb{E}[X]$, $\operatorname{Var}(X)$, and $\sigma_X$.

**Problem 10.2.** A random variable has CDF $F(x)=0$ for $x<0$, $F(x)=x^2/4$ for $0\le x\le2$, and $F(x)=1$ for $x>2$. (a) Find the pdf $f(x)$. (b) Compute $\mathbb{P}(0.5<X<1.5)$. (c) Compute $\mathbb{E}[X]$ and $\operatorname{Var}(X)$.

**Problem 10.3.** Roll $100$ fair dice and let $X$ be the sum. Find $\mathbb{E}[X]$, $\operatorname{Var}(X)$, and $\sigma_X$.

**Problem 10.4.** $X\sim\operatorname{Binomial}(20,0.1)$. Compute $\mathbb{E}[X]$, $\operatorname{Var}(X)$, and $\mathbb{P}(X=0)$.

**Problem 10.5.** $X\sim\operatorname{Poisson}(3)$. Compute $\mathbb{P}(X=0)$, $\mathbb{P}(X=2)$, and $\operatorname{Var}(X)$.

**Problem 10.6.** $X\sim\operatorname{Uniform}(2,6)$. Compute $\mathbb{E}[X]$, $\operatorname{Var}(X)$, $\mathbb{P}(X<3)$, and $\mathbb{P}(2.5<X<5)$.

**Problem 10.7.** $X\sim\operatorname{Exponential}(2)$. Compute $\mathbb{P}(X>1)$, $\mathbb{P}(X>3\mid X>1)$, and $\operatorname{Var}(X)$.

**Problem 10.8.** $X\sim\mathcal{N}(10,4)$ (so $\sigma=2$). Find $\mathbb{P}(8\le X\le12)$ and $\mathbb{P}(X>12)$ using the 68–95–99.7 approximations.

**Problem 10.9.** The joint pmf of $X,Y$ is given by $\mathbb{P}(0,0)=0.2$, $\mathbb{P}(0,1)=0.3$, $\mathbb{P}(1,0)=0.1$, $\mathbb{P}(1,1)=0.4$. Compute the marginals, $\mathbb{E}[X]$, $\mathbb{E}[Y]$, $\operatorname{Cov}(X,Y)$, and $\rho_{X,Y}$.

**Problem 10.10.** $X,Y$ are independent with $\operatorname{Var}(X)=4$, $\operatorname{Var}(Y)=9$. (a) Compute $\operatorname{Var}(2X-3Y)$. (b) Now suppose instead $\operatorname{Cov}(X,Y)=2$. Compute $\operatorname{Var}(2X-3Y)$.

**Problem 10.11.** A coin is tossed $10$ times independently and shows $7$ heads. Find the Bernoulli MLE $\hat p$ and verify it maximizes the log-likelihood.

**Problem 10.12.** Data $2,4,6,8$ are modeled as iid $\mathcal{N}(\mu,\sigma^2)$. Compute the MLE $(\hat\mu,\hat\sigma^2)$.

**Problem 10.13.** Data $0.3,1.2,0.7,2.1$ are modeled as iid $\operatorname{Uniform}(0,\theta)$. Find $\hat\theta$ and explain why the sample mean is not the MLE.

**Problem 10.14.** Prove that for a random variable $X$ with finite variance, the function $g(c)=\mathbb{E}[(X-c)^2]$ is minimized at $c=\mathbb{E}[X]$, with minimum value $\operatorname{Var}(X)$.

**Problem 10.15 (Proof).** Let $X_1,\dots,X_n$ be iid with mean $\mu$. Prove that the sample mean $\bar X=\frac1n\sum_i X_i$ is unbiased: $\mathbb{E}[\bar X]=\mu$.

---

### Solutions

**Solution 10.1.** Probabilities are nonnegative and $0.2+0.5+0.3=1$. $\mathbb{E}[X]=(-1)(0.2)+0(0.5)+2(0.3)=-0.2+0.6=0.4$. $\mathbb{E}[X^2]=1(0.2)+0(0.5)+4(0.3)=0.2+1.2=1.4$. $\operatorname{Var}(X)=1.4-(0.4)^2=1.4-0.16=1.24$; $\sigma_X=\sqrt{1.24}\approx1.114$.

**Solution 10.2.** (a) $f(x)=F'(x)=x/2$ on $[0,2]$ and $0$ elsewhere. Check: $\int_0^2 x/2\,dx=[x^2/4]_0^2=1$. (b) $\mathbb{P}(0.5<X<1.5)=F(1.5)-F(0.5)=2.25/4-0.25/4=0.5$. (c) $\mathbb{E}[X]=\int_0^2 x\cdot\frac x2\,dx=\left[\frac{x^3}{6}\right]_0^2=\frac43$. $\mathbb{E}[X^2]=\int_0^2 x^2\cdot\frac x2\,dx=\left[\frac{x^4}{8}\right]_0^2=2$. $\operatorname{Var}(X)=2-\left(\frac43\right)^2=2-\frac{16}{9}=\frac29$.

**Solution 10.3.** Each die has mean $7/2$ and variance $35/12$ (Examples 10.18 and 10.29). By linearity, $\mathbb{E}[X]=100\cdot\frac72=350$. By independence, $\operatorname{Var}(X)=100\cdot\frac{35}{12}=\frac{875}{3}\approx291.67$, so $\sigma_X=\sqrt{875/3}\approx17.08$.

**Solution 10.4.** $\mathbb{E}[X]=np=20(0.1)=2$; $\operatorname{Var}(X)=np(1-p)=20(0.1)(0.9)=1.8$. $\mathbb{P}(X=0)=\binom{20}{0}(0.1)^0(0.9)^{20}=0.9^{20}\approx0.1216$.

**Solution 10.5.** $\mathbb{P}(X=0)=e^{-3}\frac{3^0}{0!}=e^{-3}\approx0.0498$; $\mathbb{P}(X=2)=e^{-3}\frac{3^2}{2!}=4.5e^{-3}\approx0.2240$; $\operatorname{Var}(X)=\lambda=3$.

**Solution 10.6.** $\mathbb{E}[X]=(2+6)/2=4$; $\operatorname{Var}(X)=(6-2)^2/12=16/12=4/3$. The pdf is $1/4$ on $[2,6]$, so $\mathbb{P}(X<3)=1/4$ and $\mathbb{P}(2.5<X<5)=2.5/4=5/8$.

**Solution 10.7.** $\mathbb{P}(X>1)=e^{-2\cdot1}=e^{-2}\approx0.1353$. By memorylessness, $\mathbb{P}(X>3\mid X>1)=\mathbb{P}(X>2)=e^{-4}\approx0.0183$. $\operatorname{Var}(X)=1/\lambda^2=1/4$.

**Solution 10.8.** Standardize: $Z=(X-10)/2$. $\mathbb{P}(8\le X\le12)=\mathbb{P}(-1\le Z\le1)\approx0.6827$. By symmetry, $\mathbb{P}(Z>1)\approx(1-0.6827)/2=0.15865$, so $\mathbb{P}(X>12)\approx0.1587$.

**Solution 10.9.** Marginals: $\mathbb{P}(X=1)=0.1+0.4=0.5$, so $\mathbb{P}(X=0)=0.5$; $\mathbb{P}(Y=1)=0.3+0.4=0.7$, so $\mathbb{P}(Y=0)=0.3$. Thus $\mathbb{E}[X]=0.5$, $\mathbb{E}[Y]=0.7$. $\mathbb{E}[XY]$: only $(1,1)$ contributes $1\cdot0.4=0.4$. So $\operatorname{Cov}(X,Y)=0.4-0.5\cdot0.7=0.4-0.35=0.05$. $\operatorname{Var}(X)=0.5\cdot0.5=0.25$, $\operatorname{Var}(Y)=0.7\cdot0.3=0.21$, so $\rho=0.05/\sqrt{0.25\cdot0.21}=0.05/\sqrt{0.0525}\approx0.218$.

**Solution 10.10.** (a) Since $X,Y$ independent, $\operatorname{Var}(2X-3Y)=2^2\operatorname{Var}(X)+(-3)^2\operatorname{Var}(Y)=4\cdot4+9\cdot9=16+81=97$. (b) With $\operatorname{Cov}(X,Y)=2$: $\operatorname{Var}(2X-3Y)=16+81+2(2)(-3)(2)=97-24=73$.

**Solution 10.11.** With $n=10$, $k=7$: $\hat p=7/10=0.7$. $\ell(p)=7\ln p+3\ln(1-p)$, $\ell'(p)=7/p-3/(1-p)=0\iff7(1-p)=3p\iff p=0.7$. $\ell''(p)=-7/p^2-3/(1-p)^2<0$ at $p=0.7$ (indeed for all $p\in(0,1)$), so it is the unique maximum.

**Solution 10.12.** $\bar x=(2+4+6+8)/4=5$. $S=(2-5)^2+(4-5)^2+(6-5)^2+(8-5)^2=9+1+1+9=20$. $\hat\mu=5$, $\hat\sigma^2=S/n=20/4=5$.

**Solution 10.13.** $\hat\theta=\max(0.3,1.2,0.7,2.1)=2.1$. The likelihood is $\theta^{-4}$ for $\theta\ge2.1$ and $0$ below $2.1$; it is strictly decreasing on $[2.1,\infty)$, so the boundary $\theta=2.1$ is the maximizer. The mean $\bar x=1.075$ is less than $2.1$, which would make the observed value $2.1$ impossible (likelihood $0$), so the mean cannot be the MLE.

**Solution 10.14.** Write $X-c=(X-\mu)+(\mu-c)$ where $\mu=\mathbb{E}[X]$. Squaring and taking expectations,
$$\mathbb{E}[(X-c)^2]=\mathbb{E}[(X-\mu)^2]+2(\mu-c)\mathbb{E}[X-\mu]+(\mu-c)^2=\operatorname{Var}(X)+(\mu-c)^2,$$
because $\mathbb{E}[X-\mu]=0$. Since $(\mu-c)^2\ge0$, the minimum is at $c=\mu=\mathbb{E}[X]$, with value $\operatorname{Var}(X)$.

**Solution 10.15.** By linearity of expectation (Theorem 10.20),
$$\mathbb{E}[\bar X]=\mathbb{E}\!\left[\frac1n\sum_{i=1}^n X_i\right]=\frac1n\sum_{i=1}^n\mathbb{E}[X_i]=\frac1n\cdot n\mu=\mu.$$
No independence is needed for unbiasedness; independence is used for $\operatorname{Var}(\bar X)=\sigma^2/n$.

---

## Chapter 10 recap

- **Random variables and distributions:** discrete random variables have pmfs ($p\ge0$, $\sum p=1$); CDFs are nondecreasing, right-continuous, with limits $0$ and $1$, and $\mathbb{P}(a<X\le b)=F(b)-F(a)$ (Theorem 10.13); continuous random variables have pdfs ($f\ge0$, $\int f=1$) and $\mathbb{P}(a<X\le b)=\int_a^b f$; single points have probability $0$.
- **Integration tools:** FTC, substitution, integration by parts, Gaussian integral $\int e^{-x^2/2}dx=\sqrt{2\pi}$ (Section 10.1).
- **Expectation:** weighted average; linearity always holds; $\mathbb{E}[g(X)]$ via LOTUS; $\mathbb{E}[\mathbf{1}_A]=\mathbb{P}(A)$ and sums of indicators count events (Theorems 10.20–10.24).
- **Variance and covariance:** $\operatorname{Var}(X)=\mathbb{E}[X^2]-(\mathbb{E}X)^2$; $\operatorname{Var}(aX+b)=a^2\operatorname{Var}(X)$; $\operatorname{Cov}(X,Y)=\mathbb{E}[XY]-\mathbb{E}X\mathbb{E}Y$; independent $\Rightarrow$ uncorrelated (converse false); $\operatorname{Var}(X+Y)=\operatorname{Var}X+\operatorname{Var}Y+2\operatorname{Cov}(X,Y)$; independent sums add variances; $\operatorname{Var}(\bar X)=\sigma^2/n$ (Theorems 10.27–10.41).
- **Correlation:** $\rho=\operatorname{Cov}/(\sigma_X\sigma_Y)\in[-1,1]$; $|\rho|=1$ iff perfect linear relation; $\rho=0$ means uncorrelated, not independent.
- **Distributions:** Bernoulli($p$), Binomial($n,p$), Poisson($\lambda$), Uniform($a,b$), Exponential($\lambda$), Gaussian($\mu,\sigma^2$), with the means and variances in the summary table; Gaussian integral and standardization; Poisson as limit of binomial.
- **MLE:** maximize $L(\theta)=\prod_i f_\theta(x_i)$ or $\ell=\ln L$; Bernoulli $\hat p=k/n$; Gaussian $\hat\mu=\bar x$, $\hat\sigma^2=\frac1n\sum(x_i-\bar x)^2$; Uniform$(0,\theta)$: $\hat\theta=\max x_i$; Poisson $\hat\lambda=\bar x$; Exponential rate $\hat\lambda=1/\bar x$; negative log-likelihood links to MSE, cross-entropy, and logistic loss.

**Next:** Chapter 11 proves the concentration inequalities — Markov, Chebyshev, the weak law of large numbers, and **Hoeffding's inequality** — which bound how far a random average can stray from its mean and explain why machine learning generalizes.

