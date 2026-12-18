# Chapter 7 — Single-Variable Calculus from Scratch

**What this chapter is for.** Calculus is the mathematics of **change**. A derivative answers one question: *if I nudge the input a tiny bit, how much does the output move?* This chapter builds that idea from average rates of change, defines the derivative as a limit, and proves every differentiation rule you will use in machine learning — products, quotients, chains, exponentials, logs, and trigonometric functions.

**What you need from earlier chapters.** Chapter 0 (functions, inequalities, the Mean Value Theorem proved there, trig identities, exponential/log rules). No calculus is assumed: the word "derivative" is defined here.

---

## 7.1 The problem calculus solves

Take a function $f(x)$ and draw its graph. Pick two input values $a$ and $a+h$. The **secant line** through the points $(a,f(a))$ and $(a+h,f(a+h))$ has slope

$$\frac{\text{change in output}}{\text{change in input}}=\frac{f(a+h)-f(a)}{h}.$$

This is the **average rate of change** of $f$ over the interval $[a,a+h]$. For example, if $f(t)$ is the position of a car at time $t$, this is average speed over a time interval of length $h$.

```
        y
        |              * (a+h, f(a+h))
        |             /|
        |            / |  f(a+h) - f(a)
        |    * (a,f(a))
        |    |      /  |
        |    |     /   |
        |    |    /    |
        +----+---+-----+------> x
             a  a+h   h
```

**The tangent question.** Average speed over an interval does not tell us the speed at a single instant. But as $h$ gets smaller and smaller, the secant line pivots around $(a,f(a))$ and approaches a limiting line: the **tangent line**. Its slope should be the limit of the secant slopes as $h\to0$:

$$\text{instantaneous rate of change at }a=\lim_{h\to0}\frac{f(a+h)-f(a)}{h}.$$

This limit is the derivative $f'(a)$. Everything in this chapter flows from making "limit" precise.

---

## 7.2 Limits and continuity

### The idea of a limit

> **Definition 7.1 (Limit, intuitive form).** We write
> $$\lim_{x\to a}f(x)=L$$
> if the values $f(x)$ can be made arbitrarily close to $L$ by taking $x$ sufficiently close to $a$ (but $x\neq a$). The function need not be defined at $x=a$; the limit is about what happens **near** $a$.

**Worked example 7.2.** Let $f(x)=\frac{x^2-1}{x-1}$. This is undefined at $x=1$, but for $x\neq1$ we can factor:

$$f(x)=\frac{(x-1)(x+1)}{x-1}=x+1.$$

So as $x$ approaches $1$ through values other than $1$, $f(x)=x+1$ approaches $2$. Hence $\lim_{x\to1}f(x)=2$, even though $f(1)$ is undefined. $\checkmark$

**Definition 7.3 (Limit, precise $\varepsilon$-$\delta$ form).** $\lim_{x\to a}f(x)=L$ means: for every $\varepsilon>0$ there exists $\delta>0$ such that

$$0<|x-a|<\delta\implies |f(x)-L|<\varepsilon.$$

In words: no matter how tight a tolerance $\varepsilon$ around $L$ you demand, you can find a neighborhood of radius $\delta$ around $a$ (excluding $a$ itself) on which $f$ stays inside that tolerance.

**Worked example 7.4 ($\varepsilon$-$\delta$ proof).** Show $\lim_{x\to 3}(2x+1)=7$. Let $\varepsilon>0$. We need $|(2x+1)-7|=|2x-6|=2|x-3|<\varepsilon$, i.e. $|x-3|<\varepsilon/2$. So choose $\delta=\varepsilon/2$; then $0<|x-3|<\delta$ gives $|f(x)-7|<\varepsilon$. $\checkmark$

### Limit laws

**Theorem 7.5 (Limit laws).** Suppose $\lim_{x\to a}f(x)=L$ and $\lim_{x\to a}g(x)=M$. Then:

1. $\lim_{x\to a}(f(x)+g(x))=L+M$;
2. $\lim_{x\to a}(c f(x))=cL$ for any constant $c$;
3. $\lim_{x\to a}f(x)g(x)=LM$;
4. if $M\neq0$, $\lim_{x\to a}\frac{f(x)}{g(x)}=\frac{L}{M}$;
5. if $f(x)\le g(x)$ near $a$, then $L\le M$ (order is preserved).

**Proof.** We prove (1) and (3); (2) is simpler, (4) follows from (3) applied to $1/g$ (shown below), and (5) is proved by contradiction (if $L>M$, choose $\varepsilon=(L-M)/2$; for $x$ close to $a$, $f(x)>L-\varepsilon>M+\varepsilon>g(x)$, contradicting $f\le g$).

(1) Let $\varepsilon>0$. Pick $\delta_1>0$ so $|f(x)-L|<\varepsilon/2$ when $0<|x-a|<\delta_1$, and $\delta_2>0$ so $|g(x)-M|<\varepsilon/2$ when $0<|x-a|<\delta_2$ (these exist by the limit hypothesis). Let $\delta=\min(\delta_1,\delta_2)$. For $0<|x-a|<\delta$,

$$|(f(x)+g(x))-(L+M)|\le|f(x)-L|+|g(x)-M|<\frac{\varepsilon}{2}+\frac{\varepsilon}{2}=\varepsilon.$$

(3) Let $\varepsilon>0$. First, since $f(x)\to L$, there is $\delta_1>0$ such that for $0<|x-a|<\delta_1$, $|f(x)-L|<1$, so $|f(x)|<|L|+1$. Choose $\delta_2>0$ so $|f(x)-L|<\frac{\varepsilon}{2(|M|+1)}$ for $0<|x-a|<\delta_2$, and $\delta_3>0$ so $|g(x)-M|<\frac{\varepsilon}{2(|L|+1)}$ for $0<|x-a|<\delta_3$. Let $\delta=\min(\delta_1,\delta_2,\delta_3)$. Then for $0<|x-a|<\delta$,

$$|f(x)g(x)-LM|=|f(x)(g(x)-M)+M(f(x)-L)|\le |f(x)||g(x)-M|+|M||f(x)-L|$$

$$<(|L|+1)\frac{\varepsilon}{2(|L|+1)}+|M|\frac{\varepsilon}{2(|M|+1)}<\frac{\varepsilon}{2}+\frac{\varepsilon}{2}=\varepsilon.$$

(4) First, $\lim_{x\to a}\frac1{g(x)}=\frac1M$: since $g(x)\to M\neq0$, for $x$ close to $a$ we have $|g(x)-M|<|M|/2$, so $|g(x)|>|M|/2$ (reverse triangle inequality: $|M|\le|M-g(x)|+|g(x)|$). Given $\varepsilon>0$, choose $\delta$ so that $|g(x)-M|<\varepsilon M^2/2$ and $|g(x)-M|<|M|/2$; then

$$\left|\frac1{g(x)}-\frac1M\right|=\frac{|g(x)-M|}{|g(x)||M|}<\frac{\varepsilon M^2/2}{(|M|/2)|M|}=\varepsilon.$$

Then apply (3) to $f(x)\cdot(1/g(x))$. $\square$

**Two special limits.**

- **Constant:** $\lim_{x\to a}c=c$.
- **Identity:** $\lim_{x\to a}x=a$.

Combining these with the limit laws, every polynomial is continuous (its limit at $a$ is its value at $a$), and every rational function is continuous wherever its denominator is nonzero.

**Theorem 7.6 (Squeeze theorem).** If $g(x)\le f(x)\le h(x)$ near $a$ and $\lim_{x\to a}g(x)=\lim_{x\to a}h(x)=L$, then $\lim_{x\to a}f(x)=L$.

**Proof.** Let $\varepsilon>0$. Pick $\delta_g,\delta_h$ so that $|g(x)-L|<\varepsilon$ and $|h(x)-L|<\varepsilon$ near $a$. For $x$ close enough to $a$, $L-\varepsilon<g(x)\le f(x)\le h(x)<L+\varepsilon$, so $|f(x)-L|<\varepsilon$. $\square$

### Continuity

> **Definition 7.7 (Continuous function).** A function $f$ is **continuous at $a$** if
> $$\lim_{x\to a}f(x)=f(a).$$
> It is **continuous on an interval** if it is continuous at every point of the interval.

In plain English: a continuous function has no holes or jumps; to evaluate the limit, just plug in $a$.

**Which functions are continuous?**

- **Polynomials and rational functions** (away from zero denominators): by the limit laws.
- **$\sin x$ and $\cos x$:** from the addition formulas and the special limits in Section 7.3 below; for instance $|\sin(x+h)-\sin x|=|\sin x(\cos h-1)+\cos x\sin h|\le|\cos h-1|+|\sin h|\to0$.
- **Compositions of continuous functions:** if $g$ is continuous at $a$ and $f$ is continuous at $g(a)$, then $\lim_{x\to a}f(g(x))=f(\lim_{x\to a}g(x))=f(g(a))$ (this follows from the $\varepsilon$-$\delta$ definition: small changes in $g$ produce small changes in $f$).
- **Sums, products, quotients** of continuous functions are continuous where defined, by Theorem 7.5.

**Two ways continuity fails:** a hole (removable discontinuity like $(x^2-1)/(x-1)$ at $x=1$), a jump, or a blow-up (like $1/x$ at $0$). Continuous functions on closed intervals have the Extreme Value Theorem and Intermediate Value Theorem from Chapter 0 (Theorems 0.9 and 0.10).

---

## 7.3 The derivative

> **Definition 7.8 (Derivative).** Let $f$ be defined on an open interval containing $a$. The **derivative of $f$ at $a$** is
> $$f'(a)=\lim_{h\to 0}\frac{f(a+h)-f(a)}{h},$$
> provided the limit exists. If it exists, $f$ is **differentiable at $a$**. The function whose value at $x$ is $f'(x)$ is the **derivative** $f'$, and we also write $\frac{df}{dx}$, $\frac{d}{dx}f(x)$, or $Df$.

**Geometric meaning.** $f'(a)$ is the slope of the tangent line to the graph at $(a,f(a))$. The tangent line itself has equation
$$y=f(a)+f'(a)(x-a).$$
**Physical meaning.** If $f(t)$ is position at time $t$, $f'(t)$ is instantaneous velocity. **ML meaning.** If $f(w)$ is a loss and $w$ a parameter, $f'(w)$ tells you the direction and steepness of the loss as you change $w$.

**Notation warning.** $\frac{df}{dx}$ is not a fraction; it is a single symbol for $f'(x)$. Later, the chain rule will let us manipulate it *like* a fraction — that is a theorem, not an assumption.

### Derivatives from the definition

**Example 7.9 ($f(x)=x^2$).** For any $a$,

$$\frac{(a+h)^2-a^2}{h}=\frac{a^2+2ah+h^2-a^2}{h}=\frac{2ah+h^2}{h}=2a+h\qquad(h\neq0).$$

Letting $h\to0$ gives $f'(a)=2a$. So $(x^2)'=2x$. $\checkmark$

**Example 7.10 ($f(x)=1/x$, $x\neq0$).**

$$\frac{\frac1{a+h}-\frac1a}{h}=\frac{\frac{a-(a+h)}{a(a+h)}}{h}=\frac{-h}{h\,a(a+h)}=\frac{-1}{a(a+h)}\xrightarrow{h\to0}-\frac{1}{a^2}.$$

So $\left(\frac1x\right)'=-\frac1{x^2}$. $\checkmark$

**Example 7.11 ($f(x)=\sqrt{x}$, $x>0$).** Use the conjugate trick: multiply and divide by $\sqrt{a+h}+\sqrt{a}$:

$$\frac{\sqrt{a+h}-\sqrt{a}}{h}=\frac{(a+h)-a}{h(\sqrt{a+h}+\sqrt{a})}=\frac{1}{\sqrt{a+h}+\sqrt{a}}\xrightarrow{h\to0}\frac{1}{2\sqrt{a}}.$$

So $(\sqrt x)'=\frac{1}{2\sqrt x}$ for $x>0$. $\checkmark$

**Example 7.12 (A function that is not differentiable at $0$).** $f(x)=|x|$ at $a=0$: for $h>0$, $\frac{|h|-0}{h}=1$; for $h<0$, $\frac{|h|-0}{h}=-1$. The two one-sided limits differ, so the limit does not exist. Geometrically, the graph has a corner at $0$: no unique tangent line. $\checkmark$

### Differentiability implies continuity

**Theorem 7.13.** If $f$ is differentiable at $a$, then $f$ is continuous at $a$.

**Proof.** We must show $\lim_{x\to a}f(x)=f(a)$, i.e. $\lim_{x\to a}(f(x)-f(a))=0$. For $x\neq a$, write

$$f(x)-f(a)=\frac{f(x)-f(a)}{x-a}(x-a).$$

As $x\to a$, the fraction tends to $f'(a)$ by definition of the derivative, and $x-a\to0$. By the product rule for limits (Theorem 7.5(3)),

$$\lim_{x\to a}(f(x)-f(a))=f'(a)\cdot0=0.$$

So $f(x)\to f(a)$. $\square$

**Contrapositive:** if $f$ is not continuous at $a$, it cannot be differentiable there. (A corner or jump or blow-up has no derivative.)

**Warning:** the converse is false. $f(x)=|x|$ is continuous at $0$ but not differentiable at $0$. Continuity is necessary, not sufficient.

### Standard limits for trigonometry and the exponential

**Proposition 7.14.** $\displaystyle\lim_{\theta\to0}\frac{\sin\theta}{\theta}=1$ and $\displaystyle\lim_{\theta\to0}\frac{\cos\theta-1}{\theta}=0$.

**Proof.** For small $\theta>0$, compare three areas in the unit circle: the triangle with vertices $O,(1,0),(\cos\theta,\sin\theta)$ has area $\frac12\sin\theta$; the circular sector of angle $\theta$ has area $\frac12\theta$; the right triangle with base $1$ and height $\tan\theta$ has area $\frac12\tan\theta$. Since the triangle is contained in the sector, which is contained in the larger triangle,

$$\frac12\sin\theta\le\frac12\theta\le\frac12\tan\theta.$$

Divide by $\frac12\sin\theta>0$: $1\le\frac{\theta}{\sin\theta}\le\frac{1}{\cos\theta}$, i.e. $\cos\theta\le\frac{\sin\theta}{\theta}\le1$. As $\theta\to0$, $\cos\theta\to1$ (the point on the unit circle approaches $(1,0)$, so its $x$-coordinate approaches $1$), so the squeeze theorem gives $\frac{\sin\theta}{\theta}\to1$. The function $\frac{\sin\theta}{\theta}$ is even, so the same holds for $\theta\to0^-$.

For the second limit, use the half-angle identity $1-\cos\theta=2\sin^2(\theta/2)$ (which follows from $\cos(2\alpha)=1-2\sin^2\alpha$ with $\alpha=\theta/2$):

$$\frac{\cos\theta-1}{\theta}=-\frac{2\sin^2(\theta/2)}{\theta}=-\sin(\theta/2)\cdot\frac{\sin(\theta/2)}{\theta/2}\xrightarrow{\theta\to0}0\cdot1=0. \quad\square$$

**Fact 7.15 (The exponential function).** The number $e\approx2.71828$ is the unique base for which the exponential function $f(x)=e^x$ satisfies

$$\lim_{h\to0}\frac{e^h-1}{h}=1,$$

equivalently, the defining property is that $e^x$ is its own derivative: $\frac{d}{dx}e^x=e^x$. A construction of $e$ and a rigorous proof of this limit belong to real analysis; in this book we use this characterizing property of $e$, together with the algebraic rules for $e^x$ and its inverse $\ln x$ from Chapter 0.

---

## 7.4 Differentiation rules, with proofs

> **Theorem 7.16 (Basic rules).** Let $f,g$ be differentiable at $x$ and let $c\in\mathbb{R}$. Then:
> 1. $(c)'=0$;
> 2. $(f+g)'=f'+g'$ and $(cf)'=cf'$;
> 3. **Product rule:** $(fg)'=f'g+fg'$;
> 4. **Reciprocal rule:** $\left(\frac1g\right)'=-\frac{g'}{g^2}$ (where $g(x)\neq0$);
> 5. **Quotient rule:** $\left(\frac fg\right)'=\frac{f'g-fg'}{g^2}$;
> 6. **Chain rule:** if $g$ is differentiable at $x$ and $f$ is differentiable at $g(x)$, then
>    $$\frac{d}{dx}f(g(x))=f'(g(x))\,g'(x).$$

**Proof.** (1) and (2) follow directly from the limit definition and the limit laws: $\frac{c-c}{h}=0$, and difference quotients add and scale.

(3) **Product rule.** Add and subtract $f(x+h)g(x)$ in the numerator:
$$\frac{f(x+h)g(x+h)-f(x)g(x)}{h}
=f(x+h)\frac{g(x+h)-g(x)}{h}+g(x)\frac{f(x+h)-f(x)}{h}.$$
As $h\to0$, the first fraction tends to $g'(x)$, the second to $f'(x)$, and $f(x+h)\to f(x)$ because differentiability implies continuity (Theorem 7.13). So the limit is $f(x)g'(x)+g(x)f'(x)$.

(4) **Reciprocal rule.** For $h\neq0$,
$$\frac{\frac1{g(x+h)}-\frac1{g(x)}}{h}=\frac{g(x)-g(x+h)}{h\,g(x+h)g(x)}=-\frac{g(x+h)-g(x)}{h}\cdot\frac1{g(x+h)g(x)}.$$
As $h\to0$, the first factor tends to $g'(x)$ and the second to $1/g(x)^2$ (because $g$ is continuous and $g(x)\neq0$). This gives $-g'(x)/g(x)^2$.

(5) **Quotient rule.** Apply the product rule to $f\cdot(1/g)$ and then the reciprocal rule:
$$\left(f\cdot\frac1g\right)'=f'\frac1g+f\left(-\frac{g'}{g^2}\right)=\frac{f'g-fg'}{g^2}.$$

(6) **Chain rule.** The key reformulation of differentiability is this: $f$ is differentiable at $a$ with derivative $f'(a)$ if and only if there is a function $\varepsilon(h)$ with $\varepsilon(h)\to0$ as $h\to0$ (and $\varepsilon(0)=0$) such that
$$f(a+h)=f(a)+f'(a)h+\varepsilon(h)h. \tag{7.1}$$
Indeed, for $h\neq0$, define $\varepsilon(h)=\frac{f(a+h)-f(a)}{h}-f'(a)$; the limit defining $f'(a)$ says exactly $\varepsilon(h)\to0$.

Now let $u=g(x)$ and $\Delta u=g(x+h)-g(x)$. By (7.1) applied to $g$ at $x$, $\Delta u=g'(x)h+\varepsilon_g(h)h$ with $\varepsilon_g(h)\to0$. In particular $\Delta u\to0$ as $h\to0$. By (7.1) applied to $f$ at $u$ (with step $\Delta u$),
$$f(u+\Delta u)-f(u)=f'(u)\Delta u+\varepsilon_f(\Delta u)\Delta u$$
for a function $\varepsilon_f$ with $\varepsilon_f(k)\to0$ as $k\to0$. Substitute $u+\Delta u=g(x+h)$ and divide by $h$:
$$\frac{f(g(x+h))-f(g(x))}{h}=\big(f'(u)+\varepsilon_f(\Delta u)\big)\frac{\Delta u}{h}.$$
As $h\to0$, $\Delta u\to0$, so $\varepsilon_f(\Delta u)\to0$; also $\frac{\Delta u}{h}=g'(x)+\varepsilon_g(h)\to g'(x)$. Therefore the product tends to $(f'(u)+0)g'(x)=f'(g(x))g'(x)$. $\square$

**Worked example 7.17 (Chain rule in action).**

- $\frac{d}{dx}(3x^2+1)^5$: outer function $(\cdot)^5$, inner $3x^2+1$. Derivative $=5(3x^2+1)^4\cdot(6x)=30x(3x^2+1)^4$.
- $\frac{d}{dx}\sin(x^2)=\cos(x^2)\cdot2x$.
- $\frac{d}{dx}e^{2x}=e^{2x}\cdot2$.
- $\frac{d}{dx}\ln(x^2+1)=\frac{1}{x^2+1}\cdot2x=\frac{2x}{x^2+1}$.

### Power rule and the standard derivatives

**Theorem 7.18 (Power rule for integers).** For every integer $n$ and all $x$ where the expressions are defined,
$$\frac{d}{dx}x^n=nx^{n-1}.$$

**Proof.** For positive integers $n$, expand by the binomial theorem:
$$\frac{(x+h)^n-x^n}{h}=\frac{1}{h}\sum_{k=1}^{n}\binom nk x^{n-k}h^k=\sum_{k=1}^{n}\binom nk x^{n-k}h^{k-1}\xrightarrow{h\to0}\binom n1 x^{n-1}=nx^{n-1},$$
because all terms with $k\ge2$ still contain a factor $h$ and vanish. For $n=0$, $(1)'=0$. For negative $n=-m$ ($m>0$), $x^{-m}=1/x^m$; by the reciprocal rule and the positive-integer case,
$$\left(\frac1{x^m}\right)'=-\frac{mx^{m-1}}{(x^m)^2}=-mx^{m-1-2m}=-mx^{-m-1}=nx^{n-1}. \quad\square$$

**Theorem 7.19 (Power rule for rational exponents).** For a rational number $r=p/q$ ($p\in\mathbb{Z}$, $q\in\mathbb{N}$, $x>0$),
$$\frac{d}{dx}x^r=rx^{r-1}.$$

**Proof.** Let $y=x^{p/q}$, so $y^q=x^p$. Differentiate both sides with respect to $x$ using the chain rule (left) and Theorem 7.18 (right):
$$qy^{q-1}y'=px^{p-1}.$$
Since $x>0$, $y>0$, so
$$y'=\frac{p x^{p-1}}{q y^{q-1}}=\frac{p}{q}\cdot\frac{x^{p-1}}{x^{(p/q)(q-1)}}=\frac pq x^{p-1-p+p/q}=\frac pq x^{p/q-1}. \quad\square$$

**Theorem 7.20 (Trigonometric derivatives).** For all real $x$,
$$\frac{d}{dx}\sin x=\cos x,\qquad \frac{d}{dx}\cos x=-\sin x.$$

**Proof.** Using the addition formula for sine,
$$\sin(x+h)-\sin x=\sin x(\cos h-1)+\cos x\sin h.$$
Divide by $h$ and let $h\to0$. By Proposition 7.14, $(\cos h-1)/h\to0$ and $(\sin h)/h\to1$, so the limit is $\cos x$. For cosine, the addition formula gives
$$\cos(x+h)-\cos x=\cos x(\cos h-1)-\sin x\sin h,$$
and dividing by $h$ gives $-\sin x$. $\square$

**Theorem 7.21 (Exponential and logarithm).** For all real $x$ and all $x>0$,
$$\frac{d}{dx}e^x=e^x,\qquad \frac{d}{dx}\ln x=\frac1x,\qquad \frac{d}{dx}a^x=(\ln a)\,a^x\ (a>0).$$

**Proof.** The first is Fact 7.15. For the second, use the definition of the derivative and the log rule $\ln(x+h)-\ln x=\ln(1+h/x)$:
$$\frac{\ln(x+h)-\ln x}{h}=\frac{1}{x}\cdot\frac{\ln(1+y)}{y},\qquad y=\frac hx.$$
As $h\to0$, $y\to0$. Put $z=\ln(1+y)$, so $1+y=e^z$ and $y=e^z-1$. As $y\to0$, $z\to0$ (since $\ln 1=0$ and $\ln$ is continuous at $1$), and
$$\frac{\ln(1+y)}{y}=\frac{z}{e^z-1}=\frac{1}{(e^z-1)/z}\xrightarrow{y\to0}\frac11=1$$
by Fact 7.15 (applied with $z$ in place of $h$). Hence the derivative is $1/x$.
For $a^x$, write $a^x=e^{x\ln a}$ and apply the chain rule: $(e^{x\ln a})'=e^{x\ln a}\cdot\ln a=(\ln a)a^x$. $\square$

**Derivative table.**

| $f(x)$ | $f'(x)$ | Domain |
|---|---|---|
| $c$ | $0$ | all |
| $x^n$ | $n x^{n-1}$ | $n\in\mathbb{Z}$ (away from $0$ if $n<0$); rational $n$ with $x>0$ |
| $e^x$ | $e^x$ | all |
| $a^x$ | $(\ln a)a^x$ | all |
| $\ln x$ | $1/x$ | $x>0$ |
| $\sin x$ | $\cos x$ | all |
| $\cos x$ | $-\sin x$ | all |
| $\tan x=\sin x/\cos x$ | $1/\cos^2 x=\sec^2x$ | $\cos x\neq0$ |

**Proving the tangent row:** by the quotient rule, $(\sin x/\cos x)'=(\cos x\cos x-\sin x(-\sin x))/\cos^2x=(\cos^2x+\sin^2x)/\cos^2x=1/\cos^2x$. $\square$

**Worked example 7.22 (Mixed rules).**

1. $\frac{d}{dx}\left(x^2\sin x\right)=2x\sin x+x^2\cos x$ (product rule).
2. $\frac{d}{dx}\frac{x^2+1}{x-1}=\frac{2x(x-1)-(x^2+1)\cdot1}{(x-1)^2}=\frac{x^2-2x-1}{(x-1)^2}$ (quotient rule; $x\neq1$).
3. $\frac{d}{dx}\ln(\sin x)=\frac{\cos x}{\sin x}=\cot x$ (chain rule, $\sin x>0$).
4. $\frac{d}{dx}e^{x^2\sin x}=e^{x^2\sin x}\left(2x\sin x+x^2\cos x\right)$ (chain rule + product rule).
5. $\frac{d}{dx}\sin^2x=2\sin x\cos x$. (Here $\sin^2x$ means $(\sin x)^2$.)

**Differentiating $e^{f(x)}$ and $\ln f(x)$.** For differentiable $f$ (with $f(x)>0$ for the log),
$$\left(e^{f(x)}\right)'=f'(x)e^{f(x)},\qquad \left(\ln f(x)\right)'=\frac{f'(x)}{f(x)}.$$
Both are immediate from the chain rule with outer function $e^u$ or $\ln u$.

---

## 7.5 Linear approximation and Taylor's theorem

Because $f$ is differentiable at $a$, the error in replacing $f(a+h)$ by the tangent-line value is small compared to $h$:

$$f(a+h)=f(a)+f'(a)h+\varepsilon(h)h,\qquad \varepsilon(h)\to0\text{ as }h\to0. \tag{7.2}$$

So the **linear approximation** (tangent line) is
$$f(a+h)\approx f(a)+f'(a)h.$$
The error is not just small; it is *quadratically* smaller than the step in the sense that error$/h\to0$.

**Example 7.23.** Approximate $\sqrt{4.1}$. Take $f(x)=\sqrt x$, $a=4$, $h=0.1$. Then $f(4)=2$, $f'(4)=\frac1{2\sqrt4}=\frac14$, so
$$\sqrt{4.1}\approx2+\frac14(0.1)=2.025.$$
The true value is about $2.02485$, so the error is tiny. $\checkmark$

**Theorem 7.24 (Second-order Taylor formula with Lagrange remainder).** Suppose $f$ is twice differentiable on an interval containing $a$ and $a+h$. Then there exists $c$ strictly between $a$ and $a+h$ such that
$$f(a+h)=f(a)+f'(a)h+\frac12 f''(c)h^2.$$

**Proof.** Assume $h>0$; the case $h<0$ is identical on the interval $[a+h,a]$. Let $g(t)=f(a+t)-f(a)-f'(a)t-\frac{M}{2}t^2$, where $M$ is chosen so that $g(h)=0$:
$$M=\frac{2\big(f(a+h)-f(a)-f'(a)h\big)}{h^2}.$$
Then $g(0)=0$, $g(h)=0$, and $g'(t)=f'(a+t)-f'(a)-Mt$ so $g'(0)=0$. By Rolle's theorem (the first step in the proof of the Mean Value Theorem, Theorem 0.11), there exists $c_1\in(0,h)$ with $g'(c_1)=0$. Applying Rolle's theorem to $g'$ on $[0,c_1]$ (valid since $g'$ is continuous on $[0,c_1]$ and differentiable on $(0,c_1)$) gives $c\in(0,c_1)$ with $g''(c)=0$. But $g''(t)=f''(a+t)-M$, so $M=f''(a+c)$. Substituting $M$ back into $g(h)=0$ gives
$$0=f(a+h)-f(a)-f'(a)h-\frac12f''(a+c)h^2,$$
which rearranges to the claimed formula. $\square$

**Corollary 7.25 (Quadratic approximation).** If $f''$ is continuous at $a$, then
$$f(a+h)=f(a)+f'(a)h+\frac12f''(a)h^2+o(h^2),$$
where $o(h^2)$ denotes a quantity whose ratio to $h^2$ tends to $0$. *Proof:* by Theorem 7.24, the difference between the left side and the quadratic polynomial is $\frac12(f''(c)-f''(a))h^2$; as $h\to0$, $c\to a$, so $f''(c)-f''(a)\to0$ by continuity. $\square$

**Example 7.26 (Standard second-order approximations).**

- $e^x\approx1+x+\frac{x^2}{2}$ near $0$ (since $(e^x)''=e^0=1$).
- $\sin x\approx x$ near $0$ (since $(\sin x)'|_{0}=1$, $(\sin x)''|_{0}=-\sin0=0$).
- $\cos x\approx1-\frac{x^2}{2}$ near $0$ (since $\cos0=1$, $\cos'0=0$, $\cos''0=-1$).
- $(1+x)^r\approx1+rx+\frac{r(r-1)}2x^2$ near $0$ (binomial approximation).

For $x=0.1$: $e^{0.1}\approx1+0.1+0.005=1.105$ (true $1.10517$); $\cos(0.1)\approx1-0.005=0.995$ (true $0.995004$); $\sqrt{1.1}=(1+0.1)^{1/2}\approx1+0.05-\frac18(0.01)=1.04875$ (true $1.04881$). $\checkmark$

---

## 7.6 Optimization in one variable

> **Definition 7.27 (Local and global extrema).** A point $a$ is a **local minimum** of $f$ if $f(a)\le f(x)$ for all $x$ sufficiently close to $a$; a **local maximum** is defined with $\ge$. A **global minimum/maximum** (absolute extremum) is a point where $f(a)\le f(x)$ (or $\ge$) for **all** $x$ in the domain. An extremum is **interior** if $a$ is not an endpoint of the domain.

**Theorem 7.28 (Fermat's theorem).** If $f$ has a local extremum at an interior point $a$ and $f$ is differentiable at $a$, then
$$f'(a)=0.$$

**Proof.** Suppose $a$ is a local minimum (the maximum case is the same with $f$ replaced by $-f$). Then for all sufficiently small $h$, $f(a+h)-f(a)\ge0$.

- For $h>0$, the difference quotient satisfies $\frac{f(a+h)-f(a)}h\ge0$; letting $h\to0^+$, we get $f'(a)\ge0$.
- For $h<0$, the numerator is $\ge0$ and the denominator is $<0$, so $\frac{f(a+h)-f(a)}h\le0$; letting $h\to0^-$, we get $f'(a)\le0$.

Hence $f'(a)=0$. $\square$

> **Definition 7.29 (Critical point).** An interior point $a$ in the domain of $f$ where $f'(a)=0$ or $f'(a)$ does not exist is a **critical point**.

**How to find global extrema on a closed interval $[a,b]$:** by Theorem 7.28, any interior extremum must be a critical point, so the global extrema occur among:

1. critical points in $(a,b)$;
2. endpoints $a$ and $b$.

Evaluate $f$ at all these candidates and compare.

**Theorem 7.30 (First derivative test).** Let $f$ be continuous at a critical point $a$ and differentiable near $a$ (on both sides, except possibly at $a$).

- If $f'(x)<0$ for $x<a$ close to $a$ and $f'(x)>0$ for $x>a$ close to $a$, then $a$ is a local minimum.
- If $f'(x)>0$ on the left and $f'(x)<0$ on the right, then $a$ is a local maximum.
- If $f'$ has the same sign on both sides, $a$ is not a local extremum.

**Proof.** Consider the first case and pick $\delta>0$ so that $f'<0$ on $(a-\delta,a)$ and $f'>0$ on $(a,a+\delta)$. For $x\in(a-\delta,a)$, the Mean Value Theorem (Theorem 0.11) gives $f(a)-f(x)=f'(c)(a-x)$ for some $c\in(x,a)$. Since $f'(c)<0$ and $a-x>0$, $f(a)-f(x)<0$, i.e. $f(a)<f(x)$. For $x\in(a,a+\delta)$, MVT gives $f(x)-f(a)=f'(c)(x-a)$ with $f'(c)>0$, so $f(x)>f(a)$. Hence $f(a)\le f(x)$ for all $x$ near $a$: local minimum. The other cases are identical with the inequalities reversed. $\square$

**Theorem 7.31 (Second derivative test).** Suppose $f'(a)=0$ and $f''(a)$ exists.

- If $f''(a)>0$, then $a$ is a local minimum.
- If $f''(a)<0$, then $a$ is a local maximum.
- If $f''(a)=0$, the test is inconclusive.

**Proof.** By definition of the second derivative,
$$f''(a)=\lim_{h\to0}\frac{f'(a+h)-f'(a)}h=\lim_{h\to0}\frac{f'(a+h)}h,$$
because $f'(a)=0$. If $f''(a)>0$, then for all sufficiently small nonzero $h$, $\frac{f'(a+h)}h>0$. For $h>0$ this means $f'(a+h)>0$; for $h<0$ it means $f'(a+h)<0$. By the first derivative test, $a$ is a local minimum. The case $f''(a)<0$ is the same with inequalities reversed. If $f''(a)=0$, examples like $x^4$ (min), $-x^4$ (max), and $x^3$ (neither) at $a=0$ show that anything can happen. $\square$

**Worked example 7.32.** Find the local extrema of $f(x)=x^3-3x$ on $[-1.5,1.5]$ and the global extrema.

**Step 1.** $f'(x)=3x^2-3=3(x-1)(x+1)$, so critical points are $x=-1$ and $x=1$ (both inside the interval).

**Step 2.** $f''(x)=6x$. At $x=1$: $f''(1)=6>0$, local minimum, value $f(1)=1-3=-2$. At $x=-1$: $f''(-1)=-6<0$, local maximum, value $f(-1)=-1+3=2$.

**Step 3.** Endpoints: $f(-1.5)=-3.375+4.5=1.125$; $f(1.5)=3.375-4.5=-1.125$.

**Step 4.** Compare all candidates: global maximum is $2$ at $x=-1$; global minimum is $-2$ at $x=1$. $\checkmark$

---

## 7.7 Common mistakes

1. **Cancelling $h$ when $h=0$.** In a difference quotient we cancel $h$ only for $h\neq0$; then we take the limit. Write "for $h\neq0$" until the limit is evaluated.
2. **Forgetting the inner derivative in the chain rule.** $(3x^2+1)^5$ has derivative $5(3x^2+1)^4\cdot6x$, not $5(3x^2+1)^4$.
3. **Confusing $\frac{d}{dx}f(g(x))$ with $f'(x)g'(x)$.** The outer derivative is evaluated at the **inner function** $g(x)$: $f'(g(x))g'(x)$.
4. **Thinking $\frac{d}{dx}(fg)=f'g'$.** Product rule: $f'g+fg'$.
5. **Wrong sign in the quotient rule.** It is $(f'g-fg')/g^2$, and the derivative of the denominator enters with a minus sign.
6. **Thinking differentiability is automatic from continuity.** $|x|$ is continuous at $0$ but not differentiable there. Differentiability implies continuity, not the reverse.
7. **Differentiating $\ln|x|$ for negative $x$ carelessly.** For $x\neq0$, $(\ln|x|)'=1/x$; the formula $(\ln x)'=1/x$ requires $x>0$.
8. **Using degrees in calculus limits.** $\lim_{\theta\to0}\frac{\sin\theta}{\theta}=1$ requires radians. In degrees the limit is $\pi/180$.
9. **Dropping the absolute value in $\sqrt{x^2}$.** $\sqrt{x^2}=|x|$, not $x$; this matters when differentiating $\sqrt{u}$ or solving equations.
10. **Saying $f'(a)=0$ guarantees a local extremum.** $f(x)=x^3$ at $a=0$ has $f'(0)=0$ but no extremum; the first/second derivative tests or a sign check are needed.
11. **Confusing the second-order Taylor approximation with the actual value.** $f(a+h)\approx f(a)+f'(a)h+\frac12f''(a)h^2$ has an error that is $o(h^2)$ only when $f''$ is continuous; the exact statement uses $f''(c)$ at an unknown point $c$ between $a$ and $a+h$.
12. **Extrema on a closed interval without checking endpoints.** Global extrema on $[a,b]$ can occur at $a$ or $b$, where $f'$ need not vanish.

---

## 7.8 Check yourself

**Problem 7.1.** Use the limit definition to compute $f'(3)$ for $f(x)=x^2-4x$.

**Problem 7.2.** Differentiate:
(a) $f(x)=(2x^3-5x+1)^4$; (b) $g(x)=x e^{x^2}$; (c) $h(x)=\ln(\cos x)$; (d) $k(x)=\dfrac{x^2+1}{\sin x}$.

**Problem 7.3.** Find the tangent line to $y=x^2e^x$ at $x=1$.

**Problem 7.4.** Differentiate $h(x)=\sqrt{1+e^{3x}}$.

**Problem 7.5.** Use the rational power rule to differentiate $y=x^{3/2}$ and $y=x^{-1/2}$ for $x>0$.

**Problem 7.6.** Use the linear and quadratic approximations of $(1+x)^r$ at $x=0$ to estimate $1.02^5$. Compare with the true value.

**Problem 7.7.** Find and classify all critical points of $f(x)=x^4-2x^2$. Find the global extrema on $\mathbb{R}$.

**Problem 7.8.** Find the global maximum and minimum of $f(x)=x^2e^{-x}$ on $[0,3]$.

**Problem 7.9.** Prove that if $f$ is differentiable on an interval $I$ and $f'(x)=0$ for all $x\in I$, then $f$ is constant on $I$.

**Problem 7.10.** Suppose $f$ is twice differentiable on $\mathbb{R}$ with $f''(x)\ge0$ for all $x$, and $f'(a)=0$. Prove that $a$ is a global minimum of $f$.

**Problem 7.11.** Differentiate $y=\frac{\sin x}{x}$ (for $x\neq0$).

**Problem 7.12.** Prove the three-factor product rule $(fgh)'=f'gh+fg'h+fgh'$ using the two-factor product rule.

**Problem 7.13.** Use the second-order Taylor formula to estimate $e^{-0.1}$, and compare with the true value $0.904837\dots$.

---

### Solutions

**Solution 7.1.** $f(3)=9-12=-3$. $\frac{f(3+h)-f(3)}h=\frac{(9+6h+h^2-12-4h)-(-3)}h=\frac{2h+h^2}h=2+h$ for $h\neq0$. Letting $h\to0$ gives $f'(3)=2$. (Rule check: $f'(x)=2x-4$, $f'(3)=2$. $\checkmark$)

**Solution 7.2.**
(a) $f'(x)=4(2x^3-5x+1)^3(6x^2-5)$.
(b) $g'(x)=e^{x^2}+x\cdot2xe^{x^2}=(1+2x^2)e^{x^2}$.
(c) $h'(x)=\frac{1}{\cos x}\cdot(-\sin x)=-\tan x$.
(d) $k'(x)=\frac{2x\sin x-(x^2+1)\cos x}{\sin^2x}$.

**Solution 7.3.** $f(1)=e$. $f'(x)=2xe^x+x^2e^x=(2x+x^2)e^x$, so $f'(1)=3e$. Tangent line: $y=e+3e(x-1)=3ex-2e$.

**Solution 7.4.** Write $h=(1+e^{3x})^{1/2}$. Chain rule: $h'=\frac12(1+e^{3x})^{-1/2}\cdot e^{3x}\cdot3=\frac{3e^{3x}}{2\sqrt{1+e^{3x}}}$.

**Solution 7.5.** $(x^{3/2})'=\frac32x^{1/2}$; $(x^{-1/2})'=-\frac12x^{-3/2}$.

**Solution 7.6.** Linear: $r=5,x=0.02$, $1+5(0.02)=1.1$. Quadratic: $1+5(0.02)+\frac{5\cdot4}{2}(0.02)^2=1+0.1+0.004=1.104$. True value $1.02^5=1.1040808032$, so the quadratic approximation is much closer ($0.00008$ error vs $0.00408$).

**Solution 7.7.** $f'(x)=4x^3-4x=4x(x-1)(x+1)$; critical points $x=-1,0,1$. $f''(x)=12x^2-4$. At $x=0$: $f''(0)=-4<0$, local max, $f(0)=0$. At $x=\pm1$: $f''(\pm1)=8>0$, local minima, $f(\pm1)=1-2=-1$. As $x\to\pm\infty$, $f\to+\infty$, so there is no global maximum; the global minimum is $-1$, attained at both $x=\pm1$.

**Solution 7.8.** $f'(x)=2xe^{-x}-x^2e^{-x}=x(2-x)e^{-x}$. On $(0,3)$, critical point $x=2$. Candidates: $f(0)=0$; $f(2)=4e^{-2}\approx0.5413$; $f(3)=9e^{-3}\approx0.4481$. Global maximum $=4e^{-2}$ at $x=2$; global minimum $=0$ at $x=0$.

**Solution 7.9.** Let $x_1<x_2$ be any two points in $I$. By the Mean Value Theorem (Theorem 0.11), there is $c\in(x_1,x_2)$ with $f(x_2)-f(x_1)=f'(c)(x_2-x_1)=0\cdot(x_2-x_1)=0$. So $f(x_2)=f(x_1)$ for all pairs, i.e. $f$ is constant.

**Solution 7.10.** For any $x\in\mathbb{R}$, apply Theorem 7.24 on the interval between $a$ and $x$: there exists $c$ between $a$ and $x$ such that
$$f(x)=f(a)+f'(a)(x-a)+\frac12f''(c)(x-a)^2=f(a)+\frac12f''(c)(x-a)^2\ge f(a),$$
because $f'(a)=0$ and $f''(c)\ge0$. So $f(a)\le f(x)$ for all $x$: global minimum.

**Solution 7.11.** Quotient rule: $y'=\frac{\cos x\cdot x-\sin x\cdot1}{x^2}=\frac{x\cos x-\sin x}{x^2}$.

**Solution 7.12.** Treat $fg$ as one function and apply the product rule: $(fgh)'=(fg)'h+(fg)h'=(f'g+fg')h+fg\,h'=f'gh+fg'h+fgh'$.

**Solution 7.13.** $f(x)=e^x$, $a=0$, $h=-0.1$: $e^{-0.1}\approx1-0.1+\frac12(0.01)=0.905$. True $0.904837\dots$; error $\approx0.000163$. The remainder is $\frac12e^c(0.1)^2$ for some $c\in(-0.1,0)$, which is less than $\frac12(0.01)=0.005$ (in fact about $0.00016$).

---

## Chapter 7 recap

- **Limit:** $\lim_{x\to a}f(x)=L$ means $f$ approaches $L$ as $x\to a$; limit laws hold (Theorem 7.5); squeeze theorem (Theorem 7.6); continuity means limit equals value.
- **Derivative:** $f'(a)=\lim_{h\to0}\frac{f(a+h)-f(a)}h$; it is the slope of the tangent, and differentiability implies continuity (Theorem 7.13).
- **Rules:** $(c)'=0$, linear, product $(fg)'=f'g+fg'$, quotient $(f/g)'=(f'g-fg')/g^2$, chain $\frac{d}{dx}f(g(x))=f'(g(x))g'(x)$ (Theorem 7.16).
- **Standard derivatives:** $(x^n)'=nx^{n-1}$ (integers and rationals), $(e^x)'=e^x$, $(a^x)'=(\ln a)a^x$, $(\ln x)'=1/x$, $(\sin x)'=\cos x$, $(\cos x)'=-\sin x$ (Theorems 7.18–7.21).
- **Approximation:** $f(a+h)=f(a)+f'(a)h+\varepsilon(h)h$; second-order Taylor $f(a+h)=f(a)+f'(a)h+\frac12f''(c)h^2$ (Theorem 7.24); quadratic approximation when $f''$ is continuous.
- **Optimization:** interior extrema have $f'=0$ (Fermat); first derivative test; second derivative test ($f''>0$ local min, $f''<0$ local max); check endpoints for global extrema on a closed interval (Theorems 7.28–7.31).

**Next:** Chapter 8 lifts everything to several variables: partial derivatives, gradients, Jacobians, Hessians, the multivariable chain rule, and the matrix derivatives used in backpropagation.

