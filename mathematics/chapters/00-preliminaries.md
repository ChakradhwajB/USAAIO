# Chapter 0 — Preliminaries: The Toolkit

**What this chapter is for.** Everything in this book is built from a small toolkit: sets, functions, sums, inequalities, and the rules of logical proof. If you have seen these before, this chapter is a fast refresher. If you have not, it is your starting line — and nothing here assumes anything beyond arithmetic with fractions and negative numbers.

**What you need from earlier chapters.** Nothing. This is the beginning.

---

## 0.1 How to read this book

Mathematics is written in a compressed language. A single sentence like

> "For every $\varepsilon>0$ there exists $\delta>0$ such that..."

can hide several ideas. In this book, every sentence like that is translated into plain English immediately, and every proof is written with its reason attached. Here are the pieces you will see on every page.

### Statements, definitions, theorems, proofs

| Piece | What it is |
|---|---|
| **Definition** | Fixes the meaning of a word or symbol for the rest of the book. It is a naming decision, not something to prove. |
| **Theorem** | A true statement that follows logically from earlier definitions and theorems. Big ones get called **Proposition** (smaller) or **Lemma** (a helper theorem used to prove a bigger one). |
| **Proof** | The step-by-step argument that shows a theorem is true. It ends with a small square $\square$. |
| **Example / Counterexample** | An example shows the definition in action. A counterexample shows a statement is *false* by giving one case where it fails. |
| **Check yourself** | Problems at the end of each chapter. Attempt them before reading the solutions. |

> **The golden rule of this book.** You are allowed to use a theorem only after you have seen its proof (or proved it yourself). If a step in a proof confuses you, there is always a reason for it somewhere above — go and find it.

### The logical symbols

| Symbol | Read it as | Example |
|---|---|---|
| $=$ | equals | $2+2=4$ |
| $\neq$ | not equal to | $3\neq 5$ |
| $<$ , $\le$ | less than, less than or equal to | $2<3$, $2\le 2$ |
| $\in$ | is an element of | $3\in\{1,2,3\}$ |
| $\notin$ | is not an element of | $5\notin\{1,2,3\}$ |
| $\forall$ | for every / for all | $\forall x\in\mathbb{R},\ x^2\ge 0$ |
| $\exists$ | there exists | $\exists x\in\mathbb{R},\ x^2=4$ |
| $\exists!$ | there exists exactly one | $\exists! x\in\mathbb{R},\ 2x=4$ |
| $\implies$ | implies / then | $x=3\implies x^2=9$ |
| $\impliedby$ | is implied by / is equivalent to "if" | $x^2=9$ does not imply $x=3$ |
| $\iff$ | if and only if (iff) | $x>0 \iff -x<0$ |
| $:$ or $\mid$ | such that | $\{x:x>0\}$ or $\{x\mid x>0\}$ |
| $\square$ | end of proof | $\blacksquare$ |

**Two warnings that save hours of confusion.**

1. **"$\implies$" is not "$\iff$".** From $x=3$ you may conclude $x^2=9$. From $x^2=9$ you may *not* conclude $x=3$, because $x=-3$ also works. Squaring both sides can create extra solutions.
2. **"$\exists$" is not "$\forall$".** "Every student passed" means $\forall$ student, passed. "Some student passed" means $\exists$ student, passed. These are very different claims, and their negations differ too:
   $$\neg(\forall x,\ P(x)) \iff \exists x,\ \neg P(x), \qquad \neg(\exists x,\ P(x)) \iff \forall x,\ \neg P(x).$$

### "If and only if" and "equivalently"

The phrase **$A$ if and only if $B$** (written $A\iff B$) means two claims:

- $A\implies B$ (if $A$, then $B$), and
- $B\implies A$ (if $B$, then $A$).

When a book says "**equivalently**", it means the new statement is an if-and-only-if rewrite of the previous one. When a proof says "**we need to show both directions**", it will prove "$A\implies B$" and "$B\implies A$" separately.

---

## 0.2 Sets and numbers

### Sets

A **set** is a collection of objects, called its **elements**. We write sets with curly brackets, either listing elements or describing a rule:

$$A=\{1,2,3\},\qquad B=\{x\in\mathbb{R}: x^2=4\}=\{-2,2\}.$$

| Notation | Meaning |
|---|---|
| $x\in A$ | $x$ is an element of $A$ |
| $x\notin A$ | $x$ is not an element of $A$ |
| $A\subseteq B$ | $A$ is a **subset** of $B$: every element of $A$ is also in $B$ |
| $A\subsetneq B$ | $A\subseteq B$ and $A\neq B$ (proper subset) |
| $A=B$ | $A\subseteq B$ and $B\subseteq A$ |
| $\varnothing$ | the **empty set**, a set with no elements |
| $A\cup B$ | **union**: elements in $A$, or in $B$, or in both |
| $A\cap B$ | **intersection**: elements in both $A$ and $B$ |
| $A\setminus B$ | **set difference**: elements in $A$ that are not in $B$ |
| $A^c$ | **complement** (relative to a universe $U$): $U\setminus A$ |
| $A\times B$ | **Cartesian product**: all ordered pairs $(a,b)$ with $a\in A$, $b\in B$ |

**Proving two sets are equal.** Always prove both inclusions: pick an arbitrary $x\in A$ and show $x\in B$; then pick an arbitrary $x\in B$ and show $x\in A$. "Arbitrary" means you assume nothing about $x$ beyond $x\in A$, so the conclusion holds for every element.

**Example 0.1.** Let $A=\{1,2,3\}$ and $B=\{2,3,4\}$. Then $A\cup B=\{1,2,3,4\}$, $A\cap B=\{2,3\}$, $A\setminus B=\{1\}$, and $A\times B$ has $3\cdot 3=9$ ordered pairs, such as $(1,4)$ and $(3,2)$. Note $(1,4)\neq(4,1)$: order matters in an ordered pair.

**Distributive laws.** For any sets $A,B,C$:

$$A\cap(B\cup C)=(A\cap B)\cup(A\cap C),\qquad A\cup(B\cap C)=(A\cup B)\cap(A\cup C).$$

*Proof of the first identity.* We show both inclusions.

$(\subseteq)$ Let $x\in A\cap(B\cup C)$. Then $x\in A$, and $x\in B$ or $x\in C$. If $x\in B$, then $x\in A\cap B\subseteq (A\cap B)\cup(A\cap C)$. If $x\in C$, then $x\in A\cap C\subseteq (A\cap B)\cup(A\cap C)$. Either way, $x$ is in the right-hand side.

$(\supseteq)$ Let $x\in (A\cap B)\cup(A\cap C)$. Then $x\in A\cap B$ or $x\in A\cap C$. In the first case $x\in A$ and $x\in B\subseteq B\cup C$. In the second case $x\in A$ and $x\in C\subseteq B\cup C$. So in both cases $x\in A\cap(B\cup C)$. $\square$

### The number systems

| Symbol | Name | What it contains |
|---|---|---|
| $\mathbb{N}$ | Natural numbers | $1,2,3,\dots$ (we start at $1$; $\mathbb{N}_0=\{0,1,2,\dots\}$ if we need $0$) |
| $\mathbb{Z}$ | Integers | $\dots,-2,-1,0,1,2,\dots$ |
| $\mathbb{Q}$ | Rationals | all fractions $p/q$ with $p,q\in\mathbb{Z}$, $q\neq 0$ |
| $\mathbb{R}$ | Real numbers | all points on an infinite number line: rationals and irrationals together |
| $\mathbb{R}^2$ | Plane | ordered pairs $(x,y)$ of real numbers |
| $\mathbb{R}^n$ | $n$-dimensional space | ordered lists $(x_1,\dots,x_n)$ of $n$ real numbers |

Real numbers that are not rational are **irrational**; we prove $\sqrt{2}$ is irrational in Section 0.6.

### Intervals

An **interval** is a connected piece of the number line:

| Notation | Set | Includes endpoints? |
|---|---|---|
| $[a,b]$ | $\{x:a\le x\le b\}$ | both |
| $[a,b)$ | $\{x:a\le x<b\}$ | left only |
| $(a,b]$ | $\{x:a<x\le b\}$ | right only |
| $(a,b)$ | $\{x:a<x<b\}$ | neither |
| $[a,\infty)$ | $\{x:x\ge a\}$ | left only |
| $(a,\infty)$ | $\{x:x>a\}$ | neither |
| $(-\infty,b]$ | $\{x:x\le b\}$ | right only |

The symbol $\infty$ is not a real number; it is shorthand for "unbounded above".

### Functions

A **function** $f:A\to B$ assigns to each input $a\in A$ **exactly one** output $f(a)\in B$. The set $A$ is the **domain**, $B$ is the **codomain**, and the **range** (or image) is

$$f(A)=\{f(a):a\in A\}\subseteq B.$$

**Example 0.2.** $f:\mathbb{R}\to\mathbb{R}$, $f(x)=x^2$. Domain $\mathbb{R}$, codomain $\mathbb{R}$, range $[0,\infty)$. Although the codomain includes negative numbers, no input produces one.

| Property | Definition | How to prove it |
|---|---|---|
| **Injective** (one-to-one) | $f(a)=f(b)\implies a=b$ | Start with $f(a)=f(b)$ and derive $a=b$ |
| **Surjective** (onto) | For every $b\in B$, there exists $a\in A$ with $f(a)=b$ | Start with an arbitrary $b\in B$ and construct $a$ |
| **Bijective** | Both injective and surjective | Prove both |

A bijection has a **unique inverse function** $f^{-1}:B\to A$ defined by $f^{-1}(b)=a$ where $f(a)=b$.

**Proposition 0.3.** *(a)* The function $f:\mathbb{R}\to\mathbb{R}$, $f(x)=2x+1$, is bijective, with inverse $f^{-1}(y)=\tfrac{y-1}{2}$. *(b)* If $f:A\to B$ and $g:B\to C$ are bijections, then $g\circ f:A\to C$, $(g\circ f)(a)=g(f(a))$, is a bijection.

**Proof.** *(a)* **Injective:** if $2a+1=2b+1$, subtract 1 and divide by 2 to get $a=b$. **Surjective:** given $y\in\mathbb{R}$, take $a=\frac{y-1}{2}\in\mathbb{R}$; then $f(a)=2\cdot\frac{y-1}{2}+1=y$.

*(b)* **Injective:** if $g(f(a_1))=g(f(a_2))$, apply injectivity of $g$ to get $f(a_1)=f(a_2)$, then injectivity of $f$ to get $a_1=a_2$. **Surjective:** given $c\in C$, surjectivity of $g$ gives $b\in B$ with $g(b)=c$; surjectivity of $f$ gives $a\in A$ with $f(a)=b$; then $(g\circ f)(a)=g(f(a))=g(b)=c$. $\square$

**Example 0.4.** $f:\mathbb{R}\to\mathbb{R}$, $f(x)=x^2$ is neither injective ($f(2)=f(-2)=4$ but $2\neq -2$) nor surjective ($-1$ is not in the range). Restricted to $[0,\infty)\to[0,\infty)$ it becomes a bijection, with inverse $f^{-1}(y)=\sqrt{y}$.

---

## 0.3 Inequalities, absolute value, and facts about $\mathbb{R}$

### Bounding and inequalities

We use the standard order on $\mathbb{R}$: $a<b$ means $a$ is to the left of $b$ on the number line. Adding the same number to both sides, or multiplying both sides by a **positive** number, preserves the inequality. Multiplying by a **negative** number reverses it:

$$a<b \implies -a>-b.$$

**Absolute value.** For $x\in\mathbb{R}$,

$$|x|=\begin{cases} x, & x\ge 0,\\ -x, & x<0.\end{cases}$$

It measures distance from $0$. Two useful facts:

- $|x|\le a \iff -a\le x\le a$ (for $a\ge 0$),
- $|xy|=|x|\,|y|$.

**Theorem 0.5 (Triangle inequality).** For all $x,y\in\mathbb{R}$,

$$|x+y|\le |x|+|y|.$$

**Proof.** Because both sides are nonnegative, it is enough to square both sides (for nonnegative numbers, $u\le v\iff u^2\le v^2$). Using $|z|^2=z^2$,

$$|x+y|^2=(x+y)^2=x^2+2xy+y^2\le x^2+2|xy|+y^2=|x|^2+2|x||y|+|y|^2=(|x|+|y|)^2,$$

where the inequality uses $xy\le |x||y|$ and $|x|^2=x^2$. Taking square roots gives the result. $\square$

Geometrically: the direct route from $0$ to $x+y$ is never longer than going from $0$ to $x$, then along a segment of length $y$. A second form, $|x-y|\ge ||x|-|y||$, follows by writing $x=(x-y)+y$.

**Proposition 0.6 (AM–GM inequality for two numbers).** For all $a,b\ge 0$,

$$\frac{a+b}{2}\ge\sqrt{ab},$$

with equality if and only if $a=b$.

**Proof.** Since $(\sqrt{a}-\sqrt{b})^2\ge 0$, expanding gives $a-2\sqrt{ab}+b\ge 0$, so $a+b\ge 2\sqrt{ab}$. Equality holds exactly when $(\sqrt{a}-\sqrt{b})^2=0$, i.e. $\sqrt{a}=\sqrt{b}$, i.e. $a=b$ (both nonnegative). $\square$

### The completeness axiom and its consequences

Some facts about $\mathbb{R}$ require the fact that the number line has no gaps. We state this as an axiom (a starting assumption about $\mathbb{R}$) and then prove the consequences we will actually use.

> **Axiom 0.7 (Completeness of $\mathbb{R}$).** Every nonempty set $S\subseteq\mathbb{R}$ that is bounded above has a **least upper bound** $\sup S\in\mathbb{R}$: $\sup S$ is an upper bound ($s\le\sup S$ for all $s\in S$), and no smaller number is an upper bound (for every $\varepsilon>0$ there is $s\in S$ with $s>\sup S-\varepsilon$).

The greatest lower bound $\inf S$ is defined symmetrically.

**Fact 0.8 (Bolzano–Weierstrass, by bisection).** Every bounded sequence $(x_n)$ in $\mathbb{R}$ has a convergent subsequence. *Sketch of why:* keep a closed interval containing infinitely many terms, cut it in half, keep a half containing infinitely many terms, and repeat. The nested intervals shrink to a single point $L$ (by completeness), and choosing one term from each kept interval $[L-1/k,L+1/k]$ gives a subsequence converging to $L$.

**Theorem 0.9 (Extreme Value Theorem, EVT).** If $f:[a,b]\to\mathbb{R}$ is continuous and $[a,b]$ is a closed bounded interval, then $f$ attains a maximum and a minimum: there exist $x_{\max},x_{\min}\in[a,b]$ with

$$f(x_{\min})\le f(x)\le f(x_{\max})\quad\text{for all }x\in[a,b].$$

**Proof.** First, $f$ is bounded above. Otherwise, for each $n\in\mathbb{N}$ there is $x_n\in[a,b]$ with $f(x_n)>n$. The sequence $(x_n)$ is bounded, so by Fact 0.8 it has a subsequence $x_{n_k}\to x^*\in[a,b]$. Continuity gives $f(x_{n_k})\to f(x^*)$, but $f(x_{n_k})>n_k\to\infty$, a contradiction. So the set $\{f(x):x\in[a,b]\}$ is nonempty and bounded above; let $M=\sup\{f(x):x\in[a,b]\}$ (Axiom 0.7). For each $k$, since $M-1/k$ is not an upper bound, there is $y_k\in[a,b]$ with $f(y_k)>M-1/k$. By Fact 0.8, a subsequence $y_{k_j}\to y^*\in[a,b]$. Continuity gives $f(y^*)=\lim_j f(y_{k_j})=M$ because $M-1/k_j<f(y_{k_j})\le M$. Hence the maximum is attained at $y^*$. Applying the same argument to $-f$ gives the minimum. $\square$

**Theorem 0.10 (Intermediate Value Theorem, IVT).** If $f:[a,b]\to\mathbb{R}$ is continuous and $c$ lies between $f(a)$ and $f(b)$, then there exists $x\in[a,b]$ with $f(x)=c$.

**Proof.** Assume $f(a)\le c\le f(b)$ (the other case is identical with $f$ replaced by $-f$). Let $S=\{x\in[a,b]:f(x)\le c\}$. Then $a\in S$, so $S$ is nonempty, and $S$ is bounded above by $b$. Let $x^*=\sup S$ (Axiom 0.7). We claim $f(x^*)=c$.

- If $f(x^*)<c$, continuity gives a $\delta>0$ such that $|x-x^*|<\delta$ implies $|f(x)-f(x^*)|<c-f(x^*)$. Then for $x=x^*+\delta/2\in[a,b]$ (if $\delta$ is small enough), $f(x)<c$, so $x\in S$, contradicting $x^*$ being an upper bound of $S$.
- If $f(x^*)>c$, continuity gives a $\delta>0$ such that $|x-x^*|<\delta$ implies $f(x)>c$. Then no point in $(x^*-\delta,x^*]$ belongs to $S$, contradicting that $x^*$ is the *least* upper bound.

So $f(x^*)=c$. $\square$

**Theorem 0.11 (Mean Value Theorem, MVT).** If $f$ is continuous on $[a,b]$ and differentiable on $(a,b)$, then there exists $c\in(a,b)$ such that

$$f'(c)=\frac{f(b)-f(a)}{b-a}.$$

**Proof.** *(We use the derivative from Chapter 7 only in the second step; the logic is self-contained.)* Define the straight-line function $\ell(x)=f(a)+\frac{f(b)-f(a)}{b-a}(x-a)$, which is differentiable with constant derivative $\frac{f(b)-f(a)}{b-a}$, and set $h(x)=f(x)-\ell(x)$. Then $h$ is continuous on $[a,b]$, differentiable on $(a,b)$, and $h(a)=h(b)=0$.

By the EVT (Theorem 0.9), $h$ attains a maximum and a minimum. If both occur at the endpoints, then $h$ is constant (its max and min are both $0$), so $h'(x)=0$ for all $x\in(a,b)$, and any $c$ works. Otherwise, an extreme value occurs at some interior point $c\in(a,b)$.

At an interior maximum, the difference quotient satisfies

$$\frac{h(c+t)-h(c)}{t}\le 0\ \ (t>0),\qquad \frac{h(c+t)-h(c)}{t}\ge 0\ \ (t<0).$$

Letting $t\to 0$, the left inequality gives $h'(c)\le 0$ and the right gives $h'(c)\ge 0$; hence $h'(c)=0$. At an interior minimum, the same argument with the inequalities reversed also gives $h'(c)=0$. Therefore

$$0=h'(c)=f'(c)-\frac{f(b)-f(a)}{b-a},$$

which rearranges to the claimed formula. $\square$

> **Note.** In Section 7.4 we use the MVT exactly as proved here: the instantaneous slope at some interior point equals the average slope across the whole interval.

---

## 0.4 Summation and product notation

When a formula has a pattern over many indices, we write it compactly.

### Sigma notation (sums)

$$\sum_{i=1}^{n} a_i = a_1+a_2+\cdots+a_n.$$

The letter $i$ is a **dummy index**: it just counts. Renaming it does not change the sum: $\sum_{i=1}^n a_i=\sum_{k=1}^n a_k$.

**Example 0.12.**
$$\sum_{i=1}^{4} i^2 = 1+4+9+16=30,\qquad \sum_{i=1}^{3}(2i-1)=1+3+5=9.$$

**Rules of sums.** Prove each by expanding the finite sum.

1. **Constant multiple:** $\sum_{i=1}^n c\,a_i = c\sum_{i=1}^n a_i$.
2. **Sum of sums:** $\sum_{i=1}^n (a_i+b_i)=\sum_{i=1}^n a_i+\sum_{i=1}^n b_i$.
3. **Constants:** $\sum_{i=1}^n c=nc$.
4. **Splitting:** if $1\le k\le n$, then $\sum_{i=1}^n a_i=\sum_{i=1}^k a_i+\sum_{i=k+1}^n a_i$.
5. **Index shift:** $\sum_{i=1}^n a_i=\sum_{i=0}^{n-1} a_{i+1}$.

*Proof of (1) and (2).* Expanding,
$$\sum_{i=1}^n c\,a_i = ca_1+\cdots+ca_n = c(a_1+\cdots+a_n)=c\sum_{i=1}^n a_i,$$
$$\sum_{i=1}^n(a_i+b_i)=(a_1+b_1)+\cdots+(a_n+b_n)=(a_1+\cdots+a_n)+(b_1+\cdots+b_n).$$
The others follow the same way. $\square$

**Two famous sums.**

**Proposition 0.13.** For every $n\in\mathbb{N}$,

$$\sum_{i=1}^{n} i=\frac{n(n+1)}{2}.$$

**Proof (pairing).** Write
$$S=1+2+\cdots+n.$$
Reversing the order, $S=n+(n-1)+\cdots+1$. Adding the two expressions term by term (pairing $1$ with $n$, $2$ with $n-1$, and so on) gives $2S=(n+1)+(n+1)+\cdots+(n+1)=n(n+1)$. Dividing by $2$ gives the result. $\square$

**Proposition 0.14 (Geometric sum).** For $r\neq 1$ and $n\in\mathbb{N}$,
$$\sum_{i=0}^{n-1} r^i=1+r+r^2+\cdots+r^{n-1}=\frac{1-r^n}{1-r}=\frac{r^n-1}{r-1}.$$

**Proof.** Let $S=1+r+\cdots+r^{n-1}$. Then $rS=r+r^2+\cdots+r^n$. Subtracting, $rS-S=r^n-1$, so $S(r-1)=r^n-1$, and divide by $r-1$. (For $r=1$, the sum is $n$.) $\square$

### Double sums

A **double sum** adds over two indices:

$$\sum_{i=1}^{m}\sum_{j=1}^{n} a_{ij}=\sum_{i=1}^{m}\left(\sum_{j=1}^{n} a_{ij}\right)=\sum_{j=1}^{n}\left(\sum_{i=1}^{m} a_{ij}\right).$$

The two orderings give the same number because both add up the same $mn$ entries $a_{ij}$ of a rectangular table. This fact is called **interchanging the order of summation**, and it is used heavily in Chapter 8.

**Example 0.15.** Let $a_{ij}=i+j$ for $1\le i\le 2$, $1\le j\le 3$.
$$\sum_{i=1}^{2}\sum_{j=1}^{3}(i+j)=\sum_{i=1}^{2}\big((i+1)+(i+2)+(i+3)\big)= (2+3+4)+(3+4+5)=21.$$
Summing over $i$ first: for $j=1,2,3$ the inner sums are $(1+j)+(2+j)=3+2j$, giving $5+7+9=21$. Same answer. $\square$

### Pi notation (products)

$$\prod_{i=1}^{n} a_i=a_1a_2\cdots a_n.$$

For example, $\prod_{i=1}^{4} i=1\cdot2\cdot3\cdot4=24$, and $\prod_{j=1}^3 (x+j)=(x+1)(x+2)(x+3)$. Constants pull out: $\prod_{i=1}^n c\,a_i=c^n\prod_{i=1}^n a_i$ (one factor of $c$ per index).

---

## 0.5 Factorials, binomial coefficients, and the binomial theorem

### Factorials

For $n\in\mathbb{N}_0$, define $n!$ ("$n$ factorial") by

$$0!=1,\qquad n!=1\cdot2\cdots(n-1)\cdot n\quad(n\ge 1).$$

So $1!=1$, $2!=2$, $3!=6$, $4!=24$, $5!=120$. By convention $0!=1$, which makes the formulas below work at the boundary.

### Binomial coefficients

For integers $0\le k\le n$, define "$n$ choose $k$":

$$\binom{n}{k}=\frac{n!}{k!\,(n-k)!}.$$

**Meaning.** $\binom{n}{k}$ is the number of ways to choose a $k$-element subset from a set of $n$ distinct objects, ignoring order. *Why:* there are $n(n-1)\cdots(n-k+1)=n!/(n-k)!$ ordered lists of $k$ distinct objects; each subset is counted $k!$ times (one for each ordering of its $k$ elements); divide by $k!$.

**Basic identities.**

1. **Symmetry:** $\binom{n}{k}=\binom{n}{n-k}$. *Proof:* swapping $k$ and $n-k$ in the formula does not change it. (Combinatorially: choosing $k$ elements is the same as choosing the $n-k$ you leave out.)
2. **Boundary values:** $\binom{n}{0}=\binom{n}{n}=1$.
3. **Pascal's identity:** for $1\le k\le n$,
   $$\binom{n+1}{k}=\binom{n}{k-1}+\binom{n}{k}.$$
   *Proof:* Start with the right-hand side:
   $$\frac{n!}{(k-1)!(n-k+1)!}+\frac{n!}{k!(n-k)!}
   =\frac{n!\cdot k+n!\cdot(n-k+1)}{k!(n-k+1)!}
   =\frac{n!(n+1)}{k!(n-k+1)!}
   =\binom{n+1}{k}.$$
   (Combinatorially: a $k$-subset of $n+1$ objects either contains object number $n+1$ — choose the other $k-1$ from the first $n$ — or does not — choose all $k$ from the first $n$.) $\square$
4. **Pascal's triangle:** using (2) and (3), each entry is the sum of the two above it:
   ```
        n=0:          1
        n=1:         1 1
        n=2:        1 2 1
        n=3:       1 3 3 1
        n=4:      1 4 6 4 1
        n=5:     1 5 10 10 5 1
   ```

### The binomial theorem

**Theorem 0.16 (Binomial Theorem).** For all real numbers $a,b$ and every $n\in\mathbb{N}$,

$$(a+b)^n=\sum_{k=0}^{n}\binom{n}{k}a^{n-k}b^k.$$

**Proof by induction on $n$.** **Base case $n=1$:** $(a+b)^1=a+b=\binom10 a+\binom11 b$, true. **Inductive step:** assume the formula holds for $n$, and consider $(a+b)^{n+1}=(a+b)(a+b)^n$. Using the induction hypothesis and distributing,

$$(a+b)^{n+1}=\sum_{k=0}^{n}\binom{n}{k}a^{n+1-k}b^k+\sum_{k=0}^{n}\binom{n}{k}a^{n-k}b^{k+1}.$$

In the second sum, shift the index by writing $j=k+1$:

$$\sum_{k=0}^{n}\binom{n}{k}a^{n-k}b^{k+1}=\sum_{j=1}^{n+1}\binom{n}{j-1}a^{n+1-j}b^{j}.$$

The first sum has terms $k=0,\dots,n$ with coefficient $\binom nk$; the shifted second sum has terms $j=1,\dots,n+1$ with coefficient $\binom n{j-1}$. The $k=0$ term is $a^{n+1}$ and the $j=n+1$ term is $b^{n+1}$. Matching the middle terms (rename $j$ to $k$) and using Pascal's identity,

$$\binom{n+1}{k}=\binom{n}{k}+\binom{n}{k-1}\qquad(1\le k\le n),$$

we obtain $(a+b)^{n+1}=\sum_{k=0}^{n+1}\binom{n+1}{k}a^{n+1-k}b^k$. By induction, the formula holds for all $n$. $\square$

**Example 0.17.**
$$(a+b)^3=\binom30 a^3+\binom31 a^2b+\binom32 ab^2+\binom33 b^3=a^3+3a^2b+3ab^2+b^3.$$
Setting $a=b=1$ gives the useful identity $\sum_{k=0}^n\binom nk=2^n$ (a set of $n$ objects has $2^n$ subsets).

---

## 0.6 Logic and proof methods

Theorems do not become true by being written in a book. Each theorem in this book is justified by one of the following proof patterns. Learn to recognize them — and to write them.

### Pattern 1: Direct proof of "$P\implies Q$"

**How:** Assume $P$ is true. Use definitions and known results to deduce $Q$ step by step.

**Example.** *If $n$ is even, then $n^2$ is even.* Proof: $n$ even means $n=2k$ for some integer $k$. Then $n^2=4k^2=2(2k^2)$, which is $2$ times an integer, so $n^2$ is even. $\square$

### Pattern 2: Proof by contrapositive

The **contrapositive** of "$P\implies Q$" is "$\neg Q\implies \neg P$". They are logically equivalent: if every $P$ is a $Q$, then anything that is not a $Q$ cannot be a $P$; conversely, if every non-$Q$ is a non-$P$, then any $P$ must be a $Q$. Sometimes the contrapositive is easier to prove.

**Example.** *If $n^2$ is even, then $n$ is even.* Direct proof is awkward because $n^2=2k$ does not immediately make $n$ divisible by $2$. Contrapositive: *if $n$ is odd, then $n^2$ is odd.* If $n=2k+1$, then $n^2=4k^2+4k+1=2(2k^2+2k)+1$, which is odd. $\square$

### Pattern 3: Proof by contradiction

**How:** To prove statement $S$, assume $S$ is false and derive a contradiction (a statement that is both true and false). Therefore $S$ must be true.

**Proposition 0.18.** $\sqrt{2}$ is not a rational number.

**Proof.** Suppose, for contradiction, that $\sqrt{2}$ is rational. Then $\sqrt{2}=p/q$ for integers $p,q$ with $q\neq 0$. By cancelling common factors, we may assume $p$ and $q$ are not both even. Squaring and rearranging gives

$$2q^2=p^2.$$

The left side is even, so $p^2$ is even. By the contrapositive example above, $p$ is even: $p=2k$. Then $2q^2=(2k)^2=4k^2$, so $q^2=2k^2$ is even, and the same argument shows $q$ is even. Thus $p$ and $q$ are both even, contradicting our choice that they are not both even. Hence $\sqrt2$ is irrational. $\square$

### Pattern 4: Proof by exhaustion (cases)

**How:** Split into all possible cases and prove each.

**Example.** *For all real $x$, $|x|\ge x$.* If $x\ge 0$, $|x|=x\ge x$. If $x<0$, $|x|=-x>0>x$. Both cases done. $\square$

### Pattern 5: Mathematical induction

**Principle of induction.** Let $P(1),P(2),P(3),\dots$ be statements. If

- **(Base case)** $P(1)$ is true, and
- **(Inductive step)** for every $k\ge 1$, $P(k)$ being true implies $P(k+1)$ is true,

then $P(n)$ is true for every $n\in\mathbb{N}$.

Think of dominoes: the first falls, and every domino is placed so that if it falls it knocks the next one over; therefore all fall.

We already used induction to prove the binomial theorem (Theorem 0.16). Here is a second example.

**Proposition 0.19.** For every $n\in\mathbb{N}$ and every real $x\ge -1$,

$$(1+x)^n\ge 1+nx.$$

(Bernoulli's inequality. It is used in Chapter 11.)

**Proof by induction.** **Base case $n=1$:** $(1+x)^1=1+x=1+1\cdot x$. **Inductive step:** assume $(1+x)^k\ge 1+kx$. Since $1+x\ge 0$, multiplying both sides by $1+x$ preserves the inequality:

$$(1+x)^{k+1}\ge (1+kx)(1+x)=1+(k+1)x+kx^2\ge 1+(k+1)x,$$

because $kx^2\ge 0$. So $P(k+1)$ holds. By induction, the statement holds for all $n$. $\square$

**Proposition 0.20 (Sum of squares).** For every $n\in\mathbb{N}$,
$$\sum_{i=1}^{n} i^2=\frac{n(n+1)(2n+1)}{6}.$$

**Proof by induction.** **Base case $n=1$:** left side $=1$, right side $=\frac{1\cdot2\cdot3}{6}=1$. **Inductive step:** assume the formula for $n=k$. Then

$$\sum_{i=1}^{k+1}i^2=\frac{k(k+1)(2k+1)}{6}+(k+1)^2
=(k+1)\left[\frac{k(2k+1)+6(k+1)}{6}\right]
=(k+1)\frac{2k^2+7k+6}{6}.$$

Since $2k^2+7k+6=(k+2)(2k+3)$, this equals

$$\frac{(k+1)(k+2)(2(k+1)+1)}{6},$$

which is the formula for $n=k+1$. By induction, done. $\square$

### Quantifiers: the two most common mistakes

1. **Proving an $\exists$ statement:** exhibit one example. You are done.
2. **Proving a $\forall$ statement:** pick an arbitrary element and argue without assuming anything special about it.
3. **Disproving a $\forall$ statement:** one counterexample is enough.
4. **Disproving an $\exists$ statement:** you must show *no* example exists — usually by assuming one exists and deriving a contradiction.

---

## 0.7 Exponentials, logarithms, and trigonometry

This section collects the facts from pre-calculus that later chapters use. You do not need to memorize all of it now; come back when a formula appears.

### Integer and rational powers

For a real number $a$ and positive integer $n$, $a^n=\underbrace{a\cdots a}_{n\text{ times}}$, $a^0=1$ (for $a\neq0$), and $a^{-n}=1/a^n$. The **power rules**

$$a^m a^n=a^{m+n},\qquad (a^m)^n=a^{mn},\qquad (ab)^n=a^nb^n,\qquad \frac{a^m}{a^n}=a^{m-n}$$

follow by counting factors. For $a>0$, $a^{p/q}$ is defined as the positive number whose $q$-th power is $a^p$; this is well-defined because $x\mapsto x^q$ is strictly increasing on $[0,\infty)$.

### The exponential and the natural logarithm

The exponential function $e^x$ has the property that it is its own derivative (this is what makes $e\approx 2.71828$ special; see Chapter 7). For now we need only its algebraic behavior and the natural logarithm $\ln x$, defined for $x>0$ as the inverse of $e^x$. Because they are inverses,

$$e^{\ln x}=x\ (x>0),\qquad \ln(e^y)=y.$$

The power rule for exponents translates into the **logarithm rules**:

$$\ln(xy)=\ln x+\ln y,\qquad \ln\!\left(\frac xy\right)=\ln x-\ln y,\qquad \ln(x^r)=r\ln x,$$

valid for $x,y>0$ and any real $r$. *Proof of the first:* let $u=\ln x$, $v=\ln y$. Then $x=e^u$, $y=e^v$, so $xy=e^ue^v=e^{u+v}$ (the defining property of the exponential). Taking $\ln$ of both sides gives $\ln(xy)=u+v=\ln x+\ln y$. $\square$ The others are proved the same way.

**Why logarithms matter in this book.** Products of many tiny probabilities underflow and are hard to differentiate; taking $\ln$ turns products into sums. That is why Maximum Likelihood (Chapter 10) maximizes a **log**-likelihood.

| Rule | Example |
|---|---|
| $\ln 1=0$, $\ln e=1$ | $e^0=1$, $e^1=e$ |
| $\ln(xy)=\ln x+\ln y$ | $\ln 6=\ln2+\ln3$ |
| $\ln(x^r)=r\ln x$ | $\ln(x^2)=2\ln x$ |
| $\ln(e^x)=x$ | $\ln(e^5)=5$ |

### Angles, sine, and cosine

Angles are measured in **radians**. Draw a circle of radius $1$ centered at the origin. An angle $\theta$ measured counterclockwise from the positive $x$-axis marks a point $(\cos\theta,\sin\theta)$ on the circle:

```
                 y
                 |
        (cosθ, sinθ)
              *   |  /|
            /     | / |  sinθ
          /       |/  |
   ------+--------+---+------> x
         O        cosθ
```

So $\cos\theta$ is the $x$-coordinate and $\sin\theta$ is the $y$-coordinate of that point. A full turn is $2\pi$ radians ($360^\circ$), a half turn is $\pi$, a right angle is $\pi/2$.

**Immediate consequences:**

1. $|\cos\theta|\le 1$ and $|\sin\theta|\le 1$, because the point lies on the unit circle.
2. **Pythagorean identity:** $\cos^2\theta+\sin^2\theta=1$, because that is the equation $x^2+y^2=1$ of the unit circle.
3. Values: $\sin 0=0$, $\cos 0=1$; $\sin(\pi/2)=1$, $\cos(\pi/2)=0$; $\sin\pi=0$, $\cos\pi=-1$; $\sin(\pi/6)=1/2$, $\cos(\pi/6)=\sqrt3/2$; $\sin(\pi/4)=\cos(\pi/4)=\sqrt2/2$.
4. **Even/odd:** $\cos(-\theta)=\cos\theta$, $\sin(-\theta)=-\sin\theta$ (reflection across the $x$-axis).
5. **Addition formulas** (proved geometrically by rotating triangles in the unit circle):

$$\sin(\alpha+\beta)=\sin\alpha\cos\beta+\cos\alpha\sin\beta,$$
$$\cos(\alpha+\beta)=\cos\alpha\cos\beta-\sin\alpha\sin\beta.$$

6. **Periodicity:** $\sin(\theta+2\pi)=\sin\theta$, $\cos(\theta+2\pi)=\cos\theta$.

**Rotation by angle $\theta$.** A counterclockwise rotation of the plane by $\theta$ sends the vector $(1,0)$ to $(\cos\theta,\sin\theta)$ and the vector $(0,1)$ to $(-\sin\theta,\cos\theta)$. You will meet this in Chapter 3 as the rotation matrix

$$R_\theta=\begin{bmatrix}\cos\theta & -\sin\theta\\ \sin\theta & \cos\theta\end{bmatrix}.$$

**Special limits used in calculus.** Two geometric facts will be used in Chapter 7 when differentiating $\sin$ and $e^x$:

$$\lim_{\theta\to 0}\frac{\sin\theta}{\theta}=1,\qquad \lim_{h\to 0}\frac{e^h-1}{h}=1.$$

The first follows by comparing, for small $\theta>0$, the area of a triangle inside a unit-circle sector, the sector itself, and a triangle outside it: $\frac12\sin\theta\le\frac12\theta\le\frac12\tan\theta$. Rearranging gives $\cos\theta\le\frac{\sin\theta}{\theta}\le 1$; as $\theta\to0$, $\cos\theta\to1$, so the ratio is squeezed to $1$. The second is the definition of $e$ (the unique base for which this limit equals $1$).

### Greek letters

| Letter | Name | Common use in this book |
|---|---|---|
| $\alpha,\beta,\gamma$ | alpha, beta, gamma | angles, scalars, coefficients |
| $\delta,\Delta$ | delta | small change, difference |
| $\varepsilon$ | epsilon | small positive number |
| $\eta$ | eta | learning rate |
| $\theta$ | theta | angle, convex combination parameter |
| $\lambda$ | lambda | eigenvalue; Lagrange multiplier |
| $\mu$ | mu | mean; strong convexity constant |
| $\nu$ | nu | Lagrange multiplier for equality constraints |
| $\pi$ | pi | $3.14159\dots$; also used for a policy/probability only if defined |
| $\sigma$ | sigma | standard deviation; singular value |
| $\Sigma$ | capital sigma | summation sign; covariance matrix |
| $\phi,\varphi$ | phi | functions |
| $\omega$ | omega | angular speed / vector |

---

## 0.8 Check yourself

Work each problem on paper before checking the solutions. A tick means you can do it from scratch in one go.

**Problem 0.1.** Let $A=\{1,2\}$, $B=\{2,3\}$, $C=\{3,4\}$. Compute $A\cup C$, $A\cap B$, $(A\cup B)\cap C$, and $A\times B$.

**Problem 0.2.** Prove that $(A\cup B)^c=A^c\cap B^c$ (De Morgan's law).

**Problem 0.3.** Decide whether $f:\mathbb{R}\to\mathbb{R}$, $f(x)=x^3$, is injective, surjective, or both. Justify.

**Problem 0.4.** Use the triangle inequality to show $|a-b|\le |a-c|+|c-b|$ for all real $a,b,c$.

**Problem 0.5.** Prove that for all real $a,b$, $|ab|\le \frac{a^2+b^2}{2}$.

**Problem 0.6.** Compute $\sum_{i=1}^{10}(3i-2)$ using the formulas in Section 0.4.

**Problem 0.7.** Expand $(2x-1)^4$ using the binomial theorem.

**Problem 0.8.** Prove that $\binom{n}{0}+\binom{n}{1}+\cdots+\binom{n}{n}=2^n$ by induction, without using the binomial theorem.

**Problem 0.9.** Prove that for every $n\in\mathbb{N}$, $\sum_{i=1}^n (2i-1)=n^2$.

**Problem 0.10.** Prove by contradiction that there is no largest real number.

**Problem 0.11.** Prove the contrapositive of: "if $m$ and $n$ are both even then $m+n$ is even" — wait, that statement has a false converse. Instead: prove that if $m+n$ is odd, then one of $m,n$ is odd and the other is even.

**Problem 0.12.** Simplify $\ln\left(\frac{e^3\sqrt{x}}{y^2}\right)$.

**Problem 0.13.** For which real $x$ is $(x-1)(x+2)\ge 0$?

**Problem 0.14.** Prove by induction that $\sum_{i=1}^n i^3=\left(\frac{n(n+1)}{2}\right)^2$.

---

### Solutions

**Solution 0.1.** $A\cup C=\{1,2,3,4\}$; $A\cap B=\{2\}$; $A\cup B=\{1,2,3\}$, so $(A\cup B)\cap C=\{3\}$; $A\times B=\{(1,2),(1,3),(2,2),(2,3)\}$.

**Solution 0.2.** ($\subseteq$) Let $x\in(A\cup B)^c$. Then $x\notin A\cup B$, so $x\notin A$ and $x\notin B$, i.e. $x\in A^c\cap B^c$. ($\supseteq$) If $x\in A^c\cap B^c$, then $x\notin A$ and $x\notin B$, so $x\notin A\cup B$, i.e. $x\in(A\cup B)^c$. Both inclusions proved.

**Solution 0.3.** **Injective:** if $a^3=b^3$, then $a^3-b^3=(a-b)(a^2+ab+b^2)=0$. The factor $a^2+ab+b^2=(a+\frac b2)^2+\frac34b^2$ is zero only if $a=b=0$; in either case we get $a=b$. **Surjective:** given $y\in\mathbb{R}$, take $x=\sqrt[3]{y}$ (the real cube root exists for every real $y$); then $f(x)=y$. So $f$ is bijective.

**Solution 0.4.** Apply the triangle inequality to $x=a-c$ and $y=c-b$: $|(a-c)+(c-b)|\le |a-c|+|c-b|$. The left side is $|a-b|$.

**Solution 0.5.** Since $(|a|-|b|)^2\ge 0$, we get $a^2-2|a||b|+b^2\ge 0$, hence $2|ab|=2|a||b|\le a^2+b^2$. Divide by $2$.

**Solution 0.6.** $\sum_{i=1}^{10}(3i-2)=3\sum_{i=1}^{10}i-\sum_{i=1}^{10}2=3\cdot\frac{10\cdot11}{2}-20=165-20=145$.

**Solution 0.7.** $(2x-1)^4=\sum_{k=0}^4\binom4k(2x)^{4-k}(-1)^k = 16x^4 - 32x^3+24x^2-8x+1$.

**Solution 0.8.** Let $S_n=\sum_{k=0}^n\binom nk$. Base $n=1$: $1+1=2$. Assume $S_n=2^n$. Using Pascal's identity for $1\le k\le n$,
$$S_{n+1}=\binom{n+1}{0}+\sum_{k=1}^{n}\left[\binom nk+\binom n{k-1}\right]+\binom{n+1}{n+1}=2\sum_{k=0}^n\binom nk=2\cdot 2^n=2^{n+1}.$$
(We used $\binom{n+1}{0}=\binom n0=1$ and $\binom{n+1}{n+1}=\binom nn=1$.)

**Solution 0.9.** Base $n=1$: $1=1^2$. Assume true for $n$: then $\sum_{i=1}^{n+1}(2i-1)=n^2+(2(n+1)-1)=n^2+2n+1=(n+1)^2$.

**Solution 0.10.** Suppose $M$ were the largest real number. Then $M+1$ is a real number and $M+1>M$, so $M$ is not the largest — contradiction.

**Solution 0.11.** Suppose $m+n$ is odd. If both $m$ and $n$ were even, then $m=2a$, $n=2b$, and $m+n=2(a+b)$ would be even, contradiction. If both were odd, then $m=2a+1$, $n=2b+1$, and $m+n=2(a+b+1)$ would be even, contradiction. Since each integer is either even or odd, exactly one is even and the other is odd.

**Solution 0.12.** $\ln(e^3x^{1/2}/y^2)=\ln(e^3)+\ln(x^{1/2})-\ln(y^2)=3+\frac12\ln x-2\ln y$ (for $x,y>0$).

**Solution 0.13.** The product changes sign only at $x=1$ and $x=-2$. Testing $x<-2$ gives $(-)(-)>0$; between $-2$ and $1$ gives $(+)(-)<0$; above $1$ gives $(+)(+)>0$. So the solution set is $(-\infty,-2]\cup[1,\infty)$.

**Solution 0.14.** Base $n=1$: $1^3=1=(1\cdot2/2)^2$. Assume for $n$: then
$$\sum_{i=1}^{n+1}i^3=\left(\frac{n(n+1)}{2}\right)^2+(n+1)^3=(n+1)^2\left[\frac{n^2}{4}+(n+1)\right]=\frac{(n+1)^2(n^2+4n+4)}{4}=\left(\frac{(n+1)(n+2)}{2}\right)^2.$$

---

## Chapter 0 recap

- $\mathbb{R}$ satisfies **completeness**; EVT, IVT, and MVT follow from it (Theorems 0.9–0.11).
- A function is **bijective** if it is both injective and surjective; then it has an inverse.
- $\sum_{i=1}^n i=\frac{n(n+1)}2$, $\sum_{i=1}^n i^2=\frac{n(n+1)(2n+1)}6$, $\sum_{i=0}^{n-1}r^i=\frac{1-r^n}{1-r}$.
- $(a+b)^n=\sum_{k=0}^n\binom nk a^{n-k}b^k$, with Pascal's identity $\binom{n+1}{k}=\binom nk+\binom n{k-1}$.
- Proof methods: direct, contrapositive, contradiction, cases, induction.
- $|x+y|\le|x|+|y|$; $\frac{a+b}{2}\ge\sqrt{ab}$ for $a,b\ge0$; $(1+x)^n\ge 1+nx$ for $x\ge-1$.
- $\ln(xy)=\ln x+\ln y$, $\ln(x^r)=r\ln x$, and $\cos^2\theta+\sin^2\theta=1$.

**Next:** in Chapter 1 you will meet your first real objects of study — vectors — and see how the triangle inequality becomes a statement about arrows in space.
