# Chapter 2 — Vector Spaces, Bases, and Rank

**What this chapter is for.** In Chapter 1 you added and scaled vectors in $\mathbb{R}^n$ using coordinates. The *rules* of that arithmetic — commutativity, distributivity, and so on — are what actually matter. Here we name those rules, collect everything that obeys them into the idea of a **vector space**, and then answer three fundamental questions:

1. How few vectors do we need to build the whole space? (**basis, dimension**)
2. When is a list of vectors redundant? (**linear independence**)
3. How much information does a matrix carry? (**rank, nullity**)

**What you need from earlier chapters.** Chapter 1 (vector arithmetic, dot product, norm, orthogonality, projection onto a vector) and the proof methods from Chapter 0.

---

## 2.1 Why abstract vector spaces?

So far a vector is a list of numbers. But the same arithmetic shows up in places that are not lists of numbers:

- **Polynomials of degree at most $2$:** $p(x)=a+bx+cx^2$. You can add two of them and multiply by a number, and the result still has degree at most $2$.
- **$2\times 2$ matrices:** $\begin{bmatrix}a&b\\c&d\end{bmatrix}$; add entrywise and scale entrywise.
- **Functions:** $(f+g)(x)=f(x)+g(x)$ and $(cf)(x)=cf(x)$.
- **Signals, images, probability distributions, feature vectors:** all can be added and scaled.

In every case, the *same eight rules* hold, and the *same proofs* go through. So we state the rules once, as axioms, and prove everything else from them. Later, any theorem we prove for an abstract vector space automatically applies to $\mathbb{R}^n$, polynomials, matrices, and functions simultaneously.

---

## 2.2 Definition of a vector space

> **Definition 2.1 (Vector space).** A **vector space** over $\mathbb{R}$ is a set $V$ together with two operations:
> - **addition:** to each pair $\mathbf{u},\mathbf{v}\in V$ assigns a vector $\mathbf{u}+\mathbf{v}\in V$;
> - **scalar multiplication:** to each $c\in\mathbb{R}$ and $\mathbf{v}\in V$ assigns a vector $c\mathbf{v}\in V$;
>
> such that for all $\mathbf{u},\mathbf{v},\mathbf{w}\in V$ and all $a,b\in\mathbb{R}$:
>
> | # | Axiom | Statement |
> |---|---|---|
> | A1 | Commutativity of addition | $\mathbf{u}+\mathbf{v}=\mathbf{v}+\mathbf{u}$ |
> | A2 | Associativity of addition | $(\mathbf{u}+\mathbf{v})+\mathbf{w}=\mathbf{u}+(\mathbf{v}+\mathbf{w})$ |
> | A3 | Additive identity | there exists $\mathbf{0}\in V$ with $\mathbf{v}+\mathbf{0}=\mathbf{v}$ for all $\mathbf{v}$ |
> | A4 | Additive inverses | for each $\mathbf{v}$ there exists $-\mathbf{v}\in V$ with $\mathbf{v}+(-\mathbf{v})=\mathbf{0}$ |
> | A5 | Distributivity over vector addition | $a(\mathbf{u}+\mathbf{v})=a\mathbf{u}+a\mathbf{v}$ |
> | A6 | Distributivity over scalar addition | $(a+b)\mathbf{v}=a\mathbf{v}+b\mathbf{v}$ |
> | A7 | Compatibility of scalars | $a(b\mathbf{v})=(ab)\mathbf{v}$ |
> | A8 | Scalar identity | $1\mathbf{v}=\mathbf{v}$ |
>
> The elements of $V$ are called **vectors**, and elements of $\mathbb{R}$ are called **scalars**.

**Plain English.** A vector space is any collection where "add two things" and "stretch by a number" make sense and obey the ordinary rules of algebra. Note that "closure" — that $\mathbf{u}+\mathbf{v}$ and $c\mathbf{v}$ land back in $V$ — is built into the phrase "assigns a vector in $V$"; often textbooks list closure separately as two more axioms.

**The model example: $\mathbb{R}^n$.** Proposition 1.5 proved all eight axioms for $\mathbb{R}^n$ using one coordinate at a time. So $\mathbb{R}^n$ is a vector space, and the standard basis vectors are $\mathbf{e}_1,\dots,\mathbf{e}_n$.

**More examples.**

1. **The zero space** $\{\mathbf{0}\}$ with $0+0=0$ and $c\cdot 0=0$. Check all axioms by hand.
2. **Matrices $\mathbb{R}^{m\times n}$:** $m\times n$ arrays with entrywise addition and scaling. The zero matrix has all entries $0$. All eight axioms hold entrywise.
3. **Polynomials of degree at most $d$:** $P_d=\{a_0+a_1x+\cdots+a_dx^d:a_i\in\mathbb{R}\}$. Add and scale coefficient by coefficient. Zero polynomial is the zero vector. Axioms hold coefficientwise.
4. **All real-valued functions on a set $X$:** $(f+g)(x)=f(x)+g(x)$, $(cf)(x)=cf(x)$; zero function $x\mapsto0$. Axioms hold pointwise.
5. **Symmetric $n\times n$ matrices:** the sum of two symmetric matrices is symmetric and a scalar multiple of a symmetric matrix is symmetric; axioms hold because they hold for all matrices. (We will define "symmetric" in Chapter 3; for now it means $A_{ij}=A_{ji}$.)

**A non-example, and why the axioms matter.** Let $V$ be the **first quadrant** $\{(x,y):x\ge0,\ y\ge0\}$ with the usual addition and scaling from $\mathbb{R}^2$. Take $\mathbf{v}=(1,0)$ and scalar $c=-1$. Then $c\mathbf{v}=(-1,0)$ is not in $V$, so scalar multiplication does not even produce an element of $V$. A8 fails (along with closure). The first quadrant is not a vector space. A **line in $\mathbb{R}^2$ not passing through the origin**, say $y=x+1$, is also not a vector space: it has no zero vector, because the only candidate zero is $(0,0)$ and $(0,0)$ is not on the line.

---

## 2.3 First consequences of the axioms

The axioms look obvious, partly because we chose them to match $\mathbb{R}^n$. Here is what makes them powerful: even in an abstract vector space, everything you can prove from the axioms is true everywhere. Let us prove the basic "obvious" facts so we never have to assume them.

> **Note.** In each proof, cite the axiom you use. This is good practice: it shows there are no hidden assumptions.

**Theorem 2.2.** Let $V$ be a vector space over $\mathbb{R}$.

1. **The zero vector is unique.** If $\mathbf{z}\in V$ satisfies $\mathbf{v}+\mathbf{z}=\mathbf{v}$ for all $\mathbf{v}$, then $\mathbf{z}=\mathbf{0}$.
2. **Additive inverses are unique.** For each $\mathbf{v}$, the vector $-\mathbf{v}$ with $\mathbf{v}+(-\mathbf{v})=\mathbf{0}$ is the only such vector.
3. $0\cdot\mathbf{v}=\mathbf{0}$ for every $\mathbf{v}\in V$.
4. $c\cdot\mathbf{0}=\mathbf{0}$ for every $c\in\mathbb{R}$.
5. $(-1)\mathbf{v}=-\mathbf{v}$ for every $\mathbf{v}\in V$.
6. $c\mathbf{v}=\mathbf{0}$ implies $c=0$ or $\mathbf{v}=\mathbf{0}$.
7. **Cancellation:** if $\mathbf{u}+\mathbf{w}=\mathbf{v}+\mathbf{w}$, then $\mathbf{u}=\mathbf{v}$.

**Proof.** (1) Let $\mathbf{z}$ be as stated. Since $\mathbf{0}$ is an additive identity, $\mathbf{z}=\mathbf{z}+\mathbf{0}$. Since $\mathbf{z}$ is *also* an additive identity, $\mathbf{z}+\mathbf{0}=\mathbf{0}$ (apply the property of $\mathbf{z}$ with $\mathbf{v}=\mathbf{0}$). Therefore $\mathbf{z}=\mathbf{0}$.

(2) Suppose $\mathbf{v}+\mathbf{w}=\mathbf{0}$ and $\mathbf{v}+\mathbf{w}'=\mathbf{0}$. Add $-\mathbf{v}$ (which exists by A4) to both sides of $\mathbf{v}+\mathbf{w}=\mathbf{0}$:
$$-\mathbf{v}+(\mathbf{v}+\mathbf{w})=-\mathbf{v}+\mathbf{0}.$$
The left side is $(-\mathbf{v}+\mathbf{v})+\mathbf{w}=(\mathbf{v}+(-\mathbf{v}))+\mathbf{w}=\mathbf{0}+\mathbf{w}=\mathbf{w}$ by A2, A1, A4, A3. The right side is $-\mathbf{v}$ by A3 and A1. So $\mathbf{w}=-\mathbf{v}$. The same argument gives $\mathbf{w}'=-\mathbf{v}$, hence $\mathbf{w}=\mathbf{w}'$.

(3) Start with the tautology $0\mathbf{v}=(0+0)\mathbf{v}$. By A6, the right side is $0\mathbf{v}+0\mathbf{v}$. So $0\mathbf{v}=0\mathbf{v}+0\mathbf{v}$. Now add $-(0\mathbf{v})$ to both sides and use A2–A4:
$$\mathbf{0}=0\mathbf{v}+[-(0\mathbf{v})]=[0\mathbf{v}+0\mathbf{v}]+[-(0\mathbf{v})]=0\mathbf{v}+[0\mathbf{v}+-(0\mathbf{v})]=\mathbf{0}+0\mathbf{v}=0\mathbf{v}.$$

(4) Similarly, $c\mathbf{0}=c(\mathbf{0}+\mathbf{0})=c\mathbf{0}+c\mathbf{0}$ by A5; add $-(c\mathbf{0})$ to both sides to get $c\mathbf{0}=\mathbf{0}$.

(5) By A8, A6, and (3),
$$\mathbf{v}+(-1)\mathbf{v}=1\mathbf{v}+(-1)\mathbf{v}=(1+(-1))\mathbf{v}=0\mathbf{v}=\mathbf{0}.$$
By uniqueness of additive inverses (part 2), $(-1)\mathbf{v}=-\mathbf{v}$.

(6) Suppose $c\mathbf{v}=\mathbf{0}$. If $c=0$, done. If $c\neq 0$, multiply both sides by $1/c$ and use A7, A8, and (4):
$$\mathbf{v}=1\mathbf{v}=\left(\frac1c\cdot c\right)\mathbf{v}=\frac1c(c\mathbf{v})=\frac1c\mathbf{0}=\mathbf{0}.$$

(7) Add $-\mathbf{w}$ to both sides and use A2–A4. $\square$

**Why this matters.** These facts are used silently everywhere: e.g. when we solve $(A-\lambda I)\mathbf{x}=\mathbf{0}$ and conclude that a nonzero eigenvector requires $\det(A-\lambda I)=0$ (Chapter 5), or when we claim the zero vector belongs to every subspace.

---

## 2.4 Subspaces

Often we do not need all of $V$: a smaller collection inside $V$ that is itself a vector space is enough.

> **Definition 2.3 (Subspace).** A subset $W\subseteq V$ is a **subspace** of $V$ if $W$ is itself a vector space under the same addition and scalar multiplication as $V$.

Checking all eight axioms every time is tedious. The next theorem says only three things need checking.

**Theorem 2.4 (Subspace test).** A subset $W\subseteq V$ is a subspace if and only if:

1. $\mathbf{0}\in W$;
2. **closed under addition:** $\mathbf{u},\mathbf{v}\in W\implies\mathbf{u}+\mathbf{v}\in W$;
3. **closed under scalar multiplication:** $c\in\mathbb{R},\ \mathbf{v}\in W\implies c\mathbf{v}\in W$.

**Proof.** ($\implies$) If $W$ is a vector space, it contains its own zero vector; by Theorem 2.2(1) that zero vector equals the zero of $V$, so $\mathbf{0}\in W$. Closure under the two operations is part of being a vector space.

($\impliedby$) Assume (1)–(3). We must verify the axioms A1–A8 for $W$. Axioms A1, A2, A5, A6, A7, A8 are equations that hold for **all** vectors in $V$, so they certainly hold for vectors in $W$. A3 holds because $\mathbf{0}\in W$ by (1) and $\mathbf{v}+\mathbf{0}=\mathbf{v}$ for all $\mathbf{v}\in V$. A4 holds because for $\mathbf{v}\in W$, the vector $-\mathbf{v}=(-1)\mathbf{v}$ lies in $W$ by (3), and $\mathbf{v}+(-\mathbf{v})=\mathbf{0}$ in $V$, hence in $W$. So all axioms hold in $W$. $\square$

**Plain English.** A subspace is a nonempty part of $V$ that is closed under the two operations: adding or scaling vectors inside it never leaves it. Since $0$ times any vector is $0$, checking $\mathbf{0}\in W$ is really a way of checking that $W$ is nonempty (for a set closed under scalar multiplication).

**Example 2.5 (Subspaces of $\mathbb{R}^3$).**

- $\{\mathbf{0}\}$ and $\mathbb{R}^3$ itself.
- Any line through the origin: $L=\operatorname{span}\{\mathbf{d}\}=\{t\mathbf{d}:t\in\mathbb{R}\}$. (We prove spans are subspaces in Section 2.5.)
- Any plane through the origin: $\{\mathbf{x}:\mathbf{n}\cdot\mathbf{x}=0\}$ for a fixed normal $\mathbf{n}$. Check: $\mathbf{n}\cdot\mathbf{0}=0$; if $\mathbf{n}\cdot\mathbf{x}=\mathbf{n}\cdot\mathbf{y}=0$, then $\mathbf{n}\cdot(\mathbf{x}+\mathbf{y})=0$ and $\mathbf{n}\cdot(c\mathbf{x})=c(\mathbf{n}\cdot\mathbf{x})=0$.
- A line **not** through the origin is not a subspace (does not contain $\mathbf{0}$).

**Example 2.6 (Symmetric matrices).** Let $W$ be the set of $n\times n$ matrices with $A_{ij}=A_{ji}$. Then the zero matrix is symmetric; if $A,B$ are symmetric, $(A+B)_{ij}=A_{ij}+B_{ij}=A_{ji}+B_{ji}=(A+B)_{ji}$, and $(cA)_{ij}=cA_{ij}=cA_{ji}=(cA)_{ji}$. By Theorem 2.4, $W$ is a subspace of $\mathbb{R}^{n\times n}$.

**Theorem 2.7 (Intersections of subspaces).** If $W_1,W_2$ are subspaces of $V$, then $W_1\cap W_2$ is a subspace of $V$.

**Proof.** Check the three conditions. (1) $\mathbf{0}\in W_1$ and $\mathbf{0}\in W_2$, so $\mathbf{0}\in W_1\cap W_2$. (2) If $\mathbf{u},\mathbf{v}\in W_1\cap W_2$, then $\mathbf{u},\mathbf{v}\in W_1$ and $\mathbf{u},\mathbf{v}\in W_2$; since each is a subspace, $\mathbf{u}+\mathbf{v}\in W_1$ and $\mathbf{u}+\mathbf{v}\in W_2$, so $\mathbf{u}+\mathbf{v}\in W_1\cap W_2$. (3) If $c\in\mathbb{R}$ and $\mathbf{v}\in W_1\cap W_2$, then $c\mathbf{v}\in W_1$ and $c\mathbf{v}\in W_2$, so $c\mathbf{v}\in W_1\cap W_2$. By Theorem 2.4, done. $\square$

**Caution:** the **union** of two subspaces is usually *not* a subspace. In $\mathbb{R}^2$, the $x$-axis $W_1$ and the $y$-axis $W_2$ are subspaces, but $\mathbf{e}_1\in W_1\cup W_2$ and $\mathbf{e}_2\in W_1\cup W_2$ yet $\mathbf{e}_1+\mathbf{e}_2=(1,1)$ lies in neither. So $W_1\cup W_2$ is not closed under addition.

---

## 2.5 Linear combinations and span

> **Definition 2.8 (Linear combination).** A **linear combination** of vectors $\mathbf{v}_1,\dots,\mathbf{v}_k\in V$ is a vector of the form
> $$c_1\mathbf{v}_1+c_2\mathbf{v}_2+\cdots+c_k\mathbf{v}_k$$
> with coefficients $c_1,\dots,c_k\in\mathbb{R}$.

> **Definition 2.9 (Span).** The **span** of a set of vectors $S=\{\mathbf{v}_1,\dots,\mathbf{v}_k\}$ is the set of all linear combinations:
> $$\operatorname{span}(S)=\{c_1\mathbf{v}_1+\cdots+c_k\mathbf{v}_k:c_1,\dots,c_k\in\mathbb{R}\}.$$
> By convention, $\operatorname{span}(\varnothing)=\{\mathbf{0}\}$.

In words: $\operatorname{span}(S)$ is everything you can reach by walking along the vectors in $S$ any distances, forwards or backwards.

**Theorem 2.10 (The span is the smallest subspace containing $S$).** Let $S\subseteq V$.

1. $\operatorname{span}(S)$ is a subspace of $V$.
2. $S\subseteq\operatorname{span}(S)$.
3. If $W$ is any subspace of $V$ with $S\subseteq W$, then $\operatorname{span}(S)\subseteq W$.

**Proof.** (1) Check the subspace test. **Zero:** $0\mathbf{v}_1+\cdots+0\mathbf{v}_k=\mathbf{0}$ is a linear combination, so $\mathbf{0}\in\operatorname{span}(S)$ (for $S=\varnothing$ this is true by convention). **Addition:** if $\mathbf{u}=\sum_i a_i\mathbf{v}_i$ and $\mathbf{w}=\sum_i b_i\mathbf{v}_i$, then $\mathbf{u}+\mathbf{w}=\sum_i(a_i+b_i)\mathbf{v}_i$ is again a linear combination. **Scaling:** $c\mathbf{u}=\sum_i(ca_i)\mathbf{v}_i$. By Theorem 2.4, $\operatorname{span}(S)$ is a subspace.

(2) Every $\mathbf{v}_j$ equals $1\cdot\mathbf{v}_j+\sum_{i\neq j}0\cdot\mathbf{v}_i$.

(3) Let $W$ be a subspace containing $S$. Since $W$ is closed under scalar multiplication and addition, every $c_i\mathbf{v}_i\in W$ (as $\mathbf{v}_i\in W$) and therefore $\sum_i c_i\mathbf{v}_i\in W$ (by repeated use of closure under addition). So every linear combination lies in $W$, i.e. $\operatorname{span}(S)\subseteq W$. $\square$

**Worked example 2.11.** In $\mathbb{R}^3$, let $\mathbf{v}_1=\begin{bmatrix}1\\0\\0\end{bmatrix}$, $\mathbf{v}_2=\begin{bmatrix}0\\1\\0\end{bmatrix}$, and $\mathbf{v}_3=\begin{bmatrix}2\\3\\0\end{bmatrix}$. Then $\operatorname{span}(\mathbf{v}_1,\mathbf{v}_2)$ is the $xy$-plane $\{(x,y,0):x,y\in\mathbb{R}\}$. Since $\mathbf{v}_3=2\mathbf{v}_1+3\mathbf{v}_2$ already lies in that plane, adding it does not enlarge the span:

$$\operatorname{span}(\mathbf{v}_1,\mathbf{v}_2,\mathbf{v}_3)=\operatorname{span}(\mathbf{v}_1,\mathbf{v}_2).$$

No combination of these vectors can produce $\begin{bmatrix}0\\0\\1\end{bmatrix}$, because every combination has third coordinate $0$. *Proof:* $c_1\mathbf{v}_1+c_2\mathbf{v}_2+c_3\mathbf{v}_3=\begin{bmatrix}c_1+2c_3\\c_2+3c_3\\0\end{bmatrix}$, whose third entry is always $0$, while $(0,0,1)$ has third entry $1$. $\square$

**How to decide whether $\mathbf{b}\in\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_k)$.** You must decide whether there exist $c_1,\dots,c_k$ with

$$c_1\mathbf{v}_1+\cdots+c_k\mathbf{v}_k=\mathbf{b}.$$

Writing out coordinates gives one linear equation per coordinate in the unknowns $c_1,\dots,c_k$. We study these systems systematically in Chapter 4; for now we solve small systems by hand.

**Example 2.12.** Is $\mathbf{b}=\begin{bmatrix}3\\5\end{bmatrix}$ in $\operatorname{span}\left\{\begin{bmatrix}1\\2\end{bmatrix},\begin{bmatrix}0\\1\end{bmatrix}\right\}$? Solve $c_1\begin{bmatrix}1\\2\end{bmatrix}+c_2\begin{bmatrix}0\\1\end{bmatrix}=\begin{bmatrix}3\\5\end{bmatrix}$. The first coordinate gives $c_1=3$. The second gives $2c_1+c_2=5$, so $c_2=5-6=-1$. Check: $3\begin{bmatrix}1\\2\end{bmatrix}-\begin{bmatrix}0\\1\end{bmatrix}=\begin{bmatrix}3\\5\end{bmatrix}$. Yes, $\mathbf{b}$ is in the span. $\checkmark$

---

## 2.6 Linear independence

A list of vectors is **independent** if none of them is redundant — none is a linear combination of the others.

> **Definition 2.13 (Linearly independent / dependent).** Vectors $\mathbf{v}_1,\dots,\mathbf{v}_k\in V$ are **linearly independent** if
> $$c_1\mathbf{v}_1+c_2\mathbf{v}_2+\cdots+c_k\mathbf{v}_k=\mathbf{0}\quad\implies\quad c_1=c_2=\cdots=c_k=0.$$
> If there is a nonzero choice of coefficients giving $\mathbf{0}$, the vectors are **linearly dependent**.

**How to read this.** The zero vector can always be produced trivially by taking all coefficients $0$. Independence says there is **no other way** to produce the zero vector. Equivalently, any equation
$$c_1\mathbf{v}_1+\cdots+c_k\mathbf{v}_k=c_1'\mathbf{v}_1+\cdots+c_k'\mathbf{v}_k$$
forces $c_i=c_i'$ for all $i$ (subtract one side from the other and use independence). So bases (Section 2.7) give unique coordinates.

**Tiny examples.**

1. A single vector $\{\mathbf{v}\}$ is linearly independent iff $\mathbf{v}\neq\mathbf{0}$ (because $c\mathbf{v}=\mathbf{0}$ with $c\neq0$ is possible iff $\mathbf{v}=\mathbf{0}$, Theorem 2.2(6)).
2. The set $\{\mathbf{0}\}$ (or any set containing $\mathbf{0}$) is linearly dependent: $1\cdot\mathbf{0}=\mathbf{0}$.
3. Two nonzero vectors $\{\mathbf{u},\mathbf{v}\}$ are dependent iff one is a scalar multiple of the other. *Proof:* if $c_1\mathbf{u}+c_2\mathbf{v}=\mathbf{0}$ with, say, $c_1\neq0$, then $\mathbf{u}=(-c_2/c_1)\mathbf{v}$; conversely if $\mathbf{u}=t\mathbf{v}$, then $1\cdot\mathbf{u}-t\mathbf{v}=\mathbf{0}$ with coefficient $1\neq0$. $\square$
4. In $\mathbb{R}^2$, any three vectors are linearly dependent (they are "too many" for the plane; this is made precise by Theorem 2.19).
5. The standard basis $\mathbf{e}_1,\dots,\mathbf{e}_n$ is linearly independent: $\sum c_i\mathbf{e}_i=(c_1,\dots,c_n)=\mathbf{0}$ means every $c_i=0$.

**Theorem 2.14 (Dependence means one vector is a combination of the others).** Vectors $\mathbf{v}_1,\dots,\mathbf{v}_k$ ($k\ge1$) are linearly dependent if and only if some $\mathbf{v}_j$ is a linear combination of the remaining vectors.

**Proof.** ($\implies$) If $c_1\mathbf{v}_1+\cdots+c_k\mathbf{v}_k=\mathbf{0}$ with some $c_j\neq0$, then
$$\mathbf{v}_j=-\sum_{i\neq j}\frac{c_i}{c_j}\mathbf{v}_i,$$
a linear combination of the others.

($\impliedby$) If $\mathbf{v}_j=\sum_{i\neq j}a_i\mathbf{v}_i$, then $1\cdot\mathbf{v}_j-\sum_{i\neq j}a_i\mathbf{v}_i=\mathbf{0}$ is a nontrivial relation (coefficient $1$ on $\mathbf{v}_j$). $\square$

**Consequences for spans and independence.**

- **Adding a redundant vector does nothing:** if $\mathbf{v}_k\in\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_{k-1})$, then $\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_k)=\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_{k-1})$. *Proof:* "$\supseteq$" is clear. For "$\subseteq$", any $\sum_{i\le k}c_i\mathbf{v}_i = \sum_{i<k}(c_i+c_ka_i)\mathbf{v}_i$ if $\mathbf{v}_k=\sum_{i<k}a_i\mathbf{v}_i$. $\square$
- **Every subset of an independent set is independent.** *Proof:* if $\sum_{i\in I}c_i\mathbf{v}_i=\mathbf{0}$ for a subset $I$, set the other coefficients to $0$; independence of the full list forces all $c_i=0$ (for $i\in I$). $\square$
- **A set containing the zero vector is dependent.** *Proof:* $\mathbf{0}=1\cdot\mathbf{0}$ is a nontrivial relation. $\square$

---

## 2.7 Basis and dimension

> **Definition 2.15 (Basis).** A set $B=\{\mathbf{b}_1,\dots,\mathbf{b}_n\}$ is a **basis** of a vector space $V$ if
> 1. $B$ is linearly independent, and
> 2. $\operatorname{span}(B)=V$.

In words: a basis is a minimal building set — enough vectors to build everything, with no redundancy.

> **Definition 2.16 (Finite-dimensional).** A vector space $V$ is **finite-dimensional** if it has a basis with finitely many vectors. All vector spaces in this book are finite-dimensional unless stated otherwise.

**Example 2.17.** The **standard basis** of $\mathbb{R}^n$ is $\{\mathbf{e}_1,\dots,\mathbf{e}_n\}$: it spans (every $\mathbf{x}=\sum x_i\mathbf{e}_i$) and is independent. So $\dim\mathbb{R}^n=n$.

**Example 2.18 (Other bases of $\mathbb{R}^2$).** $\left\{\begin{bmatrix}1\\1\end{bmatrix},\begin{bmatrix}1\\-1\end{bmatrix}\right\}$ is a basis: neither is a scalar multiple of the other (independent by the two-vector test), and the two vectors span $\mathbb{R}^2$ because any $(a,b)=c_1(1,1)+c_2(1,-1)$ has the solution $c_1=\frac{a+b}{2}$, $c_2=\frac{a-b}{2}$.

### Coordinates are unique

**Theorem 2.19 (Unique coordinates).** Let $B=\{\mathbf{b}_1,\dots,\mathbf{b}_n\}$ be a basis of $V$. Then every $\mathbf{v}\in V$ can be written in exactly one way as
$$\mathbf{v}=c_1\mathbf{b}_1+\cdots+c_n\mathbf{b}_n.$$
The numbers $c_1,\dots,c_n$ are called the **coordinates** of $\mathbf{v}$ in the basis $B$, written $[\mathbf{v}]_B=(c_1,\dots,c_n)^\top$.

**Proof.** Existence: $B$ spans $V$. Uniqueness: suppose $\mathbf{v}=\sum c_i\mathbf{b}_i=\sum c_i'\mathbf{b}_i$. Subtracting gives $\sum(c_i-c_i')\mathbf{b}_i=\mathbf{0}$. Since $B$ is independent, $c_i-c_i'=0$ for every $i$, so $c_i=c_i'$. $\square$

### The Steinitz exchange lemma

How do we know that two different bases of the same space have the same number of vectors? The next lemma is the engine that proves it, and it is also the backbone of the rank–nullity proof.

**Lemma 2.20 (Steinitz exchange).** Suppose $\{\mathbf{v}_1,\dots,\mathbf{v}_m\}$ spans $V$ and $\{\mathbf{w}_1,\dots,\mathbf{w}_k\}$ is linearly independent in $V$. Then $k\le m$, and after reordering $\mathbf{v}_1,\dots,\mathbf{v}_m$ if necessary, the set
$$\{\mathbf{w}_1,\dots,\mathbf{w}_k,\mathbf{v}_{k+1},\dots,\mathbf{v}_m\}$$
spans $V$. (If $k=m$, the set is just $\{\mathbf{w}_1,\dots,\mathbf{w}_m\}$.)

**Proof by induction on $k$.** **Base $k=0$:** the empty set is independent, $0\le m$, and the original spanning set remains. **Inductive step:** let $k\ge1$ and assume the result for $k-1$. Since subsets of an independent set are independent, $\{\mathbf{w}_1,\dots,\mathbf{w}_{k-1}\}$ is independent. By induction, $k-1\le m$ and we may reorder the $\mathbf{v}$'s so that
$$\{\mathbf{w}_1,\dots,\mathbf{w}_{k-1},\mathbf{v}_k,\dots,\mathbf{v}_m\}\quad\text{spans }V.$$
Write $\mathbf{w}_k$ as a linear combination of this spanning set:
$$\mathbf{w}_k=\sum_{i=1}^{k-1}\alpha_i\mathbf{w}_i+\sum_{i=k}^{m}\beta_i\mathbf{v}_i.$$
At least one coefficient $\beta_i$ must be nonzero: otherwise $\mathbf{w}_k$ would be a linear combination of $\mathbf{w}_1,\dots,\mathbf{w}_{k-1}$, contradicting the linear independence of $\{\mathbf{w}_1,\dots,\mathbf{w}_k\}$ (Theorem 2.14). This also shows there must be some $\mathbf{v}_i$ present, so $k\le m$. Reorder $\mathbf{v}_k,\dots,\mathbf{v}_m$ so that $\beta_k\neq0$. Then
$$\mathbf{v}_k=\frac{1}{\beta_k}\left(\mathbf{w}_k-\sum_{i=1}^{k-1}\alpha_i\mathbf{w}_i-\sum_{i=k+1}^{m}\beta_i\mathbf{v}_i\right),$$
so $\mathbf{v}_k$ lies in $\operatorname{span}(\mathbf{w}_1,\dots,\mathbf{w}_k,\mathbf{v}_{k+1},\dots,\mathbf{v}_m)$. Since every vector of $V$ is a linear combination of $\mathbf{w}_1,\dots,\mathbf{w}_{k-1},\mathbf{v}_k,\mathbf{v}_{k+1},\dots,\mathbf{v}_m$, and we just expressed $\mathbf{v}_k$ using the new set, every vector of $V$ is a combination of $\mathbf{w}_1,\dots,\mathbf{w}_k,\mathbf{v}_{k+1},\dots,\mathbf{v}_m$. This new set spans $V$, completing the induction. $\square$

**Remark (the intuitive meaning).** Steinitz says: if you have a spanning set of size $m$ and an independent set of size $k$, then you can replace $k$ of the spanning vectors by your independent vectors and keep spanning. So independent sets can never be larger than spanning sets.

**Theorem 2.21 (All bases have the same size).** Let $B=\{\mathbf{b}_1,\dots,\mathbf{b}_m\}$ and $C=\{\mathbf{c}_1,\dots,\mathbf{c}_n\}$ both be bases of $V$. Then $m=n$.

**Proof.** Since $B$ spans and $C$ is independent, Lemma 2.20 gives $n\le m$. Since $C$ spans and $B$ is independent, the same lemma gives $m\le n$. Hence $m=n$. $\square$

> **Definition 2.22 (Dimension).** The **dimension** of a finite-dimensional vector space $V$, written $\dim V$, is the number of vectors in any basis of $V$. Theorem 2.21 says this number does not depend on which basis we choose, so the definition is well-defined.

**Example 2.23.** $\dim\{\mathbf{0}\}=0$ (the empty set is a basis: it spans $\{\mathbf{0}\}$ by convention and is independent). $\dim\mathbb{R}^n=n$. The space of $m\times n$ matrices has dimension $mn$. The space $P_d$ of polynomials of degree at most $d$ has basis $\{1,x,\dots,x^d\}$, so $\dim P_d=d+1$.

### Existence and extension of bases

**Theorem 2.24 (Extending an independent set to a basis).** In a finite-dimensional vector space $V$, every linearly independent set $\{\mathbf{v}_1,\dots,\mathbf{v}_k\}$ can be enlarged to a basis.

**Proof.** If $S=\{\mathbf{v}_1,\dots,\mathbf{v}_k\}$ already spans $V$, it is a basis. Otherwise choose $\mathbf{v}_{k+1}\notin\operatorname{span}(S)$. Then $S\cup\{\mathbf{v}_{k+1}\}$ is independent: if $c_1\mathbf{v}_1+\cdots+c_k\mathbf{v}_k+c_{k+1}\mathbf{v}_{k+1}=\mathbf{0}$ and $c_{k+1}\neq0$, then $\mathbf{v}_{k+1}$ is a combination of $S$, contradicting its choice; so $c_{k+1}=0$, and then independence of $S$ forces all other $c_i=0$. Repeat. The process must stop: every independent set has at most $\dim V$ vectors (by Lemma 2.20 applied to an independent set and a basis), so it cannot go on forever. At the stopping point, the independent set spans $V$, hence is a basis. $\square$

**Theorem 2.25 (Every spanning set contains a basis).** If $S$ spans a finite-dimensional $V$, then some subset of $S$ is a basis of $V$.

**Proof.** Start with the finite spanning list $S=(\mathbf{v}_1,\dots,\mathbf{v}_m)$ (if $S$ is infinite, a finite subset already spans $V$ because any vector is a finite combination; take that finite subset). If $S$ is independent, it is a basis. If it is dependent, by Theorem 2.14 some vector is a linear combination of the others; remove it. The remaining set still spans $V$ (Consequence after Theorem 2.14). Repeat; each step shortens the list, so the process terminates at a linearly independent spanning set, i.e. a basis. $\square$

**Corollary 2.26 (Sizes that force a basis).** Let $\dim V=n$.

1. Any $n$ linearly independent vectors in $V$ form a basis.
2. Any $n$ vectors that span $V$ form a basis.
3. Any set of more than $n$ vectors in $V$ is linearly dependent.
4. Any set of fewer than $n$ vectors cannot span $V$.

**Proof.** (1) Extend the independent set to a basis by Theorem 2.24. Every basis has $n$ vectors, and the set already has $n$, so no vectors were added: it is a basis. (2) By Theorem 2.25 it contains a basis of $n$ vectors; since the set itself has only $n$ vectors, the basis is the whole set, which is therefore independent. (3) If $k>n$ vectors were independent, Lemma 2.20 with a basis (spanning set of size $n$) would give $k\le n$, contradiction. (4) If they spanned, Theorem 2.25 would give a basis of size $\le k<n$, contradicting that all bases have size $n$. $\square$

---

## 2.8 Rank and the rank–nullity theorem

Now we apply the machinery to matrices. A matrix is a rectangular array of numbers; Chapter 3 treats matrix algebra in full. Here we only need two ways to read it.

> **Definition 2.27 (Matrix, columns, rows).** An $m\times n$ matrix is an array with $m$ rows and $n$ columns:
> $$A=\begin{bmatrix}a_{11}&a_{12}&\cdots&a_{1n}\\ a_{21}&a_{22}&\cdots&a_{2n}\\ \vdots&\vdots&\ddots&\vdots\\ a_{m1}&a_{m2}&\cdots&a_{mn}\end{bmatrix}.$$
> Its $j$-th **column** is $\mathbf{a}_j=(a_{1j},\dots,a_{mj})^\top\in\mathbb{R}^m$; its $i$-th **row** is $\mathbf{r}_i=(a_{i1},\dots,a_{in})\in\mathbb{R}^n$. (When the transpose returns in Chapter 3, $\mathbf{r}_i$ will be the $i$-th row of $A^\top$.)

> **Definition 2.28 (Column space and nullspace).**
> $$\operatorname{col}(A)=\operatorname{span}(\mathbf{a}_1,\dots,\mathbf{a}_n)\subseteq\mathbb{R}^m,$$
> $$\operatorname{null}(A)=\{\mathbf{x}\in\mathbb{R}^n:\mathbf{r}_i\cdot\mathbf{x}=0\text{ for every row }\mathbf{r}_i\text{ of }A\}\subseteq\mathbb{R}^n.$$

If $\mathbf{x}=(x_1,\dots,x_n)^\top$, then the vector whose $i$-th entry is $\mathbf{r}_i\cdot\mathbf{x}=\sum_j a_{ij}x_j$ is written $A\mathbf{x}$. A one-line index check shows

$$A\mathbf{x}=\begin{bmatrix}\sum_j a_{1j}x_j\\ \vdots\\ \sum_j a_{mj}x_j\end{bmatrix}=x_1\mathbf{a}_1+x_2\mathbf{a}_2+\cdots+x_n\mathbf{a}_n. \tag{2.1}$$

So **$A\mathbf{x}$ is the linear combination of the columns of $A$ with coefficients $x_1,\dots,x_n$**. This identity is the bridge between matrices and spans.

**Theorem 2.29.** For every $m\times n$ matrix $A$, $\operatorname{col}(A)$ is a subspace of $\mathbb{R}^m$ and $\operatorname{null}(A)$ is a subspace of $\mathbb{R}^n$.

**Proof.** $\operatorname{col}(A)=\operatorname{span}(\mathbf{a}_1,\dots,\mathbf{a}_n)$ is a subspace by Theorem 2.10. For $\operatorname{null}(A)$: $\mathbf{0}$ satisfies $\mathbf{r}_i\cdot\mathbf{0}=0$; if $\mathbf{x},\mathbf{y}\in\operatorname{null}(A)$, then $\mathbf{r}_i\cdot(\mathbf{x}+\mathbf{y})=\mathbf{r}_i\cdot\mathbf{x}+\mathbf{r}_i\cdot\mathbf{y}=0$; and $\mathbf{r}_i\cdot(c\mathbf{x})=c(\mathbf{r}_i\cdot\mathbf{x})=0$. By Theorem 2.4, $\operatorname{null}(A)$ is a subspace. $\square$

> **Definition 2.30 (Rank and nullity).** For an $m\times n$ matrix $A$,
> $$\operatorname{rank}(A)=\dim\operatorname{col}(A),\qquad \operatorname{nullity}(A)=\dim\operatorname{null}(A).$$

**Example 2.31.** Let $A=\begin{bmatrix}1&2&3\\2&4&6\end{bmatrix}$. Its columns are $\mathbf{a}_1=\begin{bmatrix}1\\2\end{bmatrix}$, $\mathbf{a}_2=\begin{bmatrix}2\\4\end{bmatrix}=2\mathbf{a}_1$, and $\mathbf{a}_3=\begin{bmatrix}3\\6\end{bmatrix}=3\mathbf{a}_1$. So $\operatorname{col}(A)=\operatorname{span}(\mathbf{a}_1)$, which has basis $\{\mathbf{a}_1\}$ and dimension $1$: $\operatorname{rank}(A)=1$. The nullspace consists of $\mathbf{x}=(x_1,x_2,x_3)$ satisfying

$$x_1+2x_2+3x_3=0\quad\text{and}\quad 2x_1+4x_2+6x_3=0.$$

The second equation is just twice the first, so the nullspace is $\{(-2s-3t,\ s,\ t):s,t\in\mathbb{R}\}=\operatorname{span}\{(-2,1,0),(-3,0,1)\}$. These two vectors are independent (the last two coordinates show it: $(-2,1,0)$ is not a multiple of $(-3,0,1)$), so $\operatorname{nullity}(A)=2$. Notice

$$\operatorname{rank}(A)+\operatorname{nullity}(A)=1+2=3=n.$$

**Theorem 2.32 (Rank–nullity theorem).** For every $m\times n$ matrix $A$,

$$\operatorname{rank}(A)+\operatorname{nullity}(A)=n.$$

**Proof.** Let $k=\operatorname{nullity}(A)$ and let $\{\mathbf{v}_1,\dots,\mathbf{v}_k\}$ be a basis of $\operatorname{null}(A)$. By Theorem 2.24, extend it to a basis

$$\{\mathbf{v}_1,\dots,\mathbf{v}_k,\mathbf{u}_1,\dots,\mathbf{u}_r\}$$

of $\mathbb{R}^n$ (so $k+r=n$). We claim that $\{A\mathbf{u}_1,\dots,A\mathbf{u}_r\}$ is a basis of $\operatorname{col}(A)$.

**They span $\operatorname{col}(A)$.** By (2.1), every vector in $\operatorname{col}(A)$ is $A\mathbf{x}$ for some $\mathbf{x}\in\mathbb{R}^n$. Write $\mathbf{x}=\sum_{i=1}^k\alpha_i\mathbf{v}_i+\sum_{j=1}^r\beta_j\mathbf{u}_j$. Then, using linearity of the map $\mathbf{x}\mapsto A\mathbf{x}$ (which is just distributing sums in each row):

$$A\mathbf{x}=\sum_i\alpha_i A\mathbf{v}_i+\sum_j\beta_j A\mathbf{u}_j=\sum_j\beta_j A\mathbf{u}_j,$$

because each $A\mathbf{v}_i=\mathbf{0}$ (the $\mathbf{v}_i$ lie in the nullspace). So the $A\mathbf{u}_j$ span $\operatorname{col}(A)$.

**They are independent.** Suppose $\sum_j\beta_j A\mathbf{u}_j=\mathbf{0}$. Then $A\left(\sum_j\beta_j\mathbf{u}_j\right)=\mathbf{0}$, so $\mathbf{w}:=\sum_j\beta_j\mathbf{u}_j\in\operatorname{null}(A)=\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_k)$. Write $\mathbf{w}=\sum_i\alpha_i\mathbf{v}_i$. Then

$$\sum_i\alpha_i\mathbf{v}_i-\sum_j\beta_j\mathbf{u}_j=\mathbf{0}.$$

Since $\{\mathbf{v}_1,\dots,\mathbf{v}_k,\mathbf{u}_1,\dots,\mathbf{u}_r\}$ is a basis, all coefficients are $0$, in particular every $\beta_j=0$. So the $A\mathbf{u}_j$ are independent.

Therefore $\operatorname{rank}(A)=r$, and $\operatorname{rank}(A)+\operatorname{nullity}(A)=r+k=n$. $\square$

**Plain English.** Every vector $\mathbf{x}\in\mathbb{R}^n$ splits uniquely into a nullspace part (which $A$ destroys) and a part built from $r$ basis vectors $\mathbf{u}_j$ (which $A$ turns into $r$ independent columns). So $r$ dimensions survive, $k$ are lost, and $r+k=n$.

**Immediate consequence.** $\operatorname{rank}(A)\le\min(m,n)$, because $\operatorname{col}(A)$ is a subspace of $\mathbb{R}^m$ (so rank $\le m$) and rank $=n-\text{nullity}\le n$. We say $A$ has **full rank** if $\operatorname{rank}(A)=\min(m,n)$; in particular a square $n\times n$ matrix has full rank iff its columns are independent iff $\operatorname{null}(A)=\{\mathbf{0}\}$.

**Example 2.33.** For the matrix in Example 2.31, $n=3$, nullity $2$, so rank $=1=\dim\operatorname{col}(A)$. The formula checks.

---

## 2.9 Orthogonal bases, orthogonal complements, and row rank

### Coordinates in an orthonormal basis are dot products

**Theorem 2.34 (Orthogonal sets are independent).** Every orthogonal set of nonzero vectors is linearly independent. In particular, every orthonormal set is linearly independent.

**Proof.** Let $\mathbf{q}_1,\dots,\mathbf{q}_k$ be nonzero and pairwise orthogonal, and suppose $\sum_{i=1}^k c_i\mathbf{q}_i=\mathbf{0}$. Take the dot product of both sides with $\mathbf{q}_j$:
$$0=\left(\sum_i c_i\mathbf{q}_i\right)\cdot\mathbf{q}_j=\sum_i c_i(\mathbf{q}_i\cdot\mathbf{q}_j)=c_j\|\mathbf{q}_j\|^2,$$
because $\mathbf{q}_i\cdot\mathbf{q}_j=0$ for $i\neq j$. Since $\|\mathbf{q}_j\|^2>0$, we get $c_j=0$. This holds for every $j$. $\square$

**Theorem 2.35 (Coordinates in an orthonormal basis).** If $\mathbf{q}_1,\dots,\mathbf{q}_k$ is orthonormal and $\mathbf{v}\in\operatorname{span}(\mathbf{q}_1,\dots,\mathbf{q}_k)$, then
$$\mathbf{v}=(\mathbf{q}_1\cdot\mathbf{v})\mathbf{q}_1+\cdots+(\mathbf{q}_k\cdot\mathbf{v})\mathbf{q}_k.$$

**Proof.** Write $\mathbf{v}=\sum_i c_i\mathbf{q}_i$ (unique by Theorem 2.19 and independence from Theorem 2.34). Dot with $\mathbf{q}_j$: $\mathbf{q}_j\cdot\mathbf{v}=\sum_i c_i(\mathbf{q}_j\cdot\mathbf{q}_i)=c_j$. $\square$

This is the reason orthonormal bases are precious: **no linear system to solve** — coordinates are just dot products.

### Orthogonal complements

> **Definition 2.36 (Orthogonal complement).** For a subspace $W\subseteq\mathbb{R}^n$, its **orthogonal complement** is
> $$W^\perp=\{\mathbf{v}\in\mathbb{R}^n:\mathbf{v}\cdot\mathbf{w}=0\text{ for all }\mathbf{w}\in W\}.$$

**Example 2.37.** In $\mathbb{R}^3$, the orthogonal complement of the $xy$-plane is the $z$-axis. The orthogonal complement of a line spanned by $\mathbf{d}$ is the plane through the origin with normal $\mathbf{d}$.

**Theorem 2.38.** Let $W\subseteq\mathbb{R}^n$ be a subspace. Then:

1. $W^\perp$ is a subspace of $\mathbb{R}^n$;
2. $W\cap W^\perp=\{\mathbf{0}\}$;
3. $\dim W+\dim W^\perp=n$;
4. every $\mathbf{x}\in\mathbb{R}^n$ can be written uniquely as $\mathbf{x}=\mathbf{w}+\mathbf{w}^\perp$ with $\mathbf{w}\in W$ and $\mathbf{w}^\perp\in W^\perp$.

**Proof.** (1) $\mathbf{0}\cdot\mathbf{w}=0$ for all $\mathbf{w}$, so $\mathbf{0}\in W^\perp$; if $\mathbf{v}_1,\mathbf{v}_2\in W^\perp$ and $c\in\mathbb{R}$ then $(\mathbf{v}_1+\mathbf{v}_2)\cdot\mathbf{w}=0$ and $(c\mathbf{v}_1)\cdot\mathbf{w}=0$, so $W^\perp$ passes the subspace test (Theorem 2.4).

(2) If $\mathbf{v}\in W\cap W^\perp$, then $\mathbf{v}\cdot\mathbf{v}=0$, so $\mathbf{v}=\mathbf{0}$ by positive definiteness of the dot product.

(3)–(4) We construct the decomposition. Let $\dim W=k$ and let $\{\mathbf{w}_1,\dots,\mathbf{w}_k\}$ be a basis of $W$. By Theorem 2.24, extend it to a basis $\{\mathbf{w}_1,\dots,\mathbf{w}_k,\mathbf{z}_1,\dots,\mathbf{z}_{n-k}\}$ of $\mathbb{R}^n$ (so the basis has $n$ vectors by Example 2.17 and Theorem 2.21). Apply the Gram–Schmidt procedure (Section 2.10, Theorem 2.41) to this full list. The output $\mathbf{q}_1,\dots,\mathbf{q}_n$ is an orthonormal basis with

$$\operatorname{span}(\mathbf{q}_1,\dots,\mathbf{q}_k)=\operatorname{span}(\mathbf{w}_1,\dots,\mathbf{w}_k)=W$$

by the span-preservation property of Gram–Schmidt. Then $\mathbf{q}_{k+1},\dots,\mathbf{q}_n$ are orthogonal to $\mathbf{q}_1,\dots,\mathbf{q}_k$, hence to all of $W$ (every $\mathbf{w}\in W$ is a combination of the $\mathbf{q}_i$, $i\le k$). So $\mathbf{q}_{k+1},\dots,\mathbf{q}_n\in W^\perp$.

Conversely, any $\mathbf{x}\in W^\perp$ has expansion $\mathbf{x}=\sum_{i=1}^n c_i\mathbf{q}_i$ and, for $i\le k$, $c_i=\mathbf{q}_i\cdot\mathbf{x}=0$ because $\mathbf{q}_i\in W$. Hence $\mathbf{x}\in\operatorname{span}(\mathbf{q}_{k+1},\dots,\mathbf{q}_n)$. Therefore $W^\perp=\operatorname{span}(\mathbf{q}_{k+1},\dots,\mathbf{q}_n)$, so $\dim W^\perp=n-k$, proving (3).

Finally, every $\mathbf{x}=\sum_{i=1}^n c_i\mathbf{q}_i$ splits as $\mathbf{w}+\mathbf{w}^\perp$ with $\mathbf{w}=\sum_{i\le k}c_i\mathbf{q}_i\in W$ and $\mathbf{w}^\perp=\sum_{i>k}c_i\mathbf{q}_i\in W^\perp$. Uniqueness: if $\mathbf{w}+\mathbf{w}^\perp=\mathbf{w}'+\mathbf{w}'^\perp$, then $\mathbf{w}-\mathbf{w}'=\mathbf{w}'^\perp-\mathbf{w}^\perp\in W\cap W^\perp=\{\mathbf{0}\}$ by (2), so $\mathbf{w}=\mathbf{w}'$ and $\mathbf{w}^\perp=\mathbf{w}'^\perp$. $\square$

**Orthogonality between the column space and the nullspace of the transpose.** Recall rows of $A$ are $\mathbf{r}_i$, and $\operatorname{null}(A)=\{\mathbf{x}:\mathbf{r}_i\cdot\mathbf{x}=0\}$.

**Theorem 2.39.** Let $A$ be $m\times n$. Let $\operatorname{col}(A)^\perp=\{\mathbf{y}\in\mathbb{R}^m:\mathbf{y}\cdot\mathbf{a}_j=0\text{ for every column }\mathbf{a}_j\text{ of }A\}$. Then
$$\operatorname{col}(A)^\perp=\{\mathbf{y}\in\mathbb{R}^m:\mathbf{y}\cdot\mathbf{a}_j=0\ \forall j\}=\operatorname{null}(A^\top),$$
and consequently $\dim\operatorname{col}(A)^\perp=m-\operatorname{rank}(A)$.

**Proof.** A vector $\mathbf{y}$ is orthogonal to every vector in $\operatorname{col}(A)$ iff it is orthogonal to every spanning vector $\mathbf{a}_j$ (since dot products are additive and homogeneous: if $\mathbf{y}\cdot\mathbf{a}_j=0$ for all $j$, then $\mathbf{y}\cdot(\sum c_j\mathbf{a}_j)=\sum c_j(\mathbf{y}\cdot\mathbf{a}_j)=0$). The equality with $\{\mathbf{y}:\mathbf{y}\cdot\mathbf{a}_j=0\ \forall j\}$ follows. By Theorem 2.38(3) with $W=\operatorname{col}(A)$, $\dim W^\perp=m-\dim W=m-\operatorname{rank}(A)$. $\square$

**Theorem 2.40 (Row rank equals column rank).** For every matrix $A$, the dimension of the row space (span of the rows) equals the dimension of the column space.

**Proof.** Let $B$ be the $n\times m$ matrix whose rows are the columns of $A$ (so the columns of $B$ are the rows of $A$). Apply the rank–nullity theorem (Theorem 2.32) to $B$. Its column space is the row space of $A$, so $\operatorname{rank}(B)=\dim(\text{row space of }A)$. Its nullspace is $\{\mathbf{y}\in\mathbb{R}^m:\mathbf{y}\cdot\mathbf{a}_j=0\ \forall j\}=\operatorname{col}(A)^\perp$. Therefore

$$\dim(\text{row space})=\operatorname{rank}(B)=m-\dim\operatorname{col}(A)^\perp=m-(m-\operatorname{rank}(A))=\operatorname{rank}(A). \quad\square$$

So there is only one number, $\operatorname{rank}(A)$: it counts independent columns and independent rows alike.

---

## 2.10 Gram–Schmidt and QR decomposition

Given several linearly independent vectors, Gram–Schmidt turns them into an orthonormal set that spans the same space, without changing what can be built. Geometrically, at each new vector we subtract its shadow (projection) on the directions already fixed.

```
   v2
   /|         u2 = v2 - (v2·q1) q1
  / |             (the part of v2 perpendicular to q1)
 /  |
/___|________ q1
    shadow = (v2·q1) q1
```

**Input:** linearly independent $\mathbf{v}_1,\dots,\mathbf{v}_k\in\mathbb{R}^n$.

**Algorithm (Gram–Schmidt).**

1. $\mathbf{u}_1=\mathbf{v}_1$, $\displaystyle\mathbf{q}_1=\frac{\mathbf{u}_1}{\|\mathbf{u}_1\|}$.
2. For $j=2,\dots,k$:
   - **subtract projections:** $\displaystyle\mathbf{u}_j=\mathbf{v}_j-\sum_{i=1}^{j-1}(\mathbf{v}_j\cdot\mathbf{q}_i)\mathbf{q}_i$;
   - **normalize:** $\displaystyle\mathbf{q}_j=\frac{\mathbf{u}_j}{\|\mathbf{u}_j\|}$.

**Output:** an orthonormal set $\{\mathbf{q}_1,\dots,\mathbf{q}_k\}$ with $\operatorname{span}(\mathbf{q}_1,\dots,\mathbf{q}_k)=\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_k)$.

**Theorem 2.41 (Gram–Schmidt works).** The algorithm never divides by zero, its output is orthonormal, and it preserves spans.

**Proof by induction on $j$.** For $j=1$: $\mathbf{v}_1\neq\mathbf{0}$ (an independent set cannot contain $\mathbf{0}$), so $\|\mathbf{u}_1\|>0$, $\mathbf{q}_1$ is a unit vector, and $\operatorname{span}(\mathbf{q}_1)=\operatorname{span}(\mathbf{v}_1)$.

Assume that $\mathbf{q}_1,\dots,\mathbf{q}_{j-1}$ are orthonormal and span the same space as $\mathbf{v}_1,\dots,\mathbf{v}_{j-1}$.

**Step 1: $\mathbf{u}_j$ is orthogonal to the previous $\mathbf{q}$'s.** For each $l\in\{1,\dots,j-1\}$,
$$\mathbf{u}_j\cdot\mathbf{q}_l
=\mathbf{v}_j\cdot\mathbf{q}_l-\sum_{i=1}^{j-1}(\mathbf{v}_j\cdot\mathbf{q}_i)(\mathbf{q}_i\cdot\mathbf{q}_l)
=\mathbf{v}_j\cdot\mathbf{q}_l-(\mathbf{v}_j\cdot\mathbf{q}_l)\cdot1=0,$$
because $\mathbf{q}_i\cdot\mathbf{q}_l=0$ for $i\neq l$ and $1$ for $i=l$.

**Step 2: $\mathbf{u}_j\neq\mathbf{0}$.** If $\mathbf{u}_j=\mathbf{0}$, then
$$\mathbf{v}_j=\sum_{i=1}^{j-1}(\mathbf{v}_j\cdot\mathbf{q}_i)\mathbf{q}_i\in\operatorname{span}(\mathbf{q}_1,\dots,\mathbf{q}_{j-1})=\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_{j-1}),$$
contradicting that $\{\mathbf{v}_1,\dots,\mathbf{v}_j\}$ is linearly independent (Theorem 2.14). So dividing by $\|\mathbf{u}_j\|$ is legal, and $\mathbf{q}_j$ is a unit vector.

**Step 3: orthonormal.** $\mathbf{q}_j$ is a positive scalar multiple of $\mathbf{u}_j$, so it is orthogonal to $\mathbf{q}_1,\dots,\mathbf{q}_{j-1}$ by Step 1, and $\|\mathbf{q}_j\|=1$. Together with the previous $\mathbf{q}$'s, the set is orthonormal.

**Step 4: spans match.** Since $\mathbf{u}_j=\mathbf{v}_j-\sum_{i<j}(\mathbf{v}_j\cdot\mathbf{q}_i)\mathbf{q}_i$, rearranging gives
$$\mathbf{v}_j=\|\mathbf{u}_j\|\mathbf{q}_j+\sum_{i=1}^{j-1}(\mathbf{v}_j\cdot\mathbf{q}_i)\mathbf{q}_i\in\operatorname{span}(\mathbf{q}_1,\dots,\mathbf{q}_j),$$
so $\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_j)\subseteq\operatorname{span}(\mathbf{q}_1,\dots,\mathbf{q}_j)$. Conversely, $\mathbf{q}_j=\mathbf{u}_j/\|\mathbf{u}_j\|$ is a combination of $\mathbf{v}_j$ and $\mathbf{q}_1,\dots,\mathbf{q}_{j-1}$, and by induction each earlier $\mathbf{q}_i$ is in $\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_{j-1})$, so $\mathbf{q}_j\in\operatorname{span}(\mathbf{v}_1,\dots,\mathbf{v}_j)$; the reverse inclusion follows. $\square$

**Worked example 2.42.** Orthonormalize $\mathbf{v}_1=\begin{bmatrix}1\\1\\0\end{bmatrix}$, $\mathbf{v}_2=\begin{bmatrix}1\\0\\1\end{bmatrix}$.

**Step 1.** $\|\mathbf{v}_1\|=\sqrt2$, so
$$\mathbf{q}_1=\frac{1}{\sqrt2}\begin{bmatrix}1\\1\\0\end{bmatrix}.$$

**Step 2.** First compute the shadow of $\mathbf{v}_2$ on $\mathbf{q}_1$:
$$\mathbf{v}_2\cdot\mathbf{q}_1=\frac{1}{\sqrt2}(1\cdot1+0\cdot1+1\cdot0)=\frac{1}{\sqrt2}.$$
Subtract:
$$\mathbf{u}_2=\mathbf{v}_2-\frac{1}{\sqrt2}\mathbf{q}_1=\begin{bmatrix}1\\0\\1\end{bmatrix}-\frac12\begin{bmatrix}1\\1\\0\end{bmatrix}=\begin{bmatrix}1/2\\-1/2\\1\end{bmatrix}.$$
Its norm is $\sqrt{\frac14+\frac14+1}=\sqrt{\frac32}=\frac{\sqrt6}{2}$, so
$$\mathbf{q}_2=\frac{2}{\sqrt6}\begin{bmatrix}1/2\\-1/2\\1\end{bmatrix}=\frac{1}{\sqrt6}\begin{bmatrix}1\\-1\\2\end{bmatrix}.$$
Check orthonormality: $\mathbf{q}_1\cdot\mathbf{q}_2=\frac{1}{\sqrt{12}}(1-1+0)=0$, $\|\mathbf{q}_1\|=\|\mathbf{q}_2\|=1$. $\checkmark$

### QR decomposition

Keep track of what Gram–Schmidt did. At step $j$,
$$\mathbf{v}_j=\sum_{i=1}^{j-1}(\mathbf{v}_j\cdot\mathbf{q}_i)\mathbf{q}_i+\|\mathbf{u}_j\|\mathbf{q}_j. \tag{2.2}$$

**Theorem 2.43 (QR decomposition).** Let $A$ be an $m\times n$ matrix with linearly independent columns $\mathbf{a}_1,\dots,\mathbf{a}_n$. Run Gram–Schmidt on the columns to get orthonormal $\mathbf{q}_1,\dots,\mathbf{q}_n$. Then
$$A=QR,$$
where $Q$ is the $m\times n$ matrix with columns $\mathbf{q}_1,\dots,\mathbf{q}_n$ (so $Q^\top Q=I_n$), and $R$ is the $n\times n$ upper-triangular matrix with entries
$$R_{ij}=\begin{cases}\mathbf{q}_i\cdot\mathbf{a}_j, & i<j,\\ \|\mathbf{u}_j\|, & i=j,\\ 0, & i>j.\end{cases}$$
The diagonal entries of $R$ are strictly positive.

**Proof.** Look at the $j$-th column of $QR$. By (2.1), it is $\sum_{i=1}^n R_{ij}\mathbf{q}_i$. Since $R_{ij}=0$ for $i>j$, this equals $\sum_{i<j}(\mathbf{q}_i\cdot\mathbf{a}_j)\mathbf{q}_i+\|\mathbf{u}_j\|\mathbf{q}_j$, which is exactly $\mathbf{a}_j$ by (2.2). So every column matches. The inner products $\mathbf{q}_i\cdot\mathbf{q}_j=\delta_{ij}$ say precisely that $Q^\top Q=I_n$. The diagonal entries $\|\mathbf{u}_j\|$ are positive because the columns are independent, so $\mathbf{u}_j\neq\mathbf{0}$ (Step 2 of Theorem 2.41). $\square$

**Why QR matters.** Solving least-squares problems (Chapter 6) with $A=QR$ avoids inverting $A^\top A$, which squares the condition number. In ML, QR is also used inside eigenvalue algorithms to compute an orthonormal basis of a subspace.

---

## 2.11 Common mistakes

1. **Assuming a subset is a subspace without checking the three test conditions.** "It contains $0$ and looks closed" is not a proof.
2. **Confusing "linearly independent" with "no vector is a scalar multiple of another."** That shortcut works only for sets of **two** vectors. For three or more, dependence can involve all of them (e.g., $\mathbf{v}_1+\mathbf{v}_2-\mathbf{v}_3=\mathbf{0}$).
3. **Writing "the basis" instead of "a basis."** A space has many bases; coordinates depend on which basis you chose.
4. **Forgetting that bases are ordered when writing coordinates.** The coordinate vector $(2,-1)^\top$ means $2\mathbf{b}_1-\mathbf{b}_2$; swapping $\mathbf{b}_1,\mathbf{b}_2$ changes the vector.
5. **Mixing up the dimension of the column space and the number of rows.** $\operatorname{rank}(A)\le\min(m,n)$, not automatically $m$.
6. **Forgetting that Gram–Schmidt only applies at step $j$ to all previous $\mathbf{q}$'s.** Subtracting only the last one is not enough.
7. **Using Gram–Schmidt on a dependent list.** If the list is dependent, some $\mathbf{u}_j=\mathbf{0}$ and normalization fails; you must remove dependent vectors first (or just stop when $\mathbf{u}_j=\mathbf{0}$).
8. **Confusing $W^\perp$ with the set complement of $W$.** $W^\perp$ is defined by dot products, not by set theory; it is another subspace of the same dimension $n-\dim W$.

---

## 2.12 Check yourself

**Problem 2.1.** Is the set $W=\{(x,y)\in\mathbb{R}^2:xy=0\}$ a subspace of $\mathbb{R}^2$? Justify with the subspace test or a counterexample.

**Problem 2.2.** Let $W=\{(x,y,z)\in\mathbb{R}^3:x+2y-z=0\}$. Prove that $W$ is a subspace, find a basis of $W$, and compute $\dim W$.

**Problem 2.3.** Show that $\operatorname{span}\{(1,2),(3,4)\}=\mathbb{R}^2$.

**Problem 2.4.** Decide whether $\mathbf{v}_1=(1,0,1)$, $\mathbf{v}_2=(0,1,1)$, $\mathbf{v}_3=(1,1,2)$ are linearly independent. If dependent, write one as a combination of the others.

**Problem 2.5.** Find a basis for the column space and the nullspace of $A=\begin{bmatrix}1&1&2\\2&2&4\end{bmatrix}$, and verify rank–nullity.

**Problem 2.6.** Suppose $A$ is $3\times 5$ and $\operatorname{rank}(A)=2$. What is $\dim\operatorname{null}(A)$? What is the dimension of the row space? What is the dimension of $\operatorname{col}(A)^\perp$?

**Problem 2.7.** Let $W=\operatorname{span}\{(1,1,0)\}$ in $\mathbb{R}^3$. Find $W^\perp$ and give a basis for $\mathbb{R}^3$ consisting of a basis of $W$ together with a basis of $W^\perp$.

**Problem 2.8.** Prove that if $W_1,W_2$ are subspaces and $W_1\subseteq W_2$, then $\dim W_1\le\dim W_2$. Give an example where $W_1\subsetneq W_2$ but the dimensions are equal. (Why can that not happen in a finite-dimensional space?)

**Problem 2.9.** Apply Gram–Schmidt to $\mathbf{v}_1=(3,0,0)$, $\mathbf{v}_2=(0,1,0)$, $\mathbf{v}_3=(1,1,1)$ to get an orthonormal basis of $\mathbb{R}^3$.

**Problem 2.10.** Find the QR decomposition of $A=\begin{bmatrix}1&1\\0&1\end{bmatrix}$.

**Problem 2.11.** Use Theorem 2.35 to write $\mathbf{v}=(3,5)$ in the orthonormal basis $\mathbf{q}_1=\frac1{\sqrt2}(1,1)$, $\mathbf{q}_2=\frac1{\sqrt2}(1,-1)$.

**Problem 2.12.** Let $A$ be $m\times n$ with columns $\mathbf{a}_1,\dots,\mathbf{a}_n$. Prove that $\operatorname{null}(A)=\{\mathbf{0}\}$ if and only if the columns are linearly independent. (Use (2.1).)

---

### Solutions

**Solution 2.1.** No. $\mathbf{u}=(1,0)\in W$ and $\mathbf{v}=(0,1)\in W$, but $\mathbf{u}+\mathbf{v}=(1,1)$ has $xy=1\neq0$, so $W$ is not closed under addition. (Geometrically, $W$ is the union of the two coordinate axes.)

**Solution 2.2.** Write $\mathbf{x}=(x,y,z)$. If $\mathbf{x},\mathbf{x}'\in W$ and $c\in\mathbb{R}$, then $z=x+2y$ and $z'=x'+2y'$; for $\mathbf{x}+\mathbf{x}'$ the third coordinate is $z+z'=(x+x')+2(y+y')$, so $\mathbf{x}+\mathbf{x}'\in W$, and $cz=c(x+2y)$, so $c\mathbf{x}\in W$; $(0,0,0)\in W$. Subspace. Solving $x+2y-z=0$: $x=-2y+z$, so $(x,y,z)=y(-2,1,0)+z(1,0,1)$. The vectors $(-2,1,0)$ and $(1,0,1)$ are independent (second coordinates force $y=0$, then $z=0$), so they form a basis and $\dim W=2$.

**Solution 2.3.** Any $(a,b)=c_1(1,2)+c_2(3,4)$ gives the two equations $c_1+3c_2=a$, $2c_1+4c_2=b$. Subtract twice the first from the second: $-2c_2=b-2a$, so $c_2=a-\frac b2$, and $c_1=a-3c_2=-2a+\frac{3b}{2}$. A solution exists for every $(a,b)$, so the span is all of $\mathbb{R}^2$.

**Solution 2.4.** Notice $\mathbf{v}_1+\mathbf{v}_2=(1,1,2)=\mathbf{v}_3$, so the set is dependent. (Check coefficients $1,1,-1$.)

**Solution 2.5.** Columns: $(1,2)$ and $(1,2)$ and $(2,4)$ are all multiples of $(1,2)$, so $\operatorname{col}(A)=\operatorname{span}\{(1,2)\}$, rank $1$. Nullspace: $x_1+x_2+2x_3=0$ (the second row is twice the first), so $\operatorname{null}(A)=\operatorname{span}\{(-1,1,0),(-2,0,1)\}$; these are independent, so nullity $2$. Check: $1+2=3=n$. $\checkmark$

**Solution 2.6.** $n=5$, so nullity $=5-2=3$. Row rank $=$ column rank $=2$. $\dim\operatorname{col}(A)^\perp=m-\operatorname{rank}(A)=3-2=1$.

**Solution 2.7.** $(x,y,z)\perp(1,1,0)$ iff $x+y=0$, i.e. $y=-x$. So $W^\perp=\{(x,-x,z):x,z\in\mathbb{R}\}=\operatorname{span}\{(1,-1,0),(0,0,1)\}$. Basis of $\mathbb{R}^3$: $\{(1,1,0),(1,-1,0),(0,0,1)\}$; pairwise orthogonal, so independent, and three vectors span $\mathbb{R}^3$.

**Solution 2.8.** A basis of $W_1$ is linearly independent in $W_2$; by Theorem 2.24 it can be extended to a basis of $W_2$, so $\dim W_1\le\dim W_2$. If $W_1\subsetneq W_2$, pick $\mathbf{v}\in W_2\setminus W_1$; this vector is not in $\operatorname{span}$ of a basis of $W_1$, so adjoining it gives a larger independent set in $W_2$, forcing $\dim W_2\ge\dim W_1+1$. Equal dimensions with strict inclusion cannot happen in finite dimensions (it is possible only in infinite-dimensional spaces).

**Solution 2.9.** $\mathbf{q}_1=(1,0,0)$. $\mathbf{v}_2\cdot\mathbf{q}_1=0$, so $\mathbf{q}_2=(0,1,0)$. For $\mathbf{v}_3$: $\mathbf{v}_3\cdot\mathbf{q}_1=1$, $\mathbf{v}_3\cdot\mathbf{q}_2=1$, so $\mathbf{u}_3=(1,1,1)-(1,0,0)-(0,1,0)=(0,0,1)=\mathbf{q}_3$. (Check orthonormal: yes.)

**Solution 2.10.** Columns $\mathbf{a}_1=(1,0)$, $\mathbf{a}_2=(1,1)$. $\mathbf{q}_1=(1,0)$. $\mathbf{u}_2=\mathbf{a}_2-(\mathbf{a}_2\cdot\mathbf{q}_1)\mathbf{q}_1=(1,1)-(1,0)=(0,1)$, so $\mathbf{q}_2=(0,1)$. Then $Q=\begin{bmatrix}1&0\\0&1\end{bmatrix}=I$, and $R_{11}=\|\mathbf{a}_1\|=1$, $R_{12}=\mathbf{q}_1\cdot\mathbf{a}_2=1$, $R_{22}=\|\mathbf{u}_2\|=1$, $R_{21}=0$, so $R=\begin{bmatrix}1&1\\0&1\end{bmatrix}=A$. Thus $A=IA$. $\checkmark$

**Solution 2.11.** $\mathbf{q}_1\cdot\mathbf{v}=\frac{3+5}{\sqrt2}=\frac{8}{\sqrt2}=4\sqrt2$, $\mathbf{q}_2\cdot\mathbf{v}=\frac{3-5}{\sqrt2}=-\sqrt2$. So $\mathbf{v}=4\sqrt2\,\mathbf{q}_1-\sqrt2\,\mathbf{q}_2$. Check: $4(1,1)-(1,-1)=(3,5)$. $\checkmark$

**Solution 2.12.** By (2.1), $\mathbf{x}\in\operatorname{null}(A)$ iff $A\mathbf{x}=\mathbf{0}$ iff $\sum_{j=1}^n x_j\mathbf{a}_j=\mathbf{0}$. So $\operatorname{null}(A)\neq\{\mathbf{0}\}$ iff there exists a nonzero coefficient vector giving $\mathbf{0}$, i.e. iff the columns are dependent. Therefore $\operatorname{null}(A)=\{\mathbf{0}\}$ iff the columns are independent.

---

## Chapter 2 recap

- A **vector space** is a set with addition and scalar multiplication satisfying axioms A1–A8; basic facts (uniqueness of $\mathbf{0}$ and $-\mathbf{v}$, $0\mathbf{v}=\mathbf{0}$, $(-1)\mathbf{v}=-\mathbf{v}$) follow from the axioms (Theorem 2.2).
- **Subspace test:** $\mathbf{0}\in W$, closed under addition, closed under scalar multiplication (Theorem 2.4).
- **Span** is the smallest subspace containing a set (Theorem 2.10).
- **Independent:** only the trivial combination gives $\mathbf{0}$; dependent iff one vector is a combination of the others (Theorem 2.14).
- **Basis:** independent and spanning; coordinates are unique (Theorem 2.19). **Steinitz exchange** (Lemma 2.20) gives: independent sets $\le$ spanning sets, hence all bases have the same size, **dimension** (Theorem 2.21).
- **Rank–nullity:** $\operatorname{rank}(A)+\operatorname{nullity}(A)=n$ (Theorem 2.32). Row rank $=$ column rank $=$ rank (Theorem 2.40). $\dim W+\dim W^\perp=n$ (Theorem 2.38).
- **Orthonormal bases:** coordinates are dot products (Theorem 2.35). **Gram–Schmidt** produces them (Theorem 2.41); its bookkeeping is the **QR decomposition** $A=QR$ (Theorem 2.43).

**Next:** Chapter 3 develops matrix algebra and linear transformations in full, including matrix multiplication in three visual ways, rotations, shears, and affine transformations.
