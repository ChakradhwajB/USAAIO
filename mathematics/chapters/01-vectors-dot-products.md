# Chapter 1 — Vectors, Dot Products, and Geometry

**What this chapter is for.** Vectors are the objects that linear algebra moves around. Here you learn what they are, how to add and scale them, how to measure their length and the angle between them, and how to describe lines and planes with them. Everything is concrete: points in the plane, arrows in space, and lists of numbers.

**What you need from earlier chapters.** Chapter 0: real numbers, inequalities (especially the triangle inequality), summation notation, and $\cos,\sin$. Nothing else.

---

## 1.1 What is a vector?

A vector is a list of numbers, or equivalently an arrow. Both views are useful, and you should be able to switch between them instantly.

> **Definition 1.1 (Vector in $\mathbb{R}^n$).** A **vector** with $n$ entries is an ordered list of $n$ real numbers. In this book vectors are written as columns:
> $$\mathbf{x}=\begin{bmatrix}x_1\\x_2\\ \vdots\\ x_n\end{bmatrix}=(x_1,x_2,\dots,x_n).$$
> The set of all such vectors is written $\mathbb{R}^n$. The number $x_i$ is the $i$-th **coordinate** (or component) of $\mathbf{x}$. Two vectors are equal exactly when all corresponding coordinates are equal.

In handwriting, $\mathbf{x}$ is often written $\vec{x}$. The bold symbol and the arrow mean the same thing: "this is a vector, not a plain number." A plain number is called a **scalar**.

**Two pictures of the same vector.**

- **Arrow picture (2D, 3D):** $\begin{bmatrix}3\\2\end{bmatrix}$ is the arrow from the origin $(0,0)$ to the point $(3,2)$: right $3$, up $2$.
  ```
        y
        |        * (3,2)
        |      / |
        |    /   | 2
        |  /     |
        +--------+--- x
        0        3
  ```
- **List picture ($n$D):** in machine learning a data point with $n$ features (age, height, ...) is a vector in $\mathbb{R}^n$. We cannot draw $\mathbb{R}^{100}$, but the algebra works exactly the same.

> **Definition 1.2 (Standard basis vectors).** For $i=1,\dots,n$, the vector $\mathbf{e}_i\in\mathbb{R}^n$ has a $1$ in position $i$ and $0$ everywhere else:
> $$\mathbf{e}_1=\begin{bmatrix}1\\0\\ \vdots\\0\end{bmatrix},\quad \mathbf{e}_2=\begin{bmatrix}0\\1\\ \vdots\\0\end{bmatrix},\quad\dots,\quad \mathbf{e}_n=\begin{bmatrix}0\\0\\ \vdots\\1\end{bmatrix}.$$

Every vector can be built from the standard basis vectors:
$$\mathbf{x}=\begin{bmatrix}x_1\\x_2\\ \vdots\\ x_n\end{bmatrix}=x_1\mathbf{e}_1+x_2\mathbf{e}_2+\cdots+x_n\mathbf{e}_n.$$

---

## 1.2 Vector arithmetic: adding and scaling

> **Definition 1.3 (Vector addition and scalar multiplication).** For vectors $\mathbf{u},\mathbf{v}\in\mathbb{R}^n$ and a scalar $c\in\mathbb{R}$,
> $$\mathbf{u}+\mathbf{v}=\begin{bmatrix}u_1+v_1\\ u_2+v_2\\ \vdots\\ u_n+v_n\end{bmatrix},\qquad c\mathbf{v}=\begin{bmatrix}cv_1\\ cv_2\\ \vdots\\ cv_n\end{bmatrix},$$
> and $\mathbf{u}-\mathbf{v}=\mathbf{u}+(-1)\mathbf{v}$.

**In words:** add vectors coordinate by coordinate; multiply a vector by a scalar by multiplying every coordinate by that scalar. The vector with all zeros is the **zero vector** $\mathbf{0}$.

**Worked example 1.4.** Let $\mathbf{u}=\begin{bmatrix}2\\-1\end{bmatrix}$ and $\mathbf{v}=\begin{bmatrix}1\\3\end{bmatrix}$. Then
$$\mathbf{u}+\mathbf{v}=\begin{bmatrix}2+1\\-1+3\end{bmatrix}=\begin{bmatrix}3\\2\end{bmatrix},\qquad
3\mathbf{u}=\begin{bmatrix}6\\-3\end{bmatrix},\qquad
\mathbf{u}-\mathbf{v}=\begin{bmatrix}2-1\\-1-3\end{bmatrix}=\begin{bmatrix}1\\-4\end{bmatrix}.$$

### The arrow picture

**Addition = tip-to-tail.** To draw $\mathbf{u}+\mathbf{v}$, put the tail of $\mathbf{v}$ at the tip of $\mathbf{u}$; the sum is the arrow from the tail of $\mathbf{u}$ to the tip of $\mathbf{v}$. Doing it in the other order gives the same arrow, the diagonal of a parallelogram:

```
          v
      P--------Q
      |        |
   u  |        | u
      |        |
      O--------R
          v

   O -> R is u+v.  Path O->P->Q gives the same arrow as O->R->Q.
```

**Scalar multiplication = stretching.** $2\mathbf{v}$ is the arrow twice as long in the same direction; $-\mathbf{v}$ points in the opposite direction; $\frac12\mathbf{v}$ is half as long:

```
        -v        O        v        2v
   <----------   *   --->   ---->   -------->
```

**Subtraction = arrow from one tip to the other.** $\mathbf{u}-\mathbf{v}$ is the arrow from the tip of $\mathbf{v}$ to the tip of $\mathbf{u}$, because $(\mathbf{u}-\mathbf{v})+\mathbf{v}=\mathbf{u}$.

### The algebra of arrows

The following rules follow immediately by computing coordinate by coordinate. They are listed now because in Chapter 2 we will turn them into the *axioms* of an abstract vector space.

**Proposition 1.5 (Arithmetic rules in $\mathbb{R}^n$).** For all $\mathbf{u},\mathbf{v},\mathbf{w}\in\mathbb{R}^n$ and all $a,b\in\mathbb{R}$:

1. $\mathbf{u}+\mathbf{v}=\mathbf{v}+\mathbf{u}$ (commutativity),
2. $(\mathbf{u}+\mathbf{v})+\mathbf{w}=\mathbf{u}+(\mathbf{v}+\mathbf{w})$ (associativity),
3. $\mathbf{u}+\mathbf{0}=\mathbf{u}$,
4. $\mathbf{u}+(-\mathbf{u})=\mathbf{0}$,
5. $a(\mathbf{u}+\mathbf{v})=a\mathbf{u}+a\mathbf{v}$,
6. $(a+b)\mathbf{u}=a\mathbf{u}+b\mathbf{u}$,
7. $a(b\mathbf{u})=(ab)\mathbf{u}$,
8. $1\mathbf{u}=\mathbf{u}$.

**Proof.** Each is proved by looking at one coordinate at a time. For (1), the $i$-th coordinate of $\mathbf{u}+\mathbf{v}$ is $u_i+v_i$, which equals $v_i+u_i$, the $i$-th coordinate of $\mathbf{v}+\mathbf{u}$, because addition of real numbers is commutative. For (5), the $i$-th coordinate of $a(\mathbf{u}+\mathbf{v})$ is $a(u_i+v_i)=au_i+av_i$, which is the $i$-th coordinate of $a\mathbf{u}+a\mathbf{v}$. The other six rules are checked with the same one-coordinate calculation. $\square$

**A vector built from pieces.** A sum like $3\mathbf{e}_1+2\mathbf{e}_2$ is a **linear combination** of the basis vectors: we walk $3$ steps right and $2$ steps up. The word *linear combination* will be central in Chapter 2.

---

## 1.3 The dot product

The dot product takes two vectors and returns a single number. It measures how much the vectors "point in the same direction".

> **Definition 1.6 (Dot product).** For $\mathbf{u},\mathbf{v}\in\mathbb{R}^n$,
> $$\mathbf{u}\cdot\mathbf{v}=\sum_{i=1}^{n}u_i v_i=u_1v_1+u_2v_2+\cdots+u_nv_n.$$

For example, $\begin{bmatrix}2\\-1\end{bmatrix}\cdot\begin{bmatrix}1\\3\end{bmatrix}=(2)(1)+(-1)(3)=2-3=-1$. Notice that the output is a **scalar**, not a vector.

> **Notation.** When vectors are written as columns, $\mathbf{u}\cdot\mathbf{v}$ is often written $\mathbf{u}^\top\mathbf{v}$. The "$\top$" means transpose, which turns a column into a row so the product of the row and the column is the sum of coordinatewise products. We introduce matrices formally in Chapter 3; for now read $\mathbf{u}^\top\mathbf{v}$ as another way to write $\mathbf{u}\cdot\mathbf{v}$.

**Proposition 1.7 (Rules of the dot product).** For all $\mathbf{u},\mathbf{v},\mathbf{w}\in\mathbb{R}^n$ and $c\in\mathbb{R}$:

1. $\mathbf{u}\cdot\mathbf{v}=\mathbf{v}\cdot\mathbf{u}$ (symmetry),
2. $\mathbf{u}\cdot(\mathbf{v}+\mathbf{w})=\mathbf{u}\cdot\mathbf{v}+\mathbf{u}\cdot\mathbf{w}$ (additivity),
3. $(c\mathbf{u})\cdot\mathbf{v}=c(\mathbf{u}\cdot\mathbf{v})$ (homogeneity),
4. $\mathbf{u}\cdot\mathbf{u}=u_1^2+\cdots+u_n^2\ge 0$, and $\mathbf{u}\cdot\mathbf{u}=0$ if and only if $\mathbf{u}=\mathbf{0}$ (positive definiteness).

**Proof.** Each is a calculation with sums:
$$\mathbf{u}\cdot\mathbf{v}=\sum_{i=1}^n u_iv_i=\sum_{i=1}^n v_i u_i=\mathbf{v}\cdot\mathbf{u},$$
$$\mathbf{u}\cdot(\mathbf{v}+\mathbf{w})=\sum_{i=1}^n u_i(v_i+w_i)=\sum_{i=1}^n(u_iv_i+u_iw_i)=\sum_{i=1}^n u_iv_i+\sum_{i=1}^n u_iw_i.$$
Rule 3 is $\sum (cu_i)v_i=c\sum u_iv_i$. Rule 4: a sum of squares of real numbers is $\ge 0$; it is $0$ only if every square is $0$, i.e. every $u_i=0$. $\square$

---

## 1.4 Length, distance, and the norm

In the picture, the length of an arrow is found by the Pythagorean theorem. That motivates the following definition in every dimension.

> **Definition 1.8 (Norm and distance).** The **Euclidean norm** (length) of $\mathbf{x}\in\mathbb{R}^n$ is
> $$\|\mathbf{x}\|=\sqrt{\mathbf{x}\cdot\mathbf{x}}=\sqrt{x_1^2+x_2^2+\cdots+x_n^2}.$$
> The **distance** between $\mathbf{u}$ and $\mathbf{v}$ is $\|\mathbf{u}-\mathbf{v}\|$.

In the plane, $\|\begin{bmatrix}3\\4\end{bmatrix}\|=\sqrt{9+16}=5$: the $3$-$4$-$5$ right triangle. The distance between $(1,1)$ and $(4,5)$ is $\|(3,4)\|=5$.

A vector of norm $1$ is called a **unit vector**. Every nonzero vector can be **normalized**: $\mathbf{u}/\|\mathbf{u}\|$ points in the same direction and has norm $1$.

**Theorem 1.9 (Properties of the norm).** For all $\mathbf{u},\mathbf{v}\in\mathbb{R}^n$ and $c\in\mathbb{R}$:

1. $\|\mathbf{u}\|\ge 0$, and $\|\mathbf{u}\|=0\iff\mathbf{u}=\mathbf{0}$;
2. $\|c\mathbf{u}\|=|c|\,\|\mathbf{u}\|$;
3. $\|\mathbf{u}+\mathbf{v}\|\le\|\mathbf{u}\|+\|\mathbf{v}\|$ (triangle inequality).

**Proof.** (1) is immediate from Definition 1.8 and positive definiteness of the dot product. For (2),
$$\|c\mathbf{u}\|^2=(c\mathbf{u})\cdot(c\mathbf{u})=c^2(\mathbf{u}\cdot\mathbf{u})=c^2\|\mathbf{u}\|^2,$$
and taking square roots gives $\|c\mathbf{u}\|=|c|\,\|\mathbf{u}\|$. For (3), we need one inequality first — Cauchy–Schwarz — which we prove next. $\square$

---

## 1.5 Cauchy–Schwarz and the angle between vectors

**Theorem 1.10 (Cauchy–Schwarz inequality).** For all $\mathbf{u},\mathbf{v}\in\mathbb{R}^n$,

$$|\mathbf{u}\cdot\mathbf{v}|\le\|\mathbf{u}\|\,\|\mathbf{v}\|.$$

Equality holds if and only if one vector is a scalar multiple of the other (this includes the case where one of them is $\mathbf{0}$).

**Proof.** If $\mathbf{v}=\mathbf{0}$, both sides are $0$ and the claim is clear. Assume $\mathbf{v}\neq\mathbf{0}$. For every real number $t$, the norm squared of $\mathbf{u}+t\mathbf{v}$ is nonnegative:

$$0\le\|\mathbf{u}+t\mathbf{v}\|^2=(\mathbf{u}+t\mathbf{v})\cdot(\mathbf{u}+t\mathbf{v})
=\|\mathbf{u}\|^2+2t(\mathbf{u}\cdot\mathbf{v})+t^2\|\mathbf{v}\|^2.$$

The right-hand side is a quadratic $At^2+Bt+C$ in $t$ with $A=\|\mathbf{v}\|^2>0$, $B=2(\mathbf{u}\cdot\mathbf{v})$, $C=\|\mathbf{u}\|^2$. A quadratic with $A>0$ is nonnegative for all $t$ exactly when its discriminant is $\le 0$ (otherwise it has two distinct real roots and dips below zero between them). Its discriminant is

$$B^2-4AC=4(\mathbf{u}\cdot\mathbf{v})^2-4\|\mathbf{u}\|^2\|\mathbf{v}\|^2\le 0,$$

so $(\mathbf{u}\cdot\mathbf{v})^2\le\|\mathbf{u}\|^2\|\mathbf{v}\|^2$. Taking square roots gives $|\mathbf{u}\cdot\mathbf{v}|\le\|\mathbf{u}\|\,\|\mathbf{v}\|$.

*Equality case:* the discriminant is $0$ exactly when the quadratic touches zero at $t^*=-B/(2A)$, i.e. $\|\mathbf{u}+t^*\mathbf{v}\|^2=0$, i.e. $\mathbf{u}=-t^*\mathbf{v}$. Conversely, if $\mathbf{u}=c\mathbf{v}$, then $|\mathbf{u}\cdot\mathbf{v}|=|c|\,\|\mathbf{v}\|^2=\|c\mathbf{v}\|\|\mathbf{v}\|$. $\square$

**Proof of Theorem 1.9(3) (triangle inequality).** Using Cauchy–Schwarz,

$$\|\mathbf{u}+\mathbf{v}\|^2=\|\mathbf{u}\|^2+2(\mathbf{u}\cdot\mathbf{v})+\|\mathbf{v}\|^2
\le \|\mathbf{u}\|^2+2\|\mathbf{u}\|\|\mathbf{v}\|+\|\mathbf{v}\|^2=(\|\mathbf{u}\|+\|\mathbf{v}\|)^2.$$

Taking square roots gives $\|\mathbf{u}+\mathbf{v}\|\le\|\mathbf{u}\|+\|\mathbf{v}\|$. $\square$

### The angle formula

For two nonzero vectors in the plane, draw them with their tails together. Let $\theta\in[0,\pi]$ be the angle between them. The **law of cosines** applied to the triangle with sides $\|\mathbf{u}\|$, $\|\mathbf{v}\|$, $\|\mathbf{u}-\mathbf{v}\|$ says

$$\|\mathbf{u}-\mathbf{v}\|^2=\|\mathbf{u}\|^2+\|\mathbf{v}\|^2-2\|\mathbf{u}\|\|\mathbf{v}\|\cos\theta.$$

But expanding the left side gives

$$\|\mathbf{u}-\mathbf{v}\|^2=\|\mathbf{u}\|^2-2(\mathbf{u}\cdot\mathbf{v})+\|\mathbf{v}\|^2.$$

Comparing the two expressions yields $\mathbf{u}\cdot\mathbf{v}=\|\mathbf{u}\|\|\mathbf{v}\|\cos\theta$. This motivates a definition that works in every dimension.

> **Definition 1.11 (Angle between vectors).** For nonzero $\mathbf{u},\mathbf{v}\in\mathbb{R}^n$, the **angle** $\theta\in[0,\pi]$ between them is the unique angle with
> $$\cos\theta=\frac{\mathbf{u}\cdot\mathbf{v}}{\|\mathbf{u}\|\,\|\mathbf{v}\|}.$$
> This is well-defined because Cauchy–Schwarz guarantees the right-hand side lies in $[-1,1]$, and $\cos$ takes each value in $[-1,1]$ exactly once on $[0,\pi]$.

| Dot product | Angle | Geometry |
|---|---|---|
| $\mathbf{u}\cdot\mathbf{v}>0$ | $0\le\theta<\pi/2$ | acute, pointing roughly the same way |
| $\mathbf{u}\cdot\mathbf{v}=0$ | $\theta=\pi/2$ | perpendicular (**orthogonal**) |
| $\mathbf{u}\cdot\mathbf{v}<0$ | $\pi/2<\theta\le\pi$ | obtuse, pointing roughly opposite ways |
| $\mathbf{u}\cdot\mathbf{v}=\|\mathbf{u}\|\|\mathbf{v}\|$ | $\theta=0$ | same direction |
| $\mathbf{u}\cdot\mathbf{v}=-\|\mathbf{u}\|\|\mathbf{v}\|$ | $\theta=\pi$ | opposite directions |

**Worked example 1.12.** Let $\mathbf{u}=\begin{bmatrix}1\\2\end{bmatrix}$ and $\mathbf{v}=\begin{bmatrix}3\\1\end{bmatrix}$. Then $\mathbf{u}\cdot\mathbf{v}=3+2=5$, $\|\mathbf{u}\|=\sqrt5$, $\|\mathbf{v}\|=\sqrt{10}$, so

$$\cos\theta=\frac{5}{\sqrt5\sqrt{10}}=\frac{5}{\sqrt{50}}=\frac{1}{\sqrt2},\qquad \theta=\frac{\pi}{4}.$$

```
      y
      |  u=(1,2)
      |  /
      | /  45° between the two arrows
      |/
      *----------  v=(3,1)
```

In the picture $\mathbf{u}=(1,2)$ is steeper and $\mathbf{v}=(3,1)$ is flatter; the angle between them is $45^\circ$ as computed.

---

## 1.6 Orthogonality and Pythagoras

> **Definition 1.13 (Orthogonal vectors).** Two vectors $\mathbf{u},\mathbf{v}$ are **orthogonal** (perpendicular), written $\mathbf{u}\perp\mathbf{v}$, if $\mathbf{u}\cdot\mathbf{v}=0$. A set of vectors is **orthogonal** if every pair of distinct vectors in it is orthogonal. It is **orthonormal** if in addition every vector has norm $1$.

The zero vector is orthogonal to every vector, because $\mathbf{0}\cdot\mathbf{v}=0$. Two nonzero vectors are orthogonal exactly when the angle between them is $\pi/2$.

**Theorem 1.14 (Pythagorean theorem, vector form).** For all $\mathbf{u},\mathbf{v}\in\mathbb{R}^n$,

$$\|\mathbf{u}+\mathbf{v}\|^2=\|\mathbf{u}\|^2+\|\mathbf{v}\|^2 \iff \mathbf{u}\perp\mathbf{v}.$$

**Proof.** Expand:
$$\|\mathbf{u}+\mathbf{v}\|^2=\|\mathbf{u}\|^2+2(\mathbf{u}\cdot\mathbf{v})+\|\mathbf{v}\|^2.$$
This equals $\|\mathbf{u}\|^2+\|\mathbf{v}\|^2$ exactly when $2(\mathbf{u}\cdot\mathbf{v})=0$, i.e. $\mathbf{u}\cdot\mathbf{v}=0$. $\square$

**Example 1.15.** $\mathbf{e}_1,\dots,\mathbf{e}_n$ are orthonormal: $\mathbf{e}_i\cdot\mathbf{e}_j=0$ for $i\neq j$ and $\|\mathbf{e}_i\|=1$. Rotating the standard axes gives another orthonormal pair, e.g. $\frac{1}{\sqrt2}\begin{bmatrix}1\\1\end{bmatrix}$ and $\frac{1}{\sqrt2}\begin{bmatrix}1\\-1\end{bmatrix}$.

---

## 1.7 Projection onto a vector

Here is a question that returns in Chapter 6 (projections, least squares, PCA): *Given a direction $\mathbf{a}$ and a vector $\mathbf{b}$, which point on the line through $\mathbf{a}$ is closest to the tip of $\mathbf{b}$?*

```
             b
            /|
           / |
          /  |  residual b - proj
         /   |
        O----+--------> a
          proj_a(b)
```

> **Definition 1.16 (Projection onto a vector).** For $\mathbf{a}\neq\mathbf{0}$, the **projection of $\mathbf{b}$ onto $\mathbf{a}$** is
> $$\operatorname{proj}_{\mathbf{a}}(\mathbf{b})=\frac{\mathbf{a}\cdot\mathbf{b}}{\mathbf{a}\cdot\mathbf{a}}\,\mathbf{a}.$$

The number $t^*=\frac{\mathbf{a}\cdot\mathbf{b}}{\mathbf{a}\cdot\mathbf{a}}$ is the signed amount of $\mathbf{a}$ we need: when $\mathbf{a}\cdot\mathbf{b}>0$ the projection points along $\mathbf{a}$, when it is negative it points the opposite way, and when $\mathbf{a}\perp\mathbf{b}$ it is the zero vector.

**Theorem 1.17 (The projection is the closest point and the residual is orthogonal).** Let $\mathbf{a}\neq\mathbf{0}$, $\mathbf{b}\in\mathbb{R}^n$, $t^*=\frac{\mathbf{a}\cdot\mathbf{b}}{\mathbf{a}\cdot\mathbf{a}}$, and $\mathbf{p}=\operatorname{proj}_{\mathbf{a}}(\mathbf{b})=t^*\mathbf{a}$. Then:

1. **Orthogonality:** $(\mathbf{b}-\mathbf{p})\cdot\mathbf{a}=0$.
2. **Closest point:** among all points $t\mathbf{a}$ on the line through $\mathbf{a}$, the distance $\|\mathbf{b}-t\mathbf{a}\|$ is smallest exactly when $t=t^*$, and the minimum distance is $\|\mathbf{b}-\mathbf{p}\|$.
3. **Pythagoras decomposition:** $\mathbf{b}=\mathbf{p}+(\mathbf{b}-\mathbf{p})$ with $\mathbf{p}\perp(\mathbf{b}-\mathbf{p})$, so
   $$\|\mathbf{b}\|^2=\|\mathbf{p}\|^2+\|\mathbf{b}-\mathbf{p}\|^2.$$

**Proof.** (1) Compute:
$$(\mathbf{b}-t^*\mathbf{a})\cdot\mathbf{a}=\mathbf{b}\cdot\mathbf{a}-t^*(\mathbf{a}\cdot\mathbf{a})=\mathbf{a}\cdot\mathbf{b}-\frac{\mathbf{a}\cdot\mathbf{b}}{\mathbf{a}\cdot\mathbf{a}}(\mathbf{a}\cdot\mathbf{a})=0.$$

(2) For any $t\in\mathbb{R}$,
$$\|\mathbf{b}-t\mathbf{a}\|^2=\|\mathbf{b}-t^*\mathbf{a}+(t^*-t)\mathbf{a}\|^2
=\|\mathbf{b}-t^*\mathbf{a}\|^2+2(t^*-t)(\mathbf{b}-t^*\mathbf{a})\cdot\mathbf{a}+(t^*-t)^2\|\mathbf{a}\|^2.$$
The middle term is $0$ by (1), so
$$\|\mathbf{b}-t\mathbf{a}\|^2=\|\mathbf{b}-\mathbf{p}\|^2+(t-t^*)^2\|\mathbf{a}\|^2\ge\|\mathbf{b}-\mathbf{p}\|^2,$$
with equality exactly when $t=t^*$ (since $\mathbf{a}\neq\mathbf{0}$).

(3) The decomposition $\mathbf{b}=\mathbf{p}+(\mathbf{b}-\mathbf{p})$ is a tautology, and $\mathbf{p}=t^*\mathbf{a}$ is orthogonal to $\mathbf{b}-\mathbf{p}$ by (1). Apply Theorem 1.14. $\square$

**Worked example 1.18.** Project $\mathbf{b}=\begin{bmatrix}3\\4\end{bmatrix}$ onto $\mathbf{a}=\begin{bmatrix}1\\2\end{bmatrix}$.

$$\mathbf{a}\cdot\mathbf{a}=1+4=5,\qquad \mathbf{a}\cdot\mathbf{b}=3+8=11,\qquad t^*=\frac{11}{5}.$$
So $\mathbf{p}=\frac{11}{5}\begin{bmatrix}1\\2\end{bmatrix}=\begin{bmatrix}2.2\\4.4\end{bmatrix}$, and the residual is $\mathbf{b}-\mathbf{p}=\begin{bmatrix}0.8\\-0.4\end{bmatrix}$. Check orthogonality: $(0.8)(1)+(-0.4)(2)=0.8-0.8=0$. $\checkmark$

---

## 1.8 Lines and planes

### Lines in $\mathbb{R}^2$ and $\mathbb{R}^n$

Pick a starting point $\mathbf{p}$ on a line and a nonzero direction vector $\mathbf{d}$ along it. Walking from $\mathbf{p}$ any distance $t$ in the direction $\mathbf{d}$ reaches every point of the line and no other points.

> **Definition 1.19 (Parametric line).** The line through $\mathbf{p}$ with direction $\mathbf{d}\neq\mathbf{0}$ is
> $$L=\{\mathbf{p}+t\mathbf{d}:t\in\mathbb{R}\}.$$

**Example 1.20.** The line through $(1,2)$ with direction $\begin{bmatrix}2\\-1\end{bmatrix}$ is
$$\begin{bmatrix}x\\y\end{bmatrix}=\begin{bmatrix}1\\2\end{bmatrix}+t\begin{bmatrix}2\\-1\end{bmatrix},\qquad\text{i.e.}\quad x=1+2t,\ y=2-t.$$
Eliminating $t$: from the second equation $t=2-y$, so $x=1+2(2-y)=5-2y$, i.e. $x+2y=5$. This is the **normal form** $x+2y=5$. A normal vector is $\mathbf{n}=\begin{bmatrix}1\\2\end{bmatrix}$, which is orthogonal to the direction $\mathbf{d}=\begin{bmatrix}2\\-1\end{bmatrix}$: $\mathbf{n}\cdot\mathbf{d}=2-2=0$. $\checkmark$

**Normal form of a line in $\mathbb{R}^2$.** For a nonzero normal vector $\mathbf{n}\in\mathbb{R}^2$ and a point $\mathbf{p}$, the set

$$\{\mathbf{x}\in\mathbb{R}^2:\mathbf{n}\cdot(\mathbf{x}-\mathbf{p})=0\}$$

is a line through $\mathbf{p}$ perpendicular to $\mathbf{n}$. *Proof:* write $\mathbf{n}=(a,b)$ and $\mathbf{x}=(x,y)$; the equation is $a(x-p_1)+b(y-p_2)=0$, i.e. $ax+by=ap_1+bp_2=c$, a linear equation in two unknowns. It contains $\mathbf{p}$ and has direction $\mathbf{d}=(-b,a)\neq\mathbf{0}$, and $\mathbf{n}\cdot\mathbf{d}=-ab+ab=0$. Every solution has the form $\mathbf{p}+t\mathbf{d}$: if $\mathbf{x}$ solves the equation, then $\mathbf{x}-\mathbf{p}$ is orthogonal to $\mathbf{n}$ and therefore parallel to $\mathbf{d}$ in $\mathbb{R}^2$ (or zero). $\square$

### Planes and hyperplanes

> **Definition 1.21 (Hyperplane).** For a nonzero vector $\mathbf{n}\in\mathbb{R}^n$ (the **normal vector**) and a point $\mathbf{p}\in\mathbb{R}^n$, the **hyperplane** through $\mathbf{p}$ with normal $\mathbf{n}$ is
> $$\mathcal{H}=\{\mathbf{x}\in\mathbb{R}^n:\mathbf{n}\cdot(\mathbf{x}-\mathbf{p})=0\}.$$
> In $\mathbb{R}^3$ a hyperplane is a plane; in $\mathbb{R}^2$ it is a line; in $\mathbb{R}^n$ it has dimension $n-1$ (Chapter 2 makes "dimension" precise).

**Parametric form of a plane in $\mathbb{R}^3$.** A plane through $\mathbf{p}=(1,0,0)$ spanned by two non-parallel directions $\mathbf{d}_1=\begin{bmatrix}1\\1\\0\end{bmatrix}$ and $\mathbf{d}_2=\begin{bmatrix}0\\1\\1\end{bmatrix}$ is $\mathbf{p}+s\mathbf{d}_1+t\mathbf{d}_2$. Its normal is the cross product $\mathbf{d}_1\times\mathbf{d}_2=\begin{bmatrix}1\\-1\\1\end{bmatrix}$, and indeed $\mathbf{n}\cdot(\mathbf{x}-\mathbf{p})=0$ is $x-y+z=1$. We do not need cross products in this book; in Chapter 2 you will find a normal vector systematically using nullspace methods.

**Example 1.22.** The plane $2x-y+3z=6$ has normal $\mathbf{n}=\begin{bmatrix}2\\-1\\3\end{bmatrix}$ and passes through $(3,0,0)$, $(0,-6,0)$, and $(0,0,2)$ (set the other coordinates to zero). A direction vector inside the plane must be orthogonal to $\mathbf{n}$; for instance $\begin{bmatrix}1\\2\\0\end{bmatrix}$ satisfies $2(1)-1(2)+3(0)=0$. $\checkmark$

**Half-spaces.** Choosing one side of a hyperplane gives a **half-space** $\{\mathbf{x}:\mathbf{n}\cdot(\mathbf{x}-\mathbf{p})\le 0\}$. Half-spaces are the building blocks of convex sets (Chapter 12) and of the SVM classifier.

---

## 1.9 Common mistakes

1. **Adding a scalar to a vector.** $3+\begin{bmatrix}1\\2\end{bmatrix}$ is not defined. Only scalar multiplication, $3\begin{bmatrix}1\\2\end{bmatrix}=\begin{bmatrix}3\\6\end{bmatrix}$, makes sense.
2. **Thinking the dot product is a vector.** $\mathbf{u}\cdot\mathbf{v}$ is one number; $c\mathbf{u}$ is a vector.
3. **Confusing norm with sum of coordinates.** $\left\|\begin{bmatrix}3\\4\end{bmatrix}\right\|=5$, not $7$.
4. **Forgetting absolute value in $\|c\mathbf{u}\|=|c|\|\mathbf{u}\|$.** For $c=-2$, the norm scales by $2$, not $-2$.
5. **Projection formula uses $\mathbf{a}\cdot\mathbf{a}$ in the denominator, not $\|\mathbf{a}\|$.** If you want the scalar length along the *unit* direction $\hat{\mathbf{a}}=\mathbf{a}/\|\mathbf{a}\|$, the scalar is $\hat{\mathbf{a}}\cdot\mathbf{b}$ and the projection is $(\hat{\mathbf{a}}\cdot\mathbf{b})\hat{\mathbf{a}}$; this is the same vector because $(\hat{\mathbf{a}}\cdot\mathbf{b})\hat{\mathbf{a}}=\frac{\mathbf{a}\cdot\mathbf{b}}{\|\mathbf{a}\|^2}\mathbf{a}$.
6. **Saying "orthogonal means angle $90^\circ$" without checking nonzero.** The zero vector is orthogonal to everything; the angle formula needs nonzero vectors.
7. **Cancelling vectors is illegal.** From $\mathbf{u}\cdot\mathbf{v}=\mathbf{u}\cdot\mathbf{w}$ you may **not** cancel $\mathbf{u}$ to conclude $\mathbf{v}=\mathbf{w}$. The equation only says $\mathbf{u}\cdot(\mathbf{v}-\mathbf{w})=0$, which merely says $\mathbf{v}-\mathbf{w}$ is orthogonal to $\mathbf{u}$; for example $\mathbf{u}=\mathbf{e}_1$, $\mathbf{v}=\mathbf{e}_2$, $\mathbf{w}=\mathbf{0}$ satisfy $0=0$ but $\mathbf{v}\neq\mathbf{w}$.

---

## 1.10 Check yourself

**Problem 1.1.** Let $\mathbf{u}=\begin{bmatrix}1\\-2\\3\end{bmatrix}$ and $\mathbf{v}=\begin{bmatrix}4\\0\\-1\end{bmatrix}$. Compute $\mathbf{u}+\mathbf{v}$, $2\mathbf{u}-\mathbf{v}$, $\mathbf{u}\cdot\mathbf{v}$, $\|\mathbf{u}\|$, and $\|\mathbf{u}-\mathbf{v}\|$.

**Problem 1.2.** Find the distance between $(1,2,3)$ and $(4,6,3)$ in $\mathbb{R}^3$.

**Problem 1.3.** Normalize $\mathbf{v}=\begin{bmatrix}2\\-1\\2\end{bmatrix}$ and verify that the result has norm $1$.

**Problem 1.4.** Find the angle between $\mathbf{u}=\begin{bmatrix}1\\1\end{bmatrix}$ and $\mathbf{v}=\begin{bmatrix}1\\0\end{bmatrix}$.

**Problem 1.5.** For which values of $c$ are $\begin{bmatrix}c\\2\end{bmatrix}$ and $\begin{bmatrix}1\\-3\end{bmatrix}$ orthogonal?

**Problem 1.6.** Use Cauchy–Schwarz to prove that for all real $a,b,c,d$,
$$(ac+bd)^2\le(a^2+b^2)(c^2+d^2),$$
and state when equality holds.

**Problem 1.7.** Prove that if $\|\mathbf{u}\|=\|\mathbf{v}\|$, then $(\mathbf{u}+\mathbf{v})\cdot(\mathbf{u}-\mathbf{v})=0$.

**Problem 1.8.** Project $\mathbf{b}=\begin{bmatrix}4\\3\end{bmatrix}$ onto $\mathbf{a}=\begin{bmatrix}2\\1\end{bmatrix}$, and write $\mathbf{b}$ as the sum of a vector parallel to $\mathbf{a}$ and a vector orthogonal to $\mathbf{a}$.

**Problem 1.9.** Find the equation of the line through $(2,-1)$ with direction $\begin{bmatrix}1\\3\end{bmatrix}$ in both parametric and normal form.

**Problem 1.10.** Find the normal vector of the plane through $(1,1,1)$, $(2,0,1)$, and $(1,2,3)$.

**Problem 1.11.** Show that the vector $\mathbf{w}=\mathbf{b}-\frac{\mathbf{a}\cdot\mathbf{b}}{\mathbf{a}\cdot\mathbf{a}}\mathbf{a}$ satisfies $\mathbf{w}\cdot\mathbf{b}=\|\mathbf{w}\|^2$ (when does this make sense geometrically?).

**Problem 1.12.** Prove that for all $\mathbf{u},\mathbf{v}\in\mathbb{R}^n$,
$$\|\mathbf{u}+\mathbf{v}\|^2+\|\mathbf{u}-\mathbf{v}\|^2=2\|\mathbf{u}\|^2+2\|\mathbf{v}\|^2.$$
(This is the **parallelogram law**: the sum of the squared diagonals of a parallelogram equals the sum of the squared four sides.)

---

### Solutions

**Solution 1.1.** $\mathbf{u}+\mathbf{v}=\begin{bmatrix}5\\-2\\2\end{bmatrix}$, $2\mathbf{u}-\mathbf{v}=\begin{bmatrix}-2\\-4\\7\end{bmatrix}$, $\mathbf{u}\cdot\mathbf{v}=4+0-3=1$, $\|\mathbf{u}\|=\sqrt{1+4+9}=\sqrt{14}$, and $\mathbf{u}-\mathbf{v}=\begin{bmatrix}-3\\-2\\4\end{bmatrix}$ so $\|\mathbf{u}-\mathbf{v}\|=\sqrt{9+4+16}=\sqrt{29}$.

**Solution 1.2.** Difference $(3,4,0)$, norm $\sqrt{9+16+0}=5$.

**Solution 1.3.** $\|\mathbf{v}\|=\sqrt{4+1+4}=3$, so $\hat{\mathbf{v}}=\frac13\begin{bmatrix}2\\-1\\2\end{bmatrix}=\begin{bmatrix}2/3\\-1/3\\2/3\end{bmatrix}$. Its norm squared is $\frac{4+1+4}{9}=1$.

**Solution 1.4.** $\mathbf{u}\cdot\mathbf{v}=1$, $\|\mathbf{u}\|=\sqrt2$, $\|\mathbf{v}\|=1$, so $\cos\theta=1/\sqrt2$ and $\theta=\pi/4$ ($45^\circ$).

**Solution 1.5.** Dot product $=c-6=0$, so $c=6$.

**Solution 1.6.** Take $\mathbf{u}=(a,b)$ and $\mathbf{v}=(c,d)$ in $\mathbb{R}^2$. Then Cauchy–Schwarz says $|ac+bd|=|\mathbf{u}\cdot\mathbf{v}|\le\|\mathbf{u}\|\|\mathbf{v}\|=\sqrt{a^2+b^2}\sqrt{c^2+d^2}$. Squaring gives the inequality. Equality holds iff $(a,b)$ and $(c,d)$ are scalar multiples of each other.

**Solution 1.7.** Expand: $(\mathbf{u}+\mathbf{v})\cdot(\mathbf{u}-\mathbf{v})=\mathbf{u}\cdot\mathbf{u}-\mathbf{u}\cdot\mathbf{v}+\mathbf{v}\cdot\mathbf{u}-\mathbf{v}\cdot\mathbf{v}=\|\mathbf{u}\|^2-\|\mathbf{v}\|^2=0$.

**Solution 1.8.** $\mathbf{a}\cdot\mathbf{a}=5$, $\mathbf{a}\cdot\mathbf{b}=8+3=11$, so $\mathbf{p}=\frac{11}{5}\begin{bmatrix}2\\1\end{bmatrix}=\begin{bmatrix}22/5\\11/5\end{bmatrix}$ and $\mathbf{b}-\mathbf{p}=\begin{bmatrix}-2/5\\4/5\end{bmatrix}$. Check: $(-2/5)(2)+(4/5)(1)=0$. $\checkmark$

**Solution 1.9.** Parametric: $(x,y)=(2,-1)+t(1,3)=(2+t,-1+3t)$. Eliminate $t=x-2$: $y=-1+3(x-2)=3x-7$, so normal form $3x-y=7$ with normal $\begin{bmatrix}3\\-1\end{bmatrix}$.

**Solution 1.10.** Two direction vectors in the plane: $\mathbf{d}_1=(2,0,1)-(1,1,1)=(1,-1,0)$ and $\mathbf{d}_2=(1,2,3)-(1,1,1)=(0,1,2)$. A normal $\mathbf{n}=(n_1,n_2,n_3)$ must satisfy $\mathbf{n}\cdot\mathbf{d}_1=0$ and $\mathbf{n}\cdot\mathbf{d}_2=0$:
$$n_1-n_2=0,\qquad n_2+2n_3=0.$$
Take $n_3=1$: $n_2=-2$, $n_1=-2$. So $\mathbf{n}=\begin{bmatrix}-2\\-2\\1\end{bmatrix}$ (or any nonzero multiple). Check: $\mathbf{n}\cdot(\mathbf{x}-(1,1,1))=0$ becomes $-2(x-1)-2(y-1)+(z-1)=0$, i.e. $-2x-2y+z=-3$. Check all three points: $-2-2+1=-3$, $-4-0+1=-3$, $-2-4+3=-3$. $\checkmark$

**Solution 1.11.** By Theorem 1.17(1) with $t=t^*$, $\mathbf{w}\cdot\mathbf{a}=0$, and $\mathbf{w}=\mathbf{b}-\mathbf{p}$ where $\mathbf{p}\perp\mathbf{w}$. Then
$$\mathbf{w}\cdot\mathbf{b}=\mathbf{w}\cdot(\mathbf{p}+\mathbf{w})=\mathbf{w}\cdot\mathbf{p}+\|\mathbf{w}\|^2=\|\mathbf{w}\|^2.$$
Geometrically, in the right triangle with hypotenuse $\mathbf{b}$ and legs $\mathbf{p},\mathbf{w}$, the angle at $\mathbf{b}$ satisfies $\cos\angle(\mathbf{w},\mathbf{b})=\|\mathbf{w}\|/\|\mathbf{b}\|$, which is equivalent to this identity.

**Solution 1.12.** Expand both norms:
$$\|\mathbf{u}+\mathbf{v}\|^2=\|\mathbf{u}\|^2+2\mathbf{u}\cdot\mathbf{v}+\|\mathbf{v}\|^2,$$
$$\|\mathbf{u}-\mathbf{v}\|^2=\|\mathbf{u}\|^2-2\mathbf{u}\cdot\mathbf{v}+\|\mathbf{v}\|^2.$$
Adding cancels the cross terms and gives $2\|\mathbf{u}\|^2+2\|\mathbf{v}\|^2$.

---

## Chapter 1 recap

- A vector in $\mathbb{R}^n$ is a column of $n$ real numbers; vectors add and scale coordinatewise.
- $\mathbf{u}\cdot\mathbf{v}=\sum_i u_iv_i$ is a scalar; $\|\mathbf{x}\|=\sqrt{\mathbf{x}\cdot\mathbf{x}}$; $d(\mathbf{u},\mathbf{v})=\|\mathbf{u}-\mathbf{v}\|$.
- **Cauchy–Schwarz:** $|\mathbf{u}\cdot\mathbf{v}|\le\|\mathbf{u}\|\|\mathbf{v}\|$, with equality iff the vectors are parallel.
- Angle: $\cos\theta=\frac{\mathbf{u}\cdot\mathbf{v}}{\|\mathbf{u}\|\|\mathbf{v}\|}$. Orthogonal means $\mathbf{u}\cdot\mathbf{v}=0$.
- **Projection:** $\operatorname{proj}_{\mathbf{a}}(\mathbf{b})=\frac{\mathbf{a}\cdot\mathbf{b}}{\mathbf{a}\cdot\mathbf{a}}\mathbf{a}$; the residual $\mathbf{b}-\operatorname{proj}$ is orthogonal to $\mathbf{a}$ and $t^*\mathbf{a}$ is the closest point on the line.
- Lines: $\mathbf{p}+t\mathbf{d}$; hyperplanes: $\mathbf{n}\cdot(\mathbf{x}-\mathbf{p})=0$.

**Next:** Chapter 2 takes the rules you just verified for $\mathbb{R}^n$ and asks what they really define — vector spaces — then builds basis, dimension, rank, and the Gram–Schmidt procedure from them.
