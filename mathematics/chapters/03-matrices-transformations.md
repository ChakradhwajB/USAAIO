# Chapter 3 — Matrices, Multiplication, and Transformations

**What this chapter is for.** A matrix is a rectangular block of numbers, but it is much more than a spreadsheet: it is a **machine that turns vectors into vectors**, and matrix multiplication is **composition of machines**. By the end of this chapter you will be able to multiply matrices three different ways, explain every rule of matrix algebra, recognize rotations, scalings, shears, reflections, projections, and **affine transformations**, and chain them with homogeneous coordinates.

**What you need from earlier chapters.** Chapter 1 (vectors, dot product) and Chapter 2 (linear combinations, span, nullspace, column space, dimension). Nothing about matrices beyond Definition 2.27 is assumed.

> **Interactive demo.** Keep [`visuals/matrix-vector.html`](../visuals/matrix-vector.html) and [`visuals/matrix-multiplication.html`](../visuals/matrix-multiplication.html) open while reading Sections 3.1 and 3.2, and [`visuals/linear-transformation.html`](../visuals/linear-transformation.html) open for Section 3.4.

---

## 3.1 Matrices and matrix–vector multiplication

> **Definition 3.1 (Matrix).** An $m\times n$ **matrix** is an array of numbers with $m$ rows and $n$ columns:
> $$A=\begin{bmatrix}a_{11}&a_{12}&\cdots&a_{1n}\\ a_{21}&a_{22}&\cdots&a_{2n}\\ \vdots&\vdots&\ddots&\vdots\\ a_{m1}&a_{m2}&\cdots&a_{mn}\end{bmatrix}.$$
> The entry in row $i$, column $j$ is written $a_{ij}$ (or $A_{ij}$). The matrix is **square** if $m=n$. The set of all $m\times n$ real matrices is written $\mathbb{R}^{m\times n}$.

**Column and row views.** The $j$-th **column** of $A$ is the vector $\mathbf{a}_j=(a_{1j},\dots,a_{mj})^\top\in\mathbb{R}^m$. The $i$-th **row**, written as a row vector, is $(a_{i1},\dots,a_{in})$.

> **Definition 3.2 (Matrix–vector product: row view).** For $A\in\mathbb{R}^{m\times n}$ and $\mathbf{x}\in\mathbb{R}^n$, the product $A\mathbf{x}\in\mathbb{R}^m$ is the vector whose $i$-th entry is the dot product of row $i$ of $A$ with $\mathbf{x}$:
> $$(A\mathbf{x})_i=\sum_{j=1}^{n}a_{ij}x_j.$$

**Example 3.3.** Let
$$A=\begin{bmatrix}2&1&0\\-1&3&2\end{bmatrix},\qquad \mathbf{x}=\begin{bmatrix}4\\-1\\2\end{bmatrix}.$$
Then
$$A\mathbf{x}=\begin{bmatrix}2(4)+1(-1)+0(2)\\ -1(4)+3(-1)+2(2)\end{bmatrix}=\begin{bmatrix}8-1+0\\-4-3+4\end{bmatrix}=\begin{bmatrix}7\\-3\end{bmatrix}.$$

```
Row 1:   2    1    0        [ 4 ]     2·4 + 1·(-1) + 0·2 =  7
        ------- · · ·        [ -1 ]  =  --------------------
Row 2:  -1    3    2        [ 2 ]    -1·4 + 3·(-1) + 2·2 = -3
```

**The same product: column view.** By (2.1) from Chapter 2,

$$A\mathbf{x}=x_1\mathbf{a}_1+x_2\mathbf{a}_2+\cdots+x_n\mathbf{a}_n. \tag{3.1}$$

For Example 3.3,
$$A\mathbf{x}=4\begin{bmatrix}2\\-1\end{bmatrix}+(-1)\begin{bmatrix}1\\3\end{bmatrix}+2\begin{bmatrix}0\\2\end{bmatrix}
=\begin{bmatrix}8\\-4\end{bmatrix}+\begin{bmatrix}-1\\-3\end{bmatrix}+\begin{bmatrix}0\\4\end{bmatrix}=\begin{bmatrix}7\\-3\end{bmatrix}. \quad\checkmark$$

**Two views, two messages.**

| View | Computation | What it tells you |
|---|---|---|
| **Row view** | $(A\mathbf{x})_i=\text{row}_i\cdot\mathbf{x}$ | each output coordinate is a weighted sum of the inputs |
| **Column view** | $A\mathbf{x}=\sum_j x_j\mathbf{a}_j$ | the output is a combination of the columns of $A$; the input entries say *how much* of each column |

The **column view** is the one used in machine learning: a neural network layer $A\mathbf{x}$ is a combination of learned feature directions $\mathbf{a}_j$.

**Shapes.** If $A$ is $m\times n$ and $\mathbf{x}$ is $n\times 1$, the product $A\mathbf{x}$ is $m\times 1$. The number of columns of $A$ must equal the number of entries of $\mathbf{x}$; the number of rows of $A$ becomes the length of the output.

> **Definition 3.4 (Identity matrix).** The $n\times n$ **identity matrix** is
> $$I_n=\begin{bmatrix}1&0&\cdots&0\\0&1&\cdots&0\\ \vdots&\vdots&\ddots&\vdots\\0&0&\cdots&1\end{bmatrix}.$$
> For every $\mathbf{x}\in\mathbb{R}^n$, $I_n\mathbf{x}=\mathbf{x}$: each row picks off one coordinate.

---

## 3.2 Matrix–matrix multiplication

Matrices can be multiplied when the columns of the first match the rows of the second.

> **Definition 3.5 (Matrix product).** Let $A\in\mathbb{R}^{m\times n}$ and $B\in\mathbb{R}^{n\times p}$. Their product $AB$ is the $m\times p$ matrix with entries
> $$(AB)_{ij}=\sum_{k=1}^{n}a_{ik}b_{kj}.$$
> **Shape rule:** $(m\times \underline{n})\cdot(\underline{n}\times p)=(m\times p)$. The inner numbers must match; the output has the outer numbers.

### The row-by-column picture, step by step

Let us multiply
$$A=\begin{bmatrix}2&1&0\\-1&3&2\end{bmatrix}\quad(2\times3),\qquad
B=\begin{bmatrix}1&4\\3&-2\\2&1\end{bmatrix}\quad(3\times2).$$
The product $C=AB$ is $2\times2$. Each entry $C_{ij}$ is a dot product of **row $i$ of $A$** with **column $j$ of $B$**:

```
                 B
               col1  col2
              [ 1    4  ]
              [ 3   -2  ]
              [ 2    1  ]
row 1 of A  [ 2  1  0 ]   C11 = (2)(1)+(1)(3)+(0)(2) = 5
            [-1  3  2 ]   C12 = (2)(4)+(1)(-2)+(0)(1) = 6
                          C21 = (-1)(1)+(3)(3)+(2)(2) = 12
                          C22 = (-1)(4)+(3)(-2)+(2)(1) = -8
```

So
$$C=\begin{bmatrix}5&6\\12&-8\end{bmatrix}.$$

**One entry under the microscope: $C_{12}$.**

```
Row 1 of A:      2     1     0
                 ×     ×     ×
Column 2 of B:   4    -2     1
                 ↓     ↓     ↓
Products:        8    -2     0     -----> add: 8 + (-2) + 0 = 6 = C(1,2)
```

**One entry under the microscope: $C_{21}$.**

```
Row 2 of A:     -1     3     2
                 ×     ×     ×
Column 1 of B:   1     3     2
                 ↓     ↓     ↓
Products:       -1     9     4     -----> add: -1 + 9 + 4 = 12 = C(2,1)
```

**The full result grid** (outer labels are rows of $A$ and columns of $B$):

```
                 col 1 of B      col 2 of B
                  (1,3,2)         (4,-2,1)
row 1 of A (2,1,0)   5               6
row 2 of A (-1,3,2) 12              -8
```

> **Interactive demo.** Open [`visuals/matrix-multiplication.html`](../visuals/matrix-multiplication.html) to animate this row-and-column highlighting, edit the entries, and watch every $C_{ij}$ fill in.

### Three ways to see $AB$ (all proved)

Let $A\in\mathbb{R}^{m\times n}$, $B\in\mathbb{R}^{n\times p}$, with columns $\mathbf{b}_1,\dots,\mathbf{b}_p$.

**View 1 — Column by column: each column of $AB$ is $A$ times that column of $B$.**
$$(AB)\mathbf{e}_j=A(B\mathbf{e}_j)=A\mathbf{b}_j,\quad\text{so the }j\text{-th column of }AB\text{ is }A\mathbf{b}_j.$$
*Proof:* the $i$-th entry of the $j$-th column of $AB$ is $(AB)_{ij}=\sum_k a_{ik}b_{kj}$, which is the $i$-th entry of $A\mathbf{b}_j$. $\square$

**View 2 — Row by row: each row of $AB$ is a combination of the rows of $B$.** If $\mathbf{r}_i$ is row $i$ of $A$, then row $i$ of $AB$ is $\sum_{k=1}^n a_{ik}\,(\text{row }k\text{ of }B)$. *Proof:* its $j$-th entry is $\sum_k a_{ik}b_{kj}$, the same sum. $\square$

**View 3 — Sum of outer products:**
$$AB=\sum_{k=1}^{n}\mathbf{a}_k\mathbf{b}^{(k)},$$
where $\mathbf{a}_k$ is column $k$ of $A$ ($m\times1$) and $\mathbf{b}^{(k)}$ is row $k$ of $B$ ($1\times p$), and $\mathbf{a}_k\mathbf{b}^{(k)}$ is the $m\times p$ **outer product** with entries $a_{ik}b_{kj}$.

*Proof:* the $i,j$ entry of the sum is $\sum_k a_{ik}b_{kj}=(AB)_{ij}$. $\square$

**Visual check of View 3 for our example:**
$$
\underbrace{\begin{bmatrix}2\\-1\end{bmatrix}\begin{bmatrix}1&4\end{bmatrix}}_{\begin{bmatrix}2&8\\-1&-4\end{bmatrix}}
+\underbrace{\begin{bmatrix}1\\3\end{bmatrix}\begin{bmatrix}3&-2\end{bmatrix}}_{\begin{bmatrix}3&-2\\9&-6\end{bmatrix}}
+\underbrace{\begin{bmatrix}0\\2\end{bmatrix}\begin{bmatrix}2&1\end{bmatrix}}_{\begin{bmatrix}0&0\\4&2\end{bmatrix}}
=\begin{bmatrix}5&6\\12&-8\end{bmatrix}. \quad\checkmark
$$
Add the entries: top-left $2+3+0=5$, top-right $8-2+0=6$, bottom-left $-1+9+4=12$, bottom-right $-4-6+2=-8$.

### Why matrices multiply this way: composition

Matrix multiplication is defined by row–column dot products because that is exactly what **composition of linear maps** requires (Theorem 3.20). If you first apply $B$ to $\mathbf{x}$ and then apply $A$, you get $A(B\mathbf{x})=(AB)\mathbf{x}$. The next chapter uses this constantly, and backpropagation in deep learning is nothing but a long chain of such compositions.

**Worked example 3.6 (non-square shapes).** Let $A=\begin{bmatrix}1&2\\0&1\end{bmatrix}$ and $B=\begin{bmatrix}1&0&1\\2&-1&0\end{bmatrix}$. Then $A$ is $2\times2$, $B$ is $2\times3$, so $AB$ is $2\times3$:

$$AB=\begin{bmatrix}1\cdot1+2\cdot2 & 1\cdot0+2(-1) & 1\cdot1+2\cdot0\\ 0\cdot1+1\cdot2 & 0\cdot0+1(-1) & 0\cdot1+1\cdot0\end{bmatrix}
=\begin{bmatrix}5&-2&1\\2&-1&0\end{bmatrix}.$$

The reverse product $BA$ is $2\times2$: $BA=\begin{bmatrix}1&2\\2&-1\end{bmatrix}$. Both products exist, but they have different sizes and different entries.

### Properties of matrix multiplication

**Theorem 3.7 (Algebra of matrix multiplication).** For matrices of compatible sizes:

1. **Associative:** $(AB)C=A(BC)$.
2. **Distributive:** $A(B+C)=AB+AC$ and $(A+B)C=AC+BC$.
3. **Identity:** $I_mA=A$ and $AI_n=A$ for $A\in\mathbb{R}^{m\times n}$.
4. **Scalars:** $(cA)B=A(cB)=c(AB)$.
5. **Not commutative in general:** $AB\neq BA$ is possible even for square matrices of the same size.

**Proof.** For (1), let $A$ be $m\times n$, $B$ $n\times p$, $C$ $p\times q$. Both $(AB)C$ and $A(BC)$ are $m\times q$. Their $i,j$ entries are

$$\big((AB)C\big)_{ij}=\sum_{l=1}^{p}\left(\sum_{k=1}^{n}a_{ik}b_{kl}\right)c_{lj}
=\sum_{k=1}^{n}\sum_{l=1}^{p}a_{ik}b_{kl}c_{lj}
=\sum_{k=1}^{n}a_{ik}\left(\sum_{l=1}^{p}b_{kl}c_{lj}\right)=\big(A(BC)\big)_{ij},$$

where the middle step interchanges the finite sums (Chapter 0, Section 0.4). For (2), entry $(i,j)$ of $A(B+C)$ is $\sum_k a_{ik}(b_{kj}+c_{kj})=\sum_k a_{ik}b_{kj}+\sum_k a_{ik}c_{kj}$. Part (3): $(I_mA)_{ij}=\sum_k \delta_{ik}a_{kj}=a_{ij}$, where $\delta_{ik}=1$ if $i=k$ and $0$ otherwise. Part (4) is the same calculation. For (5), take

$$A=\begin{bmatrix}0&1\\0&0\end{bmatrix},\qquad B=\begin{bmatrix}0&0\\1&0\end{bmatrix}.$$
Then $AB=\begin{bmatrix}1&0\\0&0\end{bmatrix}$ while $BA=\begin{bmatrix}0&0\\0&1\end{bmatrix}$: different. $\square$

**Warning:** because matrices do not commute, familiar algebra like $(A+B)^2=A^2+2AB+B^2$ is **false** in general. The correct expansion is
$$(A+B)^2=A^2+AB+BA+B^2.$$
The binomial theorem (Chapter 0) holds for matrices only when $A$ and $B$ commute ($AB=BA$); for a single matrix $A$, powers are unambiguous: $A^k=\underbrace{A\cdots A}_{k\text{ times}}$ for $k\ge1$, and $A^0=I$.

**Why order matters in plain English.** Applying transformation $B$ then $A$ is not the same as applying $A$ then $B$: "rotate then reflect across the $x$-axis" is not "reflect then rotate". The product $AB$ always means "**$B$ first, then $A$**".

---

## 3.3 Transpose, symmetric matrices, and trace

> **Definition 3.8 (Transpose).** For $A\in\mathbb{R}^{m\times n}$, the **transpose** $A^\top\in\mathbb{R}^{n\times m}$ is obtained by flipping rows and columns:
> $$(A^\top)_{ij}=a_{ji}.$$

For example, $\begin{bmatrix}1&2&3\\4&5&6\end{bmatrix}^\top=\begin{bmatrix}1&4\\2&5\\3&6\end{bmatrix}$.

**Theorem 3.9 (Transpose rules).** For matrices of compatible sizes and $c\in\mathbb{R}$:

1. $(A^\top)^\top=A$;
2. $(A+B)^\top=A^\top+B^\top$;
3. $(cA)^\top=cA^\top$;
4. $(AB)^\top=B^\top A^\top$ (reverse the order!);
5. $\mathbf{x}\cdot\mathbf{y}=\mathbf{x}^\top\mathbf{y}$ for column vectors $\mathbf{x},\mathbf{y}\in\mathbb{R}^n$; more generally $(A\mathbf{x})\cdot\mathbf{y}=\mathbf{x}\cdot(A^\top\mathbf{y})$.

**Proof.** (1)–(3) are immediate from $(A^\top)_{ij}=a_{ji}$. For (4), let $A$ be $m\times n$ and $B$ $n\times p$. Both sides are $p\times m$; the $i,j$ entry of $(AB)^\top$ is

$$(AB)_{ji}=\sum_{k=1}^{n}a_{jk}b_{ki}=\sum_{k=1}^{n}(B^\top)_{ik}(A^\top)_{kj}=\big(B^\top A^\top\big)_{ij}.$$

For (5), $(A\mathbf{x})\cdot\mathbf{y}=\sum_i\left(\sum_j a_{ij}x_j\right)y_i=\sum_{j,i}x_j a_{ij}y_i=\sum_j x_j\left(\sum_i a_{ij}y_i\right)=\sum_j x_j(A^\top\mathbf{y})_j=\mathbf{x}\cdot(A^\top\mathbf{y})$. $\square$

> **Definition 3.10 (Symmetric and skew-symmetric).** A square matrix $A$ is **symmetric** if $A^\top=A$, and **skew-symmetric** if $A^\top=-A$.

For example, $\begin{bmatrix}2&1\\1&3\end{bmatrix}$ is symmetric; $\begin{bmatrix}0&2\\-2&0\end{bmatrix}$ is skew-symmetric. The diagonal entries of a skew-symmetric matrix are $0$: $a_{ii}=-a_{ii}$ gives $2a_{ii}=0$, so $a_{ii}=0$. Symmetric matrices are the stars of Chapter 5 (the spectral theorem) and Chapter 6 (covariance matrices).

> **Definition 3.11 (Trace).** For a square $n\times n$ matrix $A$, the **trace** is the sum of its diagonal entries:
> $$\operatorname{tr}(A)=\sum_{i=1}^{n}a_{ii}.$$

The trace of $\begin{bmatrix}1&2\\3&4\end{bmatrix}$ is $1+4=5$.

**Theorem 3.12 (Trace rules).** Whenever the products below are defined:

1. $\operatorname{tr}(A+B)=\operatorname{tr}(A)+\operatorname{tr}(B)$;
2. $\operatorname{tr}(cA)=c\operatorname{tr}(A)$;
3. $\operatorname{tr}(A^\top)=\operatorname{tr}(A)$;
4. $\operatorname{tr}(AB)=\operatorname{tr}(BA)$ for $A\in\mathbb{R}^{m\times n}$, $B\in\mathbb{R}^{n\times m}$;
5. **Cyclic property:** $\operatorname{tr}(ABC)=\operatorname{tr}(BCA)=\operatorname{tr}(CAB)$ for compatible matrices;
6. $\operatorname{tr}(A^\top B)=\sum_{i,j}a_{ij}b_{ij}$ (the Frobenius inner product of $A$ and $B$).

**Proof.** (1)–(3) are immediate. For (4), $AB$ is $m\times m$ and $BA$ is $n\times n$:
$$\operatorname{tr}(AB)=\sum_{i=1}^{m}(AB)_{ii}=\sum_{i=1}^{m}\sum_{k=1}^{n}a_{ik}b_{ki}
=\sum_{k=1}^{n}\sum_{i=1}^{m}b_{ki}a_{ik}=\sum_{k=1}^{n}(BA)_{kk}=\operatorname{tr}(BA).$$
For (5), apply (4) twice: $\operatorname{tr}((AB)C)=\operatorname{tr}(C(AB))=\operatorname{tr}((CA)B)=\operatorname{tr}(B(CA))=\operatorname{tr}(BCA)$; then repeat for $CAB$. For (6), $\operatorname{tr}(A^\top B)=\sum_i\sum_k(A^\top)_{ik}b_{ki}=\sum_i\sum_k a_{ki}b_{ki}=\sum_{k,i}a_{ki}b_{ki}$. $\square$

**Caution:** $\operatorname{tr}(AB)=\operatorname{tr}(BA)$ only lets you rotate whole factors; it is **not** true that $\operatorname{tr}(ABC)=\operatorname{tr}(ACB)$ in general. For example, with $A=\begin{bmatrix}1&0\\0&0\end{bmatrix}$, $B=\begin{bmatrix}0&1\\0&0\end{bmatrix}$, $C=\begin{bmatrix}0&0\\1&0\end{bmatrix}$, one computes $ABC=\begin{bmatrix}1&0\\0&0\end{bmatrix}$ (trace $1$) while $ACB=\begin{bmatrix}0&0\\0&0\end{bmatrix}$ (trace $0$).

Trace is used in matrix calculus (Chapter 8) because it turns expressions like $\sum_i \mathbf{x}^\top A^{(i)}\mathbf{x}$ into $\operatorname{tr}\!\left(A\sum_i\mathbf{x}\mathbf{x}^\top\right)$, and in PCA because $\operatorname{tr}(C)$ is total variance.

---

## 3.4 Linear transformations

A matrix acts on vectors. The maps that arise this way have a special property: they respect addition and scaling.

> **Definition 3.13 (Linear transformation).** A function $T:\mathbb{R}^n\to\mathbb{R}^m$ is **linear** if for all $\mathbf{u},\mathbf{v}\in\mathbb{R}^n$ and all $c\in\mathbb{R}$:
> $$T(\mathbf{u}+\mathbf{v})=T(\mathbf{u})+T(\mathbf{v}),\qquad T(c\mathbf{v})=cT(\mathbf{v}).$$
> Equivalently, $T(c\mathbf{u}+d\mathbf{v})=cT(\mathbf{u})+dT(\mathbf{v})$ for all scalars $c,d$.

**First consequences.** $T(\mathbf{0})=\mathbf{0}$: using $T(\mathbf{0})=T(0\cdot\mathbf{0})=0\cdot T(\mathbf{0})=\mathbf{0}$. More generally, $T\left(\sum_i c_i\mathbf{v}_i\right)=\sum_i c_iT(\mathbf{v}_i)$: a linear map is completely determined by where it sends a set of vectors whose span is the whole space.

**Examples of linear maps.**

| Map | Formula | Comment |
|---|---|---|
| Zero map | $T(\mathbf{x})=\mathbf{0}$ | matrix $0$ |
| Identity | $T(\mathbf{x})=\mathbf{x}$ | matrix $I_n$ |
| Scaling | $T(\mathbf{x})=c\mathbf{x}$ | matrix $cI_n$ |
| Rotation by $\theta$ in $\mathbb{R}^2$ | $R_\theta\mathbf{x}$ | matrix below |
| Shear | $S_k(x,y)=(x+ky,y)$ | matrix $\begin{bmatrix}1&k\\0&1\end{bmatrix}$ |
| Reflection across $x$-axis | $(x,y)\mapsto(x,-y)$ | matrix $\begin{bmatrix}1&0\\0&-1\end{bmatrix}$ |
| Projection onto $x$-axis | $(x,y)\mapsto(x,0)$ | matrix $\begin{bmatrix}1&0\\0&0\end{bmatrix}$ |
| Translation | $T(\mathbf{x})=\mathbf{x}+\mathbf{b}$, $\mathbf{b}\neq\mathbf{0}$ | **not linear** (affine; Section 3.5) |

Check translation is not linear: a linear map must send $\mathbf{0}$ to $\mathbf{0}$, but $T(\mathbf{0})=\mathbf{b}\neq\mathbf{0}$.

**Theorem 3.14 (Every linear map is a matrix, and every matrix is a linear map).** Let $T:\mathbb{R}^n\to\mathbb{R}^m$ be linear. Let $\mathbf{a}_j=T(\mathbf{e}_j)\in\mathbb{R}^m$ for $j=1,\dots,n$, and form the $m\times n$ matrix
$$A=\begin{bmatrix}\mathbf{a}_1&\mathbf{a}_2&\cdots&\mathbf{a}_n\end{bmatrix}.$$
Then $T(\mathbf{x})=A\mathbf{x}$ for every $\mathbf{x}\in\mathbb{R}^n$. Conversely, every matrix $A\in\mathbb{R}^{m\times n}$ defines a linear map $\mathbf{x}\mapsto A\mathbf{x}$. Moreover, the matrix $A$ is **unique**: if $A\mathbf{x}=B\mathbf{x}$ for all $\mathbf{x}$, then $A=B$.

**Proof.** Write $\mathbf{x}=\sum_j x_j\mathbf{e}_j$. By linearity and (3.1),
$$T(\mathbf{x})=\sum_{j=1}^n x_jT(\mathbf{e}_j)=\sum_{j=1}^n x_j\mathbf{a}_j=A\mathbf{x}.$$
Conversely, for any $A$, $A(\mathbf{u}+\mathbf{v})=\sum_j(u_j+v_j)\mathbf{a}_j=\sum_j u_j\mathbf{a}_j+\sum_j v_j\mathbf{a}_j=A\mathbf{u}+A\mathbf{v}$, and similarly $A(c\mathbf{u})=cA\mathbf{u}$. For uniqueness, take $\mathbf{x}=\mathbf{e}_j$: $A\mathbf{e}_j$ is column $j$ of $A$, equal to $B\mathbf{e}_j$, column $j$ of $B$; hence all columns agree. $\square$

**Plain English.** The $j$-th column of the matrix $A$ is literally where the basis vector $\mathbf{e}_j$ lands under $T$. To find the matrix of a linear map, see where it sends the standard basis, and put those outputs in the columns.

**Example 3.15 (Rotation matrix).** A counterclockwise rotation by $\theta$ sends $\mathbf{e}_1=(1,0)$ to $(\cos\theta,\sin\theta)=\mathbf{e}_1\cos\theta+\mathbf{e}_2\sin\theta$ and sends $\mathbf{e}_2=(0,1)$ to $(-\sin\theta,\cos\theta)=-\mathbf{e}_1\sin\theta+\mathbf{e}_2\cos\theta$. So its matrix is
$$R_\theta=\begin{bmatrix}\cos\theta&-\sin\theta\\ \sin\theta&\cos\theta\end{bmatrix}.$$
Check that it really rotates an arbitrary vector. Write $(x,y)=(r\cos\phi,r\sin\phi)$. Then
$$R_\theta\begin{bmatrix}x\\y\end{bmatrix}=\begin{bmatrix}x\cos\theta-y\sin\theta\\ x\sin\theta+y\cos\theta\end{bmatrix}
=r\begin{bmatrix}\cos\phi\cos\theta-\sin\phi\sin\theta\\ \sin\phi\cos\theta+\cos\phi\sin\theta\end{bmatrix}
=r\begin{bmatrix}\cos(\phi+\theta)\\ \sin(\phi+\theta)\end{bmatrix},$$
using the addition formulas from Chapter 0. That is the vector of length $r$ at angle $\phi+\theta$: exactly a rotation by $\theta$. $\checkmark$

**Example 3.16 (Shear).** $S_k=\begin{bmatrix}1&k\\0&1\end{bmatrix}$ maps $\begin{bmatrix}x\\y\end{bmatrix}$ to $\begin{bmatrix}x+ky\\y\end{bmatrix}$. Points on the $x$-axis stay put; points higher up slide sideways by $ky$. A unit square whose corners are $(0,0),(1,0),(1,1),(0,1)$ becomes a parallelogram with corners $(0,0),(1,0),(1+k,1),(k,1)$.

```
 before shear               after shear (k = 1)
 y                          y
 |  +----+                  |     +----+
 |  |    |                  |    /    /
 |  +----+------ x          |   +----+-------- x
 +                          +
```

**Theorem 3.17 (Composition is matrix multiplication).** Let $T:\mathbb{R}^n\to\mathbb{R}^p$ have matrix $M_T$ and let $S:\mathbb{R}^p\to\mathbb{R}^m$ have matrix $M_S$. Then the composition $S\circ T$ (first $T$, then $S$) is linear and has matrix $M_SM_T$:
$$(S\circ T)(\mathbf{x})=S(T(\mathbf{x}))=M_S(M_T\mathbf{x})=(M_SM_T)\mathbf{x}.$$
In particular, applying $T$ then $S$ is represented by the product with $S$ on the **left**.

**Proof.** By definition of the matrices and associativity of matrix multiplication (Theorem 3.7(1)),
$$(S\circ T)(\mathbf{x})=M_S(M_T\mathbf{x})=(M_SM_T)\mathbf{x}.$$
The right side is a matrix times $\mathbf{x}$, hence linear by Theorem 3.14. $\square$

**Example 3.18 (Order matters, visually).** Let $R$ be rotation by $90^\circ$: $R=\begin{bmatrix}0&-1\\1&0\end{bmatrix}$, and let $F$ be reflection across the $x$-axis: $F=\begin{bmatrix}1&0\\0&-1\end{bmatrix}$. Then
$$RF=\begin{bmatrix}0&1\\1&0\end{bmatrix}\quad(\text{reflect, then rotate}),\qquad
FR=\begin{bmatrix}0&-1\\-1&0\end{bmatrix}\quad(\text{rotate, then reflect}).$$
Take the vector $(1,2)$: $RF(1,2)=(2,1)$ while $FR(1,2)=(-2,-1)$. Different results. $\checkmark$

**Four geometric questions a $2\times2$ matrix answers.** For $A=\begin{bmatrix}\mathbf{a}_1&\mathbf{a}_2\end{bmatrix}$:

```
       A e2 = a2 (second column)
         ^
         |
         +-------> A e1 = a1 (first column)
```

- Where does the square spanned by $\mathbf{e}_1,\mathbf{e}_2$ go? To the parallelogram spanned by $\mathbf{a}_1,\mathbf{a}_2$.
- What happens to grid lines? They stay straight and evenly spaced (linearity), possibly rotated and sheared.
- Does the map collapse the plane? Exactly when $\mathbf{a}_1,\mathbf{a}_2$ are dependent (Chapter 4: determinant $0$).
- Does it preserve area? The **determinant** $\det A$ scales areas, with sign for orientation (Chapter 4).

> **Interactive demo.** In [`visuals/linear-transformation.html`](../visuals/linear-transformation.html), drag the input vector and edit $A$; the transformed grid, the columns $\mathbf{a}_1,\mathbf{a}_2$, and the signed area are drawn live.

---

## 3.5 Affine transformations

Translations are not linear, but they are too useful to abandon. Adding a translation to a linear map gives the next most important class of transformations in ML and computer graphics.

> **Definition 3.19 (Affine transformation).** A map $T:\mathbb{R}^n\to\mathbb{R}^m$ is **affine** if it has the form
> $$T(\mathbf{x})=A\mathbf{x}+\mathbf{b}$$
> for some matrix $A\in\mathbb{R}^{m\times n}$ and some vector $\mathbf{b}\in\mathbb{R}^m$. The linear map $\mathbf{x}\mapsto A\mathbf{x}$ is its **linear part**, and $\mathbf{b}$ is its **translation part**.

An affine map is a linear map followed by a translation. It is linear exactly when $\mathbf{b}=\mathbf{0}$: if $\mathbf{b}=\mathbf{0}$, it is linear; if $T$ is linear, then $\mathbf{b}=T(\mathbf{0})=\mathbf{0}$.

**Examples.**

- **Translation** by $\mathbf{b}$: $T(\mathbf{x})=\mathbf{x}+\mathbf{b}$ ($A=I$).
- **Rotation about a point $\mathbf{c}$ by angle $\theta$:** move $\mathbf{c}$ to the origin, rotate, move back:
  $$T(\mathbf{x})=R_\theta(\mathbf{x}-\mathbf{c})+\mathbf{c}=R_\theta\mathbf{x}+(\mathbf{c}-R_\theta\mathbf{c}).$$
  So it is affine with linear part $R_\theta$ and translation $\mathbf{c}-R_\theta\mathbf{c}$. (If $\mathbf{c}=\mathbf{0}$, it reduces to the linear rotation $R_\theta\mathbf{x}$.)
- **Dilation (scaling) about a center $\mathbf{c}$ by factor $s$:** $T(\mathbf{x})=\mathbf{c}+s(\mathbf{x}-\mathbf{c})=s\mathbf{x}+(1-s)\mathbf{c}$.
- **Standard affine layer in a neural network:** $\mathbf{y}=W\mathbf{x}+\mathbf{b}$.

> **Interactive demo.** The same [`visuals/linear-transformation.html`](../visuals/linear-transformation.html) has a translation control $\mathbf{b}$; switch it on to see the grid shift and the origin move to $\mathbf{b}$.

**Theorem 3.20 (Affine maps preserve affine combinations).** $T(\mathbf{x})=A\mathbf{x}+\mathbf{b}$ is affine if and only if for all $\mathbf{x}_1,\dots,\mathbf{x}_k\in\mathbb{R}^n$ and all scalars $c_1,\dots,c_k$ with $\sum_i c_i=1$,
$$T\!\left(\sum_{i=1}^k c_i\mathbf{x}_i\right)=\sum_{i=1}^k c_iT(\mathbf{x}_i). \tag{3.2}$$

**Proof.** ($\implies$) Using $\sum_i c_i=1$,
$$T\!\left(\sum_i c_i\mathbf{x}_i\right)=A\sum_i c_i\mathbf{x}_i+\mathbf{b}=\sum_i c_iA\mathbf{x}_i+\left(\sum_i c_i\right)\mathbf{b}=\sum_i c_i(A\mathbf{x}_i+\mathbf{b})=\sum_i c_iT(\mathbf{x}_i).$$
($\impliedby$) Assume (3.2) holds for all affine combinations. Put $\mathbf{b}=T(\mathbf{0})$ and define $A(\mathbf{x})=T(\mathbf{x})-\mathbf{b}$. We prove $A$ is linear in two short steps.

*Homogeneity.* Apply (3.2) with weights $c$ and $1-c$ to the points $\mathbf{x}$ and $\mathbf{0}$:
$$T(c\mathbf{x})=cT(\mathbf{x})+(1-c)T(\mathbf{0}).$$
Subtract $\mathbf{b}=T(\mathbf{0})$ from both sides:
$$A(c\mathbf{x})=T(c\mathbf{x})-\mathbf{b}=cT(\mathbf{x})+T(\mathbf{0})-cT(\mathbf{0})-\mathbf{b}=c(T(\mathbf{x})-\mathbf{b})=cA(\mathbf{x}).$$
*Additivity.* Apply (3.2) with weights $\tfrac12,\tfrac12$ to $\mathbf{x}$ and $\mathbf{y}$:
$$T\!\left(\tfrac{\mathbf{x}+\mathbf{y}}2\right)=\tfrac12T(\mathbf{x})+\tfrac12T(\mathbf{y}).$$
Subtract $\mathbf{b}$ and use homogeneity $A\big(\tfrac12(\mathbf{x}+\mathbf{y})\big)=\tfrac12A(\mathbf{x}+\mathbf{y})$ on the left:
$$\tfrac12A(\mathbf{x}+\mathbf{y})=\tfrac12\big(A(\mathbf{x})+A(\mathbf{y})\big).$$
Multiplying by $2$ gives $A(\mathbf{x}+\mathbf{y})=A(\mathbf{x})+A(\mathbf{y})$. So $A$ is linear, and $T(\mathbf{x})=A\mathbf{x}+\mathbf{b}$ is affine. $\square$

**What affine maps preserve and do not preserve.**

| Property | Preserved? | Reason |
|---|---|---|
| Lines map to lines | Yes | $T(\mathbf{p}+t\mathbf{d})=(A\mathbf{p}+\mathbf{b})+t(A\mathbf{d})$ |
| Line segments map to line segments | Yes | $t\in[0,1]$ maps to $t\in[0,1]$ |
| Midpoints and ratios along a line | Yes | (3.2) with weights $1-t,t$ |
| Parallel lines stay parallel | Yes | direction vectors $\mathbf{d}$ map to $A\mathbf{d}$; parallel directions stay parallel |
| The origin stays fixed | **No** (unless $\mathbf{b}=\mathbf{0}$) | $T(\mathbf{0})=\mathbf{b}$ |
| Lengths and angles | Not generally | only when $A$ is orthogonal (Chapter 4) |
| Areas/volumes | Scaled by $|\det A|$ | Chapter 4 |

**Theorem 3.21 (Composition and inverses of affine maps).** Let $T_1(\mathbf{x})=A_1\mathbf{x}+\mathbf{b}_1$ and $T_2(\mathbf{x})=A_2\mathbf{x}+\mathbf{b}_2$ be affine maps with compatible sizes.

1. **Composition is affine:**
   $$(T_2\circ T_1)(\mathbf{x})=(A_2A_1)\mathbf{x}+(A_2\mathbf{b}_1+\mathbf{b}_2).$$
2. If $A$ has an inverse $A^{-1}$ (Chapter 4), then $T(\mathbf{x})=A\mathbf{x}+\mathbf{b}$ is a bijection, and its inverse is affine:
   $$T^{-1}(\mathbf{y})=A^{-1}(\mathbf{y}-\mathbf{b})=A^{-1}\mathbf{y}-A^{-1}\mathbf{b}.$$

**Proof.** (1) $(T_2\circ T_1)(\mathbf{x})=A_2(A_1\mathbf{x}+\mathbf{b}_1)+\mathbf{b}_2=(A_2A_1)\mathbf{x}+(A_2\mathbf{b}_1+\mathbf{b}_2)$. (2) With $S(\mathbf{y})=A^{-1}\mathbf{y}-A^{-1}\mathbf{b}$,
$$(T\circ S)(\mathbf{y})=A(A^{-1}\mathbf{y}-A^{-1}\mathbf{b})+\mathbf{b}=\mathbf{y}-AA^{-1}\mathbf{b}+\mathbf{b}=\mathbf{y},$$
and similarly $(S\circ T)(\mathbf{x})=A^{-1}(A\mathbf{x}+\mathbf{b})-A^{-1}\mathbf{b}=\mathbf{x}$. So $S$ is the inverse of $T$. $\square$

---

## 3.6 Homogeneous coordinates: turning affine maps into linear maps

Composition of affine maps (Theorem 3.21) requires multiplying $2\times2$ matrices and adding vectors. There is a trick that packages both into a single matrix multiplication: add one extra coordinate, fixed at $1$.

> **Definition 3.22 (Homogeneous coordinates).** For $\mathbf{x}\in\mathbb{R}^n$, its **homogeneous coordinate vector** is $\tilde{\mathbf{x}}=\begin{bmatrix}\mathbf{x}\\1\end{bmatrix}\in\mathbb{R}^{n+1}$. For an affine map $T(\mathbf{x})=A\mathbf{x}+\mathbf{b}$ with $A\in\mathbb{R}^{m\times n}$, define its **augmented matrix**
> $$\tilde A=\left[\begin{array}{c|c}A&\mathbf{b}\\ \hline \mathbf{0}^\top&1\end{array}\right]\in\mathbb{R}^{(m+1)\times(n+1)},$$
> where $\mathbf{0}^\top$ is a row of $n$ zeros.

**Theorem 3.23 (Homogeneous matrix encodes the affine map).** With $\tilde A$ and $\tilde{\mathbf{x}}$ as above,
$$\tilde A\tilde{\mathbf{x}}=\begin{bmatrix}A\mathbf{x}+\mathbf{b}\\1\end{bmatrix}.$$
Moreover, if $T_2\circ T_1$ has affine matrix $(A_2A_1,\ A_2\mathbf{b}_1+\mathbf{b}_2)$, then its augmented matrix is the product
$$\widetilde{T_2\circ T_1}=\tilde A_2\tilde A_1.$$

**Proof.** Multiply blocks (each block entry is a matrix product or sum):
$$\begin{bmatrix}A&\mathbf{b}\\ \mathbf{0}^\top&1\end{bmatrix}\begin{bmatrix}\mathbf{x}\\1\end{bmatrix}=\begin{bmatrix}A\mathbf{x}+\mathbf{b}\cdot1\\ \mathbf{0}^\top\mathbf{x}+1\cdot1\end{bmatrix}=\begin{bmatrix}A\mathbf{x}+\mathbf{b}\\1\end{bmatrix}.$$
For the composition, compute
$$\begin{bmatrix}A_2&\mathbf{b}_2\\ \mathbf{0}^\top&1\end{bmatrix}\begin{bmatrix}A_1&\mathbf{b}_1\\ \mathbf{0}^\top&1\end{bmatrix}
=\begin{bmatrix}A_2A_1&A_2\mathbf{b}_1+\mathbf{b}_2\\ \mathbf{0}^\top&1\end{bmatrix},$$
which is exactly the augmented matrix of $T_2\circ T_1$ by Theorem 3.21(1). $\square$

**Worked example 3.24 (Rotate about a point).** Rotate the plane by $90^\circ$ about the point $\mathbf{c}=(2,1)$. With $R=\begin{bmatrix}0&-1\\1&0\end{bmatrix}$, the affine map is
$$T(\mathbf{x})=R(\mathbf{x}-\mathbf{c})+\mathbf{c}=R\mathbf{x}+(\mathbf{c}-R\mathbf{c}).$$
Compute $R\mathbf{c}=\begin{bmatrix}-1\\2\end{bmatrix}$, so $\mathbf{c}-R\mathbf{c}=\begin{bmatrix}3\\-1\end{bmatrix}$ and $T(x,y)=(-y+3,\ x-1)$. As a homogeneous matrix,
$$\tilde T=\begin{bmatrix}0&-1&3\\1&0&-1\\0&0&1\end{bmatrix}.$$
Check on the center: $\tilde T\begin{bmatrix}2\\1\\1\end{bmatrix}=\begin{bmatrix}0-1+3\\2+0-1\\1\end{bmatrix}=\begin{bmatrix}2\\1\\1\end{bmatrix}$ (the center stays fixed). Check on $(2,2)$: it should move to $(1,1)$ (rotate the vector $(0,1)$ to $(-1,0)$); the formula gives $(-2+3,\ 2-1)=(1,1)$. $\checkmark$

**Why homogeneous coordinates matter.** In computer graphics, robotics, and computer vision, a whole pipeline of rotations, translations, scalings, and shears is stored as a single product of $(n+1)\times(n+1)$ matrices. In ML, the affine layer $\mathbf{y}=W\mathbf{x}+\mathbf{b}$ becomes a linear map $\begin{bmatrix}W&\mathbf{b}\\ \mathbf{0}^\top&1\end{bmatrix}$ on augmented vectors, which is why you will sometimes see biases absorbed into weights by appending a constant $1$ to the input.

**Affine combination and convex combination.** A linear combination $\sum c_i\mathbf{x}_i$ with $\sum c_i=1$ is called an **affine combination**; if additionally every $c_i\ge0$ it is a **convex combination**. Affine maps preserve affine combinations (Theorem 3.20); convex combinations take values on line segments and are the subject of Chapter 12. A set closed under convex combinations is a **convex set**.

---

## 3.7 Common mistakes

1. **Multiplying matrices entrywise.** $\begin{bmatrix}1&2\\3&4\end{bmatrix}\begin{bmatrix}1&0\\0&1\end{bmatrix}$ is not $\begin{bmatrix}1&0\\0&4\end{bmatrix}$; do the row-by-column dot products.
2. **Mismatching shapes.** $AB$ requires columns of $A$ = rows of $B$. If $A$ is $2\times3$ and $B$ is $2\times3$, $AB$ is undefined ($BA$ is $3\times3$).
3. **Reversing the order in $(AB)^\top$.** It is $B^\top A^\top$, not $A^\top B^\top$.
4. **Assuming $AB=BA$.** Even square matrices rarely commute.
5. **Calling every map with a matrix "linear" when a bias is present.** $A\mathbf{x}+\mathbf{b}$ is affine; it is linear only if $\mathbf{b}=\mathbf{0}$.
6. **Thinking columns of a matrix are its rows.** Column $j$ is where $\mathbf{e}_j$ goes. Writing the matrix of a transformation with rows instead of columns transposes your answer.
7. **Confusing the direction of composition.** The matrix for "first $B$, then $A$" is $AB$, with $A$ on the left.
8. **Forgetting the extra homogenous coordinate.** An affine map on $\mathbb{R}^n$ is represented by an $(n+1)\times(n+1)$ matrix acting on $(\mathbf{x},1)$. Forgetting the trailing $1$ gives the wrong result.
9. **Treating $\operatorname{tr}(AB)=\operatorname{tr}(BA)$ as full commutativity.** It only allows cyclic rotation of all factors, not swapping two adjacent factors.

---

## 3.8 Check yourself

**Problem 3.1.** Let $A=\begin{bmatrix}1&2\\3&4\end{bmatrix}$ and $\mathbf{x}=\begin{bmatrix}5\\-1\end{bmatrix}$. Compute $A\mathbf{x}$ using both the row view and the column view.

**Problem 3.2.** Multiply using row-by-column dot products:
$$\begin{bmatrix}1&-1&2\\0&3&1\end{bmatrix}\begin{bmatrix}2&0\\1&1\\-1&4\end{bmatrix}.$$

**Problem 3.3.** Compute the same product as a sum of three outer products. Verify that every entry matches Problem 3.2.

**Problem 3.4.** Let $A=\begin{bmatrix}2&1\\0&3\end{bmatrix}$ and $B=\begin{bmatrix}1&-1\\2&0\end{bmatrix}$. Compute $AB$ and $BA$. Are they equal?

**Problem 3.5.** Show that $(A+B)^2=A^2+AB+BA+B^2$ for any two $n\times n$ matrices.

**Problem 3.6.** Let $A=\begin{bmatrix}1&2\\3&4\end{bmatrix}$ and $B=\begin{bmatrix}0&1\\1&0\end{bmatrix}$. Verify $(AB)^\top=B^\top A^\top$ and that $\operatorname{tr}(AB)=\operatorname{tr}(BA)$.

**Problem 3.7.** Find the matrix of the linear map $T:\mathbb{R}^2\to\mathbb{R}^2$ given by $T(x,y)=(3x-y,\ x+2y)$. Then compute $T(1,2)$ two ways.

**Problem 3.8.** Find the matrix of reflection across the line $y=x$. Verify $F^2=I$.

**Problem 3.9.** Write the affine map $T(x,y)=(2x-y+1,\ x+3y-2)$ as a $3\times3$ homogeneous matrix. Use it to compute $T(1,1)$.

**Problem 3.10.** Find the affine map that rotates by $180^\circ$ about the point $(1,-1)$, in the form $A\mathbf{x}+\mathbf{b}$ and as a $3\times3$ matrix.

**Problem 3.11.** Compose the affine maps $T_1(x,y)=(x+1,\ y)$ (translation) and $T_2(x,y)=(y,\ x)$ (reflection across $y=x$). Compute $T_2\circ T_1$ and $T_1\circ T_2$; are they the same?

**Problem 3.12.** Prove that an affine map $T(\mathbf{x})=A\mathbf{x}+\mathbf{b}$ maps the line segment from $\mathbf{p}$ to $\mathbf{q}$ onto the line segment from $T(\mathbf{p})$ to $T(\mathbf{q})$.

---

### Solutions

**Solution 3.1.** Row view: $A\mathbf{x}=\begin{bmatrix}1\cdot5+2(-1)\\3\cdot5+4(-1)\end{bmatrix}=\begin{bmatrix}3\\11\end{bmatrix}$. Column view: $5\begin{bmatrix}1\\3\end{bmatrix}-1\begin{bmatrix}2\\4\end{bmatrix}=\begin{bmatrix}5\\15\end{bmatrix}-\begin{bmatrix}2\\4\end{bmatrix}=\begin{bmatrix}3\\11\end{bmatrix}$. $\checkmark$

**Solution 3.2.** Let $C=AB$. Row 1 of $A$ is $(1,-1,2)$, row 2 is $(0,3,1)$. Columns of $B$: $(2,1,-1)^\top$ and $(0,1,4)^\top$.
$$C_{11}=1(2)+(-1)(1)+2(-1)=-1,\quad C_{12}=1(0)+(-1)(1)+2(4)=7,$$
$$C_{21}=0(2)+3(1)+1(-1)=2,\quad C_{22}=0(0)+3(1)+1(4)=7.$$
So $C=\begin{bmatrix}-1&7\\2&7\end{bmatrix}$.

**Solution 3.3.** Columns of $A$ times rows of $B$:
$$\begin{bmatrix}1\\0\end{bmatrix}\begin{bmatrix}2&0\end{bmatrix}=\begin{bmatrix}2&0\\0&0\end{bmatrix},\quad
\begin{bmatrix}-1\\3\end{bmatrix}\begin{bmatrix}1&1\end{bmatrix}=\begin{bmatrix}-1&-1\\3&3\end{bmatrix},\quad
\begin{bmatrix}2\\1\end{bmatrix}\begin{bmatrix}-1&4\end{bmatrix}=\begin{bmatrix}-2&8\\-1&4\end{bmatrix}.$$
Sum: $\begin{bmatrix}2-1-2&0-1+8\\0+3-1&0+3+4\end{bmatrix}=\begin{bmatrix}-1&7\\2&7\end{bmatrix}$. $\checkmark$

**Solution 3.4.** $AB=\begin{bmatrix}2(1)+1(2)&2(-1)+1(0)\\0(1)+3(2)&0(-1)+3(0)\end{bmatrix}=\begin{bmatrix}4&-2\\6&0\end{bmatrix}$. $BA=\begin{bmatrix}1(2)+(-1)(0)&1(1)+(-1)(3)\\2(2)+0(0)&2(1)+0(3)\end{bmatrix}=\begin{bmatrix}2&-2\\4&2\end{bmatrix}$. Not equal.

**Solution 3.5.** $(A+B)^2=(A+B)(A+B)=A(A+B)+B(A+B)=A^2+AB+BA+B^2$, using the distributive law twice.

**Solution 3.6.** $AB=\begin{bmatrix}2&1\\4&3\end{bmatrix}$, so $(AB)^\top=\begin{bmatrix}2&4\\1&3\end{bmatrix}$. $B^\top A^\top=\begin{bmatrix}0&1\\1&0\end{bmatrix}\begin{bmatrix}1&3\\2&4\end{bmatrix}=\begin{bmatrix}2&4\\1&3\end{bmatrix}$. $\checkmark$ Traces: $\operatorname{tr}(AB)=2+3=5$; $BA=\begin{bmatrix}3&4\\1&2\end{bmatrix}$ (check: row1 $(0,1)$ of $B$ times $A$: $(3,4)$; row2 $(1,0)$: $(1,2)$), trace $3+2=5$. $\checkmark$

**Solution 3.7.** $T(\mathbf{e}_1)=T(1,0)=(3,1)$, $T(\mathbf{e}_2)=T(0,1)=(-1,2)$, so $A=\begin{bmatrix}3&-1\\1&2\end{bmatrix}$. Then $T(1,2)=A(1,2)^\top=(3-2,\ 1+4)=(1,5)$, which matches the formula directly: $(3\cdot1-2,\ 1+2\cdot2)=(1,5)$. $\checkmark$

**Solution 3.8.** $F(\mathbf{e}_1)=(0,1)=\mathbf{e}_2$, $F(\mathbf{e}_2)=(1,0)=\mathbf{e}_1$, so $F=\begin{bmatrix}0&1\\1&0\end{bmatrix}$. $F^2=\begin{bmatrix}1&0\\0&1\end{bmatrix}=I$.

**Solution 3.9.** $\tilde T=\begin{bmatrix}2&-1&1\\1&3&-2\\0&0&1\end{bmatrix}$. On $(1,1,1)^\top$: first entry $2-1+1=2$, second $1+3-2=2$, third $1$; so $T(1,1)=(2,2)$. Check directly: $(2-1+1,\ 1+3-2)=(2,2)$. $\checkmark$

**Solution 3.10.** A $180^\circ$ rotation has $R=\begin{bmatrix}-1&0\\0&-1\end{bmatrix}=-I$. About $\mathbf{c}=(1,-1)$:
$$T(\mathbf{x})=-(\mathbf{x}-\mathbf{c})+\mathbf{c}=-\mathbf{x}+2\mathbf{c}=-\mathbf{x}+\begin{bmatrix}2\\-2\end{bmatrix}.$$
Homogeneous matrix: $\begin{bmatrix}-1&0&2\\0&-1&-2\\0&0&1\end{bmatrix}$. Check: $T(1,-1)=(1,-1)$. $\checkmark$

**Solution 3.11.** $T_2(T_1(x,y))=T_2(x+1,y)=(y,x+1)$. $T_1(T_2(x,y))=T_1(y,x)=(y+1,x)$. Not the same. (In matrices: $A_2=\begin{bmatrix}0&1\\1&0\end{bmatrix}$, $A_1=I$, $\mathbf{b}_1=(1,0)$, $\mathbf{b}_2=\mathbf{0}$; $A_2\mathbf{b}_1+\mathbf{b}_2=(0,1)\neq(1,0)$.)

**Solution 3.12.** The segment is $\{\mathbf{p}+t(\mathbf{q}-\mathbf{p}):t\in[0,1]\}$. For $t\in[0,1]$,
$$T(\mathbf{p}+t(\mathbf{q}-\mathbf{p}))=A\mathbf{p}+tA(\mathbf{q}-\mathbf{p})+\mathbf{b}=(1-t)(A\mathbf{p}+\mathbf{b})+t(A\mathbf{q}+\mathbf{b})=(1-t)T(\mathbf{p})+tT(\mathbf{q}),$$
which runs exactly over the segment from $T(\mathbf{p})$ (at $t=0$) to $T(\mathbf{q})$ (at $t=1$) as $t$ goes from $0$ to $1$.

---

## Chapter 3 recap

- $(A\mathbf{x})_i=\text{row}_i(A)\cdot\mathbf{x}$; equivalently $A\mathbf{x}=\sum_j x_j\mathbf{a}_j$ (column combination).
- $(AB)_{ij}=\sum_k a_{ik}b_{kj}$; shapes $(m\times n)(n\times p)=(m\times p)$. Three views: columns of $AB$ are $A\mathbf{b}_j$; rows of $AB$ combine rows of $B$; $AB=\sum_k\mathbf{a}_k\mathbf{b}^{(k)}$ (outer products).
- Associative, distributive, $AI=A$; **not commutative**. $(AB)^\top=B^\top A^\top$; $\operatorname{tr}(AB)=\operatorname{tr}(BA)$ and cyclic invariance; $\operatorname{tr}(A^\top B)=\sum_{ij}a_{ij}b_{ij}$.
- **Linear map:** respects addition and scaling; determined by the columns $T(\mathbf{e}_j)$; composition = matrix multiplication.
- **Affine map:** $T(\mathbf{x})=A\mathbf{x}+\mathbf{b}$; preserves lines, segments, parallel lines, and affine combinations; composition and inverse formulas in Theorem 3.21.
- **Homogeneous coordinates:** $\tilde A=\begin{bmatrix}A&\mathbf{b}\\ \mathbf{0}^\top&1\end{bmatrix}$, acting on $\begin{bmatrix}\mathbf{x}\\1\end{bmatrix}$; composition becomes matrix multiplication.

**Next:** Chapter 4 investigates when matrices can be undone (**inverse**), how much they stretch area or volume (**determinant**), and how to solve systems of linear equations completely.
