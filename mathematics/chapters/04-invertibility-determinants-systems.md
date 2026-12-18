# Chapter 4 — Invertibility, Determinants, and Linear Systems

**What this chapter is for.** Three questions about a square matrix $A$ turn out to be the same question:

1. Can we **undo** the map $\mathbf{x}\mapsto A\mathbf{x}$? (Does $A$ have an inverse?)
2. Can we **solve** $A\mathbf{x}=\mathbf{b}$ uniquely for every right-hand side $\mathbf{b}$?
3. Does $A$ **stretch** space without squashing any direction flat? (Is $\det A\neq 0$?)

This chapter answers all three, proves they are equivalent, and gives you the algorithms: Gaussian elimination for systems, Gauss–Jordan for inverses, and determinants for area, volume, and invertibility.

**What you need from earlier chapters.** Chapter 2 (column space, nullspace, rank–nullity, dimension) and Chapter 3 (matrix multiplication, transpose, trace, linear maps).

---

## 4.1 Linear systems and Gaussian elimination

A **linear system** is a list of equations of the form

$$a_{i1}x_1+a_{i2}x_2+\cdots+a_{in}x_n=b_i,\qquad i=1,\dots,m.$$

It is exactly the matrix equation $A\mathbf{x}=\mathbf{b}$, where $A\in\mathbb{R}^{m\times n}$ collects the coefficients, $\mathbf{x}\in\mathbb{R}^n$ is the unknown vector, and $\mathbf{b}\in\mathbb{R}^m$ is the right-hand side. The system is **consistent** if it has at least one solution.

### Elementary row operations

There are three operations on equations that do not change the solution set:

1. **Swap** two equations.
2. **Scale** an equation by a nonzero number.
3. **Add** a multiple of one equation to another.

*Why the solution set is unchanged:* each operation is reversible. A swap is undone by swapping again; scaling by $c\neq0$ is undone by scaling by $1/c$; adding $c$ times equation $i$ to equation $j$ is undone by subtracting $c$ times equation $i$ from the new equation $j$. A solution of the original equations satisfies the new ones, and vice versa. $\square$

Applying these operations to the equations is the same as applying them to the rows of the **augmented matrix**

$$[A\mid\mathbf{b}]=\left[\begin{array}{ccc|c}a_{11}&\cdots&a_{1n}&b_1\\ \vdots&&\vdots&\vdots\\ a_{m1}&\cdots&a_{mn}&b_m\end{array}\right].$$

**Pivot and row echelon form.** The **leading entry** of a row is its leftmost nonzero entry. A matrix is in **row echelon form (REF)** if:

- every row of all zeros lies below every row with a nonzero entry;
- each leading entry is strictly to the right of the leading entry of the row above it.

It is in **reduced row echelon form (RREF)** if in addition:

- every leading entry (called a **pivot**) equals $1$;
- every entry above and below each pivot is $0$.

**Gaussian elimination** is the process of using row operations to bring $[A\mid\mathbf{b}]$ to RREF (or REF followed by back-substitution). The standard recipe is:

1. Find the leftmost column with a nonzero entry. Move a row with a nonzero entry in that column to the top. Scale it so the entry is $1$. This is a pivot.
2. Add multiples of the pivot row to every other row to make all other entries in the pivot column $0$.
3. Repeat on the submatrix below and to the right of the pivot.
4. If a row has a pivot, clean above it too. That gives RREF.

**Worked example 4.1.** Solve the system

$$\begin{cases}x+2y+z=2,\\ 2x+4y+3z=5,\\ 3x+6y+4z=7.\end{cases}$$

**Step 1: write the augmented matrix.**
$$\left[\begin{array}{ccc|c}1&2&1&2\\2&4&3&5\\3&6&4&7\end{array}\right].$$

**Step 2: eliminate below the first pivot (row 1, column 1).**
Row 2 $\leftarrow$ Row 2 $-2$ Row 1: $[2-2,\ 4-4,\ 3-2,\ 5-4]=[0,0,1,1]$.
Row 3 $\leftarrow$ Row 3 $-3$ Row 1: $[3-3,\ 6-6,\ 4-3,\ 7-6]=[0,0,1,1]$.
$$\left[\begin{array}{ccc|c}1&2&1&2\\0&0&1&1\\0&0&1&1\end{array}\right].$$

**Step 3: the next pivot is in column 3, row 2. Eliminate below and above.**
Row 3 $\leftarrow$ Row 3 $-$ Row 2 gives $[0,0,0,0]$. Row 1 $\leftarrow$ Row 1 $-$ Row 2 gives $[1,2,0,1]$.
$$\left[\begin{array}{ccc|c}1&2&0&1\\0&0&1&1\\0&0&0&0\end{array}\right].$$

**Step 4: read off the solution.** The pivot columns are 1 and 3; column 2 has no pivot, so $y$ is a **free variable**. The rows say

$$x+2y=1 \implies x=1-2y,\qquad z=1.$$

So the solution set is

$$\begin{bmatrix}x\\y\\z\end{bmatrix}=\begin{bmatrix}1-2y\\y\\1\end{bmatrix}=\begin{bmatrix}1\\0\\1\end{bmatrix}+y\begin{bmatrix}-2\\1\\0\end{bmatrix},\qquad y\in\mathbb{R}.$$

There are infinitely many solutions, one for each choice of $y$. Check $y=0$: $(1,0,1)$ gives $1+0+1=2$, $2+0+3=5$, $3+0+4=7$. $\checkmark$

**Plain English.** The pivots are the variables the equations **pin down**. The free variables are the directions of freedom: each free variable adds one parameter to the solution set.

### The consistency and uniqueness theorem

**Theorem 4.2 (Solving a linear system from RREF).** Let $[A\mid\mathbf{b}]$ be in RREF. Then:

1. The system $A\mathbf{x}=\mathbf{b}$ is **inconsistent** if and only if some row is $[0\ \cdots\ 0\mid c]$ with $c\neq0$.
2. The system is **consistent** if and only if $\operatorname{rank}(A)=\operatorname{rank}([A\mid\mathbf{b}])$.
3. If consistent, the solution set has $n-r$ free parameters, where $r=\operatorname{rank}(A)$.
4. If consistent, the solution is **unique** if and only if $r=n$ (every column of $A$ is a pivot column).

**Proof.** Row operations do not change the solution set, so we may read the answers from the RREF.

(1) A row $[0\ \cdots\ 0\mid c]$ with $c\neq0$ represents the equation $0=c$, which has no solution. Conversely, if no such row exists, assign arbitrary values to the free variables, set each pivot variable from its pivot row, and you get a solution: the pivot row has a $1$ in its pivot column, zeros in all other pivot columns, and possibly entries in free-variable columns; solving for the pivot variable uses only free variables and the constant. So a solution exists.

(2) The rank of $[A\mid\mathbf{b}]$ exceeds the rank of $A$ exactly when there is a pivot in the last column ($\mathbf{b}$ column), which is exactly a row $[0\ \cdots\ 0\mid c]$ with $c\neq0$. So (2) is equivalent to (1).

(3) Each free variable can be chosen arbitrarily in $\mathbb{R}$, and then the pivot variables are forced. Distinct choices of free variables give distinct solutions (they differ in a free coordinate). The number of free variables is $n-r$, because there are $r$ pivot columns and $n$ columns in total.

(4) There are no free variables exactly when $n-r=0$, i.e. $r=n$; then the solution is unique. $\square$

**Theorem 4.3 (Solution set = particular solution + nullspace).** Suppose $A\mathbf{x}=\mathbf{b}$ is consistent and $\mathbf{x}_p$ is one solution. Then the full solution set is

$$\{\mathbf{x}_p+\mathbf{z}:\mathbf{z}\in\operatorname{null}(A)\}.$$

**Proof.** ($\subseteq$) If $\mathbf{x}$ is any solution, let $\mathbf{z}=\mathbf{x}-\mathbf{x}_p$. Then $A\mathbf{z}=A\mathbf{x}-A\mathbf{x}_p=\mathbf{b}-\mathbf{b}=\mathbf{0}$, so $\mathbf{z}\in\operatorname{null}(A)$ and $\mathbf{x}=\mathbf{x}_p+\mathbf{z}$.

($\supseteq$) If $\mathbf{z}\in\operatorname{null}(A)$, then $A(\mathbf{x}_p+\mathbf{z})=A\mathbf{x}_p+A\mathbf{z}=\mathbf{b}+\mathbf{0}=\mathbf{b}$, so $\mathbf{x}_p+\mathbf{z}$ is a solution. $\square$

In Example 4.1, $\mathbf{x}_p=(1,0,1)^\top$ and the nullspace is $\operatorname{span}\{(-2,1,0)^\top\}$, matching the one free parameter.

---

## 4.2 Matrix inverse

> **Definition 4.4 (Inverse).** A square $n\times n$ matrix $A$ is **invertible** if there exists an $n\times n$ matrix $B$ such that
> $$AB=BA=I_n.$$
> Then $B$ is called the **inverse** of $A$, written $B=A^{-1}$. A matrix that is not invertible is called **singular**.

**Example 4.5.** For $A=\begin{bmatrix}1&2\\3&4\end{bmatrix}$, take $B=\begin{bmatrix}-2&1\\3/2&-1/2\end{bmatrix}$. Check:
$$AB=\begin{bmatrix}1(-2)+2(3/2)&1(1)+2(-1/2)\\3(-2)+4(3/2)&3(1)+4(-1/2)\end{bmatrix}=\begin{bmatrix}1&0\\0&1\end{bmatrix},$$
and $BA=\begin{bmatrix}-2(1)+1(3)&-2(2)+1(4)\\ (3/2)(1)+(-1/2)(3)&(3/2)(2)+(-1/2)(4)\end{bmatrix}=\begin{bmatrix}1&0\\0&1\end{bmatrix}$. $\checkmark$

**Theorem 4.6 (Inverse is unique, and basic rules).**

1. If $A$ has an inverse, it is unique.
2. $(A^{-1})^{-1}=A$.
3. If $A,B$ are invertible, then $AB$ is invertible and $(AB)^{-1}=B^{-1}A^{-1}$.
4. If $A$ is invertible and $c\neq0$, then $(cA)^{-1}=\frac1c A^{-1}$.
5. If $A$ is invertible, then $A^\top$ is invertible and $(A^\top)^{-1}=(A^{-1})^\top$.
6. **2×2 formula:** if $ad-bc\neq0$, then
   $$\begin{bmatrix}a&b\\c&d\end{bmatrix}^{-1}=\frac{1}{ad-bc}\begin{bmatrix}d&-b\\-c&a\end{bmatrix}.$$

**Proof.** (1) Suppose $AB=I$ and $B'A=I$ (or $AB'=I$). The clean argument for two-sided inverses: if $AB=BA=I$ and $AC=CA=I$, then $B=B(AC)=(BA)C=C$. So there is at most one. For one-sided inverses see Theorem 4.10 below.

(2) $AA^{-1}=A^{-1}A=I$ says exactly that $A$ is the inverse of $A^{-1}$.

(3) Multiply: $(AB)(B^{-1}A^{-1})=A(BB^{-1})A^{-1}=AA^{-1}=I$, and $(B^{-1}A^{-1})(AB)=B^{-1}(A^{-1}A)B=B^{-1}B=I$. So $B^{-1}A^{-1}$ is the inverse of $AB$.

(4) $(cA)(\tfrac1cA^{-1})=cc^{-1}AA^{-1}=I$ and similarly the other order.

(5) Take the transpose of $AA^{-1}=I$: $(A^{-1})^\top A^\top=I$ using Theorem 3.9(4). Take the transpose of $A^{-1}A=I$: $A^\top(A^{-1})^\top=I$. So $(A^{-1})^\top$ is the inverse of $A^\top$.

(6) Direct multiplication (assuming $ad-bc\neq0$):
$$\begin{bmatrix}a&b\\c&d\end{bmatrix}\frac{1}{ad-bc}\begin{bmatrix}d&-b\\-c&a\end{bmatrix}
=\frac{1}{ad-bc}\begin{bmatrix}ad-bc&-ab+ab\\ cd-dc&-bc+ad\end{bmatrix}=I.$$
The product in the other order is computed the same way. $\square$

**Why $(AB)^{-1}=B^{-1}A^{-1}$ makes sense.** To undo "first $B$, then $A$", you first undo $A$ (apply $A^{-1}$), then undo $B$ (apply $B^{-1}$). The socks-and-shoes order reverses.

### When is a square matrix invertible?

**Theorem 4.7 (Invertibility criteria, part 1).** For a square $n\times n$ matrix $A$, the following are equivalent:

1. $A$ is invertible.
2. The only solution of $A\mathbf{x}=\mathbf{0}$ is $\mathbf{x}=\mathbf{0}$ (i.e. $\operatorname{null}(A)=\{\mathbf{0}\}$).
3. The columns of $A$ are linearly independent.
4. The columns of $A$ form a basis of $\mathbb{R}^n$.
5. $\operatorname{rank}(A)=n$.
6. The linear map $T(\mathbf{x})=A\mathbf{x}$ is bijective.

**Proof.** We prove $1\implies2\implies3\implies5\implies4\implies6\implies1$.

($1\implies2$) If $A\mathbf{x}=\mathbf{0}$, multiply on the left by $A^{-1}$: $\mathbf{x}=A^{-1}A\mathbf{x}=A^{-1}\mathbf{0}=\mathbf{0}$.

($2\implies3$) By (3.1), a linear combination $c_1\mathbf{a}_1+\cdots+c_n\mathbf{a}_n$ equals $A\mathbf{c}$ where $\mathbf{c}=(c_1,\dots,c_n)^\top$. If it equals $\mathbf{0}$, condition 2 forces $\mathbf{c}=\mathbf{0}$; that is independence.

($3\implies5$) The columns span $\operatorname{col}(A)$, which has dimension $\operatorname{rank}(A)$; if they are independent, they are a basis of $\operatorname{col}(A)$ (Theorem 2.24 says an independent set can be extended to a basis, and it is already spanning), so $\operatorname{rank}(A)=n$.

($5\implies4$) The columns span $\operatorname{col}(A)=\mathbb{R}^n$ because $A$ has $n$ rows and rank $n$. By Corollary 2.26(2), $n$ spanning vectors in an $n$-dimensional space form a basis.

($4\implies6$) Every $\mathbf{b}\in\mathbb{R}^n$ is a linear combination $\mathbf{b}=c_1\mathbf{a}_1+\cdots+c_n\mathbf{a}_n=A\mathbf{c}$ (spanning), so $T$ is surjective. If $A\mathbf{c}=A\mathbf{c}'$, then the difference $\mathbf{c}-\mathbf{c}'$ gives a dependence among the columns; independence forces $\mathbf{c}=\mathbf{c}'$, so $T$ is injective. Hence bijective.

($6\implies1$) Since $T$ is surjective, for each standard basis vector $\mathbf{e}_j$ there is a vector $\mathbf{b}_j$ with $A\mathbf{b}_j=\mathbf{e}_j$. Let $B=[\mathbf{b}_1\ \cdots\ \mathbf{b}_n]$; then $AB=I$. Since $T$ is injective, $\operatorname{null}(A)=\{\mathbf{0}\}$, so by rank–nullity (Theorem 2.32) $\operatorname{rank}(A)=n$. Thus $A^\top$ also has rank $n$ (Theorem 2.40), and the same argument applied to $A^\top$ gives a matrix $C$ with $A^\top C=I$. Transposing gives $C^\top A=I$. Then
$$B=(C^\top A)B=C^\top(AB)=C^\top,$$
so $BA=C^\top A=I$ as well. Therefore $B$ is a two-sided inverse and $A$ is invertible. $\square$

**Theorem 4.8 (One-sided inverse is enough for square matrices).** Let $A$ be $n\times n$. If there is a matrix $B$ with $BA=I_n$ or with $AB=I_n$, then $A$ is invertible and $B=A^{-1}$.

**Proof.** Suppose $BA=I$. If $A\mathbf{x}=\mathbf{0}$, then $\mathbf{x}=I\mathbf{x}=BA\mathbf{x}=B\mathbf{0}=\mathbf{0}$; by Theorem 4.7, $A$ is invertible. Then multiply $BA=I$ on the right by $A^{-1}$: $B=BA A^{-1}=A^{-1}$. The case $AB=I$ is the same with the roles reversed (or transpose). $\square$

### Finding the inverse by Gauss–Jordan elimination

Apply row operations to the augmented matrix $[A\mid I]$. If $A$ row-reduces to $I$, then the same operations turn $I$ into $A^{-1}$:

$$[A\mid I]\ \xrightarrow{\text{row operations}}\ [I\mid A^{-1}].$$

**Why this works.** Each elementary row operation is multiplication on the left by an **elementary matrix** $E$ (the identity with that one operation applied). If the operations $E_1,\dots,E_k$ reduce $A$ to $I$, then

$$E_k\cdots E_1 A=I.$$

Multiplying the whole equation on the right by $A^{-1}$ (or applying Theorem 4.8) shows $E_k\cdots E_1=A^{-1}$. Applying the same product to $I$ gives $E_k\cdots E_1 I=A^{-1}$. So the right block becomes $A^{-1}$. If $A$ cannot be reduced to $I$ (a zero row appears on the left), then $\operatorname{rank}(A)<n$ and $A$ is singular. $\square$

**Worked example 4.9 (2×2).** Invert $A=\begin{bmatrix}1&2\\3&4\end{bmatrix}$.

$$\left[\begin{array}{cc|cc}1&2&1&0\\3&4&0&1\end{array}\right]
\xrightarrow{R_2\leftarrow R_2-3R_1}
\left[\begin{array}{cc|cc}1&2&1&0\\0&-2&-3&1\end{array}\right]$$
$$\xrightarrow{R_2\leftarrow -\frac12 R_2}
\left[\begin{array}{cc|cc}1&2&1&0\\0&1&3/2&-1/2\end{array}\right]
\xrightarrow{R_1\leftarrow R_1-2R_2}
\left[\begin{array}{cc|cc}1&0&-2&1\\0&1&3/2&-1/2\end{array}\right].$$

So $A^{-1}=\begin{bmatrix}-2&1\\3/2&-1/2\end{bmatrix}$, matching Example 4.5. Notice this equals $\frac{1}{1\cdot4-2\cdot3}\begin{bmatrix}4&-2\\-3&1\end{bmatrix}=\frac{1}{-2}\begin{bmatrix}4&-2\\-3&1\end{bmatrix}$. $\checkmark$

**Worked example 4.10 (3×3).** Invert $A=\begin{bmatrix}2&1&0\\1&2&1\\0&1&2\end{bmatrix}$.

$$\left[\begin{array}{ccc|ccc}2&1&0&1&0&0\\1&2&1&0&1&0\\0&1&2&0&0&1\end{array}\right].$$
Swap $R_1,R_2$ and then eliminate:
$$R_1\leftrightarrow R_2:\ \left[\begin{array}{ccc|ccc}1&2&1&0&1&0\\2&1&0&1&0&0\\0&1&2&0&0&1\end{array}\right]$$
$$R_2\leftarrow R_2-2R_1:\ \left[\begin{array}{ccc|ccc}1&2&1&0&1&0\\0&-3&-2&1&-2&0\\0&1&2&0&0&1\end{array}\right]$$
$$R_2\leftrightarrow R_3:\ \left[\begin{array}{ccc|ccc}1&2&1&0&1&0\\0&1&2&0&0&1\\0&-3&-2&1&-2&0\end{array}\right]$$
$$R_3\leftarrow R_3+3R_2:\ \left[\begin{array}{ccc|ccc}1&2&1&0&1&0\\0&1&2&0&0&1\\0&0&4&1&-2&3\end{array}\right]$$
Scale the pivots to $1$ and clear above:
$$R_3\leftarrow R_3/4:\ \left[\begin{array}{ccc|ccc}1&2&1&0&1&0\\0&1&2&0&0&1\\0&0&1&1/4&-1/2&3/4\end{array}\right]$$
$$R_2\leftarrow R_2-2R_3:\ \left[\begin{array}{ccc|ccc}1&2&1&0&1&0\\0&1&0&-1/2&1&-1/2\\0&0&1&1/4&-1/2&3/4\end{array}\right]$$
$$R_1\leftarrow R_1-R_3:\ \left[\begin{array}{ccc|ccc}1&2&0&-1/4&3/2&-3/4\\0&1&0&-1/2&1&-1/2\\0&0&1&1/4&-1/2&3/4\end{array}\right]$$
$$R_1\leftarrow R_1-2R_2:\ \left[\begin{array}{ccc|ccc}1&0&0&3/4&-1/2&1/4\\0&1&0&-1/2&1&-1/2\\0&0&1&1/4&-1/2&3/4\end{array}\right].$$

Therefore
$$A^{-1}=\frac14\begin{bmatrix}3&-2&1\\-2&4&-2\\1&-2&3\end{bmatrix}.$$
Quick check of row 1 of $A$ against column 1 of $A^{-1}$: $\frac14(2\cdot3+1\cdot(-2)+0)=1$ $\checkmark$; against column 2: $\frac14(2(-2)+1(4)+0)=0$ $\checkmark$.

**Solving $A\mathbf{x}=\mathbf{b}$ with an inverse.** When $A$ is invertible, the unique solution is $\mathbf{x}=A^{-1}\mathbf{b}$. In practice one usually uses elimination directly on $[A\mid\mathbf{b}]$ rather than computing $A^{-1}$, but the inverse formula is essential in derivations (least squares, lower bounds, Gaussian integrals).

---

## 4.3 Determinants

Determinants measure how a linear map scales area or volume, with a sign that records whether orientation is preserved or flipped. They also give a single-number test for invertibility.

### Definition via permutations (Leibniz formula)

> **Definition 4.11 (Permutation and sign).** A **permutation** of $\{1,\dots,n\}$ is a rearrangement $(\sigma(1),\dots,\sigma(n))$ of the numbers $1,\dots,n$. An **inversion** is a pair $i<j$ with $\sigma(i)>\sigma(j)$. The **sign** of the permutation is
> $$\operatorname{sgn}(\sigma)=(-1)^{\#\text{inversions}}\in\{+1,-1\}.$$

For $n=2$: $(1,2)$ has $0$ inversions (sign $+1$); $(2,1)$ has $1$ inversion (sign $-1$). For $n=3$:

| $\sigma$ | inversions | sign |
|---|---|---|
| $(1,2,3)$ | none | $+1$ |
| $(1,3,2)$ | $(3,2)$ | $-1$ |
| $(2,1,3)$ | $(2,1)$ | $-1$ |
| $(2,3,1)$ | $(2,1),(3,1)$ | $+1$ |
| $(3,1,2)$ | $(3,1),(3,2)$ | $+1$ |
| $(3,2,1)$ | $(3,1),(3,2),(2,1)$ | $-1$ |

**Fact 4.12 (Swapping two entries flips the sign).** If two entries of a permutation are swapped, the number of inversions changes by an odd number, so $\operatorname{sgn}$ changes sign. *Why:* swapping two **adjacent** entries changes the inversion count by exactly $1$ (only the pair itself changes order; relative orders with all other entries are unchanged). Swapping entries $p<q$ can be performed by $2(q-p)-1$ adjacent swaps (slide the entry at $p$ right to position $q$, then slide the original entry at $q$ left to position $p$); this is odd, so the sign flips. $\square$

> **Definition 4.13 (Determinant).** For an $n\times n$ matrix $A$, the **determinant** is
> $$\det(A)=\sum_{\sigma}\operatorname{sgn}(\sigma)\prod_{i=1}^{n}a_{i,\sigma(i)},$$
> where the sum runs over all $n!$ permutations $\sigma$ of $\{1,\dots,n\}$.

**For $n=2$:** the two permutations give
$$\det\begin{bmatrix}a_{11}&a_{12}\\a_{21}&a_{22}\end{bmatrix}=+a_{11}a_{22}-a_{12}a_{21}.$$

**For $n=3$:** the six permutations give
$$\det\begin{bmatrix}a_{11}&a_{12}&a_{13}\\a_{21}&a_{22}&a_{23}\\a_{31}&a_{32}&a_{33}\end{bmatrix}
=a_{11}(a_{22}a_{33}-a_{23}a_{32})-a_{12}(a_{21}a_{33}-a_{23}a_{31})+a_{13}(a_{21}a_{32}-a_{22}a_{31}).$$

The pattern: take the $3\times3$ matrix, choose one entry from each row and each column; terms with an odd permutation get a minus sign. The formula is also called the **Leibniz formula**.

**Example 4.14.** For $A=\begin{bmatrix}2&1&0\\1&2&1\\0&1&2\end{bmatrix}$,
$$\det(A)=2(2\cdot2-1\cdot1)-1(1\cdot2-1\cdot0)+0=2(3)-1(2)=4.$$
Since $\det(A)=4\neq0$, this matrix is invertible (we will prove this criterion in Theorem 4.22); indeed Example 4.10 found its inverse.

### The three defining properties

**Lemma 4.15 (Characterization of the determinant).** The determinant function $D(A)=\det(A)$ has three properties:

1. **Multilinear in the columns:** for each column position $j$, $D$ is linear in column $j$ when the other columns are held fixed.
2. **Alternating:** if two columns of $A$ are equal, then $D(A)=0$. Equivalently, swapping two columns multiplies the determinant by $-1$.
3. **Normalized:** $D(I_n)=1$.

**Proof.** Write the columns as $\mathbf{a}_1,\dots,\mathbf{a}_n$. In the Leibniz formula each term $\prod_i a_{i,\sigma(i)}$ contains exactly one entry from column $j$ (the entry in row $i$ with $\sigma(i)=j$), and the remaining factor does not involve column $j$. Hence each term, and therefore the sum, is linear in column $j$: this proves (1).

For (2), suppose columns $j$ and $k$ ($j\neq k$) are equal. Let $\tau$ be the permutation that swaps the numbers $j$ and $k$ and fixes all others. Pair each permutation $\sigma$ with $\sigma'=\tau\circ\sigma$. By Fact 4.12, $\operatorname{sgn}(\sigma')=-\operatorname{sgn}(\sigma)$. Because columns $j$ and $k$ are equal, $a_{i,\sigma'(i)}=a_{i,\sigma(i)}$ for every row $i$ (if $\sigma(i)$ is $j$ or $k$, the swapped column has the same entry; otherwise nothing changes). Therefore the term for $\sigma'$ is the negative of the term for $\sigma$. The terms cancel in pairs, so $D(A)=0$.

For the "equivalently" statement: let $B$ be obtained from $A$ by swapping columns $j,k$. Since swapping is a permutation of columns, by the Leibniz formula applied to the columns, the same pairing argument shows $D(B)=-D(A)$.

For (3), in $I_n$ the entry $a_{i,\sigma(i)}$ is $0$ unless $\sigma(i)=i$. The only permutation with $\sigma(i)=i$ for all $i$ is the identity, which has sign $+1$ and product $1$. So $D(I_n)=1$. $\square$

**Lemma 4.16 (There is only one such function).** Suppose a function $D$, defined on ordered lists of $n$ vectors (columns), is multilinear in the columns, alternating, and satisfies $D(I_n)=1$. Then $D(A)=\det(A)$ for every $A$.

**Proof.** Let $D$ be such a function.

- **If the columns of $A$ are linearly dependent,** then one column is a linear combination of the others (Theorem 2.14), say $\mathbf{a}_j=\sum_{k\neq j}c_k\mathbf{a}_k$. By multilinearity,
  $$D(\mathbf{a}_1,\dots,\mathbf{a}_j,\dots)= \sum_{k\neq j}c_k\,D(\mathbf{a}_1,\dots,\underbrace{\mathbf{a}_k}_{\text{position }j},\dots)=0,$$
  because each term has two equal columns ($\mathbf{a}_k$ originally in position $k$ also appears in position $j$), and $D$ is alternating. So $D(A)=0$.
- **If the columns of $A$ are linearly independent,** then $A$ is invertible (Theorem 4.7). Just as row operations reduce an invertible matrix to $I$ (Section 4.1), column operations reduce $A$ to $I$: swapping columns, scaling a column by a nonzero number, and adding a multiple of one column to another. Check how $D$ changes under each:
  - swapping columns multiplies $D$ by $-1$ (Lemma 4.15(2));
  - scaling column $j$ by $c\neq0$ multiplies $D$ by $c$ (multilinearity);
  - adding $c$ times column $k$ to column $j$ leaves $D$ unchanged: by multilinearity the change is $c\,D(\dots,\mathbf{a}_k,\dots,\mathbf{a}_k,\dots)=0$ (two equal columns).

  So reducing $A$ to $I$ tells us that $D(A)$ equals $D(I)$ divided by the product of the scaling factors and signs accumulated along the way — a value fixed by $A$ alone. Hence $D(A)$ is uniquely determined and equals $\det(A)$, since $\det$ also has the three properties and must give the same value. $\square$

**Plain English.** Any rule that is linear in each column, vanishes on repeated columns, and equals $1$ on the identity must be the determinant. This characterization is what makes determinant identities easy to prove.

### The effect of elementary row/column operations

From the proof above (and Lemma 4.15):

| Operation | Effect on $\det$ |
|---|---|
| Swap two rows or two columns | multiply by $-1$ |
| Multiply a row or column by $c$ | multiply by $c$ |
| Add a multiple of one row (or column) to another | no change |

**Theorem 4.17 ($\det(A^\top)=\det(A)$).** For every square matrix $A$,
$$\det(A^\top)=\det(A).$$

**Proof.** Using the Leibniz formula,
$$\det(A^\top)=\sum_{\sigma}\operatorname{sgn}(\sigma)\prod_{i=1}^{n}(A^\top)_{i,\sigma(i)}
=\sum_{\sigma}\operatorname{sgn}(\sigma)\prod_{i=1}^{n}a_{\sigma(i),i}.$$
Let $\rho=\sigma^{-1}$, so $\sigma(i)=j$ iff $i=\rho(j)$, and $\prod_i a_{\sigma(i),i}=\prod_j a_{j,\rho(j)}$. Inversions of $\sigma$ and $\sigma^{-1}$ occur in pairs ($\sigma(i)>\sigma(j)$ with $i<j$ corresponds to an inversion of $\sigma^{-1}$), so $\operatorname{sgn}(\sigma^{-1})=\operatorname{sgn}(\sigma)$. Therefore the sum becomes $\sum_{\rho}\operatorname{sgn}(\rho)\prod_j a_{j,\rho(j)}=\det(A)$. $\square$

**Consequence:** every statement about columns holds for rows too, because expanding $\det$ along rows is expanding $\det(A^\top)$ along columns. In particular, the determinant is also multilinear and alternating in the rows.

**Theorem 4.18 (Multiplicativity).** For all $n\times n$ matrices $A$ and $B$,
$$\det(AB)=\det(A)\det(B).$$

**Proof.** Fix $A$ and define $F(B)=\det(AB)$, viewing $F$ as a function of the columns $\mathbf{b}_1,\dots,\mathbf{b}_n$ of $B$. The columns of $AB$ are $A\mathbf{b}_1,\dots,A\mathbf{b}_n$ (View 1 of matrix multiplication). Because $\mathbf{b}_j\mapsto A\mathbf{b}_j$ is linear and $\det$ is multilinear and alternating in the columns, $F$ is multilinear and alternating in $\mathbf{b}_1,\dots,\mathbf{b}_n$.

Repeating the column-reduction argument in the proof of Lemma 4.16 for this $F$ (without fixing its value at $I$ yet) shows that $F(B)=c\det(B)$ for all $B$, where $c$ is a single constant: reducing any invertible $B$ to $I$ expresses $F(B)$ as a fixed multiple of $F(I)$, and the same multiplier relates $\det(B)$ to $\det(I)$; if $B$ is singular, both $F(B)$ and $\det(B)$ are $0$. Evaluating at $B=I$ gives $c=F(I)=\det(AI)=\det(A)$. Hence $F(B)=\det(A)\det(B)$, i.e. $\det(AB)=\det(A)\det(B)$. $\square$

**Theorem 4.19 (Determinant and invertibility).** For an $n\times n$ matrix $A$, the following are equivalent:

1. $A$ is invertible;
2. $\det(A)\neq0$;
3. $\operatorname{rank}(A)=n$.

If $A$ is invertible, then $\det(A^{-1})=\dfrac{1}{\det(A)}$. Also, for any scalar $c$, $\det(cA)=c^n\det(A)$.

**Proof.** ($1\implies2$) If $A$ is invertible, $AA^{-1}=I$, so by multiplicativity $\det(A)\det(A^{-1})=\det(I)=1$, hence $\det(A)\neq0$ and $\det(A^{-1})=1/\det(A)$.

($2\implies3$) Suppose $\operatorname{rank}(A)<n$. Then the columns of $A$ are dependent (otherwise they would be a basis of $\mathbb{R}^n$ by Theorem 4.7, giving rank $n$). As in the proof of Lemma 4.16, an alternating multilinear function vanishes on dependent columns, so $\det(A)=0$, contradiction. So $\operatorname{rank}(A)=n$.

($3\implies1$) This is Theorem 4.7. Finally, $\det(cA)$: multiplying each of the $n$ columns of $A$ by $c$ multiplies the determinant by $c$ at each of $n$ steps, giving $c^n\det(A)$ (alternatively, the Leibniz formula has $n$ factors in each product). $\square$

### Cofactor expansion

For an $n\times n$ matrix $A$, let $M_{ij}$ be the $(n-1)\times(n-1)$ **minor** obtained by deleting row $i$ and column $j$. The **cofactor** is $C_{ij}=(-1)^{i+j}\det(M_{ij})$.

**Theorem 4.20 (Cofactor expansion).** For every $i$ and $j$,
$$\det(A)=\sum_{j=1}^{n}a_{ij}C_{ij}\quad(\text{expansion along row }i),\qquad \det(A)=\sum_{i=1}^{n}a_{ij}C_{ij}\quad(\text{expansion along column }j).$$

**Proof (row 1).** In the Leibniz formula, group the terms according to the column $j=\sigma(1)$ paired with row $1$:
$$\det(A)=\sum_{j=1}^{n}a_{1j}\left(\sum_{\sigma:\,\sigma(1)=j}\operatorname{sgn}(\sigma)\prod_{i=2}^{n}a_{i,\sigma(i)}\right).$$
For a fixed $j$, deleting row $1$ and column $j$ leaves the rows $2,\dots,n$ and the columns $\{1,\dots,n\}\setminus\{j\}$. Relabeling those columns as $1,\dots,n-1$ in increasing order turns the restricted permutation into a permutation $\tau$ of $\{1,\dots,n-1\}$. Moving column $j$ to the first position takes $j-1$ adjacent swaps, so $\operatorname{sgn}(\sigma)=(-1)^{j-1}\operatorname{sgn}(\tau)=(-1)^{j+1}\operatorname{sgn}(\tau)$ (the exponents differ by $2$). The inner sum is therefore $(-1)^{1+j}\det(M_{1j})=C_{1j}$. This proves expansion along row 1.

**Other rows and columns.** To expand along row $i$, swap row $i$ up to row 1 ($i-1$ swaps, multiplying the determinant by $(-1)^{i-1}$), apply the row-1 result, and track the sign: $(-1)^{i-1}(-1)^{1+j}=(-1)^{i+j}$. Column expansion follows by applying the row result to $A^\top$ and using $\det(A^\top)=\det(A)$ and the fact that the minors transpose to each other. $\square$

**Example 4.21.** Compute $\det\begin{bmatrix}1&2&3\\0&4&5\\0&0&6\end{bmatrix}$ by expanding along column 1: only the first entry is nonzero, and its cofactor deletes row 1, column 1, leaving $\begin{bmatrix}4&5\\0&6\end{bmatrix}$ with determinant $24$. So $\det=1\cdot(-1)^{1+1}\cdot24=24=1\cdot4\cdot6$.

**Theorem 4.22 (Triangular matrices).** If $A$ is upper triangular or lower triangular, then
$$\det(A)=a_{11}a_{22}\cdots a_{nn}.$$

**Proof.** For upper triangular ($a_{ij}=0$ when $i>j$), a term $\prod_i a_{i,\sigma(i)}$ in the Leibniz formula can be nonzero only if $\sigma(i)\ge i$ for every $i$. Since $\sigma$ is a permutation, these inequalities force $\sigma(i)=i$ for all $i$: from $i=n$, $\sigma(n)\ge n$ gives $\sigma(n)=n$; then $i=n-1$ gives $\sigma(n-1)=n-1$ because $n$ is already used, and so on. Only the identity permutation survives, giving $\prod_i a_{ii}$. For lower triangular, apply the result to $A^\top$ and use $\det(A^\top)=\det(A)$. $\square$

**Determinants and elimination.** This theorem explains how Gaussian elimination computes determinants: row additions do not change $\det$; swaps flip its sign; scaling a row by $c$ multiplies it by $c$. Reducing $A$ to row echelon form $U$ (upper triangular), one tracks the swaps and row scalings, and then multiplies the diagonal entries of $U$.

### Geometric meaning of the determinant

**Area in 2D.** Let $A=\begin{bmatrix}a&b\\c&d\end{bmatrix}$ have columns $\mathbf{u}=(a,c)$ and $\mathbf{v}=(b,d)$. The unit square spanned by $\mathbf{e}_1,\mathbf{e}_2$ maps to the parallelogram spanned by $\mathbf{u}$ and $\mathbf{v}$. Its area is
$$\text{Area}=\|\mathbf{u}\|\,\|\mathbf{v}\|\,|\sin\theta|=\sqrt{\|\mathbf{u}\|^2\|\mathbf{v}\|^2-(\mathbf{u}\cdot\mathbf{v})^2}.$$
Substituting $\|\mathbf{u}\|^2=a^2+c^2$, $\|\mathbf{v}\|^2=b^2+d^2$, $\mathbf{u}\cdot\mathbf{v}=ab+cd$:
$$\text{Area}^2=(a^2+c^2)(b^2+d^2)-(ab+cd)^2=a^2d^2-2abcd+b^2c^2=(ad-bc)^2.$$
So
$$\text{Area}=|ad-bc|=|\det(A)|.$$

```
        v = (b,d)
        /|
       / |  height = ||v|| |sin θ|
      /  |
  O  +---+-------------> u = (a,c)
     base = ||u||
  area of parallelogram = |det[u v]| = |ad - bc|
```

**Volume in $n$D.** Each elementary column operation has a simple geometric effect on volume: adding a multiple of one column to another **shears** the parallelepiped without changing its volume; swapping two columns is a reflection (volume unchanged); scaling one column by $c$ scales the volume by $|c|$. By Lemma 4.16, $\det$ changes by the same factors, with sign recording orientation. Hence for any linear map $\mathbf{x}\mapsto A\mathbf{x}$, the image of the unit cube has $n$-dimensional volume $|\det A|$ (and the image of any region has volume multiplied by $|\det A|$). If $\det A=0$, the image collapses to a lower-dimensional set: area/volume $0$.

| $\det A$ | Geometric effect |
|---|---|
| $\det A>0$ | volumes scale by $\det A$; orientation preserved (e.g. rotation) |
| $\det A<0$ | volumes scale by $|\det A|$; orientation reversed (e.g. reflection) |
| $\det A=0$ | at least one dimension is crushed; map is not invertible |
| $\det A=1$ | volume-preserving, orientation-preserving (e.g. rotation, shear) |

> **Interactive demo.** In [`visuals/linear-transformation.html`](../visuals/linear-transformation.html), the shaded parallelogram has area $|\det A|$; drag the matrix entries and watch it grow, shrink, or collapse to a line when $\det A=0$.

---

## 4.4 Orthogonal matrices

> **Definition 4.23 (Orthogonal matrix).** A square matrix $Q$ is **orthogonal** if
> $$Q^\top Q=I.$$
> Equivalently (see Theorem 4.25), its columns form an orthonormal basis of $\mathbb{R}^n$.

**Theorem 4.24.** A square matrix $Q$ is orthogonal if and only if its columns are orthonormal.

**Proof.** Let the columns be $\mathbf{q}_1,\dots,\mathbf{q}_n$. The $(i,j)$ entry of $Q^\top Q$ is $\mathbf{q}_i\cdot\mathbf{q}_j$ (Theorem 3.9(5) with $A=Q$: $(Q^\top Q)_{ij}=\mathbf{q}_i^\top\mathbf{q}_j$). Therefore $Q^\top Q=I$ exactly when $\mathbf{q}_i\cdot\mathbf{q}_j=\delta_{ij}$ for all $i,j$, i.e. the columns are orthonormal. $\square$

**Theorem 4.25 (More equivalences for orthogonal matrices).** For a square matrix $Q$, the following are equivalent:

1. $Q^\top Q=I$;
2. the columns of $Q$ are orthonormal;
3. $QQ^\top=I$;
4. $Q^{-1}=Q^\top$ (i.e. $Q$ is invertible with inverse its transpose).

**Proof.** $(1\iff2)$ is Theorem 4.24. $(3\iff4)$: $QQ^\top=I$ and $Q^\top Q=I$ is the definition of $Q^{-1}=Q^\top$ (note $Q^\top$ is square of the same size). $(2\implies4)$: orthonormal columns are linearly independent (Theorem 2.34). Since there are $n$ of them in $\mathbb{R}^n$, $Q$ is invertible by Theorem 4.7. Multiply $Q^\top Q=I$ on the left by $Q^{-1}$: $Q^\top=Q^{-1}$. Then $QQ^\top=QQ^{-1}=I$, giving (3). $\square$

**Theorem 4.26 (Orthogonal maps preserve geometry).** If $Q$ is orthogonal, then for all $\mathbf{x},\mathbf{y}\in\mathbb{R}^n$:

1. $(Q\mathbf{x})\cdot(Q\mathbf{y})=\mathbf{x}\cdot\mathbf{y}$ (dot products, hence angles, are preserved);
2. $\|Q\mathbf{x}\|=\|\mathbf{x}\|$ (lengths are preserved);
3. $\det(Q)=\pm1$.

Conversely, if $\|Q\mathbf{x}\|=\|\mathbf{x}\|$ for all $\mathbf{x}$, then $Q$ is orthogonal.

**Proof.** (1) Using $(Q\mathbf{x})\cdot(Q\mathbf{y})=\mathbf{x}^\top Q^\top Q\mathbf{y}=\mathbf{x}^\top\mathbf{y}=\mathbf{x}\cdot\mathbf{y}$. (2) Take $\mathbf{y}=\mathbf{x}$ in (1): $\|Q\mathbf{x}\|^2=\|\mathbf{x}\|^2$; take square roots. (3) $\det(Q^\top Q)=\det(Q^\top)\det(Q)=\det(Q)^2$ by Theorems 4.17 and 4.18, while $\det(I)=1$; so $\det(Q)=\pm1$.

For the converse, assume $\|Q\mathbf{x}\|=\|\mathbf{x}\|$ for all $\mathbf{x}$, and let $\mathbf{q}_j=Q\mathbf{e}_j$ be the columns. From $\|\mathbf{q}_j\|=\|\mathbf{e}_j\|=1$. For $i\neq j$, apply the hypothesis to $\mathbf{e}_i+\mathbf{e}_j$:
$$\|\mathbf{q}_i+\mathbf{q}_j\|^2=\|\mathbf{e}_i+\mathbf{e}_j\|^2=2.$$
Expanding the left side: $\|\mathbf{q}_i\|^2+2\mathbf{q}_i\cdot\mathbf{q}_j+\|\mathbf{q}_j\|^2=2+2\mathbf{q}_i\cdot\mathbf{q}_j$, so $\mathbf{q}_i\cdot\mathbf{q}_j=0$. Columns are orthonormal, so $Q$ is orthogonal by Theorem 4.24. $\square$

**Examples.**

- **Rotation** $R_\theta=\begin{bmatrix}\cos\theta&-\sin\theta\\ \sin\theta&\cos\theta\end{bmatrix}$: its columns are $(\cos\theta,\sin\theta)$ and $(-\sin\theta,\cos\theta)$, both unit and orthogonal (dot product $-\cos\theta\sin\theta+\sin\theta\cos\theta=0$). So $R_\theta$ is orthogonal, and $\det R_\theta=\cos^2\theta+\sin^2\theta=1$: rotations preserve orientation.
- **Reflection** $F=\begin{bmatrix}0&1\\1&0\end{bmatrix}$ across $y=x$: orthogonal, $\det F=-1$: reflections reverse orientation.

So orthogonal matrices are exactly the linear maps that preserve all lengths and angles (rigid motions fixing the origin), and their determinant is $+1$ for rotations or $-1$ for reflections.

---

## 4.5 LU decomposition

Gaussian elimination is repeated elimination of entries below the diagonal. Recording the multipliers in a lower-triangular matrix $L$ turns elimination into a factorization $A=LU$.

> **Definition 4.27 (Triangular matrices).** A square matrix is **upper triangular** if all entries below the diagonal are $0$ ($a_{ij}=0$ for $i>j$), and **lower triangular** if all entries above the diagonal are $0$ ($a_{ij}=0$ for $i<j$). It is **unit lower triangular** if it is lower triangular and every diagonal entry is $1$.

**Theorem 4.28 (Product and inverse of unit lower triangular matrices).** The product of two unit lower triangular $n\times n$ matrices is unit lower triangular, and the inverse of a unit lower triangular matrix is unit lower triangular.

**Proof.** Let $A,B$ be unit lower triangular. If $i<j$ and $k$ is any index, then either $k>i$ (so $A_{ik}=0$) or $k\le i<j$ (so $B_{kj}=0$). Hence $(AB)_{ij}=\sum_k A_{ik}B_{kj}=0$ for $i<j$, so $AB$ is lower triangular. Its diagonal entries are $(AB)_{ii}=\sum_k A_{ik}B_{ki}$; the only nonzero terms have $k\le i$ (from $A_{ik}$) and $k\ge i$ (from $B_{ki}$), so $k=i$ and $(AB)_{ii}=A_{ii}B_{ii}=1$. Thus $AB$ is unit lower triangular.

For the inverse, note first that a unit lower triangular $L$ is invertible: its determinant is $1$ (Theorem 4.22), so Theorem 4.19 applies. To see the shape of $L^{-1}$, solve $L\mathbf{x}=\mathbf{e}_j$ by forward substitution. For $j>1$, the first equation is $L_{11}x_1=0$, so $x_1=0$ (since $L_{11}=1$); the second equation is $L_{21}x_1+L_{22}x_2=0$, so $x_2=0$; continuing, $x_i=0$ for all $i<j$. Thus column $j$ of $L^{-1}$ (which is the solution of $L\mathbf{x}=\mathbf{e}_j$) has zeros above row $j$, so $L^{-1}$ is lower triangular. At row $j$, the equation gives $L_{jj}x_j=1$ (all earlier $x_i$ are $0$), hence $(L^{-1})_{jj}=1$. So $L^{-1}$ is unit lower triangular. $\square$

**Theorem 4.29 (LU decomposition).** Suppose Gaussian elimination can be carried out on $A\in\mathbb{R}^{n\times n}$ without row swaps and with all pivots nonzero. Then
$$A=LU,$$
where $L$ is unit lower triangular and $U$ is upper triangular (the final echelon form). The entry $L_{ik}$ ($i>k$) is the multiplier used to eliminate $a_{ik}$ at step $k$: $L_{ik}=(\text{current entry in row }i,\text{ column }k)/(\text{pivot in row }k,\text{ column }k)$.

**Proof.** Each elimination step "row $i\leftarrow$ row $i-\ell$ row $k$" is multiplication on the left by an elementary matrix $E=I-\ell\,\mathbf{e}_i\mathbf{e}_k^\top$ (it differs from the identity only in position $(i,k)$, where it has $-\ell$). This matrix is unit lower triangular, and its inverse is $I+\ell\,\mathbf{e}_i\mathbf{e}_k^\top$ (because $\mathbf{e}_k^\top\mathbf{e}_i=0$ when $i>k$, so the products cancel), also unit lower triangular. After $m$ steps, $E_m\cdots E_1 A=U$. Therefore
$$A=(E_m\cdots E_1)^{-1}U=E_1^{-1}\cdots E_m^{-1}\,U=:LU.$$
By Theorem 4.28, a product of unit lower triangular matrices is unit lower triangular, so $L$ is unit lower triangular. The multipliers appear in $L_{ik}$ by construction. $\square$

**Worked example 4.30.** Factor
$$A=\begin{bmatrix}2&1&1\\4&3&3\\2&3&5\end{bmatrix}.$$

**Step 1 (column 1).** Pivot $2$. Multipliers: $\ell_{21}=4/2=2$, $\ell_{31}=2/2=1$.
$$R_2\leftarrow R_2-2R_1:\ [0,1,1],\qquad R_3\leftarrow R_3-R_1:\ [0,2,4].$$
**Step 2 (column 2).** Pivot $1$ (row 2, column 2). Multiplier: $\ell_{32}=2/1=2$.
$$R_3\leftarrow R_3-2R_2:\ [0,0,2].$$
So
$$U=\begin{bmatrix}2&1&1\\0&1&1\\0&0&2\end{bmatrix},\qquad L=\begin{bmatrix}1&0&0\\2&1&0\\1&2&1\end{bmatrix}.$$
**Check:**
$$LU=\begin{bmatrix}1&0&0\\2&1&0\\1&2&1\end{bmatrix}\begin{bmatrix}2&1&1\\0&1&1\\0&0&2\end{bmatrix}
=\begin{bmatrix}2&1&1\\4&3&3\\2&3&5\end{bmatrix}=A. \quad\checkmark$$

**With row swaps: $PA=LU$.** If a pivot is zero, swap in a row below it and continue. Each swap is multiplication by a permutation matrix $P$ (a matrix whose columns are the standard basis in some order). Collecting all swaps into one permutation matrix gives
$$PA=LU.$$

**Why LU is useful.** To solve $A\mathbf{x}=\mathbf{b}$, solve $L\mathbf{y}=\mathbf{b}$ by **forward substitution** (each equation gives the next variable immediately), then $U\mathbf{x}=\mathbf{y}$ by **back substitution** (work upwards). The factorization costs $\sim n^3/3$ operations once and can be reused for many right-hand sides $\mathbf{b}$. It is also the basis of how libraries compute determinants and inverses.

---

## 4.6 Common mistakes

1. **Multiplying a row by $0$ during elimination.** Allowed operations multiply by **nonzero** scalars only; multiplying by $0$ destroys information and changes the solution set.
2. **Reading pivots from the original matrix instead of the updated one.** Pivots are entries in the echelon form, after previous eliminations.
3. **Confusing inconsistent with underdetermined.** Inconsistent means no solution (a row $[0\ \cdots\ 0\mid c]$, $c\neq0$); underdetermined means infinitely many solutions (free variables).
4. **Forgetting to check the consistency condition.** A system with more equations than unknowns can be inconsistent; RREF reveals it.
5. **Thinking $\det(A+B)=\det(A)+\det(B)$.** False. Even $\det(cA)=c^n\det(A)$ has $c^n$, not $c$. Multiplicativity holds only for products: $\det(AB)=\det A\det B$.
6. **Using the 2×2 inverse formula without checking $ad-bc\neq0$.** If $ad-bc=0$, the matrix is singular and the formula divides by zero.
7. **Swapping rows and forgetting the sign in a determinant.** Each row swap multiplies the determinant by $-1$.
8. **Assuming every matrix has an LU factorization without pivoting.** If a pivot is zero, you need a row swap ($PA=LU$) or the factorization may not exist.
9. **Assuming $Q^\top Q=I$ gives $QQ^\top=I$ for rectangular matrices too.** For a square matrix they are equivalent (Theorem 4.25). For a rectangular matrix with orthonormal columns, $Q^\top Q=I$ holds, but $QQ^\top$ is a projection, not the identity; squareness is essential.

---

## 4.7 Check yourself

**Problem 4.1.** Solve the system
$$\begin{cases}2x+y-z=1,\\ x-y+z=2,\\ 3x+2y+z=7.\end{cases}$$

**Problem 4.2.** Decide whether the system $x+y+z=3$, $2x+2y+2z=7$ is consistent. If not, show the inconsistent row in RREF.

**Problem 4.3.** Find the inverse of $A=\begin{bmatrix}1&2\\4&9\end{bmatrix}$.

**Problem 4.4.** Find the inverse of $A=\begin{bmatrix}1&2&0\\0&1&3\\0&0&1\end{bmatrix}$ and verify it.

**Problem 4.5.** Compute $\det\begin{bmatrix}2&-1&3\\0&4&1\\0&0&-2\end{bmatrix}$ and $\det\begin{bmatrix}1&2&3\\4&5&6\\7&8&10\end{bmatrix}$.

**Problem 4.6.** Let $A,B$ be $3\times3$ with $\det A=2$ and $\det B=-5$. Compute $\det(AB)$, $\det(A^{-1})$, $\det(2A)$, $\det(A^\top B^{-1})$, and $\det(A^2)$.

**Problem 4.7.** If $A$ is a square matrix with $A^2=0$, prove that $\det A=0$.

**Problem 4.8.** Find all $2\times2$ orthogonal matrices with determinant $1$, and show they are exactly the rotation matrices.

**Problem 4.9.** Solve the system $x+y+z=1$, $x-y+2z=0$, $2x+z=1$, and prove your solution is unique by computing the determinant of the coefficient matrix.

**Problem 4.10.** Find an LU factorization of $A=\begin{bmatrix}1&2&1\\2&5&3\\1&3&3\end{bmatrix}$.

**Problem 4.11.** Let $A$ be invertible and suppose $AB=AC$. Prove that $B=C$. What can you say if $AB=0$?

**Problem 4.12.** Prove that if a square matrix has a column of all zeros, then its determinant is $0$.

**Problem 4.13.** Find the area of the parallelogram spanned by $(3,1)$ and $(1,2)$ using the determinant.

**Problem 4.14.** Prove by induction that $\det(A^k)=\det(A)^k$ for every integer $k\ge1$.

---

### Solutions

**Solution 4.1.** The augmented matrix is
$$\left[\begin{array}{ccc|c}2&1&-1&1\\1&-1&1&2\\3&2&1&7\end{array}\right].$$
Swap $R_1,R_2$; then eliminate: $R_2\leftarrow R_2-2R_1$ gives $[0,3,-3,-3]$, $R_3\leftarrow R_3-3R_1$ gives $[0,5,-2,1]$. Scale $R_2$ by $1/3$: $[0,1,-1,-1]$. Then $R_3\leftarrow R_3-5R_2$: $[0,0,3,6]$, so $z=2$. Back-substitute: $y-z=-1\Rightarrow y=1$; from row 1, $x-y+z=2\Rightarrow x=1$. Unique solution $(1,1,2)$; check all three equations: $2+1-2=1$, $1-1+2=2$, $3+2+2=7$. $\checkmark$

**Solution 4.2.** The augmented matrix is $\left[\begin{array}{ccc|c}1&1&1&3\\2&2&2&7\end{array}\right]$. Replace $R_2$ by $R_2-2R_1$: $[0,0,0,1]$, i.e. $0=1$. Inconsistent.

**Solution 4.3.** $\det A=1\cdot9-2\cdot4=1$, so $A^{-1}=\begin{bmatrix}9&-2\\-4&1\end{bmatrix}$. Check: $A A^{-1}=\begin{bmatrix}9-8&-2+2\\36-36&-8+9\end{bmatrix}=I$. $\checkmark$

**Solution 4.4.** Let $B=\begin{bmatrix}1&-2&6\\0&1&-3\\0&0&1\end{bmatrix}$. Then
$$AB=\begin{bmatrix}1& -2+2 & 6-6\\0&1&-3+3\\0&0&1\end{bmatrix}=I.$$
By Theorem 4.8 (or direct check of $BA=I$), $B=A^{-1}$. (This is also the pattern for inverting unit triangular matrices: forward substitution from the top.)

**Solution 4.5.** First is upper triangular: $\det=2\cdot4\cdot(-2)=-16$. For the second, expand along row 1:
$$1(5\cdot10-6\cdot8)-2(4\cdot10-6\cdot7)+3(4\cdot8-5\cdot7)=2-2(-2)+3(-3)=2+4-9=-3.$$

**Solution 4.6.** $\det(AB)=\det A\det B=2(-5)=-10$. $\det(A^{-1})=1/2$. $\det(2A)=2^3\det A=8\cdot2=16$. $\det(A^\top B^{-1})=\det(A^\top)\det(B^{-1})=\det A\cdot\frac{1}{\det B}=2\cdot\frac{1}{-5}=-\frac25$. $\det(A^2)=\det(A)^2=4$.

**Solution 4.7.** By multiplicativity, $\det(A)^2=\det(A^2)=\det(0)=0$ (the zero matrix has determinant $0$: every term in the Leibniz sum is $0$). Hence $\det A=0$.

**Solution 4.8.** Write $Q=\begin{bmatrix}a&b\\c&d\end{bmatrix}$ with columns $\mathbf{q}_1=(a,c)$, $\mathbf{q}_2=(b,d)$ orthonormal and $\det Q=ad-bc=1$. Since $\mathbf{q}_1$ is a unit vector, write $\mathbf{q}_1=(\cos\theta,\sin\theta)$ for some $\theta$ (every point on the unit circle has this form — prove it using $\cos^2+\sin^2=1$). A unit vector orthogonal to $\mathbf{q}_1$ is either $(-\sin\theta,\cos\theta)$ or $(\sin\theta,-\cos\theta)$. The determinant with the first choice is $\cos^2\theta+\sin^2\theta=1$; with the second it is $-1$. So $\det Q=1$ forces $Q=\begin{bmatrix}\cos\theta&-\sin\theta\\ \sin\theta&\cos\theta\end{bmatrix}=R_\theta$. Conversely every $R_\theta$ has orthonormal columns and determinant $1$, so it is orthogonal.

**Solution 4.9.** Coefficient matrix $A=\begin{bmatrix}1&1&1\\1&-1&2\\2&0&1\end{bmatrix}$. Expand determinant along row 1:
$$\det A=1(-1\cdot1-2\cdot0)-1(1\cdot1-2\cdot2)+1(1\cdot0-(-1)\cdot2)=-1-(-3)+2=4\neq0.$$
So the system has a unique solution. Solving: from $2x+z=1$, $z=1-2x$; the first equation gives $y=x$; substituting into the second: $x-x+2(1-2x)=0\Rightarrow x=1/2$, so $y=1/2$, $z=0$. Check: $1/2+1/2+0=1$; $1/2-1/2+0=0$; $1+0=1$. $\checkmark$

**Solution 4.10.** Pivot $1$ at $(1,1)$: $\ell_{21}=2$, $\ell_{31}=1$. Eliminate: $R_2\leftarrow R_2-2R_1=[0,1,1]$; $R_3\leftarrow R_3-R_1=[0,1,2]$. Pivot $1$ at $(2,2)$: $\ell_{32}=1$. Eliminate: $R_3\leftarrow R_3-R_2=[0,0,1]$. So
$$L=\begin{bmatrix}1&0&0\\2&1&0\\1&1&1\end{bmatrix},\qquad U=\begin{bmatrix}1&2&1\\0&1&1\\0&0&1\end{bmatrix}.$$
Check: row 2 of $LU$ is $2(1,2,1)+(0,1,1)=(2,5,3)$; row 3 is $(1,2,1)+(0,1,1)+(0,0,1)=(1,3,3)$. $\checkmark$

**Solution 4.11.** Multiply $AB=AC$ on the left by $A^{-1}$: $A^{-1}AB=A^{-1}AC$, so $B=C$. If $AB=0$, then $B=A^{-1}0=0$.

**Solution 4.12.** The determinant is multilinear in the columns: if column $j$ is $\mathbf{0}$, then writing the determinant as a function $D(\dots,c\mathbf{0},\dots)$ gives $D(\dots,\mathbf{0},\dots)=0\cdot D(\dots,\mathbf{v},\dots)=0$ for any choice of the other columns (or use the Leibniz formula: every product contains an entry $a_{i,\sigma(i)}=0$ from that column). So $\det A=0$.

**Solution 4.13.** $\det\begin{bmatrix}3&1\\1&2\end{bmatrix}=3\cdot2-1\cdot1=5$, so area $=|5|=5$.

**Solution 4.14.** Base $k=1$: $\det(A)=\det(A)^1$. Inductive step: assuming $\det(A^k)=\det(A)^k$, multiplicativity gives $\det(A^{k+1})=\det(A^kA)=\det(A^k)\det(A)=\det(A)^k\det(A)=\det(A)^{k+1}$.

---

## Chapter 4 recap

- **Gaussian elimination:** elementary row operations preserve the solution set; RREF gives consistency ($\operatorname{rank}A=\operatorname{rank}[A\mid\mathbf{b}]$), uniqueness ($\operatorname{rank}A=n$), and free parameters ($n-\operatorname{rank}A$). Solution set $=\mathbf{x}_p+\operatorname{null}(A)$ (Theorems 4.2–4.3).
- **Inverse:** $AB=BA=I$; unique; $(AB)^{-1}=B^{-1}A^{-1}$; $(A^\top)^{-1}=(A^{-1})^\top$; 2×2 formula $\frac{1}{ad-bc}\begin{bmatrix}d&-b\\-c&a\end{bmatrix}$; Gauss–Jordan $[A\mid I]\to[I\mid A^{-1}]$.
- **Invertibility criteria:** invertible $\iff$ trivial nullspace $\iff$ independent columns $\iff$ basis of $\mathbb{R}^n$ $\iff$ rank $n$ $\iff$ bijective map $\iff\det\neq0$.
- **Determinant:** Leibniz formula; unique alternating multilinear normalized function; column/row operation effects; $\det A^\top=\det A$; $\det(AB)=\det A\det B$; triangular $\det=\prod a_{ii}$; $\det A=0$ for singular; cofactor expansion; $|\det A|$ = volume scaling factor, sign = orientation.
- **Orthogonal matrices:** $Q^\top Q=QQ^\top=I$; orthonormal columns; preserve dot products, lengths, angles; $\det Q=\pm1$.
- **LU:** elimination without swaps gives $A=LU$ with $L$ unit lower triangular; with swaps $PA=LU$; solve by forward then back substitution.

**Next:** Chapter 5 asks which directions a matrix merely stretches — eigenvectors and eigenvalues — and proves the spectral theorem and the SVD.

