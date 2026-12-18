# Chapter 8 — Multivariable and Matrix Calculus

**What this chapter is for.** Machine learning models have thousands or millions of parameters, and their losses depend on all of them at once. The derivative generalizes to this setting as the **gradient** (a vector of partial derivatives), the **Jacobian** (a matrix for vector-valued functions), and the **Hessian** (a matrix of second derivatives). This chapter defines each one, proves the multivariable chain rule that powers backpropagation, and derives every matrix-calculus identity you need for ML losses.

**What you need from earlier chapters.** Chapter 7 (derivatives, product/chain rules, Taylor's theorem), Chapter 3 (matrices, transpose, matrix multiplication, trace), Chapter 2 and 5 (eigenvalues for the second derivative test).

> **Convention.** Unless stated otherwise, vectors are columns; a scalar function $f:\mathbb{R}^n\to\mathbb{R}$ takes a column vector and returns a number. The gradient $\nabla f(\mathbf{x})$ is written as a column vector with the same shape as $\mathbf{x}$.

---

## 8.1 Functions of several variables and partial derivatives

A function $f:\mathbb{R}^n\to\mathbb{R}$ takes a vector $\mathbf{x}=(x_1,\dots,x_n)$ and outputs one number. For example:

$$f(x,y)=x^2y+\sin y,\qquad g(x,y,z)=x^2+y^2+z^2,\qquad L(w_1,w_2)=\frac12(w_1^2+3w_2^2).$$

For $n=2$, the graph $z=f(x,y)$ is a surface. A **level set** (or **level curve** for $n=2$) is the set of inputs where $f$ equals a fixed constant:

$$\{ (x,y):f(x,y)=c \}.$$

For $g(x,y)=x^2+y^2$, the level curve $g=1$ is the unit circle, $g=4$ is the circle of radius $2$, and $g=0$ is just the origin. A **contour plot** draws several level curves on the same picture; it is the standard way to visualize a function of two variables.

```
   contour plot of f(x,y) = x² + 2y²         steepest ascent/descent
        y                                           y
        |      ___                                  |   ↗  ↗  ↗
        |    /     \                                |  ↗  gradient ∇f
        |   |       |                               | ↗
  ------+---|-------|--- x                  --------+--------> x
        |   |       |                               |  ↙ steepest descent -∇f
        |    \ ___ /                                |
```

### Partial derivatives

> **Definition 8.1 (Partial derivative).** For $f:\mathbb{R}^n\to\mathbb{R}$, the **partial derivative with respect to $x_i$** at $\mathbf{a}$ is the derivative of the one-variable function obtained by holding every other coordinate fixed:
> $$\frac{\partial f}{\partial x_i}(\mathbf{a})=\lim_{h\to0}\frac{f(\mathbf{a}+h\mathbf{e}_i)-f(\mathbf{a})}{h}.$$
> Other notations: $f_{x_i}$, $\partial_i f$, or $D_i f$.

**How to compute a partial derivative:** treat all variables except $x_i$ as constants, and differentiate with respect to $x_i$ using Chapter 7 rules.

**Example 8.2.** For $f(x,y)=x^2y+\sin y$:

- Treat $y$ as constant: $\frac{\partial f}{\partial x}=2xy$.
- Treat $x$ as constant: $\frac{\partial f}{\partial y}=x^2+\cos y$.

At $(x,y)=(1,2)$: $\partial_x f(1,2)=4$, $\partial_y f(1,2)=1+\cos2\approx0.584$. $\checkmark$

**Geometric meaning.** Slice the surface $z=f(x,y)$ with the plane $y=b$. The slope of the resulting curve at $x=a$ is $\partial_x f(a,b)$. Similarly, slicing with $x=a$ gives slope $\partial_y f(a,b)$. Another way to see it: if you stand at $(a,b)$ and walk in the $x$-direction (east), your rate of change of height is $f_x(a,b)$; walking north, it is $f_y(a,b)$.

```
     z = f(x,y)
          ___---___          slope in x-direction at (a,b) = f_x(a,b)
      __--         --__
     /   slice y=b      \
    +--------------------+----> y
    |  curve z=f(x,b)
    |
    x
```

**Example 8.3 (A norm-like function).** For $f(\mathbf{x})=\|\mathbf{x}\|^2=\sum_{i=1}^n x_i^2$, holding all coordinates except $x_i$ fixed gives

$$\frac{\partial f}{\partial x_i}=2x_i,\qquad\text{so}\qquad \nabla f(\mathbf{x})=(2x_1,\dots,2x_n)^\top=2\mathbf{x}.$$

### Higher-order partial derivatives and Clairaut's theorem

Differentiating a partial derivative again gives **second-order partial derivatives**:

$$f_{xx}=\frac{\partial^2 f}{\partial x^2},\qquad f_{xy}=\frac{\partial}{\partial y}\left(\frac{\partial f}{\partial x}\right),\qquad f_{yx}=\frac{\partial}{\partial x}\left(\frac{\partial f}{\partial y}\right).$$

**Theorem 8.4 (Clairaut/Schwarz: mixed partials commute).** Suppose $f$ has continuous second-order partial derivatives on an open set containing $(a,b)$. Then

$$f_{xy}(a,b)=f_{yx}(a,b).$$

**Proof.** Take small $h,k\neq0$ and consider the mixed difference

$$\Delta=f(a+h,b+k)-f(a+h,b)-f(a,b+k)+f(a,b).$$

Define $\phi(x)=f(x,b+k)-f(x,b)$. Then $\Delta=\phi(a+h)-\phi(a)$. By the Mean Value Theorem (Theorem 0.11), $\phi(a+h)-\phi(a)=h\phi'(a+\theta h)$ for some $\theta\in(0,1)$, and

$$\phi'(x)=\frac{\partial f}{\partial x}(x,b+k)-\frac{\partial f}{\partial x}(x,b).$$

Apply the MVT again in the $y$-variable to the function $y\mapsto \frac{\partial f}{\partial x}(a+\theta h,y)$:

$$\Delta=hk\,\frac{\partial^2 f}{\partial y\,\partial x}(a+\theta h,b+\eta k)$$

for some $\eta\in(0,1)$. Now repeat the same argument in the opposite order: let $\psi(y)=f(a+h,y)-f(a,y)$. Then $\Delta=\psi(b+k)-\psi(b)=k\psi'(b+\theta'k)$ for some $\theta'\in(0,1)$, and $\psi'(y)=\frac{\partial f}{\partial y}(a+h,y)-\frac{\partial f}{\partial y}(a,y)$. Applying the MVT in the $x$-variable gives

$$\Delta=hk\,\frac{\partial^2 f}{\partial x\,\partial y}(a+\xi h,b+\theta'k)$$

for some $\xi\in(0,1)$. Equating the two expressions for $\Delta$ (for all small nonzero $h,k$) and letting $h,k\to0$, continuity of the second partials gives $f_{xy}(a,b)=f_{yx}(a,b)$. $\square$

**Plain English.** For smooth functions, the order of differentiation does not matter. We will therefore write the Hessian as a symmetric matrix in Section 8.5.

---

## 8.2 The gradient and directional derivatives

> **Definition 8.5 (Gradient).** For a differentiable function $f:\mathbb{R}^n\to\mathbb{R}$, the **gradient** at $\mathbf{a}$ is the vector of partial derivatives:
> $$\nabla f(\mathbf{a})=\begin{bmatrix}\frac{\partial f}{\partial x_1}(\mathbf{a})\\ \frac{\partial f}{\partial x_2}(\mathbf{a})\\ \vdots\\ \frac{\partial f}{\partial x_n}(\mathbf{a})\end{bmatrix}\in\mathbb{R}^n.$$

In machine learning, if $L(\mathbf{w})$ is the loss as a function of the weight vector $\mathbf{w}$, then $\nabla L(\mathbf{w})$ is the direction and rate of steepest **increase** of the loss. To decrease the loss, move opposite to it (Chapter 12).

> **Definition 8.6 (Directional derivative).** For a unit vector $\mathbf{u}\in\mathbb{R}^n$ ($\|\mathbf{u}\|=1$), the **directional derivative** of $f$ at $\mathbf{a}$ in the direction $\mathbf{u}$ is
> $$D_{\mathbf{u}}f(\mathbf{a})=\lim_{t\to0}\frac{f(\mathbf{a}+t\mathbf{u})-f(\mathbf{a})}{t}.$$
> It is the rate of change of $f$ as you move from $\mathbf{a}$ in direction $\mathbf{u}$ at unit speed.

**Theorem 8.7 (Directional derivative is the gradient dotted with the direction).** If $f$ is differentiable at $\mathbf{a}$ (Definition 8.9 below), then for every unit vector $\mathbf{u}$,

$$D_{\mathbf{u}}f(\mathbf{a})=\nabla f(\mathbf{a})\cdot\mathbf{u}.$$

**Proof.** Differentiability gives (Definition 8.9)

$$f(\mathbf{a}+t\mathbf{u})=f(\mathbf{a})+t\,\nabla f(\mathbf{a})\cdot\mathbf{u}+\varepsilon(t\mathbf{u})\,\|t\mathbf{u}\|,\qquad \varepsilon(\mathbf{h})\to0\text{ as }\mathbf{h}\to\mathbf{0}.$$

Subtract $f(\mathbf{a})$ and divide by $t\neq0$:

$$\frac{f(\mathbf{a}+t\mathbf{u})-f(\mathbf{a})}{t}=\nabla f(\mathbf{a})\cdot\mathbf{u}+\varepsilon(t\mathbf{u})\,\|t\mathbf{u}\|\,\frac{1}{t}.$$

Since $\mathbf{u}$ is a unit vector, $\|t\mathbf{u}\|/t=|t|/t$ has absolute value $1$, so the error term tends to $0$ as $t\to0$ because $\varepsilon(t\mathbf{u})\to0$. Taking the limit gives $\nabla f(\mathbf{a})\cdot\mathbf{u}$. $\square$

**Theorem 8.8 (Steepest ascent and descent).** If $\nabla f(\mathbf{a})\neq\mathbf{0}$, then among all unit directions $\mathbf{u}$:

1. the directional derivative $D_{\mathbf{u}}f(\mathbf{a})$ is **maximized** when $\mathbf{u}$ points along $\nabla f(\mathbf{a})$, with maximum value $\|\nabla f(\mathbf{a})\|$;
2. it is **minimized** when $\mathbf{u}$ points along $-\nabla f(\mathbf{a})$, with minimum value $-\|\nabla f(\mathbf{a})\|$.

**Proof.** By Cauchy–Schwarz (Theorem 1.10) and Theorem 8.7,

$$\nabla f(\mathbf{a})\cdot\mathbf{u}\le\|\nabla f(\mathbf{a})\|\,\|\mathbf{u}\|=\|\nabla f(\mathbf{a})\|,$$

with equality exactly when $\mathbf{u}$ is a positive multiple of $\nabla f(\mathbf{a})$; since $\|\mathbf{u}\|=1$, this means $\mathbf{u}=\nabla f(\mathbf{a})/\|\nabla f(\mathbf{a})\|$. Similarly, $\nabla f(\mathbf{a})\cdot\mathbf{u}\ge-\|\nabla f(\mathbf{a})\|$, with equality when $\mathbf{u}=-\nabla f(\mathbf{a})/\|\nabla f(\mathbf{a})\|$. $\square$

**Consequences for optimization and geometry.**

- **Steepest ascent** direction: $\mathbf{u}=\nabla f/\|\nabla f\|$.
- **Steepest descent** direction: $\mathbf{u}=-\nabla f/\|\nabla f\|$. Gradient descent (Chapter 12) takes steps $\mathbf{x}_{t+1}=\mathbf{x}_t-\eta\nabla f(\mathbf{x}_t)$ for this reason.
- **Gradient is perpendicular to level sets.** Let $\mathbf{x}(t)$ be a differentiable curve that stays on a level set $f(\mathbf{x}(t))=c$. Differentiating with respect to $t$ using the chain rule (Theorem 8.13 below) gives
  $$\nabla f(\mathbf{x}(t))\cdot\mathbf{x}'(t)=0.$$
  Since $\mathbf{x}'(t)$ is tangent to the level curve, $\nabla f$ is orthogonal to the level curve at every point. This is why gradient arrows cross contour lines at right angles.

```
     level curves of f                    gradient field
        ____                                  ↗  ↗  ↗
      /      \                              ↗  ↗  ↗
     |   f=c  |                            ↗  ↗  ↗
      \ ____ /                            ↗  ↗  ↗
   ∇f points perpendicular to the contour, toward increasing f.
   -∇f points perpendicular, toward decreasing f.
```

---

## 8.3 Differentiability in several variables

A function $f:\mathbb{R}^n\to\mathbb{R}$ is differentiable at $\mathbf{a}$ if, zoomed in close enough, it looks like a plane (its tangent plane), just as a one-variable function looks like its tangent line.

> **Definition 8.9 (Differentiability).** $f:\mathbb{R}^n\to\mathbb{R}$ is **differentiable at $\mathbf{a}$** if there exists a vector $\mathbf{g}\in\mathbb{R}^n$ such that
> $$f(\mathbf{a}+\mathbf{h})=f(\mathbf{a})+\mathbf{g}\cdot\mathbf{h}+\varepsilon(\mathbf{h})\,\|\mathbf{h}\|, \tag{8.1}$$
> where $\varepsilon(\mathbf{h})\to0$ as $\mathbf{h}\to\mathbf{0}$. The linear function $\mathbf{h}\mapsto f(\mathbf{a})+\mathbf{g}\cdot\mathbf{h}$ is the **linear approximation** (tangent plane) of $f$ at $\mathbf{a}$.

**Theorem 8.10 (Differentiability determines the gradient uniquely).** If (8.1) holds, then the vector $\mathbf{g}$ is unique and equals $\nabla f(\mathbf{a})$. In particular, all partial derivatives exist and

$$f(\mathbf{a}+\mathbf{h})=f(\mathbf{a})+\nabla f(\mathbf{a})\cdot\mathbf{h}+\varepsilon(\mathbf{h})\|\mathbf{h}\|. \tag{8.2}$$

**Proof.** First show each partial derivative exists and equals $g_i$. Set $\mathbf{h}=t\mathbf{e}_i$ in (8.1):

$$f(\mathbf{a}+t\mathbf{e}_i)=f(\mathbf{a})+t\,g_i+\varepsilon(t\mathbf{e}_i)|t|.$$

Divide by $t$ and let $t\to0$: the difference quotient tends to $g_i$ (the error term $\varepsilon(t\mathbf{e}_i)|t|/t$ tends to $0$). So $\frac{\partial f}{\partial x_i}(\mathbf{a})=g_i$. Since this holds for every $i$, $\mathbf{g}=\nabla f(\mathbf{a})$, proving existence and uniqueness at once. $\square$

**Differentiable implies continuous.** Taking $\|\mathbf{h}\|\to0$ in (8.2), every term except $f(\mathbf{a})$ vanishes, so $f(\mathbf{a}+\mathbf{h})\to f(\mathbf{a})$.

**Warning: partial derivatives can exist even when $f$ is not differentiable (or not even continuous).** Consider

$$f(x,y)=\begin{cases}\dfrac{xy}{x^2+y^2}, & (x,y)\neq(0,0),\\ 0, & (x,y)=(0,0).\end{cases}$$

Along the axes, $f(x,0)=0$ and $f(0,y)=0$, so

$$f_x(0,0)=\lim_{h\to0}\frac{f(h,0)-f(0,0)}h=0,\qquad f_y(0,0)=\lim_{h\to0}\frac{f(0,h)-f(0,0)}h=0.$$

Yet along the diagonal $y=x$ (for $x>0$), $f(x,x)=\frac{x^2}{2x^2}=\frac12$, which does not approach $f(0,0)=0$. So $f$ is not continuous at $(0,0)$, hence not differentiable there, even though both partial derivatives exist. Partial derivatives only measure change along the coordinate axes; differentiability requires all directions to be controlled at once.

**Theorem 8.11 (Continuous partials imply differentiability).** Suppose all partial derivatives of $f$ exist and are continuous in an open ball around $\mathbf{a}$. Then $f$ is differentiable at $\mathbf{a}$.

**Proof.** Write $\mathbf{h}=(h_1,\dots,h_n)$ and define intermediate points

$$\mathbf{p}_0=\mathbf{a},\qquad \mathbf{p}_k=\mathbf{a}+h_1\mathbf{e}_1+\cdots+h_k\mathbf{e}_k\quad(1\le k\le n),$$

so $\mathbf{p}_n=\mathbf{a}+\mathbf{h}$. Telescoping,

$$f(\mathbf{a}+\mathbf{h})-f(\mathbf{a})=\sum_{k=1}^n\big(f(\mathbf{p}_k)-f(\mathbf{p}_{k-1})\big).$$

In the $k$-th term, only coordinate $k$ changes: $\mathbf{p}_k=\mathbf{p}_{k-1}+h_k\mathbf{e}_k$. By the one-dimensional Mean Value Theorem applied to the function $t\mapsto f(\mathbf{p}_{k-1}+t\mathbf{e}_k)$,

$$f(\mathbf{p}_k)-f(\mathbf{p}_{k-1})=h_k\,\frac{\partial f}{\partial x_k}(\mathbf{q}_k)$$

for some point $\mathbf{q}_k$ on the segment between $\mathbf{p}_{k-1}$ and $\mathbf{p}_k$. Therefore

$$f(\mathbf{a}+\mathbf{h})-f(\mathbf{a})=\sum_{k=1}^n h_k\frac{\partial f}{\partial x_k}(\mathbf{a})+\sum_{k=1}^n h_k\left(\frac{\partial f}{\partial x_k}(\mathbf{q}_k)-\frac{\partial f}{\partial x_k}(\mathbf{a})\right).$$

The first sum is $\nabla f(\mathbf{a})\cdot\mathbf{h}$. For the second, let $\varepsilon>0$. By continuity of the partials at $\mathbf{a}$ and the fact that every $\mathbf{q}_k\to\mathbf{a}$ as $\mathbf{h}\to\mathbf{0}$, each bracket has absolute value $<\varepsilon/\sqrt n$ for $\|\mathbf{h}\|$ small. Then by Cauchy–Schwarz the second sum is at most

$$\left(\sum_{k=1}^n h_k^2\right)^{1/2}\left(\sum_{k=1}^n\left(\frac{\varepsilon}{\sqrt n}\right)^2\right)^{1/2}=\|\mathbf{h}\|\,\varepsilon.$$

Thus (8.2) holds with $\varepsilon(\mathbf{h})\to0$. $\square$

**Plain English.** If the partial derivatives vary continuously, the function is differentiable and its tangent plane is a good approximation. Every function in this book built from polynomials, exponentials, logs, sines, and cosines has continuous partial derivatives on its domain, so the theorem applies throughout.

**Example 8.12 (Tangent plane).** Find the tangent plane to $f(x,y)=x^2+y^2$ at $(1,2)$. $f(1,2)=5$, $\partial_x f=2x=2$, $\partial_y f=2y=4$. Tangent plane:

$$z=f(1,2)+\nabla f(1,2)\cdot(x-1,y-2)=5+2(x-1)+4(y-2)=2x+4y-5.$$

Near $(1,2)$, $f(x,y)\approx2x+4y-5$: at $(1.01,1.99)$, $f=1.0201+3.9601=4.9802$; plane gives $2.02+7.96-5=4.98$, error $0.0002$. $\checkmark$

---

## 8.4 The Jacobian and the multivariable chain rule

Many functions in ML are vector-valued: a layer maps $\mathbf{x}\in\mathbb{R}^n$ to $\mathbf{z}\in\mathbb{R}^m$, and a network is a composition of such maps.

> **Definition 8.12 (Jacobian matrix).** Let $\mathbf{F}:\mathbb{R}^n\to\mathbb{R}^m$ have component functions $F_1,\dots,F_m$. Its **Jacobian matrix** at $\mathbf{x}$ is the $m\times n$ matrix
> $$\mathbf{J}_{\mathbf{F}}(\mathbf{x})=\begin{bmatrix}\dfrac{\partial F_1}{\partial x_1}&\cdots&\dfrac{\partial F_1}{\partial x_n}\\ \vdots&\ddots&\vdots\\ \dfrac{\partial F_m}{\partial x_1}&\cdots&\dfrac{\partial F_m}{\partial x_n}\end{bmatrix}.$$
> Row $i$ is the gradient of $F_i$ written as a row: the $i$-th row is $(\nabla F_i(\mathbf{x}))^\top$.

**Differentiability of vector-valued functions.** $\mathbf{F}:\mathbb{R}^n\to\mathbb{R}^m$ is **differentiable** at $\mathbf{a}$ if
$$\mathbf{F}(\mathbf{a}+\mathbf{h})=\mathbf{F}(\mathbf{a})+\mathbf{J}_{\mathbf{F}}(\mathbf{a})\mathbf{h}+\boldsymbol{\varepsilon}(\mathbf{h})\|\mathbf{h}\|, \tag{8.3}$$
where $\boldsymbol{\varepsilon}(\mathbf{h})\in\mathbb{R}^m$ and $\|\boldsymbol{\varepsilon}(\mathbf{h})\|\to0$ as $\mathbf{h}\to\mathbf{0}$. Equivalently, each component $F_i$ is differentiable as a scalar function; then the $i$-th row of $\mathbf{J}_{\mathbf{F}}$ is $\nabla F_i^\top$. (If all partial derivatives are continuous, $\mathbf{F}$ is differentiable by applying Theorem 8.11 to each component.)

**Theorem 8.13 (Chain rule for vector-valued functions).** Let $\mathbf{G}:\mathbb{R}^n\to\mathbb{R}^m$ be differentiable at $\mathbf{x}$, and let $\mathbf{F}:\mathbb{R}^m\to\mathbb{R}^k$ be differentiable at $\mathbf{G}(\mathbf{x})$. Then the composition $\mathbf{H}=\mathbf{F}\circ\mathbf{G}$ is differentiable at $\mathbf{x}$, and
$$\mathbf{J}_{\mathbf{H}}(\mathbf{x})=\mathbf{J}_{\mathbf{F}}(\mathbf{G}(\mathbf{x}))\,\mathbf{J}_{\mathbf{G}}(\mathbf{x}).$$
**Shape check:** $(k\times m)(m\times n)=(k\times n)$, matching $\mathbf{H}:\mathbb{R}^n\to\mathbb{R}^k$.

**Proof.** Let $\mathbf{u}=\mathbf{G}(\mathbf{x})$ and $\Delta\mathbf{u}=\mathbf{G}(\mathbf{x}+\mathbf{h})-\mathbf{G}(\mathbf{x})$. By (8.3) applied to $\mathbf{G}$,
$$\Delta\mathbf{u}=\mathbf{J}_{\mathbf{G}}(\mathbf{x})\mathbf{h}+\boldsymbol{\varepsilon}_{\mathbf{G}}(\mathbf{h})\|\mathbf{h}\|,$$
with $\boldsymbol{\varepsilon}_{\mathbf{G}}(\mathbf{h})\to\mathbf{0}$. In particular $\Delta\mathbf{u}\to\mathbf{0}$ as $\mathbf{h}\to\mathbf{0}$ (so $\mathbf{G}$ is continuous). By (8.3) applied to $\mathbf{F}$ at $\mathbf{u}$ with step $\Delta\mathbf{u}$,
$$\mathbf{F}(\mathbf{u}+\Delta\mathbf{u})-\mathbf{F}(\mathbf{u})=\mathbf{J}_{\mathbf{F}}(\mathbf{u})\Delta\mathbf{u}+\boldsymbol{\varepsilon}_{\mathbf{F}}(\Delta\mathbf{u})\|\Delta\mathbf{u}\|.$$
Substituting $\Delta\mathbf{u}$ into the first term:
$$\mathbf{H}(\mathbf{x}+\mathbf{h})-\mathbf{H}(\mathbf{x})
=\mathbf{J}_{\mathbf{F}}(\mathbf{u})\mathbf{J}_{\mathbf{G}}(\mathbf{x})\mathbf{h}
+\mathbf{J}_{\mathbf{F}}(\mathbf{u})\boldsymbol{\varepsilon}_{\mathbf{G}}(\mathbf{h})\|\mathbf{h}\|
+\boldsymbol{\varepsilon}_{\mathbf{F}}(\Delta\mathbf{u})\|\Delta\mathbf{u}\|.$$
Subtract the linear term $\mathbf{J}_{\mathbf{F}}(\mathbf{u})\mathbf{J}_{\mathbf{G}}(\mathbf{x})\mathbf{h}$ and divide by $\|\mathbf{h}\|$:
$$\frac{\|\text{error}\|}{\|\mathbf{h}\|}\le \|\mathbf{J}_{\mathbf{F}}(\mathbf{u})\boldsymbol{\varepsilon}_{\mathbf{G}}(\mathbf{h})\| + \|\boldsymbol{\varepsilon}_{\mathbf{F}}(\Delta\mathbf{u})\|\,\frac{\|\Delta\mathbf{u}\|}{\|\mathbf{h}\|}.$$
The first term tends to $0$ because $\boldsymbol{\varepsilon}_{\mathbf{G}}(\mathbf{h})\to\mathbf{0}$. For the second, $\boldsymbol{\varepsilon}_{\mathbf{F}}(\Delta\mathbf{u})\to\mathbf{0}$ because $\Delta\mathbf{u}\to\mathbf{0}$, and $\|\Delta\mathbf{u}\|/\|\mathbf{h}\|\le \|\mathbf{J}_{\mathbf{G}}(\mathbf{x})\|_F+\|\boldsymbol{\varepsilon}_{\mathbf{G}}(\mathbf{h})\|$ is bounded (using the bound $\|M\mathbf{v}\|\le\|M\|_F\|\mathbf{v}\|$, proved by Cauchy–Schwarz on each row). Hence the error divided by $\|\mathbf{h}\|$ tends to $0$, which is exactly differentiability with Jacobian $\mathbf{J}_{\mathbf{F}}(\mathbf{u})\mathbf{J}_{\mathbf{G}}(\mathbf{x})$. $\square$

**Corollary 8.14 (Gradient form of the chain rule).** If $L:\mathbb{R}^m\to\mathbb{R}$ is differentiable and $\mathbf{G}:\mathbb{R}^n\to\mathbb{R}^m$ is differentiable, then for $h(\mathbf{x})=L(\mathbf{G}(\mathbf{x}))$,
$$\nabla h(\mathbf{x})=\mathbf{J}_{\mathbf{G}}(\mathbf{x})^\top\,\nabla L(\mathbf{G}(\mathbf{x})).$$
**Proof.** $h$ is scalar-valued, so $\mathbf{J}_h$ is $1\times n$. By Theorem 8.13, $\mathbf{J}_h=\mathbf{J}_L(\mathbf{G}(\mathbf{x}))\mathbf{J}_{\mathbf{G}}(\mathbf{x})$, where $\mathbf{J}_L=(\nabla L)^\top$ is $1\times m$. Since $\nabla h=\mathbf{J}_h^\top$,
$$\nabla h=\mathbf{J}_{\mathbf{G}}^\top\mathbf{J}_L^\top=\mathbf{J}_{\mathbf{G}}^\top\nabla L. \quad\square$$
**Shape check:** $(n\times m)(m\times1)=n\times1$. This single equation is the working horse of backpropagation: each layer multiplies its Jacobian transpose on the left of the incoming gradient.

**Corollary 8.15 (Scalar chain rule with partial derivatives).** Let $z=f(x_1,\dots,x_n)$ and suppose each $x_i=x_i(t)$ is differentiable. Then
$$\frac{dz}{dt}=\sum_{i=1}^n\frac{\partial f}{\partial x_i}\frac{dx_i}{dt}=\nabla f(\mathbf{x})\cdot\mathbf{x}'(t).$$
More generally, if $x_i=x_i(s,t)$, then
$$\frac{\partial z}{\partial s}=\sum_{i=1}^n\frac{\partial f}{\partial x_i}\frac{\partial x_i}{\partial s}.$$

**Proof.** The composite $h(t)=f(x_1(t),\dots,x_n(t))$ is a scalar function of one variable, obtained by composing $\mathbf{x}:\mathbb{R}\to\mathbb{R}^n$ with $f$. By Corollary 8.14, $h'(t)=\mathbf{J}_{\mathbf{x}}(t)^\top\nabla f(\mathbf{x}(t))$. Here $\mathbf{J}_{\mathbf{x}}(t)$ is the $n\times1$ column vector $(x_1'(t),\dots,x_n'(t))^\top$, so the dot product is $\sum_i f_{x_i}x_i'$. The $(s,t)$ version applies the same argument to $s\mapsto\mathbf{x}(s,t)$ with $t$ fixed. $\square$

**Worked example 8.16.** Let $z=x^2y+y^3$, where $x=\sin t$ and $y=e^t$. Then
$$\frac{dz}{dt}=\frac{\partial z}{\partial x}\frac{dx}{dt}+\frac{\partial z}{\partial y}\frac{dy}{dt}=(2xy)(\cos t)+(x^2+3y^2)(e^t).$$
Substituting $x=\sin t$, $y=e^t$ gives $2e^t\sin t\cos t+e^t(\sin^2t+3e^{2t})$. $\checkmark$

**Worked example 8.17 (Chain rule with two intermediate variables).** Let $h(x,y)=f(u,v)$ where $u=x^2+y$ and $v=xy$. Then
$$\frac{\partial h}{\partial x}=f_u(u,v)\frac{\partial u}{\partial x}+f_v(u,v)\frac{\partial v}{\partial x}=2x\,f_u(x^2+y,xy)+y\,f_v(x^2+y,xy),$$
$$\frac{\partial h}{\partial y}=f_u(u,v)\cdot1+f_v(u,v)\cdot x=f_u(x^2+y,xy)+x\,f_v(x^2+y,xy).$$
$\checkmark$

**Backpropagation in one sentence.** A feedforward network computes a composition $L(\mathbf{f}^{(k)}(\cdots\mathbf{f}^{(1)}(\mathbf{x})))$. Its gradient is computed by multiplying Jacobian transposes from the output backwards to the input (Theorem 8.13 and Corollary 8.14); each layer's local Jacobian is multiplied by the gradient flowing back.

---

## 8.5 The Hessian, second-order Taylor, and classifying critical points

> **Definition 8.18 (Hessian matrix).** For a twice-differentiable scalar function $f:\mathbb{R}^n\to\mathbb{R}$, the **Hessian** at $\mathbf{x}$ is the $n\times n$ matrix of second partial derivatives:
> $$\nabla^2f(\mathbf{x})=H_f(\mathbf{x})=\begin{bmatrix}\dfrac{\partial^2f}{\partial x_1^2}&\cdots&\dfrac{\partial^2f}{\partial x_1\partial x_n}\\ \vdots&\ddots&\vdots\\ \dfrac{\partial^2f}{\partial x_n\partial x_1}&\cdots&\dfrac{\partial^2f}{\partial x_n^2}\end{bmatrix}.$$
> It is the Jacobian of the gradient: $H_f=\mathbf{J}_{\nabla f}$.

If the second partials are continuous, Clairaut's theorem (Theorem 8.4) says $H_f$ is **symmetric**: $(H_f)_{ij}=(H_f)_{ji}$.

**Example 8.19.** Let $f(x,y)=x^3+2xy^2-\sin y$. Then
$$\nabla f=\begin{bmatrix}3x^2+2y^2\\4xy-\cos y\end{bmatrix},\qquad H_f=\begin{bmatrix}6x&4y\\4y&4x+\sin y\end{bmatrix}.$$
At $(0,0)$: $H_f(0,0)=\begin{bmatrix}0&0\\0&0\end{bmatrix}$; at $(1,1)$: $H_f(1,1)=\begin{bmatrix}6&4\\4&4+\sin1\end{bmatrix}$. $\checkmark$

**Theorem 8.20 (Second-order Taylor formula).** Let $f:\mathbb{R}^n\to\mathbb{R}$ be twice continuously differentiable on an open set containing the segment from $\mathbf{a}$ to $\mathbf{a}+\mathbf{h}$. Then there exists $t\in(0,1)$ such that
$$f(\mathbf{a}+\mathbf{h})=f(\mathbf{a})+\nabla f(\mathbf{a})\cdot\mathbf{h}+\frac12\,\mathbf{h}^\top H_f(\mathbf{a}+t\mathbf{h})\,\mathbf{h}.$$
If $H_f$ is continuous at $\mathbf{a}$, then
$$f(\mathbf{a}+\mathbf{h})=f(\mathbf{a})+\nabla f(\mathbf{a})\cdot\mathbf{h}+\frac12\,\mathbf{h}^\top H_f(\mathbf{a})\,\mathbf{h}+o(\|\mathbf{h}\|^2).$$

**Proof.** Define the one-variable function $g(s)=f(\mathbf{a}+s\mathbf{h})$ for $s\in[0,1]$. By the scalar chain rule (Corollary 8.15),
$$g'(s)=\sum_i\frac{\partial f}{\partial x_i}(\mathbf{a}+s\mathbf{h})\,h_i=\nabla f(\mathbf{a}+s\mathbf{h})\cdot\mathbf{h}.$$
Differentiating again with the chain rule (each $\partial f/\partial x_i$ is a scalar function of $\mathbf{a}+s\mathbf{h}$),
$$g''(s)=\sum_j\left(\sum_i\frac{\partial^2 f}{\partial x_i\partial x_j}(\mathbf{a}+s\mathbf{h})\,h_i\right)h_j=\mathbf{h}^\top H_f(\mathbf{a}+s\mathbf{h})\,\mathbf{h},$$
using symmetry of $H_f$. Apply the one-variable second-order Taylor theorem (Theorem 7.24) to $g$ on $[0,1]$ with $a=0$, $h=1$: there exists $t\in(0,1)$ such that
$$g(1)=g(0)+g'(0)+\frac12g''(t).$$
Substituting $g(1)=f(\mathbf{a}+\mathbf{h})$, $g(0)=f(\mathbf{a})$, $g'(0)=\nabla f(\mathbf{a})\cdot\mathbf{h}$, and $g''(t)=\mathbf{h}^\top H_f(\mathbf{a}+t\mathbf{h})\mathbf{h}$ gives the first formula. For the second, subtract the formula with $H_f(\mathbf{a})$: the difference is $\frac12\mathbf{h}^\top(H_f(\mathbf{a}+t\mathbf{h})-H_f(\mathbf{a}))\mathbf{h}$, whose absolute value is at most $\frac12\|H_f(\mathbf{a}+t\mathbf{h})-H_f(\mathbf{a})\|_F\|\mathbf{h}\|^2$ (Cauchy–Schwarz in the Frobenius inner product, or the matrix bound from Theorem 8.13), and the matrix difference tends to $0$ as $\mathbf{h}\to\mathbf{0}$ by continuity. Divide by $\|\mathbf{h}\|^2$ to get $o(\|\mathbf{h}\|^2)$. $\square$

**Second-order test for local extrema.** Let $f$ be twice continuously differentiable near a critical point $\mathbf{a}$ (so $\nabla f(\mathbf{a})=\mathbf{0}$). The quadratic form $\mathbf{h}^\top H_f(\mathbf{a})\mathbf{h}$ controls the shape near $\mathbf{a}$. Recall from Chapter 5 that because $H_f(\mathbf{a})$ is symmetric, it has real eigenvalues; it is **positive definite** if all eigenvalues are $>0$, **negative definite** if all are $<0$, **indefinite** if it has both positive and negative eigenvalues, and **semidefinite** if all are $\ge0$ (positive semidefinite) or all $\le0$ (negative semidefinite).

**Theorem 8.21 (Second-order sufficient and necessary conditions).** Let $f$ be twice continuously differentiable near $\mathbf{a}$ with $\nabla f(\mathbf{a})=\mathbf{0}$.

1. If $H_f(\mathbf{a})$ is **positive definite**, then $\mathbf{a}$ is a strict local minimum.
2. If $H_f(\mathbf{a})$ is **negative definite**, then $\mathbf{a}$ is a strict local maximum.
3. If $H_f(\mathbf{a})$ is **indefinite**, then $\mathbf{a}$ is a **saddle point**: every neighborhood of $\mathbf{a}$ contains points where $f$ is larger than $f(\mathbf{a})$ and points where it is smaller; in particular $\mathbf{a}$ is not a local extremum.
4. If $H_f(\mathbf{a})$ is singular, the test is inconclusive.

**Proof.** (1) Let $\lambda_{\min}>0$ be the smallest eigenvalue of $H_f(\mathbf{a})$. By Rayleigh–Ritz (Theorem 5.19), $\mathbf{v}^\top H_f(\mathbf{a})\mathbf{v}\ge\lambda_{\min}\|\mathbf{v}\|^2$ for all $\mathbf{v}$. Since $H_f$ is continuous at $\mathbf{a}$, for $\|\mathbf{h}\|$ small enough we have $\|H_f(\mathbf{a}+t\mathbf{h})-H_f(\mathbf{a})\|_F\le\lambda_{\min}/2$ for all $t\in(0,1)$, so by the bound $|\mathbf{h}^\top M\mathbf{h}|\le\|M\|_F\|\mathbf{h}\|^2$,
$$\mathbf{h}^\top H_f(\mathbf{a}+t\mathbf{h})\mathbf{h}\ge\mathbf{h}^\top H_f(\mathbf{a})\mathbf{h}-\frac{\lambda_{\min}}2\|\mathbf{h}\|^2\ge\frac{\lambda_{\min}}2\|\mathbf{h}\|^2.$$
By Theorem 8.20 and $\nabla f(\mathbf{a})=0$,
$$f(\mathbf{a}+\mathbf{h})-f(\mathbf{a})=\frac12\mathbf{h}^\top H_f(\mathbf{a}+t\mathbf{h})\mathbf{h}\ge\frac{\lambda_{\min}}4\|\mathbf{h}\|^2>0$$
for all sufficiently small $\mathbf{h}\neq\mathbf{0}$. So $\mathbf{a}$ is a strict local minimum.

(2) Apply (1) to $-f$, whose Hessian is $-H_f(\mathbf{a})$, positive definite when $H_f(\mathbf{a})$ is negative definite.

(3) Let $\mathbf{v}$ be a unit eigenvector with eigenvalue $\lambda>0$ and $\mathbf{w}$ a unit eigenvector with eigenvalue $\mu<0$. Along the line $\mathbf{a}+s\mathbf{v}$, Theorem 8.20 gives for small $s\neq0$
$$f(\mathbf{a}+s\mathbf{v})-f(\mathbf{a})=\frac{s^2}{2}\mathbf{v}^\top H_f(\mathbf{a}+t s\mathbf{v})\mathbf{v}.$$
By continuity of $H_f$, the quadratic form in the middle is $>\lambda/2>0$ for small $s$, so $f(\mathbf{a}+s\mathbf{v})>f(\mathbf{a})$. Along $\mathbf{a}+s\mathbf{w}$, the same argument (eigenvalue $\mu<0$) gives $f(\mathbf{a}+s\mathbf{w})<f(\mathbf{a})$ for small $s\neq0$. So $\mathbf{a}$ is neither a local min nor a local max.

(4) For $f(x,y)=x^4+y^4$, $f(x,y)=-x^4-y^4$, and $f(x,y)=x^4-y^4$, the point $(0,0)$ is a critical point with $H_f(0,0)=0$ (semidefinite), yet the first is a minimum, the second a maximum, and the third a saddle. So no conclusion can be drawn from a possibly singular Hessian. $\square$

**Corollary 8.22 (The $2\times2$ Hessian test).** Let $H=\begin{bmatrix}a&b\\b&c\end{bmatrix}$ (symmetric). Then:

- $H$ is positive definite iff $a>0$ and $ac-b^2>0$;
- $H$ is negative definite iff $a<0$ and $ac-b^2>0$;
- $H$ is indefinite iff $ac-b^2<0$;
- if $ac-b^2=0$, the test is inconclusive.

**Proof.** If $a=0$, then $ac-b^2=-b^2\le0$, and $H$ cannot be positive or negative definite (evaluate on $\mathbf{e}_1$: $\mathbf{e}_1^\top H\mathbf{e}_1=a=0$, so $\mathbf{e}_1$ is a direction with zero curvature; hence not PD or ND). Assume $a\neq0$. Completing the square,
$$\begin{bmatrix}x&y\end{bmatrix}\begin{bmatrix}a&b\\b&c\end{bmatrix}\begin{bmatrix}x\\y\end{bmatrix}=a\left(x+\frac ba y\right)^2+\frac{ac-b^2}{a}y^2.$$
If $a>0$ and $ac-b^2>0$, both terms are $\ge0$ for all $(x,y)$ and the second is $>0$ whenever $y\neq0$; if $y=0$ and $(x,y)\neq(0,0)$, the first term is $ax^2>0$. So the form is positive definite. If $a>0$ and $ac-b^2<0$, choose $y=1$ and $x=-b/a$ to make the form negative, while choosing $y=0,x=1$ gives $a>0$; so it takes both signs (indefinite). If $ac-b^2=0$, the form equals $a(x+\frac ba y)^2$, which vanishes on the nonzero line $x=-\frac ba y$, so it is only semidefinite. The negative-definite case follows by applying the positive-definite result to $-H=\begin{bmatrix}-a&-b\\-b&-c\end{bmatrix}$: $-H$ is positive definite iff $-a>0$ (i.e. $a<0$) and $(-a)(-c)-(-b)^2=ac-b^2>0$. $\square$

**Worked example 8.23.** Find and classify the critical points of $f(x,y)=x^2+y^2-xy+x$. $\nabla f=(2x-y+1,\ 2y-x)$. Setting both to zero: $2x-y=-1$, $-x+2y=0\implies x=2y$; then $4y-y=-1\implies y=-\frac13$, $x=-\frac23$. Hessian everywhere: $H=\begin{bmatrix}2&-1\\-1&2\end{bmatrix}$; $a=2>0$, $ac-b^2=4-1=3>0$, so $H$ is positive definite. Hence $\left(-\frac23,-\frac13\right)$ is a strict local (in fact global) minimum. $\checkmark$

---

## 8.6 Matrix calculus identities for machine learning

**Conventions.** For a scalar function $f$ of a vector $\mathbf{x}$, the gradient $\nabla_{\mathbf{x}}f$ has the **same shape as $\mathbf{x}$** (we use column vectors). For a scalar function $f$ of a matrix $X$, the gradient $\nabla_X f$ has the **same shape as $X$**, with entries $(\nabla_X f)_{ij}=\partial f/\partial X_{ij}$. Every identity below is proved by expanding into entries, so there are no layout ambiguities.

**Theorem 8.24 (Vector identities).** Let $\mathbf{x},\mathbf{a}\in\mathbb{R}^n$, $A\in\mathbb{R}^{m\times n}$, $\mathbf{b}\in\mathbb{R}^m$. Then

1. $\nabla_{\mathbf{x}}(\mathbf{a}^\top\mathbf{x})=\mathbf{a}$;
2. $\nabla_{\mathbf{x}}(\mathbf{x}^\top\mathbf{x})=2\mathbf{x}$;
3. $\nabla_{\mathbf{x}}(\mathbf{x}^\top A\mathbf{x})=(A+A^\top)\mathbf{x}$ (and $2A\mathbf{x}$ if $A$ is symmetric);
4. $\nabla_{\mathbf{x}}\|A\mathbf{x}-\mathbf{b}\|^2=2A^\top(A\mathbf{x}-\mathbf{b})$;
5. the Jacobian of $\mathbf{x}\mapsto A\mathbf{x}$ is $A$.

**Proof.** (1) $\mathbf{a}^\top\mathbf{x}=\sum_j a_jx_j$, so $\partial/\partial x_i=\sum_j a_j\delta_{ij}=a_i$.

(2) $\mathbf{x}^\top\mathbf{x}=\sum_j x_j^2$, so $\partial/\partial x_i=2x_i$.

(3) Write the quadratic form as a double sum:
$$\mathbf{x}^\top A\mathbf{x}=\sum_{i=1}^n\sum_{j=1}^n x_iA_{ij}x_j.$$
Differentiate with respect to $x_k$. The variable $x_k$ appears as the first factor when $i=k$ and as the second factor when $j=k$ (if both, the term $A_{kk}x_k^2$ contributes $2A_{kk}x_k$, which is exactly both contributions added):
$$\frac{\partial}{\partial x_k}\mathbf{x}^\top A\mathbf{x}=\sum_{j=1}^n A_{kj}x_j+\sum_{i=1}^n x_iA_{ik}=(A\mathbf{x})_k+(A^\top\mathbf{x})_k.$$
So the gradient is $(A+A^\top)\mathbf{x}$. If $A=A^\top$, this is $2A\mathbf{x}$.

(4) Expand:
$$\|A\mathbf{x}-\mathbf{b}\|^2=(A\mathbf{x}-\mathbf{b})^\top(A\mathbf{x}-\mathbf{b})=\mathbf{x}^\top A^\top A\mathbf{x}-2\mathbf{b}^\top A\mathbf{x}+\mathbf{b}^\top\mathbf{b}.$$
Since $A^\top A$ is symmetric and $\mathbf{b}^\top A\mathbf{x}=(A^\top\mathbf{b})^\top\mathbf{x}$, parts (1) and (3) give
$$\nabla_{\mathbf{x}}\|A\mathbf{x}-\mathbf{b}\|^2=2A^\top A\mathbf{x}-2A^\top\mathbf{b}=2A^\top(A\mathbf{x}-\mathbf{b}).$$

(5) The $i$-th component of $A\mathbf{x}$ is $\sum_j A_{ij}x_j$, whose partial derivative with respect to $x_j$ is $A_{ij}$; these entries form the Jacobian $A$. $\square$

**Normal equations from calculus (revisited).** Example 6.5 derived least squares geometrically. With Theorem 8.24(4), the gradient of $L(\mathbf{x})=\frac12\|A\mathbf{x}-\mathbf{b}\|^2$ is $A^\top(A\mathbf{x}-\mathbf{b})$; setting it to $\mathbf{0}$ gives $A^\top A\mathbf{x}=A^\top\mathbf{b}$, exactly the normal equations. (The factor $\frac12$ just removes the $2$.)

**Theorem 8.25 (Matrix trace identities).** For matrices of compatible sizes,

1. $\nabla_X\operatorname{tr}(A^\top X)=A$ for $X,A\in\mathbb{R}^{m\times n}$;
2. $\nabla_X\operatorname{tr}(X^\top X)=2X$ for $X\in\mathbb{R}^{m\times n}$;
3. $\nabla_X\operatorname{tr}(AXB)=A^\top B^\top$ for $A\in\mathbb{R}^{p\times m}$, $X\in\mathbb{R}^{m\times n}$, $B\in\mathbb{R}^{n\times p}$;
4. $\nabla_X\operatorname{tr}(X^\top AX)=(A+A^\top)X$ for $X\in\mathbb{R}^{m\times n}$, $A\in\mathbb{R}^{m\times m}$.

**Proof.** (1) $\operatorname{tr}(A^\top X)=\sum_{i=1}^m\sum_{j=1}^n A_{ij}X_{ij}$ (Theorem 3.12(6)); differentiating with respect to $X_{ij}$ gives $A_{ij}$.

(2) $\operatorname{tr}(X^\top X)=\sum_{i,j}X_{ij}^2$; the derivative with respect to $X_{ij}$ is $2X_{ij}$.

(3) $\operatorname{tr}(AXB)=\sum_{i=1}^p(AXB)_{ii}=\sum_{i=1}^p\sum_{j=1}^m\sum_{k=1}^n A_{ij}X_{jk}B_{ki}$. The derivative with respect to $X_{jk}$ is
$$\sum_{i=1}^p A_{ij}B_{ki}=(BA)_{kj}=(A^\top B^\top)_{jk}.$$
(4) $\operatorname{tr}(X^\top AX)=\sum_{i=1}^n\sum_{j,k=1}^m X_{ji}A_{jk}X_{ki}$ (as computed in the proof for $n$-column case: $X^\top AX$ is $n\times n$ with diagonal entries $\sum_{j,k}X_{ji}A_{jk}X_{ki}$). Differentiating with respect to $X_{pq}$ picks up the two places where $X_{pq}$ can occur: $(j=p,i=q)$ in the first factor gives $\sum_k A_{pk}X_{kq}=(AX)_{pq}$; $(k=p,i=q)$ in the second factor gives $\sum_j X_{jq}A_{jp}=(A^\top X)_{pq}$. So the gradient entry is $((A+A^\top)X)_{pq}$. $\square$

### Softmax, cross-entropy, and sigmoid

**Definition 8.26 (Softmax and sigmoid).** For $\mathbf{z}\in\mathbb{R}^K$,
$$\operatorname{softmax}(\mathbf{z})_i=\frac{e^{z_i}}{\sum_{j=1}^K e^{z_j}},\qquad i=1,\dots,K.$$
For a scalar $z\in\mathbb{R}$, the **sigmoid** is $\sigma(z)=\dfrac{1}{1+e^{-z}}$.

**Theorem 8.27 (Derivatives of softmax and log-sum-exp).** Let $S=\sum_{j=1}^K e^{z_j}$ and $p_i=e^{z_i}/S$ (so $p=\operatorname{softmax}(\mathbf{z})$). Then

1. $\nabla_{\mathbf{z}}\log S=\mathbf{p}$;
2. the Jacobian of softmax is $\mathbf{J}_{\mathbf{p}}(\mathbf{z})=\operatorname{diag}(\mathbf{p})-\mathbf{p}\mathbf{p}^\top$;
3. $\sigma'(z)=\sigma(z)(1-\sigma(z))$.

**Proof.** (1) $\frac{\partial}{\partial z_i}\log S=\frac{1}{S}\frac{\partial S}{\partial z_i}=\frac{e^{z_i}}{S}=p_i$.

(2) By the quotient rule,
$$\frac{\partial p_i}{\partial z_j}=\frac{\delta_{ij}e^{z_i}S-e^{z_i}e^{z_j}}{S^2}=\delta_{ij}\frac{e^{z_i}}{S}-\frac{e^{z_i}}{S}\frac{e^{z_j}}{S}=\delta_{ij}p_i-p_ip_j.$$
The matrix with entries $\delta_{ij}p_i$ is $\operatorname{diag}(\mathbf{p})$; the matrix with entries $p_ip_j$ is $\mathbf{p}\mathbf{p}^\top$.

(3) $\sigma'(z)=-1\cdot(1+e^{-z})^{-2}\cdot(-e^{-z})=\frac{e^{-z}}{(1+e^{-z})^2}=\frac{1}{1+e^{-z}}\cdot\frac{e^{-z}}{1+e^{-z}}=\sigma(z)(1-\sigma(z))$. $\square$

**Theorem 8.28 (Cross-entropy loss gradient).** Let $\mathbf{z}\in\mathbb{R}^K$ be logits, $\mathbf{p}=\operatorname{softmax}(\mathbf{z})$, and let $\mathbf{y}\in\mathbb{R}^K$ be a probability vector (e.g. one-hot target, $\sum_i y_i=1$). Define the cross-entropy loss
$$L(\mathbf{z})=-\sum_{i=1}^K y_i\log p_i.$$
Then
$$\nabla_{\mathbf{z}}L=\mathbf{p}-\mathbf{y}.$$
In particular, if the true class is $k$ (so $y_k=1$ and $y_i=0$ for $i\neq k$), then $\frac{\partial L}{\partial z_i}=p_i-\delta_{ik}$.

**Proof.** Since $\log p_i=z_i-\log S$, we have
$$L(\mathbf{z})=-\sum_i y_i z_i+\left(\sum_i y_i\right)\log S=-\mathbf{y}^\top\mathbf{z}+\log S.$$
The gradient of $-\mathbf{y}^\top\mathbf{z}$ is $-\mathbf{y}$ (Theorem 8.24(1)), and the gradient of $\log S$ is $\mathbf{p}$ by Theorem 8.27(1). Adding gives $\mathbf{p}-\mathbf{y}$. The one-hot case is $\mathbf{y}=\mathbf{e}_k$. $\square$

**Why cross-entropy appears everywhere.** In classification, $p_i$ is the model's predicted probability of class $i$. The gradient $\mathbf{p}-\mathbf{y}$ is beautifully simple: the update pushes predicted probabilities toward the true one-hot target, with error zero exactly when $\mathbf{p}=\mathbf{y}$.

**Theorem 8.29 (Gradients of a linear layer / backpropagation).** Let $\mathbf{z}=W\mathbf{x}+\mathbf{b}$ with $W\in\mathbb{R}^{m\times n}$, $\mathbf{x}\in\mathbb{R}^n$, $\mathbf{b}\in\mathbb{R}^m$. Let $L:\mathbb{R}^m\to\mathbb{R}$ be differentiable and let $\mathbf{g}=\nabla_{\mathbf{z}}L(\mathbf{z})\in\mathbb{R}^m$. Then
$$\nabla_W L=\mathbf{g}\mathbf{x}^\top\in\mathbb{R}^{m\times n},\qquad \nabla_{\mathbf{b}}L=\mathbf{g}\in\mathbb{R}^m,\qquad \nabla_{\mathbf{x}}L=W^\top\mathbf{g}\in\mathbb{R}^n.$$

**Proof.** Component $k$ of $\mathbf{z}$ is $z_k=\sum_{l=1}^n W_{kl}x_l+b_k$. By the scalar chain rule (Corollary 8.15),

- $\frac{\partial L}{\partial W_{ij}}=\sum_{k=1}^m\frac{\partial L}{\partial z_k}\frac{\partial z_k}{\partial W_{ij}}=\sum_k g_k\,\delta_{ki}x_j=g_i x_j$, which is entry $(i,j)$ of $\mathbf{g}\mathbf{x}^\top$.
- $\frac{\partial L}{\partial b_j}=\sum_k g_k\frac{\partial z_k}{\partial b_j}=\sum_k g_k\delta_{kj}=g_j$.
- $\frac{\partial L}{\partial x_j}=\sum_k g_k\frac{\partial z_k}{\partial x_j}=\sum_k g_k W_{kj}=(W^\top\mathbf{g})_j$.

So the three gradients are as claimed. $\square$

**Batch version (for reference).** If $X$ is $N\times n$ (rows are samples), $W$ is $m\times n$, $\mathbf{1}_N$ is the all-ones column, and $Z=XW^\top+\mathbf{1}_N\mathbf{b}^\top$ is $N\times m$, then with $G=\nabla_Z L$ ($N\times m$):
$$\nabla_W L=G^\top X\ (m\times n),\qquad \nabla_{\mathbf{b}}L=G^\top\mathbf{1}_N\ (m\times1),\qquad \nabla_X L=GW\ (N\times n).$$
The single-sample formulas above are the case $N=1$.

**Definition 8.30 (Mean squared error).** For a data matrix $X\in\mathbb{R}^{N\times d}$, target vector $\mathbf{y}\in\mathbb{R}^N$, and weight vector $\mathbf{w}\in\mathbb{R}^d$, the mean squared error is
$$L(\mathbf{w})=\frac{1}{N}\|X\mathbf{w}-\mathbf{y}\|^2.$$
By Theorem 8.24(4),
$$\nabla_{\mathbf{w}}L(\mathbf{w})=\frac{2}{N}X^\top(X\mathbf{w}-\mathbf{y}).$$
Setting this to zero gives the normal equations $X^\top X\mathbf{w}=X^\top\mathbf{y}$ of Chapter 6.

---

## 8.7 Common mistakes

1. **Treating other variables as constants only for some rules.** In $\partial f/\partial x$, every occurrence of $y,z,\dots$ is a constant — including inside products, powers, and functions like $\sin(yz)$.
2. **Thinking partial derivatives exist $\Rightarrow$ differentiability.** The function $xy/(x^2+y^2)$ at the origin has both partials equal to $0$ yet is not even continuous. Continuous partials (Theorem 8.11) is the right sufficient condition.
3. **Confusing the gradient (shape $n$) with its transpose (shape $1\times n$).** In the chain rule, rows of a Jacobian are gradients of components; $\nabla_{\mathbf{x}}(L\circ\mathbf{G})=\mathbf{J}_{\mathbf{G}}^\top\nabla L$. Check shapes before computing.
4. **Reversing the chain-rule order.** $\mathbf{J}_{\mathbf{F}\circ\mathbf{G}}=\mathbf{J}_{\mathbf{F}}(\mathbf{G}(\mathbf{x}))\,\mathbf{J}_{\mathbf{G}}(\mathbf{x})$, not the other way around; the inner Jacobian goes on the right.
5. **Forgetting that the gradient points uphill.** $\nabla f$ is the direction of steepest **increase**; gradient descent uses $-\nabla f$.
6. **Using Cauchy–Schwarz equality in the wrong direction.** $\nabla f\cdot\mathbf{u}$ is maximized when $\mathbf{u}=\nabla f/\|\nabla f\|$; if $\nabla f=\mathbf{0}$, every direction has directional derivative $0$.
7. **Saying $\nabla f(\mathbf{a})=0$ is enough for a minimum.** It is only necessary; critical points can be local maxima or saddle points. Use the Hessian test (Theorem 8.21) or other reasoning.
8. **Applying the Hessian test at a non-critical point.** The test requires $\nabla f(\mathbf{a})=0$. Away from critical points, curvature tells you about the shape of the surface but not about extremality.
9. **Misremembering the $2\times2$ test.** Positive definite needs $a>0$ and $ac-b^2>0$; $ac-b^2<0$ means saddle (indefinite); $ac-b^2=0$ is inconclusive.
10. **Dropping the transpose on $A$ or writing $2A\mathbf{x}$ for non-symmetric $A$.** $\nabla_{\mathbf{x}}(\mathbf{x}^\top A\mathbf{x})=(A+A^\top)\mathbf{x}$; $2A\mathbf{x}$ is correct only with $A$ symmetric, as in $A^\top A$.
11. **Softmax/cross-entropy sign errors.** For $L=-\sum_i y_i\log p_i$ with $p=\operatorname{softmax}(\mathbf{z})$, the gradient is $\mathbf{p}-\mathbf{y}$ (not $\mathbf{y}-\mathbf{p}$). Check one coordinate: increasing $z_k$ for the true class must decrease the loss, so if $p_k$ is small, $\partial L/\partial z_k=p_k-1<0$.
12. **Backprop shape errors.** For $\mathbf{z}=W\mathbf{x}+\mathbf{b}$, $\nabla_W L=\mathbf{g}\mathbf{x}^\top$ ($m\times n$), not $\mathbf{g}^\top\mathbf{x}$ or $\mathbf{x}\mathbf{g}^\top$. The dimensions must match $W$ exactly.

---

## 8.8 Check yourself

**Problem 8.1.** Compute all first partial derivatives of $f(x,y,z)=x^2y+\sin(yz)+e^{xy}$.

**Problem 8.2.** For $f(x,y)=\ln(x^2+y^2)$ at $(1,2)$: (a) compute $\nabla f(1,2)$; (b) find the directional derivative in the direction $\mathbf{u}=(3/5,4/5)$; (c) what is the maximum directional derivative at $(1,2)$, and in which direction is it attained?

**Problem 8.3.** Compute the Hessian of $f(x,y)=e^{xy}+x^2$.

**Problem 8.4.** Find and classify all critical points of $f(x,y)=x^3-3x+y^2$.

**Problem 8.5.** Let $h(x,y)=f(x^2+y,xy)$ where $f$ has continuous partial derivatives. Use the chain rule to express $h_x$ and $h_y$ in terms of $f_u,f_v$. Then check your formula on $f(u,v)=u^2+v^2$.

**Problem 8.6.** Let $z=e^{xy}$ with $x=\cos t$ and $y=\sin t$. Compute $dz/dt$.

**Problem 8.7.** Find the tangent plane to $f(x,y)=e^x\sin y$ at $(0,\pi/2)$.

**Problem 8.8.** For $f(\mathbf{x})=\mathbf{x}^\top A\mathbf{x}$ with $A=\begin{bmatrix}2&3\\1&4\end{bmatrix}$, compute $\nabla f(\mathbf{x})$ at a general $\mathbf{x}=(x_1,x_2)^\top$.

**Problem 8.9.** For $A=\begin{bmatrix}1&2\\0&1\end{bmatrix}$ and $\mathbf{b}=\begin{bmatrix}1\\1\end{bmatrix}$, compute $\nabla_{\mathbf{x}}\|A\mathbf{x}-\mathbf{b}\|^2$ at $\mathbf{x}=\mathbf{0}$.

**Problem 8.10.** Let $\mathbf{z}=(1,1,1)^\top$, $\mathbf{p}=\operatorname{softmax}(\mathbf{z})$, and let the true class be $2$ (so $\mathbf{y}=(0,1,0)^\top$). Compute $\mathbf{p}$, the cross-entropy gradient $\nabla_{\mathbf{z}}L$, and the softmax Jacobian at $\mathbf{z}$.

**Problem 8.11.** Let $\mathbf{z}=W\mathbf{x}+\mathbf{b}$ with $W=\begin{bmatrix}1&2\\3&4\end{bmatrix}$, $\mathbf{x}=\begin{bmatrix}1\\-1\end{bmatrix}$, $\mathbf{b}=\begin{bmatrix}0\\1\end{bmatrix}$, and let $L(\mathbf{z})=\frac12\mathbf{z}^\top\mathbf{z}$. Compute $\mathbf{z}$, $\mathbf{g}=\nabla_{\mathbf{z}}L$, $\nabla_W L$, $\nabla_{\mathbf{b}}L$, and $\nabla_{\mathbf{x}}L$.

**Problem 8.12.** Prove that if $f:\mathbb{R}^n\to\mathbb{R}$ is differentiable at $\mathbf{a}$ and has a local minimum at $\mathbf{a}$, then $\nabla f(\mathbf{a})=\mathbf{0}$.

---

### Solutions

**Solution 8.1.**
$$f_x=2xy+ye^{xy},\qquad f_y=x^2+z\cos(yz)+xe^{xy},\qquad f_z=y\cos(yz).$$
(For $f_x$, $\sin(yz)$ is constant and the derivative of $e^{xy}$ in $x$ is $ye^{xy}$; for $f_y$, all three terms depend on $y$.)

**Solution 8.2.** (a) $f_x=\frac{2x}{x^2+y^2}$, $f_y=\frac{2y}{x^2+y^2}$. At $(1,2)$: $\nabla f=(2/5,4/5)$. (b) $D_{\mathbf{u}}f=\nabla f\cdot\mathbf{u}=(2/5)(3/5)+(4/5)(4/5)=6/25+16/25=22/25$. (c) $\|\nabla f\|=\sqrt{4/25+16/25}=\sqrt{20}/5=2\sqrt5/5$, attained in direction $\nabla f/\|\nabla f\|=(1/\sqrt5,2/\sqrt5)$.

**Solution 8.3.** $f_x=ye^{xy}+2x$, $f_y=xe^{xy}$. Then $f_{xx}=y^2e^{xy}+2$, $f_{xy}=e^{xy}+xye^{xy}=e^{xy}(1+xy)$, $f_{yy}=x^2e^{xy}$. So
$$H_f(x,y)=\begin{bmatrix}y^2e^{xy}+2&e^{xy}(1+xy)\\ e^{xy}(1+xy)&x^2e^{xy}\end{bmatrix}.$$
Symmetric as guaranteed by Clairaut's theorem; at $(1,1)$, $H=\begin{bmatrix}e+2&2e\\2e&e\end{bmatrix}$.

**Solution 8.4.** $\nabla f=(3x^2-3,\ 2y)$, so $x=\pm1$, $y=0$: critical points $(1,0)$ and $(-1,0)$. Hessian: $H=\begin{bmatrix}6x&0\\0&2\end{bmatrix}$.

- At $(1,0)$: $H=\operatorname{diag}(6,2)$, eigenvalues $6,2>0$, positive definite, so $(1,0)$ is a strict local minimum ($f(1,0)=-2$).
- At $(-1,0)$: $H=\operatorname{diag}(-6,2)$ has eigenvalues of both signs, indefinite, so $(-1,0)$ is a saddle point ($f(-1,0)=2$).

**Solution 8.5.** Let $u=x^2+y$, $v=xy$; then $u_x=2x$, $u_y=1$, $v_x=y$, $v_y=x$. By Corollary 8.15,
$$h_x=f_u\cdot2x+f_v\cdot y,\qquad h_y=f_u\cdot1+f_v\cdot x.$$
For $f(u,v)=u^2+v^2$: $f_u=2u$, $f_v=2v$, so
$$h_x=2(x^2+y)\cdot2x+2(xy)\cdot y=4x(x^2+y)+2xy^2,$$
$$h_y=2(x^2+y)+2(xy)\cdot x=2(x^2+y)+2x^2y.$$
Direct check: $h=(x^2+y)^2+x^2y^2$; differentiating gives exactly these. $\checkmark$

**Solution 8.6.** $\frac{dz}{dt}=\frac{\partial z}{\partial x}\frac{dx}{dt}+\frac{\partial z}{\partial y}\frac{dy}{dt}=ye^{xy}(-\sin t)+xe^{xy}(\cos t)=e^{xy}(\cos^2t-\sin^2t)=e^{\cos t\sin t}\cos(2t)$.

**Solution 8.7.** $f(0,\pi/2)=1$, $f_x=e^x\sin y=1$, $f_y=e^x\cos y=0$. Tangent plane: $z=1+1(x-0)+0(y-\pi/2)=1+x$.

**Solution 8.8.** $A+A^\top=\begin{bmatrix}2&3\\1&4\end{bmatrix}+\begin{bmatrix}2&1\\3&4\end{bmatrix}=\begin{bmatrix}4&4\\4&8\end{bmatrix}$. So
$$\nabla f(\mathbf{x})=(A+A^\top)\mathbf{x}=\begin{bmatrix}4x_1+4x_2\\4x_1+8x_2\end{bmatrix}.$$
Check directly: $f=2x_1^2+4x_1x_2+4x_2^2$ (since $3x_1x_2+x_2x_1=4x_1x_2$), so $f_{x_1}=4x_1+4x_2$, $f_{x_2}=4x_1+8x_2$. $\checkmark$

**Solution 8.9.** $A^\top A=\begin{bmatrix}1&0\\2&1\end{bmatrix}\begin{bmatrix}1&2\\0&1\end{bmatrix}=\begin{bmatrix}1&2\\2&5\end{bmatrix}$, $A^\top\mathbf{b}=\begin{bmatrix}1\\3\end{bmatrix}$. At $\mathbf{x}=\mathbf{0}$: $\nabla\|A\mathbf{x}-\mathbf{b}\|^2=2A^\top(A\mathbf{x}-\mathbf{b})=-2A^\top\mathbf{b}=\begin{bmatrix}-2\\-6\end{bmatrix}$.

**Solution 8.10.** $S=e+e+e=3e$, so $\mathbf{p}=(1/3,1/3,1/3)^\top$. Cross-entropy gradient: $\nabla L=\mathbf{p}-\mathbf{y}=(1/3,-2/3,1/3)^\top$. Softmax Jacobian at $\mathbf{z}$:
$$J=\operatorname{diag}(\mathbf{p})-\mathbf{p}\mathbf{p}^\top=\frac13 I-\frac19\mathbf{1}\mathbf{1}^\top=\begin{bmatrix}2/9&-1/9&-1/9\\-1/9&2/9&-1/9\\-1/9&-1/9&2/9\end{bmatrix}.$$
Check: $J\mathbf{1}=\mathbf{0}$ (adding a constant to all logits does not change softmax), as required.

**Solution 8.11.** $\mathbf{z}=W\mathbf{x}+\mathbf{b}=\begin{bmatrix}1-2\\3-4\end{bmatrix}+\begin{bmatrix}0\\1\end{bmatrix}=\begin{bmatrix}-1\\0\end{bmatrix}$. Since $L=\frac12\mathbf{z}^\top\mathbf{z}$, $\mathbf{g}=\nabla_{\mathbf{z}}L=\mathbf{z}=(-1,0)^\top$. Then
$$\nabla_W L=\mathbf{g}\mathbf{x}^\top=\begin{bmatrix}-1\\0\end{bmatrix}\begin{bmatrix}1&-1\end{bmatrix}=\begin{bmatrix}-1&1\\0&0\end{bmatrix},$$
$$\nabla_{\mathbf{b}}L=\mathbf{g}=\begin{bmatrix}-1\\0\end{bmatrix},\qquad \nabla_{\mathbf{x}}L=W^\top\mathbf{g}=\begin{bmatrix}1&3\\2&4\end{bmatrix}\begin{bmatrix}-1\\0\end{bmatrix}=\begin{bmatrix}-1\\-2\end{bmatrix}.$$
(Quick check on $\partial L/\partial W_{11}$: changing $W_{11}$ changes $z_1$ at rate $x_1=1$; $\partial L/\partial z_1=-1$; product $-1$, matches entry $(1,1)$.)

**Solution 8.12.** Let $\mathbf{u}\in\mathbb{R}^n$ be any unit vector and define $g(t)=f(\mathbf{a}+t\mathbf{u})$ for small $t$. Since $f$ has a local minimum at $\mathbf{a}$, $g$ has a local minimum at $t=0$, so by Fermat's theorem in one variable (Theorem 7.28), $g'(0)=0$. By the scalar chain rule (Corollary 8.15), $g'(0)=\nabla f(\mathbf{a})\cdot\mathbf{u}$. Hence $\nabla f(\mathbf{a})\cdot\mathbf{u}=0$ for every unit vector $\mathbf{u}$. Taking $\mathbf{u}=\mathbf{e}_i$ gives $\partial f/\partial x_i(\mathbf{a})=0$ for each $i$, so $\nabla f(\mathbf{a})=\mathbf{0}$.

---

## Chapter 8 recap

- **Partial derivative:** differentiate in one coordinate with the others held fixed; **gradient** $\nabla f$ collects the first partials as a column vector.
- **Directional derivative:** for differentiable $f$, $D_{\mathbf{u}}f=\nabla f\cdot\mathbf{u}$ (Theorem 8.7); maximum $=\|\nabla f\|$ in direction $\nabla f/\|\nabla f\|$, minimum $=-\|\nabla f\|$ opposite (Theorem 8.8); gradient is orthogonal to level sets.
- **Differentiability:** $f(\mathbf{a}+\mathbf{h})=f(\mathbf{a})+\nabla f(\mathbf{a})\cdot\mathbf{h}+\varepsilon(\mathbf{h})\|\mathbf{h}\|$, $\varepsilon\to0$ (Definition 8.9, Theorem 8.10); continuous partials imply differentiability (Theorem 8.11); existence of partials alone is not enough.
- **Clairaut:** continuous mixed partials commute, so the Hessian is symmetric (Theorem 8.4).
- **Jacobian & chain rule:** $\mathbf{J}_{\mathbf{F}\circ\mathbf{G}}=\mathbf{J}_{\mathbf{F}}(\mathbf{G}(\mathbf{x}))\,\mathbf{J}_{\mathbf{G}}(\mathbf{x})$ (Theorem 8.13); gradient form $\nabla_{\mathbf{x}}(L\circ\mathbf{G})=\mathbf{J}_{\mathbf{G}}^\top\nabla L$ (Corollary 8.14); scalar partial chain rule (Corollary 8.15).
- **Hessian & second-order Taylor:** $f(\mathbf{a}+\mathbf{h})=f(\mathbf{a})+\nabla f(\mathbf{a})\cdot\mathbf{h}+\frac12\mathbf{h}^\top H_f(\mathbf{a}+t\mathbf{h})\mathbf{h}$ (Theorem 8.20); at critical points, PD Hessian $\Rightarrow$ strict local min, ND $\Rightarrow$ strict local max, indefinite $\Rightarrow$ saddle, singular $\Rightarrow$ inconclusive (Theorem 8.21); $2\times2$ determinant test (Corollary 8.22).
- **Matrix calculus:** $\nabla_{\mathbf{x}}(\mathbf{a}^\top\mathbf{x})=\mathbf{a}$, $\nabla_{\mathbf{x}}\mathbf{x}^\top\mathbf{x}=2\mathbf{x}$, $\nabla_{\mathbf{x}}(\mathbf{x}^\top A\mathbf{x})=(A+A^\top)\mathbf{x}$, $\nabla_{\mathbf{x}}\|A\mathbf{x}-\mathbf{b}\|^2=2A^\top(A\mathbf{x}-\mathbf{b})$ (Theorem 8.24); trace identities (Theorem 8.25); softmax/log-sum-exp derivatives (Theorem 8.27); cross-entropy gradient $\mathbf{p}-\mathbf{y}$ (Theorem 8.28); linear-layer backprop (Theorem 8.29).

**Next:** with calculus in hand, Chapter 9 builds probability from the axioms, up through conditional probability and Bayes' rule — the mathematical foundation of probabilistic reasoning in AI.

