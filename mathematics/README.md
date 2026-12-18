# Mathematics for AI — From Zero to Hero

**A self-contained textbook for USAAIO Round 1 (Distinguished Honor Roll track), written so that you need no prior knowledge beyond middle-school arithmetic.**

> **Disclaimer.** This is self-authored study material. It is not affiliated with, endorsed by, or sourced from USAAIO, IOAI, or BeaverEdge.

---

## What is this folder?

This is a complete, rebuild-from-scratch textbook covering the **Mathematical Foundations** syllabus:

- **Linear algebra** — vectors, vector spaces, bases, orthonormal vectors, vector and matrix operations, **affine transformations**, **matrix decompositions**, eigenvalues and eigenvectors
- **Calculus** — single-variable derivatives, multi-variable derivatives and gradients, the chain rule
- **Probability and statistics** — discrete and continuous distributions, mean, variance, covariance, **Bayes' rule**, Maximum Likelihood Estimation, Markov/Chebyshev/**Hoeffding's inequality**
- **Convex optimization** — convexity, gradient descent, constrained optimization, **Lagrangian duality**, the **duality theorem**, and KKT conditions

The original `units/02-Mathematical Foundations for AI/` unit is a condensed exam-cram overview (and a set of notebooks and drills). It stays where it is as an archive and quick-reference. **This folder is now your main learning path.**

---

## The promises of this book

1. **Zero prerequisites assumed.** Chapter 0 starts with sets, functions, summation notation, and how to read a proof. No calculus, no linear algebra, no programming is assumed anywhere.
2. **Every new term is defined before it is used.** Definitions sit in boxes like **Definition 3.2**. If a symbol has not been introduced, it gets introduced on the spot.
3. **Every theorem used in the main text is proved.** Proofs are written out step by step. No "it is easy to see", no "left to the reader", no proof sketches pretending to be proofs. When a proof uses a fact from an earlier chapter, the exact chapter is named. A small number of standard real-analysis facts (for example Fubini's theorem for interchanging sums and integrals, term-by-term differentiation of power series, and basic Riemann-integrability facts) are stated explicitly as standard facts rather than re-proved from the construction of the real numbers; everything else is proved.
4. **No jumps in reasoning.** Algebra steps are shown line by line. When a trick is used, it is explained *before* it is applied. Long proofs get a plain-English roadmap first.
5. **Heavy visuals.** Every core operation has a picture: matrices are multiplied row-by-row and column-by-column on screen, transformations are drawn on grids, projections and PCA have geometry, gradients have contour maps. Eleven interactive demos live in [`visuals/`](visuals/) and are linked exactly where they help.
6. **Textbook depth, not density.** Short paragraphs, plain language, one idea per section, and a "common mistakes" box in every chapter. You should never have to reread a sentence five times because it packed in three results.
7. **Built for the exam.** Every syllabus item is mapped to a chapter below. Chapter 14 is a timed, full-length Round 1 practice exam with complete solutions.

---

## Table of contents

| Ch. | Chapter | What you can do afterwards | Round 1 relevance |
|-----|---------|----------------------------|-------------------|
| [0](chapters/00-preliminaries.md) | **Preliminaries: The Toolkit** | Read and write proofs; use sets, functions, summation and binomial notation; use the triangle inequality | Supports everything |
| [1](chapters/01-vectors-dot-products.md) | **Vectors, Dot Products, and Geometry** | Add and scale vectors; compute norms, angles and projections onto a direction; write lines and planes | Core |
| [2](chapters/02-vector-spaces-basis-rank.md) | **Vector Spaces, Bases, and Rank** | Prove the subspace test; test independence; find bases, dimension, rank and nullity; run Gram–Schmidt and QR | **High** |
| [3](chapters/03-matrices-transformations.md) | **Matrices, Multiplication, and Transformations** | Multiply matrices visually in three ways; represent linear and **affine transformations**; compose transformations; use homogeneous coordinates | **High** |
| [4](chapters/04-invertibility-determinants-systems.md) | **Invertibility, Determinants, and Systems** | Invert matrices; compute and geometrically interpret determinants; solve linear systems; use LU and trace | **High** |
| [5](chapters/05-eigenvalues-decompositions.md) | **Eigenvalues, Eigenvectors, and Matrix Decompositions** | Compute eigenvalues/eigenvectors; diagonalize; prove the spectral theorem; derive the SVD; prove Eckart–Young; use the pseudoinverse | **Very high** |
| [6](chapters/06-projections-least-squares-pca.md) | **Orthogonal Projections, Least Squares, and PCA** | Project onto subspaces; derive and prove the normal equations; derive PCA two ways; connect PCA to the SVD | **Very high** |
| [7](chapters/07-single-variable-calculus.md) | **Single-Variable Calculus from Scratch** | Differentiate from the definition; prove the product/quotient/chain rules; use Taylor approximation and 1D optimization | Physics of ML |
| [8](chapters/08-multivariable-matrix-calculus.md) | **Multivariable and Matrix Calculus** | Compute gradients, Jacobians and Hessians; prove the multivariable chain rule; differentiate every standard ML loss | **High** |
| [9](chapters/09-probability-bayes.md) | **Probability Foundations and Bayes' Rule** | Apply the probability axioms; use conditional probability, independence, Bayes' theorem and law of total probability; reason with natural frequencies | **High** |
| [10](chapters/10-random-variables-statistics-mle.md) | **Random Variables, Statistics, and MLE** | Work with PMFs/PDFs, expectation, variance, covariance; use Bernoulli, binomial, uniform, Gaussian, Poisson and exponential distributions; derive MLE | **High** |
| [11](chapters/11-concentration-hoeffding.md) | **Concentration Inequalities and Hoeffding's Inequality** | Prove Markov, Chebyshev, the weak law of large numbers, Hoeffding's lemma and **Hoeffding's inequality**; bound generalization gaps | **High** |
| [12](chapters/12-convexity-gradient-descent.md) | **Convexity and Gradient Descent** | Prove the first- and second-order convexity tests; run gradient descent; prove convergence rates for smooth (and strongly) convex functions | High |
| [13](chapters/13-duality-kkt.md) | **Constrained Optimization, Duality, and KKT** | Set up Lagrangians; prove weak and strong duality (Slater); derive and apply KKT conditions; solve dual problems | **Medium–High** |
| [14](chapters/14-round1-training-arena.md) | **USAAIO Round 1 Training Arena** | Take a timed 25-question mock exam with full worked solutions and a topic-by-topic error log | **Exam** |

**Quick reference:** [`formula-sheet.md`](formula-sheet.md) — every definition and formula in one place, with a pointer to the chapter where it is proved.

---

## Syllabus coverage map

The syllabus lines from the unit README (USAAIO syllabus) are covered as follows:

| Syllabus item | Where it is taught and proved |
|---|---|
| Linear algebra: space, subspace, basis, orthonormal vectors | Ch. 2 (definitions, subspace test, Steinitz exchange, dimension, Gram–Schmidt) |
| Linear algebra: vector and matrix operations | Ch. 1 and Ch. 3 (with visual row/column/outer-product multiplication) |
| Linear algebra: **affine transformations** | Ch. 3.6–3.8 (definition, matrix form, homogeneous coordinates, composition, inverses) |
| Linear algebra: eigenvalues and eigenvectors | Ch. 5.1–5.5 (characteristic polynomial, diagonalization, spectral theorem with full proof, power method) |
| Linear algebra: **matrix decompositions** | Ch. 2.9 (QR), Ch. 4.5 (LU), Ch. 5.5 (eigendecomposition), Ch. 5.6–5.9 (SVD, Eckart–Young, pseudoinverse), Ch. 6 (PCA) |
| Probability and statistics: **Bayes' rule** | Ch. 9.4–9.6 (derivation, natural-frequency trees, worked medical-test example) |
| Probability and statistics: **Hoeffding's inequality** | Ch. 11.4–11.7 (Markov → Chebyshev → Hoeffding's lemma → Hoeffding's inequality, all proved) |
| Probability and statistics: discrete and continuous distributions, mean, variance, covariance | Ch. 10.1–10.7 |
| Derivative in single-variable calculus | Ch. 7 (derivative as a limit, all differentiation rules proved) |
| Derivative in multi-variable calculus | Ch. 8 (partial derivatives, gradient, Jacobian, Hessian, chain rule proved, matrix calculus identities proved) |
| Convex optimization: convexity, gradient descent | Ch. 12 (first/second-order conditions, preserving operations, convergence proofs) |
| Convex optimization: **duality theorem** | Ch. 13.5–13.8 (weak duality, supporting-hyperplane lemma, **strong duality under Slater's condition**, KKT necessity and sufficiency) |

---

## Interactive visuals

Open any file directly in your browser (Chrome, Edge, Firefox, Safari). No internet connection or install is needed — each demo is one self-contained HTML file.

| Demo | What you can play with | Used in |
|---|---|---|
| [Matrix multiplication](visuals/matrix-multiplication.html) | Step through every row × column product; edit entries and watch the result update | Ch. 3.2 |
| [Matrix × vector, visually](visuals/matrix-vector.html) | See $A\mathbf{x}$ as a weighted combination of the columns of $A$ | Ch. 3.1 |
| [Linear & affine transformations](visuals/linear-transformation.html) | Drag the input vector; edit a $2\times2$ matrix and translation; watch the grid, determinant area and $A\mathbf{x}+\mathbf{b}$ | Ch. 3.4–3.7 |
| [Eigenvectors](visuals/eigenvectors.html) | Drag $\mathbf{v}$ and watch $A\mathbf{v}$; see which directions are only stretched | Ch. 5.1–5.4 |
| [SVD](visuals/svd.html) | Watch the unit circle become an ellipse: rotate → scale by $\sigma_1,\sigma_2$ → rotate | Ch. 5.6–5.8 |
| [Projection](visuals/projection.html) | Drag $\mathbf{a}$ and $\mathbf{b}$; see the closest point on a line and the right angle | Ch. 1.8, Ch. 6.2 |
| [PCA](visuals/pca.html) | Rotate a candidate axis through a point cloud; watch the projected spread and variance change | Ch. 6.6–6.8 |
| [Bayes' rule](visuals/bayes.html) | Slide prevalence, sensitivity and specificity; see 1,000 people split into four groups and the posterior update live | Ch. 9.5 |
| [Hoeffding's inequality](visuals/hoeffding.html) | Compare the exact binomial tail with the Hoeffding bound as you vary $n$, $p$ and the deviation | Ch. 11.7 |
| [Gradient descent](visuals/gradient-descent.html) | Click a start point, change the learning rate, and watch descent zig-zag, converge, or blow up | Ch. 12.5–12.8 |
| [Convexity](visuals/convexity.html) | Drag two points and see the chord lie above or below the curve; add the tangent line | Ch. 12.1–12.3 |

---

## How to study (this is the part most students skip)

**The loop that actually works, per section:**

1. **Read the section once** without trying to memorize. Follow the pictures.
2. **Close the book and say the main idea out loud** in one or two sentences. If you cannot, reread.
3. **Copy the main definition or theorem onto paper** from memory, then check it.
4. **Reproduce the proof line by line**, writing the *reason* for each line in the margin. If a line feels like magic, go back to the section — it was explained.
5. **Do the "Check yourself" problems at the end of the chapter** before looking at solutions. Mark each one: ✔ (solved cleanly), ~ (needed a hint), ✘ (did not know how to start).
6. **Open the interactive demo** for the section and predict what will happen before you drag anything.

**Chapter 0 is not optional.** If you have never written a proof, Chapter 0 is where you learn how. Skipping it is the most common reason students stall in Chapter 2.

### Suggested schedules

| Time available | Plan |
|---|---|
| **8–10 weeks (recommended, ~8 h/week)** | Ch. 0–2 (weeks 1–2), Ch. 3–6 (weeks 3–5), Ch. 7–8 (week 6), Ch. 9–11 (weeks 7–8), Ch. 12–13 (week 9), Ch. 14 timed + error log (week 10) |
| **4 weeks (~15 h/week)** | Week 1: Ch. 0–3. Week 2: Ch. 4–6. Week 3: Ch. 7–11. Week 4: Ch. 12–14 |
| **10-day sprint (~6 h/day)** | Day 1: Ch. 0–1. Day 2: Ch. 2–3. Day 3: Ch. 4. Day 4: Ch. 5. Day 5: Ch. 6. Day 6: Ch. 7–8. Day 7: Ch. 9–10. Day 8: Ch. 11–12. Day 9: Ch. 13. Day 10: Ch. 14 timed exam + review every miss |

**DHR is not earned by reading.** It is earned by being able to re-derive results under time pressure. The "Check yourself" sets and the timed Chapter 14 exam are the real training.

---

## Notation used throughout

| Symbol | Meaning | First defined |
|---|---|---|
| $\mathbb{N}, \mathbb{Z}, \mathbb{Q}, \mathbb{R}$ | Natural, integer, rational, real numbers | Ch. 0.2 |
| $\mathbb{R}^n$ | Lists of $n$ real numbers (vectors) | Ch. 1.1 |
| $\in,\subseteq,\cup,\cap,\setminus$ | Set membership, subset, union, intersection, set difference | Ch. 0.2 |
| $\sum_{i=1}^n a_i$, $\prod_{i=1}^n a_i$ | Sum and product notation | Ch. 0.4 |
| $\binom{n}{k}$ | Binomial coefficient ("$n$ choose $k$") | Ch. 0.4 |
| $\mathbf{v}, \mathbf{x}, \mathbf{u}$ | Vectors (bold lowercase; column vectors) | Ch. 1.1 |
| $\mathbf{e}_1,\dots,\mathbf{e}_n$ | Standard basis vectors | Ch. 1.1 |
| $\mathbf{x}\cdot\mathbf{y}$ or $\mathbf{x}^\top\mathbf{y}$ | Dot product | Ch. 1.2 |
| $\|\mathbf{x}\|$ | Euclidean length (norm) | Ch. 1.2 |
| $A, B, C$ | Matrices (uppercase); $A_{ij}$ = row $i$, column $j$ | Ch. 3.1 |
| $A^\top$ | Transpose of $A$ | Ch. 3.3 |
| $\operatorname{tr}(A)$ | Trace = sum of diagonal entries | Ch. 3.5 |
| $\det(A)$ | Determinant | Ch. 4.3 |
| $A^{-1}$ | Matrix inverse | Ch. 4.1 |
| $\operatorname{rank}(A)$ | Rank = dimension of the column space | Ch. 2.8 |
| $\operatorname{span}(S)$ | Span (all linear combinations) of $S$ | Ch. 2.4 |
| $\dim V$ | Dimension of a vector space | Ch. 2.6 |
| $\operatorname{null}(A)$ | Nullspace of $A$ | Ch. 2.8 |
| $\|\mathbf{x}\|_1$ | $\ell_1$ norm used in the $\mathbf{1}\{\cdot\}$ indicator trick | Ch. 10.4 |
| $\lambda$ | Eigenvalue (also Lagrange multiplier) | Ch. 5.1 / Ch. 13.1 |
| $\sigma_i$ | Singular value | Ch. 5.6 |
| $\nabla f$ | Gradient of $f$ | Ch. 8.2 |
| $\mathbf{J}_f$ | Jacobian of $f$ | Ch. 8.4 |
| $\nabla^2 f$, $H$ | Hessian of $f$ | Ch. 8.5 |
| $\mathbb{E}[X]$, $\operatorname{Var}(X)$, $\operatorname{Cov}(X,Y)$ | Expectation, variance, covariance | Ch. 10.2–10.5 |
| $X\sim\mathcal{N}(\mu,\sigma^2)$ | $X$ is Gaussian with mean $\mu$, variance $\sigma^2$ | Ch. 10.6 |
| $\mathbf{1}\{E\}$ | Indicator of event $E$ (1 if $E$ happens, 0 otherwise) | Ch. 10.4 |
| $\lVert\cdot\rVert_F$ | Frobenius norm of a matrix | Ch. 5.9 |
| $x^*,\,p^*,\,d^*$ | Primal minimizer, primal optimum, dual optimum | Ch. 13.1 |

---

## A note on honesty

No book can guarantee a particular score. What this book *can* do is remove every hidden prerequisite, prove every result you are expected to use, and give you a large bank of worked problems in the exact style of Round 1. If you work the problems before reading solutions and score yourself on the timed mock exam, you will know precisely where you stand.

**Good luck. Start with [Chapter 0](chapters/00-preliminaries.md).**
