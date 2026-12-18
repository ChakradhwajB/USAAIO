# Chapter 9 — Probability and Bayes' Rule

**What this chapter is for.** Probability is how AI reasons under uncertainty: a language model predicts a probability distribution over the next token, a classifier outputs class probabilities, and Bayesian updating combines prior beliefs with evidence. This chapter builds probability from axioms, proves the basic rules, and derives **Bayes' rule**, with a careful look at conditional probability and the base-rate fallacy.

**What you need from earlier chapters.** Sets and functions (Chapter 0), counting and the binomial coefficient (Chapter 0), and basic limits (Chapter 7). No prior probability knowledge is assumed.

---

## 9.1 Sample spaces and events

A **probability experiment** is any process whose outcome cannot be predicted with certainty: rolling a die, flipping a coin three times, measuring the height of a random person, drawing a card.

> **Definition 9.1 (Sample space and outcomes).** The **sample space** $\Omega$ is the set of all possible outcomes of an experiment. An **outcome** is a single element $\omega\in\Omega$. An **event** $A$ is a subset $A\subseteq\Omega$, i.e. a collection of outcomes for which we ask "did the experiment land in $A$?"
>
> - The **certain event** is $\Omega$ itself; the **impossible event** is $\varnothing$.
> - $A^c=\Omega\setminus A$ is the **complement** of $A$ ("not $A$").
> - $A\cup B$ is "$A$ or $B$ (or both)"; $A\cap B$ is "$A$ and $B$".
> - $A$ and $B$ are **disjoint** (mutually exclusive) if $A\cap B=\varnothing$.
> - $A\subseteq B$ means "if $A$ happens then $B$ happens".

**Examples of sample spaces.**

- One die: $\Omega=\{1,2,3,4,5,6\}$. Event $A=\{2,4,6\}$ ("even"). Event $B=\{1,2,3\}$ ("at most $3$").
- Two coin flips: $\Omega=\{HH,HT,TH,TT\}$. Event "exactly one head" $=\{HT,TH\}$.
- A card drawn from a standard deck: $|\Omega|=52$; event "heart" has $13$ outcomes.
- Waiting time for a bus: $\Omega=[0,\infty)$ (an uncountable sample space; we treat such spaces carefully in Chapter 10).
- A random real number in $[0,1]$: $\Omega=[0,1]$. This has infinitely many outcomes, so we cannot assign each outcome probability $1/|\Omega|$; probability will be assigned to events like intervals.

**Set identities.** For any events $A,B,C$ in $\Omega$:

- Commutativity: $A\cup B=B\cup A$, $A\cap B=B\cap A$.
- Associativity: $(A\cup B)\cup C=A\cup(B\cup C)$, and similarly for $\cap$.
- Distributivity: $A\cap(B\cup C)=(A\cap B)\cup(A\cap C)$, and $A\cup(B\cap C)=(A\cup B)\cap(A\cup C)$.
- **De Morgan's laws:** $(A\cup B)^c=A^c\cap B^c$ and $(A\cap B)^c=A^c\cup B^c$.
- $B=(B\setminus A)\cup(A\cap B)$, where $B\setminus A=B\cap A^c$; the two pieces are disjoint.

```
        Sample space Ω (rectangle)
     +-------------------------------+
     |  A          B                |
     |   (---------(-----)          |
     |   |  A∩B    |     |          |
     |   (---------(-----)          |
     |        A∪B covers both       |
     +-------------------------------+
        A^c is everything outside A.
```

---

## 9.2 The axioms of probability

> **Definition 9.2 (Probability measure / Kolmogorov axioms).** A **probability** $\mathbb{P}$ assigns to each event $A\subseteq\Omega$ a number $\mathbb{P}(A)$ satisfying:
>
> 1. **Nonnegativity:** $\mathbb{P}(A)\ge0$ for every event $A$.
> 2. **Normalization:** $\mathbb{P}(\Omega)=1$.
> 3. **Countable additivity:** if $A_1,A_2,\dots$ are pairwise disjoint events ($A_i\cap A_j=\varnothing$ for $i\neq j$), then
>    $$\mathbb{P}\!\left(\bigcup_{i=1}^\infty A_i\right)=\sum_{i=1}^\infty\mathbb{P}(A_i).$$
>
> For a finite experiment, condition 3 reduces to finite additivity for disjoint events: $\mathbb{P}(A\cup B)=\mathbb{P}(A)+\mathbb{P}(B)$ when $A\cap B=\varnothing$. (The infinite sum is taken as the limit of partial sums, which exist because all terms are nonnegative.)

**Why these axioms?** Long-run frequencies of disjoint events add: if you repeat an experiment many times, the fraction of times "A or B" happens equals the fraction for A plus the fraction for B. Normalization says something must happen. This is the standard foundation of probability (Kolmogorov, 1933); every rule below is proved from these three axioms.

**Theorem 9.3 (Basic consequences of the axioms).** For events $A,B$ in any probability space:

1. $\mathbb{P}(\varnothing)=0$.
2. **Finite additivity:** if $A\cap B=\varnothing$, then $\mathbb{P}(A\cup B)=\mathbb{P}(A)+\mathbb{P}(B)$.
3. **Complement rule:** $\mathbb{P}(A^c)=1-\mathbb{P}(A)$.
4. **Monotonicity:** if $A\subseteq B$, then $\mathbb{P}(A)\le\mathbb{P}(B)$; moreover $\mathbb{P}(B\setminus A)=\mathbb{P}(B)-\mathbb{P}(A)$.
5. **Addition rule:** $\mathbb{P}(A\cup B)=\mathbb{P}(A)+\mathbb{P}(B)-\mathbb{P}(A\cap B)$.
6. **Inclusion–exclusion for three events:**
   $$\mathbb{P}(A\cup B\cup C)=\mathbb{P}(A)+\mathbb{P}(B)+\mathbb{P}(C)-\mathbb{P}(A\cap B)-\mathbb{P}(A\cap C)-\mathbb{P}(B\cap C)+\mathbb{P}(A\cap B\cap C).$$
7. **Union bound:** for any events $A_1,\dots,A_n$,
   $$\mathbb{P}\!\left(\bigcup_{i=1}^n A_i\right)\le\sum_{i=1}^n\mathbb{P}(A_i).$$

**Proof.**

(1) The events $\Omega,\varnothing,\varnothing,\dots$ are pairwise disjoint (an empty set intersects nothing), and their union is $\Omega$. Countable additivity gives
$$1=\mathbb{P}(\Omega)=\mathbb{P}(\Omega)+\mathbb{P}(\varnothing)+\mathbb{P}(\varnothing)+\cdots.$$
The sum on the right is $1+\sum_{k\ge1}\mathbb{P}(\varnothing)$, which equals $1$ plus a nonnegative (possibly infinite) quantity. The only way this can equal $1$ is $\mathbb{P}(\varnothing)=0$. \square

(2) This is countable additivity with $A_1=A$, $A_2=B$, and all later $A_k=\varnothing$: $\mathbb{P}(A\cup B)=\mathbb{P}(A)+\mathbb{P}(B)+0+0+\cdots$. \square

(3) $A$ and $A^c$ are disjoint and $A\cup A^c=\Omega$. By (2) and normalization, $1=\mathbb{P}(\Omega)=\mathbb{P}(A)+\mathbb{P}(A^c)$, so $\mathbb{P}(A^c)=1-\mathbb{P}(A)$. \square

(4) If $A\subseteq B$, then $B=A\cup(B\setminus A)$ with $A$ and $B\setminus A$ disjoint (if $\omega\in A$ it is not in $B\setminus A$). By (2), $\mathbb{P}(B)=\mathbb{P}(A)+\mathbb{P}(B\setminus A)\ge\mathbb{P}(A)$ since probabilities are nonnegative. Rearranging gives $\mathbb{P}(B\setminus A)=\mathbb{P}(B)-\mathbb{P}(A)$. \square

(5) Write $A\cup B=A\cup(B\setminus A)$ (disjoint), so $\mathbb{P}(A\cup B)=\mathbb{P}(A)+\mathbb{P}(B\setminus A)$. Also $B=(A\cap B)\cup(B\setminus A)$ (disjoint), so $\mathbb{P}(B\setminus A)=\mathbb{P}(B)-\mathbb{P}(A\cap B)$. Substituting gives the addition rule. \square

(6) Apply (5) twice, using distributivity $A\cap(B\cup C)=(A\cap B)\cup(A\cap C)$:
$$\mathbb{P}(A\cup B\cup C)=\mathbb{P}((A\cup B)\cup C)=\mathbb{P}(A\cup B)+\mathbb{P}(C)-\mathbb{P}((A\cup B)\cap C).$$
Now $\mathbb{P}(A\cup B)=\mathbb{P}(A)+\mathbb{P}(B)-\mathbb{P}(A\cap B)$, and $(A\cup B)\cap C=(A\cap C)\cup(B\cap C)$, so by (5) again,
$$\mathbb{P}((A\cup B)\cap C)=\mathbb{P}(A\cap C)+\mathbb{P}(B\cap C)-\mathbb{P}(A\cap B\cap C).$$
Substituting and simplifying gives the claimed formula. \square

(7) For two events, the addition rule and $\mathbb{P}(A\cap B)\ge0$ give $\mathbb{P}(A\cup B)=\mathbb{P}(A)+\mathbb{P}(B)-\mathbb{P}(A\cap B)\le\mathbb{P}(A)+\mathbb{P}(B)$. For $n$ events, induction: assuming the bound for $n-1$,
$$\mathbb{P}\!\left(\bigcup_{i=1}^n A_i\right)=\mathbb{P}\!\left(\left(\bigcup_{i=1}^{n-1}A_i\right)\cup A_n\right)\le\mathbb{P}\!\left(\bigcup_{i=1}^{n-1}A_i\right)+\mathbb{P}(A_n)\le\sum_{i=1}^{n-1}\mathbb{P}(A_i)+\mathbb{P}(A_n). \quad\square$$

**Intuition for the addition rule.** If you add $\mathbb{P}(A)$ and $\mathbb{P}(B)$, you count the overlap $A\cap B$ twice; subtracting $\mathbb{P}(A\cap B)$ corrects the double count. The three-event formula adds singles, subtracts pairwise overlaps, and adds back the triple overlap (which was added three times and subtracted three times, so it needs one more add — draw a three-circle Venn diagram to check).

**Example 9.4 (Die).** Roll a fair die: $\Omega=\{1,\dots,6\}$, $A=\{2,4,6\}$, $B=\{3,4,5,6\}$. Then $A\cap B=\{4,6\}$, so
$$\mathbb{P}(A\cup B)=\frac36+\frac46-\frac26=\frac56.$$
Indeed $A\cup B=\{2,3,4,5,6\}$. Also $\mathbb{P}(A^c)=\frac12$. $\checkmark$

---

### Uniform probability on a finite sample space

Many experiments have finitely many outcomes that are symmetric; we model this axiomatically.

> **Definition 9.5 (Uniform probability).** If $\Omega$ is finite with $|\Omega|=N$ outcomes, the **uniform probability measure** is
> $$\mathbb{P}(A)=\frac{|A|}{|\Omega|}=\frac{|A|}{N}.$$

**Theorem 9.6 (The uniform measure satisfies the axioms).** For finite $\Omega$ with $|\Omega|=N\ge1$, the uniform measure is a probability measure: it satisfies nonnegativity, normalization, and finite additivity.

**Proof.** $|A|\ge0$ gives nonnegativity. $|\Omega|/|\Omega|=1$ gives normalization. If $A\cap B=\varnothing$, then $|A\cup B|=|A|+|B|$ (count elements: none are shared), so
$$\mathbb{P}(A\cup B)=\frac{|A|+|B|}{N}=\mathbb{P}(A)+\mathbb{P}(B).$$
Then finite additivity extends to any finite collection of pairwise disjoint events by induction, so the uniform measure is a probability measure. \square

**Equally likely outcomes.** In the uniform model, each outcome $\{\omega\}$ has probability $1/N$, and every event's probability is the number of favorable outcomes divided by the total number of outcomes. When a problem says "fair die", "fair coin", or "randomly chosen", it usually means this uniform model.

**Example 9.7 (Two dice).** Roll two fair dice; $\Omega=\{(i,j):i,j\in\{1,\dots,6\}\}$ has $36$ equally likely outcomes.

- Sum $7$: pairs $(1,6),(2,5),(3,4),(4,3),(5,2),(6,1)$, so $\mathbb{P}=6/36=1/6$.
- At least one $6$: $6$ with first die ($6$ pairs) plus $6$ with second die ($6$ pairs) minus $(6,6)$ double counted: $6/36+6/36-1/36=11/36$.
- Sum $\ge10$: sums $10,11,12$ have $3,2,1$ pairs, so $6/36=1/6$.

```
   second die
    6 | 7  8  9 10 11 12
    5 | 6  7  8  9 10 11
    4 | 5  6  7  8  9 10
    3 | 4  5  6  7  8  9
    2 | 3  4  5  6  7  8
    1 | 2  3  4  5  6  7
      +------------------
        1  2  3  4  5  6   first die
   The diagonal of 7s has 6 cells; equal-probability cells justify counting.
```

**Example 9.8 (Cards).** Draw one card from a shuffled 52-card deck, uniform. Let $A$ = "ace" ($4$ cards), $B$ = "heart" ($13$ cards), $A\cap B$ = "ace of hearts" ($1$ card). Then
$$\mathbb{P}(A\cup B)=\frac{4}{52}+\frac{13}{52}-\frac{1}{52}=\frac{16}{52}=\frac{4}{13}.$$
That is $13$ hearts plus the $3$ non-heart aces $=16$ favorable cards. $\checkmark$

**Example 9.9 (Counting with combinations).** A bag has $3$ red and $7$ blue balls ($10$ total, distinct). Draw $2$ without replacement; all $\binom{10}{2}=45$ pairs are equally likely. Both red: $\binom32=3$ pairs, so $\mathbb{P}=3/45=1/15$. Both same color: $\binom32+\binom72=3+21=24$ pairs, probability $24/45=8/15$. At least one red: $1-21/45=1-7/15=8/15$ (using the complement rule and choosing both from blue). $\checkmark$

**Example 9.10 (Binomial counting preview).** Flip a fair coin $n$ times. There are $2^n$ equally likely sequences. The event "exactly $k$ heads" contains $\binom nk$ sequences (choose which $k$ positions are heads), so
$$\mathbb{P}(\text{exactly }k\text{ heads})=\frac{\binom nk}{2^n}.$$
For $n=4,k=2$: $\binom42/2^4=6/16=3/8$. This is the binomial distribution, developed in Chapter 10. $\checkmark$

---

## 9.3 Conditional probability and independence

Knowing that an event $B$ occurred changes the probability of $A$: the sample space shrinks to $B$, and probabilities are renormalized so that the total probability inside $B$ is $1$.

```
  Before conditioning:                Given B occurred:
  +---------------------+             +---------------------+
  |  1  2  3  4  5  6   |             |  B:  2  4  6        |
  |  each 1/6           |             |  each 1/3           |
  +---------------------+             +---------------------+
  P(4) = 1/6                          P(4 | B) = 1/3
  Only even outcomes survive; they share the whole probability 1.
```

> **Definition 9.11 (Conditional probability).** For events $A$ and $B$ with $\mathbb{P}(B)>0$, the **conditional probability of $A$ given $B$** is
> $$\mathbb{P}(A\mid B)=\frac{\mathbb{P}(A\cap B)}{\mathbb{P}(B)}.$$

**Sanity check.** $\mathbb{P}(A\mid B)$ is the fraction of $B$'s probability that also lies in $A$. If $B\subseteq A$, then $A\cap B=B$ and $\mathbb{P}(A\mid B)=1$. If $A\cap B=\varnothing$, then $\mathbb{P}(A\mid B)=0$.

**Example 9.12 (Fair die).** $\Omega=\{1,\dots,6\}$, uniform, $A=\{4\}$, $B=\{2,4,6\}$. Then
$$\mathbb{P}(A\mid B)=\frac{\mathbb{P}(\{4\})}{\mathbb{P}(\{2,4,6\})}=\frac{1/6}{3/6}=\frac13.$$
Given the die is even, each of $2,4,6$ is equally likely, so $4$ has probability $1/3$. $\checkmark$

**Theorem 9.13 (Multiplication rule).** For events $A,B$ with $\mathbb{P}(B)>0$,
$$\mathbb{P}(A\cap B)=\mathbb{P}(A\mid B)\,\mathbb{P}(B).$$
If also $\mathbb{P}(A)>0$, then equally $\mathbb{P}(A\cap B)=\mathbb{P}(B\mid A)\,\mathbb{P}(A)$.

**Proof.** Multiply the definition $\mathbb{P}(A\mid B)=\mathbb{P}(A\cap B)/\mathbb{P}(B)$ by $\mathbb{P}(B)$; swapping $A$ and $B$ gives the second form. $\square$

**Theorem 9.14 (Chain rule for probabilities).** For events $A_1,\dots,A_n$ such that $\mathbb{P}(A_1\cap\cdots\cap A_{n-1})>0$,
$$\mathbb{P}(A_1\cap A_2\cap\cdots\cap A_n)=\mathbb{P}(A_1)\,\mathbb{P}(A_2\mid A_1)\,\mathbb{P}(A_3\mid A_1\cap A_2)\cdots\mathbb{P}(A_n\mid A_1\cap\cdots\cap A_{n-1}).$$

**Proof by induction on $n$.** For $n=2$, this is the multiplication rule. Assume the formula holds for $n-1$ events. Write $C=A_1\cap\cdots\cap A_{n-1}$. Then $A_1\cap\cdots\cap A_n=C\cap A_n$, so by the multiplication rule,
$$\mathbb{P}(C\cap A_n)=\mathbb{P}(A_n\mid C)\,\mathbb{P}(C).$$
Substituting the induction hypothesis for $\mathbb{P}(C)$ gives the formula. $\square$

**Example 9.15 (Urn without replacement).** An urn has $3$ red and $5$ blue balls ($8$ total). Draw two without replacement. Let $R_1$ = first is red, $R_2$ = second is red.
$$\mathbb{P}(R_1\cap R_2)=\mathbb{P}(R_2\mid R_1)\,\mathbb{P}(R_1)=\frac{2}{7}\cdot\frac{3}{8}=\frac{3}{28}.$$
Check by counting: $\binom32/\binom82=3/28$. $\checkmark$

### The law of total probability

A **partition** of $\Omega$ is a finite collection of pairwise disjoint events $B_1,\dots,B_n$ with $B_1\cup\cdots\cup B_n=\Omega$ and $\mathbb{P}(B_i)>0$ for all $i$. Think of $B_i$ as "cases" that cannot overlap and cover every possibility.

**Theorem 9.16 (Law of total probability).** If $B_1,\dots,B_n$ is a partition of $\Omega$, then for every event $A$,
$$\mathbb{P}(A)=\sum_{i=1}^n\mathbb{P}(A\mid B_i)\,\mathbb{P}(B_i).$$

**Proof.** The events $A\cap B_1,\dots,A\cap B_n$ are pairwise disjoint because the $B_i$ are, and their union is $A$ (every outcome in $A$ lies in exactly one case $B_i$). Finite additivity (Theorem 9.3(2)) gives
$$\mathbb{P}(A)=\sum_{i=1}^n\mathbb{P}(A\cap B_i).$$
Applying the multiplication rule to each term, $\mathbb{P}(A\cap B_i)=\mathbb{P}(A\mid B_i)\mathbb{P}(B_i)$, gives the claim. $\square$

```
   Tree diagram: first the case B_i, then whether A happens.

                  ┌── A          prob: P(A|B_1) P(B_1)
        ┌── B_1 ──┤
        │         └── A^c
   Ω ───┤
        │         ┌── A          prob: P(A|B_2) P(B_2)
        └── B_2 ──┤
                  └── A^c

   P(A) = sum of probabilities of the A-leaves
        = P(A|B_1) P(B_1) + P(A|B_2) P(B_2).
   Probabilities along a path multiply; probabilities of exclusive paths add.
```

**Example 9.17 (Two factories).** Factory 1 produces $60\%$ of a company's chips, factory 2 produces $40\%$. $2\%$ of factory 1's chips are defective, and $5\%$ of factory 2's are defective. Pick a random chip; what is the probability it is defective?

Let $B_1$ = from factory 1, $B_2$ = from factory 2, $D$ = defective. Then $\mathbb{P}(B_1)=0.6$, $\mathbb{P}(B_2)=0.4$, $\mathbb{P}(D\mid B_1)=0.02$, $\mathbb{P}(D\mid B_2)=0.05$, so
$$\mathbb{P}(D)=0.02(0.6)+0.05(0.4)=0.012+0.020=0.032=3.2\%.$$
$\checkmark$

### Independence

> **Definition 9.18 (Independence).** Events $A$ and $B$ are **independent** if
> $$\mathbb{P}(A\cap B)=\mathbb{P}(A)\,\mathbb{P}(B).$$
> Otherwise they are **dependent**.

**Theorem 9.19 (Independence via conditional probability).** If $\mathbb{P}(B)>0$, then $A$ and $B$ are independent if and only if $\mathbb{P}(A\mid B)=\mathbb{P}(A)$. Symmetrically, if $\mathbb{P}(A)>0$, independence is equivalent to $\mathbb{P}(B\mid A)=\mathbb{P}(B)$.

**Proof.** $\mathbb{P}(A\mid B)=\mathbb{P}(A)$ iff $\mathbb{P}(A\cap B)/\mathbb{P}(B)=\mathbb{P}(A)$ iff $\mathbb{P}(A\cap B)=\mathbb{P}(A)\mathbb{P}(B)$ (multiply by $\mathbb{P}(B)>0$). The symmetric statement is the same argument. $\square$

**Plain English.** $A$ and $B$ are independent when learning that $B$ happened gives no information about $A$: the conditional probability equals the original probability.

**Theorem 9.20 (Complements preserve independence).** If $A$ and $B$ are independent, then $A$ and $B^c$ are independent, $A^c$ and $B$ are independent, and $A^c$ and $B^c$ are independent.

**Proof.** Using $A=(A\cap B)\cup(A\cap B^c)$ with the two pieces disjoint (within $A$, either $B$ or $B^c$ holds):
$$\mathbb{P}(A)=\mathbb{P}(A\cap B)+\mathbb{P}(A\cap B^c).$$
So
$$\mathbb{P}(A\cap B^c)=\mathbb{P}(A)-\mathbb{P}(A\cap B)=\mathbb{P}(A)-\mathbb{P}(A)\mathbb{P}(B)=\mathbb{P}(A)(1-\mathbb{P}(B))=\mathbb{P}(A)\mathbb{P}(B^c).$$
Thus $A$ and $B^c$ are independent. Swapping roles gives $A^c$ and $B$ independent. Applying the first result to the independent pair $(A^c,B)$ gives $A^c$ and $B^c$ independent. $\square$

**Warning: disjoint and independent are opposite ideas.** If $A$ and $B$ are disjoint with $\mathbb{P}(A)>0$ and $\mathbb{P}(B)>0$, then $\mathbb{P}(A\cap B)=0$ while $\mathbb{P}(A)\mathbb{P}(B)>0$, so they are **not** independent. Knowing $B$ happened means $A$ definitely did not happen — very strong dependence.

**Mutual independence.** Events $A_1,\dots,A_n$ are **mutually independent** if for every subset $S\subseteq\{1,\dots,n\}$ with $|S|\ge2$,
$$\mathbb{P}\!\left(\bigcap_{i\in S}A_i\right)=\prod_{i\in S}\mathbb{P}(A_i).$$
Pairwise independence ($n=2$ checks only) does **not** imply mutual independence:

**Example 9.21 (Pairwise but not mutually independent).** Let $\Omega=\{1,2,3,4\}$ with uniform probability, and define
$$A=\{1,2\},\qquad B=\{1,3\},\qquad C=\{1,4\}.$$
Each has probability $1/2$. Also $A\cap B=A\cap C=B\cap C=\{1\}$, probability $1/4=(1/2)(1/2)$, so every pair is independent. But $A\cap B\cap C=\{1\}$, probability $1/4$, while $\mathbb{P}(A)\mathbb{P}(B)\mathbb{P}(C)=1/8\neq1/4$. So $A,B,C$ are not mutually independent. $\checkmark$

**Conditional independence.** Events $A$ and $B$ are **conditionally independent given $C$** (with $\mathbb{P}(C)>0$) if
$$\mathbb{P}(A\cap B\mid C)=\mathbb{P}(A\mid C)\,\mathbb{P}(B\mid C).$$
This is exactly independence inside the conditional space "given $C$". Naive Bayes classifiers assume features are conditionally independent given the class label (Example 9.26).

---

## 9.4 Bayes' rule

**Theorem 9.22 (Bayes' rule).** For events $A,B$ with $\mathbb{P}(A)>0$ and $\mathbb{P}(B)>0$,
$$\mathbb{P}(A\mid B)=\frac{\mathbb{P}(B\mid A)\,\mathbb{P}(A)}{\mathbb{P}(B)}.$$

**Proof.** By definition, $\mathbb{P}(A\mid B)=\mathbb{P}(A\cap B)/\mathbb{P}(B)$. By the multiplication rule, $\mathbb{P}(A\cap B)=\mathbb{P}(B\mid A)\mathbb{P}(A)$. Substituting gives the formula. $\square$

**How to read it.** $\mathbb{P}(A)$ is the **prior** (belief before seeing evidence), $\mathbb{P}(B\mid A)$ is the **likelihood** of the evidence if $A$ holds, and $\mathbb{P}(A\mid B)$ is the **posterior** (updated belief after seeing $B$). The denominator $\mathbb{P}(B)$ is the total probability of the evidence, which normalizes the posterior.

**Theorem 9.23 (Bayes' rule with a partition).** Let $A_1,\dots,A_n$ be a partition of $\Omega$ with $\mathbb{P}(A_i)>0$, and let $B$ be an event with $\mathbb{P}(B)>0$. Then for each $j$,
$$\mathbb{P}(A_j\mid B)=\frac{\mathbb{P}(B\mid A_j)\,\mathbb{P}(A_j)}{\sum_{i=1}^n\mathbb{P}(B\mid A_i)\,\mathbb{P}(A_i)}.$$

**Proof.** By Bayes' rule $\mathbb{P}(A_j\mid B)=\mathbb{P}(B\mid A_j)\mathbb{P}(A_j)/\mathbb{P}(B)$, and by the law of total probability (Theorem 9.16), $\mathbb{P}(B)=\sum_i\mathbb{P}(B\mid A_i)\mathbb{P}(A_i)$. Substitute. $\square$

```
   Bayes' rule as a tree:

                    P(A)        P(B|A)
          ┌──── A ─────────────────────► B   path prob P(A)P(B|A)
          │
   Ω ─────┤
          │                              B^c
          └──── A^c ───────────────────► B   path prob P(A^c)P(B|A^c)
                     P(A^c)      P(B|A^c)

   P(A | B) = (posterior path weight for A)
              ---------------------------------
              (sum of B-path weights over all cases)
```

**Example 9.24 (The base-rate fallacy: a medical test).** A disease affects $1\%$ of people. A test has **sensitivity** $99\%$: it is positive for $99\%$ of sick people, so $\mathbb{P}(+\mid D)=0.99$. It has **specificity** $95\%$: it is negative for $95\%$ of healthy people, so $\mathbb{P}(-\mid D^c)=0.95$ and the **false positive rate** is $\mathbb{P}(+\mid D^c)=0.05$. A randomly chosen person tests positive. What is the probability they have the disease?

Use Bayes' rule with the partition $D,D^c$: $\mathbb{P}(D)=0.01$, $\mathbb{P}(D^c)=0.99$.
$$\mathbb{P}(D\mid +)=\frac{\mathbb{P}(+\mid D)\mathbb{P}(D)}{\mathbb{P}(+\mid D)\mathbb{P}(D)+\mathbb{P}(+\mid D^c)\mathbb{P}(D^c)}=\frac{0.99\cdot0.01}{0.99\cdot0.01+0.05\cdot0.99}.$$
Numerator $=0.0099$; denominator $=0.0099+0.0495=0.0594$; so
$$\mathbb{P}(D\mid +)=\frac{0.0099}{0.0594}=\frac{99}{594}=\frac16\approx16.7\%.$$
**Natural-frequency table** (imagine $10{,}000$ people):

| | Sick $D$ | Healthy $D^c$ | Total |
|---|---:|---:|---:|
| Test $+$ | $99$ | $495$ | $594$ |
| Test $-$ | $1$ | $9405$ | $9406$ |
| Total | $100$ | $9900$ | $10{,}000$ |

Only $99$ of the $594$ positives are truly sick, about $1/6$. Even with a $99\%$ sensitive test, most positives are false positives because the disease is rare: the healthy group is $99$ times larger, so its $5\%$ false positive rate produces many more positives than the $1\%$ sick group's $99\%$ true positive rate. This is the **base-rate fallacy**: ignoring the prior $\mathbb{P}(D)$ overestimates the posterior. $\checkmark$

**Example 9.25 (Two positive tests).** Suppose the same person takes a second, conditionally independent test with the same characteristics, and both are positive. Given the disease status, test results are independent. Then
$$\mathbb{P}(D\mid ++)=\frac{0.01(0.99)^2}{0.01(0.99)^2+0.99(0.05)^2}=\frac{0.009801}{0.009801+0.002475}\approx0.798.$$
After two positive tests the posterior is about $79.8\%$: evidence accumulates, but priors still matter. $\checkmark$

**Example 9.26 (Naive Bayes spam filter).** Suppose $40\%$ of emails are spam: $\mathbb{P}(S)=0.4$, $\mathbb{P}(S^c)=0.6$. The word "free" appears in $60\%$ of spam and $10\%$ of non-spam. The word "meeting" appears in $10\%$ of spam and $70\%$ of non-spam. Assume the two words are conditionally independent given the class. An email contains both words. What is $\mathbb{P}(S\mid \text{free},\text{meeting})$?

By Bayes' rule with the partition $S,S^c$ and conditional independence,
$$\mathbb{P}(S\mid \text{both})=\frac{\mathbb{P}(\text{both}\mid S)\mathbb{P}(S)}{\mathbb{P}(\text{both}\mid S)\mathbb{P}(S)+\mathbb{P}(\text{both}\mid S^c)\mathbb{P}(S^c)}.$$
The likelihoods are
$$\mathbb{P}(\text{both}\mid S)=0.6\cdot0.1=0.06,\qquad \mathbb{P}(\text{both}\mid S^c)=0.1\cdot0.7=0.07.$$
Hence
$$\mathbb{P}(S\mid \text{both})=\frac{0.06\cdot0.4}{0.06\cdot0.4+0.07\cdot0.6}=\frac{0.024}{0.024+0.042}=\frac{0.024}{0.066}=\frac{4}{11}\approx36.4\%.$$
Even though "meeting" looks more like non-spam, together with "free" the overall evidence gives $36.4\%$ spam. $\checkmark$

**Theorem 9.27 (Odds form of Bayes' rule).** For events $A,B$ with all probabilities positive,
$$\frac{\mathbb{P}(A\mid B)}{\mathbb{P}(A^c\mid B)}=\frac{\mathbb{P}(A)}{\mathbb{P}(A^c)}\cdot\frac{\mathbb{P}(B\mid A)}{\mathbb{P}(B\mid A^c)}.$$
In words: **posterior odds = prior odds × likelihood ratio**.

**Proof.** By Bayes' rule, $\mathbb{P}(A\mid B)=\mathbb{P}(B\mid A)\mathbb{P}(A)/\mathbb{P}(B)$ and $\mathbb{P}(A^c\mid B)=\mathbb{P}(B\mid A^c)\mathbb{P}(A^c)/\mathbb{P}(B)$. Divide the first by the second; the common denominator $\mathbb{P}(B)$ cancels, giving the formula. $\square$

**Example 9.28 (Monty Hall).** There are three doors; a car is behind one uniformly at random, goats behind the other two. You pick door $1$. The host, who knows where the car is, opens one of the other doors that has a goat. Suppose the host opens door $2$ (when the host has a choice between two goat doors, they choose uniformly at random). Should you switch to door $3$?

Let $C_i$ = car behind door $i$, and $H_2$ = host opens door $2$. Then $\mathbb{P}(C_i)=1/3$ for each $i$.

- If $C_1$: host chooses between doors $2$ and $3$, so $\mathbb{P}(H_2\mid C_1)=1/2$.
- If $C_2$: host cannot open door $2$ (it has the car), so $\mathbb{P}(H_2\mid C_2)=0$.
- If $C_3$: host must open door $2$, so $\mathbb{P}(H_2\mid C_3)=1$.

By Bayes' rule,
$$\mathbb{P}(C_3\mid H_2)=\frac{1\cdot\frac13}{\frac12\cdot\frac13+0\cdot\frac13+1\cdot\frac13}=\frac{\frac13}{\frac16+\frac13}=\frac{\frac13}{\frac12}=\frac23.$$
Similarly $\mathbb{P}(C_1\mid H_2)=\frac16/\frac12=\frac13$. Switching to door $3$ wins with probability $2/3$; staying wins with probability $1/3$. $\checkmark$

---

## 9.5 Common mistakes

1. **Adding probabilities of overlapping events without subtracting the overlap.** $\mathbb{P}(A\cup B)=\mathbb{P}(A)+\mathbb{P}(B)-\mathbb{P}(A\cap B)$; only disjoint events permit plain addition.
2. **Confusing disjoint with independent.** Disjoint events with positive probability are strongly dependent ($\mathbb{P}(A\cap B)=0$). Independence is $\mathbb{P}(A\cap B)=\mathbb{P}(A)\mathbb{P}(B)$.
3. **Confusing $\mathbb{P}(A\mid B)$ with $\mathbb{P}(B\mid A)$.** The test's false positive rate $\mathbb{P}(+\mid D^c)$ is not the probability of disease given a positive test. Always identify which event is the condition.
4. **Using the wrong denominator in conditional probability.** Divide by the probability of the **given** event $B$, not by $\mathbb{P}(A)$ or by $1$. $\mathbb{P}(A\mid B)=\mathbb{P}(A\cap B)/\mathbb{P}(B)$.
5. **Ignoring the base rate (prior).** Only $99$ of $594$ positives in Example 9.24 are sick. A high sensitivity does not imply a high posterior when the disease is rare.
6. **Assuming independence without justification.** "Independent" is an assumption or a consequence of the problem's model (fair coins, sampling with replacement, conditional independence in Naive Bayes), not a default.
7. **Thinking pairwise independence implies mutual independence.** Example 9.21 gives three events that are pairwise independent but not mutually independent.
8. **Wrong multiplication for sampling without replacement.** After each draw the total and the number of favorable items both decrease: $(3/8)(2/7)$, not $(3/8)^2$.
9. **Misreading "given at least one die is a 6".** The conditional sample space is the $11$ pairs with at least one $6$; only $1$ of them is $(6,6)$, giving $1/11$, not $1/6$.
10. **Forgetting to condition on the host's behavior in Monty Hall.** The host always opens a goat door and chooses uniformly when both remaining doors are goats; changing these rules changes the answer.
11. **In the partition formula, omitting a case or using overlapping cases.** The $A_i$ in Theorem 9.23 must be pairwise disjoint and cover $\Omega$.
12. **Conditional independence vs marginal independence.** Features can be dependent marginally yet conditionally independent given the class (Naive Bayes); and conditional independence given $C$ does not imply independence overall.

---

## 9.6 Check yourself

**Problem 9.1.** Roll two fair dice. What is the probability that the sum is even **or** at least one die is a $6$?

**Problem 9.2.** A bag contains $4$ red and $6$ blue balls. Draw two without replacement. What is the probability they have the same color?

**Problem 9.3.** Roll two fair dice. Given that at least one die shows a $6$, what is the probability that both show $6$?

**Problem 9.4.** Urn $A$ has $3$ red and $2$ blue balls; urn $B$ has $1$ red and $4$ blue balls. Flip a fair coin to pick an urn, then draw one ball. (a) Find $\mathbb{P}(\text{red})$. (b) Given the ball is red, find $\mathbb{P}(\text{urn }A\mid\text{red})$.

**Problem 9.5.** A disease has prevalence $2\%$. A test has sensitivity $90\%$ and specificity $95\%$. A random person tests positive. Find $\mathbb{P}(D\mid +)$.

**Problem 9.6.** Events $A,B$ are independent with $\mathbb{P}(A)=0.4$, $\mathbb{P}(B)=0.3$. Compute $\mathbb{P}(A\cup B)$ and $\mathbb{P}(A^c\cap B^c)$.

**Problem 9.7.** Suppose $\mathbb{P}(A)=0.5$, $\mathbb{P}(B)=0.5$, and $A\cap B=\varnothing$. Compute $\mathbb{P}(A\cup B)$. Are $A$ and $B$ independent? Explain.

**Problem 9.8.** Three machines produce $50\%$, $30\%$, $20\%$ of a factory's output, with defect rates $1\%$, $2\%$, $5\%$ respectively. (a) Find the overall defect rate. (b) Given a randomly chosen item is defective, find the probability it came from machine $3$.

**Problem 9.9.** Draw three cards without replacement from a shuffled $52$-card deck. Find the probability all three are hearts.

**Problem 9.10.** A disease has prevalence $0.1\%$. A test has sensitivity $99\%$ and specificity $99\%$. Find $\mathbb{P}(D\mid +)$. (This is a striking base-rate example; compute with natural frequencies if helpful.)

**Problem 9.11 (Naive Bayes).** $50\%$ of messages are spam. Word $X$ appears in $80\%$ of spam and $20\%$ of non-spam; word $Y$ appears in $30\%$ of spam and $60\%$ of non-spam. Assuming $X,Y$ are conditionally independent given the class, compute the probability a message containing both words is spam.

**Problem 9.12.** Prove that if $\mathbb{P}(B)>0$, then $\mathbb{P}(A^c\mid B)=1-\mathbb{P}(A\mid B)$.

**Problem 9.13.** Suppose $\mathbb{P}(A)>0$ and $\mathbb{P}(B)>0$. Prove that $\mathbb{P}(A\mid B)>\mathbb{P}(A)$ if and only if $\mathbb{P}(B\mid A)>\mathbb{P}(B)$. Interpret in words.

---

### Solutions

**Solution 9.1.** Let $E$ = sum even, $F$ = at least one $6$. There are $36$ equally likely pairs. $\mathbb{P}(E)=18/36$ (for each first die, exactly $3$ of the $6$ second-die values make the sum even). $\mathbb{P}(F)=11/36$. $E\cap F$: pairs with at least one $6$ and even sum are $(6,2),(6,4),(6,6),(2,6),(4,6)$: $5$ pairs. So
$$\mathbb{P}(E\cup F)=\frac{18+11-5}{36}=\frac{24}{36}=\frac23.$$

**Solution 9.2.** There are $\binom{10}{2}=45$ equally likely pairs. Same color: $\binom42+\binom62=6+15=21$. Probability $21/45=7/15$.

**Solution 9.3.** Let $F$ = at least one $6$, $G$ = both $6$. Then $G\subseteq F$, $\mathbb{P}(F)=11/36$, $\mathbb{P}(G)=1/36$, so
$$\mathbb{P}(G\mid F)=\frac{\mathbb{P}(G\cap F)}{\mathbb{P}(F)}=\frac{1/36}{11/36}=\frac1{11}.$$
(Of the $11$ ordered pairs with at least one $6$, only $(6,6)$ has two sixes.)

**Solution 9.4.** (a) By total probability, $\mathbb{P}(\text{red})=\frac12\cdot\frac35+\frac12\cdot\frac15=\frac{3}{10}+\frac{1}{10}=\frac25=0.4$. (b) By Bayes' rule,
$$\mathbb{P}(A\mid\text{red})=\frac{\mathbb{P}(\text{red}\mid A)\mathbb{P}(A)}{\mathbb{P}(\text{red})}=\frac{(3/5)(1/2)}{2/5}=\frac{3/10}{2/5}=\frac34.$$

**Solution 9.5.** $\mathbb{P}(D)=0.02$, $\mathbb{P}(+\mid D)=0.90$, $\mathbb{P}(+\mid D^c)=0.05$, $\mathbb{P}(D^c)=0.98$. Then
$$\mathbb{P}(D\mid +)=\frac{0.02\cdot0.90}{0.02\cdot0.90+0.98\cdot0.05}=\frac{0.018}{0.018+0.049}=\frac{0.018}{0.067}=\frac{18}{67}\approx26.9\%.$$

**Solution 9.6.** Independence gives $\mathbb{P}(A\cap B)=0.4\cdot0.3=0.12$. So
$$\mathbb{P}(A\cup B)=0.4+0.3-0.12=0.58.$$
By De Morgan and the complement rule, $\mathbb{P}(A^c\cap B^c)=\mathbb{P}((A\cup B)^c)=1-0.58=0.42\ (=0.6\cdot0.7$, as independence of complements predicts$)$.

**Solution 9.7.** $\mathbb{P}(A\cup B)=0.5+0.5-0=1$. They are **not** independent because $\mathbb{P}(A\cap B)=0$ while $\mathbb{P}(A)\mathbb{P}(B)=0.25\neq0$. Knowing $B$ occurred guarantees $A$ did not occur.

**Solution 9.8.** (a) $\mathbb{P}(D)=0.5(0.01)+0.3(0.02)+0.2(0.05)=0.005+0.006+0.010=0.021=2.1\%$. (b)
$$\mathbb{P}(M_3\mid D)=\frac{0.2\cdot0.05}{0.021}=\frac{0.010}{0.021}=\frac{10}{21}\approx47.6\%.$$

**Solution 9.9.** By the chain rule, $\frac{13}{52}\cdot\frac{12}{51}\cdot\frac{11}{50}=\frac14\cdot\frac{4}{17}\cdot\frac{11}{50}=\frac{11}{850}\approx1.29\%$. Check: $\binom{13}{3}/\binom{52}{3}=286/22100=11/850$.

**Solution 9.10.** $\mathbb{P}(D)=0.001$, $\mathbb{P}(+\mid D)=0.99$, $\mathbb{P}(+\mid D^c)=0.01$, so
$$\mathbb{P}(D\mid +)=\frac{0.001\cdot0.99}{0.001\cdot0.99+0.999\cdot0.01}=\frac{0.00099}{0.00099+0.00999}=\frac{0.00099}{0.01098}=\frac{99}{1098}=\frac{11}{122}\approx9.0\%.$$
Even with $99\%$ sensitivity and $99\%$ specificity, a positive result gives only about $9\%$ probability of disease because only $1$ in $1000$ people are sick. In $100{,}000$ people: $100$ sick, of whom $99$ test positive; $99{,}900$ healthy, of whom $999$ test positive; $99/(99+999)=99/1098=11/122$.

**Solution 9.11.** Let $S$ = spam, $B$ = both words present. By conditional independence, $\mathbb{P}(B\mid S)=0.8\cdot0.3=0.24$ and $\mathbb{P}(B\mid S^c)=0.2\cdot0.6=0.12$. Then
$$\mathbb{P}(S\mid B)=\frac{0.24\cdot0.5}{0.24\cdot0.5+0.12\cdot0.5}=\frac{0.12}{0.12+0.06}=\frac23.$$

**Solution 9.12.** Since $B=(A\cap B)\cup(A^c\cap B)$ and the two sets are disjoint,
$$\mathbb{P}(B)=\mathbb{P}(A\cap B)+\mathbb{P}(A^c\cap B),$$
so $\mathbb{P}(A^c\cap B)=\mathbb{P}(B)-\mathbb{P}(A\cap B)$. Divide by $\mathbb{P}(B)>0$:
$$\mathbb{P}(A^c\mid B)=1-\frac{\mathbb{P}(A\cap B)}{\mathbb{P}(B)}=1-\mathbb{P}(A\mid B).$$

**Solution 9.13.** Since $\mathbb{P}(B)>0$,
$$\mathbb{P}(A\mid B)>\mathbb{P}(A)\iff \frac{\mathbb{P}(A\cap B)}{\mathbb{P}(B)}>\mathbb{P}(A)\iff \mathbb{P}(A\cap B)>\mathbb{P}(A)\mathbb{P}(B).$$
Since $\mathbb{P}(A)>0$, the last inequality is equivalent to
$$\frac{\mathbb{P}(A\cap B)}{\mathbb{P}(A)}>\mathbb{P}(B)\iff \mathbb{P}(B\mid A)>\mathbb{P}(B).$$
In words: "$B$ makes $A$ more likely" is exactly the same statement as "$A$ makes $B$ more likely."

---

## Chapter 9 recap

- **Sample space and events:** $\Omega$ is all outcomes; an event is a subset; set operations express "and, or, not".
- **Axioms:** $\mathbb{P}(A)\ge0$, $\mathbb{P}(\Omega)=1$, countable additivity for disjoint events. Consequences: $\mathbb{P}(\varnothing)=0$, finite additivity, complement rule, monotonicity, addition rule, inclusion–exclusion, union bound (Theorem 9.3).
- **Uniform finite model:** $\mathbb{P}(A)=|A|/|\Omega|$ when outcomes are equally likely (Theorem 9.6); counting favorable outcomes requires careful casework or combinations.
- **Conditional probability:** $\mathbb{P}(A\mid B)=\mathbb{P}(A\cap B)/\mathbb{P}(B)$; multiplication rule $\mathbb{P}(A\cap B)=\mathbb{P}(A\mid B)\mathbb{P}(B)$; chain rule (Theorems 9.13, 9.14).
- **Total probability:** for a partition $B_1,\dots,B_n$, $\mathbb{P}(A)=\sum_i\mathbb{P}(A\mid B_i)\mathbb{P}(B_i)$ (Theorem 9.16).
- **Independence:** $\mathbb{P}(A\cap B)=\mathbb{P}(A)\mathbb{P}(B)$, equivalent to $\mathbb{P}(A\mid B)=\mathbb{P}(A)$ when $\mathbb{P}(B)>0$; complements preserve independence (Theorems 9.19, 9.20); disjoint $\neq$ independent; pairwise $\neq$ mutual independence; conditional independence (Example 9.21).
- **Bayes' rule:** $\mathbb{P}(A\mid B)=\mathbb{P}(B\mid A)\mathbb{P}(A)/\mathbb{P}(B)$ (Theorem 9.22); partition form (Theorem 9.23); posterior odds $=$ prior odds $\times$ likelihood ratio (Theorem 9.27); base-rate fallacy (Example 9.24); applications to tests, Naive Bayes, Monty Hall.

**Next:** Chapter 10 introduces random variables, expectation, variance, covariance, the standard distributions (Bernoulli, binomial, Poisson, uniform, Gaussian), and maximum likelihood estimation.

