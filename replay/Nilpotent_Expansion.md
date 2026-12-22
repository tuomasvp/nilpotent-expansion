# Expansion and relaxation through abelianization

### Weighted nilpotent walks and the isoperimetric profile of random abelian Cayley graphs

Research draft · 22 December 2026

## Abstract

Let $G$ be a nontrivial finite nilpotent group of class $L$, let $\mu$ be any generating probability law, and let $A=G/[G,G]$. We compare the normalized edge expansion of the walk with that of its projection to $A$, up to constants depending only on $L$. The main deterministic estimate is a lower bound for the energy of the entire nonabelian part of the walk by a constant times the **Cheeger constant** of the quotient. It holds without any assumption on degree, rank or minimum weight. The proof chooses a least-displacement commutator and varies just its most expensive argument.

For the relaxation-time comparison proposed by Hermon, Huang and Salez, we give a class-two counterexample at every odd prime. The factor in the example is $(1-p^{-1/2})^{-1}$. A weighted version of the classical central-extension argument gives a universal upper bound with base $4$, sharp in exponential order in the class.

For random generators we prove a simultaneous isoperimetric profile estimate, including a quantitative dependence on the excess number of generators. This supplies a correction to the isoperimetry conjecture of Hermon and Olesker-Taylor, which fails as stated even on connected binary examples. For bounded class and a fixed proportional excess we also obtain asymptotic equality of the Cheeger constants of the group and its abelianization when $|A|^{1/k}\to\infty$.

All proofs are unconditional. Recent preprints are cited to identify questions and comparisons. No theorem in this draft depends on them or on numerical computation.

## 1. Conventions and results

Write $G_1=G$ and $G_{j+1}=[G_j,G]$, with $G_L\ne1$, $G_{L+1}=1$. We use $[x,y]=xyx^{-1}y^{-1}$ and left-nested commutators. Push the probability law $\mu$ forward to every quotient, keeping all weights and loops. Replacing $\mu$ by its additive symmetrization $(\mu+\check\mu)/2$, where $\check\mu(g)=\mu(g^{-1})$, preserves the energies, boundaries and gaps used below.

Use uniform probability on vertices. Put $R_g f(x)=f(xg)$ and
$$
 \mathcal E_G(f)=\tfrac12\mathbb E_{g\sim\mu}\|R_g f-f\|_2^2,\qquad
 b_G(f)=\tfrac12\mathbb E_{g\sim\mu}\|R_g f-f\|_1 .
$$
For an indicator these coincide and equal the stationary flow out of the set. Write $\pi(S)=|S|/|G|$ and
$$
 \Phi_G(S)=b_G(1_S)/\pi(S),\qquad
 h_G(m)=\min_{1\le |S|\le m}\Phi_G(S),\qquad
 h_G=h_G(\lfloor |G|/2\rfloor).
$$
Write $\lambda_G$ for the least energy on mean-zero unit vectors and $t_G=1/\lambda_G$ for the relaxation time of the symmetrized rate-one walk. Testing the variational formula on a centered indicator of a smallest-expansion set gives $\lambda_G\le2h_G$. Write $P_A$ for averaging on the fibers of the abelianization. Use analogous symbols on $A$.

**Theorem 1 [PROVED].** For $L\ge2$ put $l_r=3\cdot 2^{r-1}-2$ for $r\ge1$ and $C_L=12l_{L-1}^2$. Then
$$
 \|(I-P_A)f\|_2^2\le\frac{C_L}{h_A}\mathcal E_G(f),\qquad
 \frac{h_A}{1+2C_L}\le h_G\le h_A. \tag{1}
$$
In particular all eigenspaces of the symmetrized Laplacian below $h_A/C_L$ are exactly the lifts of the corresponding eigenspaces on $A$. If $\lambda_A<h_A/C_L$, then $\lambda_G=\lambda_A$. At $L=1$ the projection is the identity.

**Theorem 2 [PROVED].** Let $p_*$ be the least prime dividing $|G|$. Then
$$
 1\le \frac{t_G}{t_A}
 \le\left(\frac{2p_*}{p_*-1}\right)^{L-1}\le4^{L-1}. \tag{2}
$$
The base $4$ is necessary for an absolute exponential estimate, up to multiplicative constants. The stronger proposal $(p_* /(p_*-1))^{2L-2}$ in [2, Conjecture 2] is false. At class two there are symmetric walks with
$$
                 \frac{t_G}{t_A}=\frac1{1-p_*^{-1/2}} \tag{3}
$$
for every odd prime $p_*$. Thus even the proposed $1+O(L/p_*)$ conclusion fails for fixed class.

**Random model.** Draw $k$ independent uniform elements with replacement and give each occurrence mass $1/k$. For a nilpotent group we may instead draw independent uniform images in $A$ and choose arbitrary lifts, even after seeing the images. For $s=k-d(A)>0$ set
$$
 n=|A|,\quad B=n^{1/k},\quad d=d(A),\quad s=k-d,\qquad
 \eta=\min\{1,(s/k)\log(2B)\},\qquad
 w=\max\{1/k,\eta/\log(e/\eta)\},
$$
where $d(A)$ is the least number of generators. Logarithms are natural. High probability refers to $k\to\infty$ along any sequence satisfying the given hypotheses.

**Theorem 3 [PROVED].** If $s\to\infty$, then with high probability simultaneously for all integers $1\le m\le n/2$,
$$
            c w m^{-1/k}\le h_A(m)\le 2m^{-1/k} \tag{4}
$$
for an absolute $c>0$. The dependence on $w$ at half size is sharp up to absolute factors for elementary abelian groups, allowing the prime to vary. For bounded class $L$, (1) gives $h_G\gtrsim_L w/B$ and $h_G\le 4/B$.

**Theorem 4 [PROVED].** Fix $\delta>0$ and a bound on $L$. If $s\ge\delta k$, with high probability
$$
 h_G\asymp_{\delta,L} B^{-1},\qquad
 \lambda_G\asymp_{\delta,L} B^{-2}.
$$
If in addition $B\to\infty$, then with high probability
$$
 1-O_{\delta,L}(B^{-1/2})\le h_G/h_A\le1,\qquad
                       \lambda_G=\lambda_A . \tag{5}
$$
All these statements hold simultaneously for every lift of a good projected tuple. The scale uses the size of the abelianization, even when the full group is much larger.

## 2. A character selected by a vector

We use standard finite-group representation theory. The right regular representation decomposes orthogonally into irreducibles, and the quotient functions are precisely its one-dimensional part. In a nonlinear irreducible unitary representation $\rho$, let $j$ be the largest index for which $\rho(G_j)\ne1$. Then $2\le j\le L$ and $G_j$ acts by scalars by Schur's lemma.

The length-$j$ commutator evaluated in $\rho$ gives a nontrivial map
$$
                 F:A^j\longrightarrow\mathbb S^1
$$
which is a character separately in each variable. Here and below a character of $A$ can also be evaluated on elements of $G$. For clarity, $G_i/G_{i+1}$ is generated by left-nested commutators of length $i$ in the generators. To check this inductively, the bracket of $G_{i-1}$ with $G$ modulo $G_{i+1}$ takes values in a central subgroup. The two commutator product identities make it multiplicative in both inputs, and it kills $G_i$ in the first input and $[G,G]$ in the second. Iteration proves the assertion and multilinearity. Since the support of $\mu$ generates, some tuple of support elements has $F\ne1$.

**Lemma 5 [PROVED].** For each unit vector $v$ of $\rho$ there is a nontrivial character $\chi$ of $A$ such that for every $g$ in the support,
$$
       |1-\chi(g)|\le 8 l_{j-1}^2 \|\rho(g)v-v\|^2. \tag{6}
$$

*Proof.* Write $d(g)=\|\rho(g)v-v\|$. Among support tuples with $F\ne1$ choose one minimizing $\sum_{r=1}^j d(g_r)^2$. Freeze all arguments except one having largest displacement. Varying that argument gives a nontrivial character $\chi$. Whenever $\chi(g)\ne1$, minimality forces $d(g)$ to be at least every frozen displacement. This selection is made for the vector $v$ before averaging over the walk.

If unitaries $U,V$ satisfy $UV=zVU$, then
$$
            |1-z|\le8\max\{\|(U-I)v\|,\|(V-I)v\|\}^2.
$$
Indeed, if the maximum exceeds $1/2$ the bound is trivial. Otherwise $\|(VU-I)v\|\le1$ gives $|\langle VUv,v\rangle|\ge1/2$. Expanding $UV-VU=(U-I)(V-I)-(V-I)(U-I)$ inside the scalar product with $v$ bounds its modulus by twice the product of the displacements. Smallness is needed only to bound the denominator $|\langle VUv,v\rangle|$ away from zero.

Take $U$ to represent the first $j-1$ nested entries of the modified tuple, and $V$ the last one. The word for $U$ has length at most $l_{j-1}$ by $l_1=1$, $l_{r+1}=2l_r+2$. Displacement is subadditive under multiplication and unchanged by inversion. Thus both displacements are at most $l_{j-1}d(g)$ when $\chi(g)\ne1$, in whichever position $g$ occurs. The scalar is $\chi(g)$. This proves (6). $\square$


*Proof of Theorem 1.* A nontrivial character of order $q$ projects the walk onto a cycle of $q$ points. Write $\chi(g)=e^{2\pi i\theta_g}$ and $|\theta_g|\le1/2$. Take the inverse image of an interval of $\lfloor q/2\rfloor$ points. A step by $\theta_g$ moves at most $q|\theta_g|$ points out. Consequently
$$
 h_A\le3\mathbb E_g|\theta_g|
       \le\tfrac34\mathbb E_g|1-\chi(g)| .
$$
Apply (6) to see that $h_A\le12l_{j-1}^2\mathcal E_\rho(v)$, where $\mathcal E_\rho(v)=\frac12\mathbb E_g d(g)^2$. Summing over the nonlinear summands gives the first assertion of (1). The two orthogonal subspaces reduce the Laplacian, giving the spectral statement.

For a real function $u$ on $A$ the layer-cake formula yields
$$
 b_A(u)\ge h_A\inf_{t\in\mathbb R}\|u-t\|_1 .
$$
Indeed integrate the boundary of its level sets and use the smaller side of each cut. The integral of those smaller masses is the mean absolute deviation from a median. For $f=1_S$ with $\pi(S)\le1/2$ put $u=P_A f$. Conditional expectation contracts the boundary, and
$$
 \inf_t\|f-t\|_1=\pi(S),\qquad
 \|f-u\|_1=2\|f-u\|_2^2
$$
by computing in each fiber. Hence
$$
 b_G(f)\ge b_A(u)\ge h_A\big(\pi(S)-2\|f-u\|_2^2\big)
           \ge h_A\pi(S)-2C_L b_G(f).
$$
Lifting a quotient cut gives the opposite inequality. $\square$

## 3. Relaxation and the role of the smallest prime

*Proof of (2).* We give the weighted central-extension argument explicitly. The factor four for average Kazhdan constants is classical [3, Theorem 1.8]. Suppose $L\ge2$ and let $H=G/G_L$. Every one-dimensional representation factors through $H$. For a nonlinear irreducible $\rho$ of dimension $D$, the conjugation action on traceless matrices factors through $H$ and has no invariant vector, by centrality and Schur's lemma. For unit $v$ apply the gap of $H$ to $vv^*-I/D$ with Hilbert-Schmidt norm squared $1-1/D$. This gives
$$
 \lambda_H(1-1/D)\le
 \mathbb E_g(1-|\langle\rho(g)v,v\rangle|^2)
 \le 2\mathcal E_\rho(v).
$$
The final inequality uses $1-|a|^2\le2(1-\operatorname{Re}a)$. Also $D\ge p_*$. Indeed some commutator acts by a nonidentity scalar as in §2. The order of that scalar divides $|G|$, and it divides $D$ because the determinant of a commutator is one. Thus $\lambda_G\ge (p_*-1)\lambda_H/(2p_*)$. Iterate, using that quotient groups have no smaller prime divisor, until reaching $A$. Lifting gives the other bound.

For sharp exponential order take the dihedral group of order $2^{L+1}$ with a rotation $r$ of order $2^L$ and reflection $s$, and choose $s,rs$ with probabilities $1/2$. Its lower central terms from the second onward are $\langle r^{2^{j-1}}\rangle$ at level $j$, by inversion. The graph is a cycle of length $2^{L+1}$, the projected graph a four-cycle. Thus for $L\ge2$
$$
 \frac{t_G}{t_A}=\frac1{1-\cos(2\pi/2^{L+1})}
                \sim\frac{2}{\pi^2}4^L .
$$
This example is also [2, Example 3.1]. It gives $h_A/h_G=2^{L-1}$, leaving a gap between the bases two and four for the best general cut comparison in (1). $\square$

### A class-two counterexample for every odd prime

*Proof of (3).* We recompute the known spectral example of [4, §2] in the normalization of [2]. On triples in $\mathbb F_p^3$ use the group law
$$
 (x,y,z)(a,b,c)=(x+a,y+b,z+c+xb).
$$
The commutator coordinate $xb-ay$ shows that the center is the derived subgroup and $A=\mathbb F_p^2$. Choose with equal probability a uniform member of the $x$-axis subgroup or a uniform member of the $y$-axis subgroup. The averaging operators $P,Q$ are orthogonal projections. On the quotient, the averaging walk $(P+Q)/2$ resamples one coordinate, so $\lambda_A=1/2$.

For a direct computation on $G$, the right $x$-orbits have labels $(y,z)$ and the right $y$-orbits have labels $(x,w)$ where $w=z-xy$. The normalized indicator bases of their respective function spaces have cross Gram matrix
$$
 K_{(y,z),(x,w)}=p^{-1}1_{\{z=xy+w\}} .
$$
Let $J_m$ denote the all-ones matrix of size $m$. Two rows with different $y$ have one common incidence. Distinct rows with equal $y$ have none. Therefore
$$
 KK^*=\tfrac1p I+\tfrac1{p^2}(J_{p^2}-I_p\otimes J_p).
$$
On constants, on functions of $y$ of mean zero, and on functions of mean zero within every $y$-block, the eigenvalues are $1,0,1/p$, respectively.

Stack the two column isometries of normalized indicators into one map $M$ by horizontal concatenation. Then $MM^*=P+Q$ and $M^*M$ has identity diagonal blocks and off-diagonal blocks $K,K^*$. Its eigenvalues are one plus or minus the singular values of $K$. The nonzero spectra of these two products coincide. It follows that
$$
           \lambda_G=\tfrac12(1-1/\sqrt p).
$$
The law has mass $1/p$ at the identity. Removing that holding probability and renormalizing scales both gaps by the same factor. Thus uniform choice from the $2(p-1)$ nonidentity axis elements gives the same ratio.

For $p\ge3$, $p^{3/2}>2p-1$ (square both sides, or use $\sqrt p\ge2$ for $p\ge5$ and check $p=3$). Hence $1-1/\sqrt p<(1-1/p)^2$. This contradicts the prime-sensitive estimate in [2, Conjecture 2] and proves (3). In the notation of [2] the loopless example has $m=2(p-1)$, $k=p-1$, $\mu_*=1/m$, and $|A|=p^2$. The right side of (DC) is at most $(\log p)/5$ at class two, so this is outside the degree assumption of [2, Theorem 2.3]. $\square$


## 4. A deterministic test for all cut sizes on an abelian group

Take a tuple $z_1,\ldots,z_k$ in $A$ with equal weights. For $\chi\in\widehat A$ let $\theta_i(\chi)\in[-1/2,1/2)$ satisfy $\chi(z_i)=e^{2\pi i\theta_i(\chi)}$. Define for $x\ge0$ and $R\ge1$
$$
 \psi(x)=\min(x^2,\sqrt x),\qquad
 L_R(\chi)=\frac1k\sum_i\psi(R|\theta_i(\chi)|).
$$
The quadratic behavior controls close frequencies, while the square-root behavior makes the following integral finite.

**Lemma 6 [PROVED].** Suppose $0<a\le1$ and every nontrivial character satisfies $L_B(\chi)\ge a$. Then $h_A(m)\ge c a m^{-1/k}$ for an absolute $c>0$ simultaneously at all $m\le n/2$.

*Proof.* For $f=1_S$ with $\alpha=|S|/n\in(0,1/2]$, put probability $\nu(\chi)=|\widehat f(\chi)|^2/\alpha$ on the characters, using probability normalization in the Fourier transform. By Parseval the total is one, with each atom at most $\alpha$ and the trivial atom equal to $\alpha$. Sample $i$ uniformly and independently. For integer $T\ge2$,
$$
       \Pr_{\nu,i}(|\theta_i|\ge1/T)\le(T-1)\Phi_A(S).  \tag{7}
$$
Indeed on this event the average of $|1-e^{2\pi it\theta_i}|^2$ for $0\le t<T$ is at least one, by the geometric series and $|\sin(\pi\theta)|\ge 2|\theta|$. On the other hand the expectation for each $t$ is at most $2t\Phi_A(S)$ by Parseval and the triangle inequality for translated symmetric differences. Taking $T=\lceil 1/u\rceil$ gives a tail bound $\Phi_A(S)/u$ for $0<u\le1/2$. Integrating yields
$$
 \mathbb E_\nu L_R\le R\Phi_A(S)
                 \int_0^\infty \frac{\psi'(t)}{t}\,dt
                 =3R\Phi_A(S). \tag{8}
$$

Take $R=|S|^{1/k}$ and $D=B/R$. For bounded $D$, use $L_R\ge D^{-2}L_B$ and the nontrivial mass at least $1/2$. For large $D$ we show that at most $D^k/2$ characters have $L_R\le b a$, for an absolute $b>0$. This suffices since $\alpha=D^{-k}$.

Choose one centered representative per character and lift the phase vectors to $\mathbb R^k$ and write $|x|_{\rm av}=(\sum_i x_i^2/k)^{1/2}$. The representatives of any two distinct characters have distance at least $\sqrt a/B$ in this norm by the bound on $L_B$ for their quotient and $\psi(x)\le x^2$. Around each lift counted above put a disjoint ball of radius $\sqrt a/(3B)$, of volume at least $(2\sqrt a/(3B))^k$ by inscribing a cube. Since $\psi(x+y)\le4(\psi(x)+\psi(y))$ for nonnegative arguments, the union lies in
$$
 \left\{x:\frac1k\sum_i\psi(R|x_i|)\le u\right\},
       \qquad u=4ba+4a/(9D^2).
$$
For $u\le1$ this set has volume at most $(C\sqrt u/R)^k$. Integrate the majorant $\exp(k-\sum_i\psi(R|x_i|)/u)$, using $\int_{\mathbb R}e^{-\psi(|x|)/u}dx\le C'\sqrt u$ by splitting at one. Thus the count is at most $[C''D(\sqrt b+1/D)]^k$. Choose $b$ small and then the cutoff for large $D$ sufficiently large. This proves the claimed count and hence the lemma by (8). $\square$

The other direction of (4) holds for every tuple. Push the uniform law of $\{0,\ldots,l-1\}^k$ into $A$ by $x\mapsto\sum_i x_i z_i$, with $l=\lfloor m^{1/k}\rfloor$. Its support has size at most $m$. Translation by any generator changes the law by total variation at most $1/l$, by coupling the two boxes. Taking its density with respect to the uniform law and integrating level sets gives a nonempty cut of size at most $m$ and conductance at most $1/l\le2m^{-1/k}$.


## 5. Counting characters and the dependence on rank

**Lemma 7 [PROVED].** Under the hypotheses of Theorem 3, with high probability every nontrivial $\chi$ has $L_B(\chi)\ge c w$.

*Proof.* For order $q\ge2$, the $k$ phases are independent uniform on the centered grid modulo one of spacing $1/q$. The number of characters of exact order $q$ is at most $|A/qA|\le q^{k-s}$ by the decomposition into $d$ cyclic factors. There are $n=B^k$ characters altogether. We first work at scale $KB$ for a sufficiently large absolute $K$.

For $q>2B$, monotonicity and comparison of a decreasing sum with its integral give
$$
 \mathbb E e^{-\psi(KB|\theta_i|)}
 \le q^{-1}+\frac2{KB}\int_0^\infty e^{-\psi(x)}dx
 \le \frac{3}{5B}.
$$
Hence the probability of some such character satisfying $L_{KB}\le1/4$ is at most $(3e^{1/4}/5)^k$.

For $2\le q\le 2B$ put $r=q/(2B)$, $v=\log(e/\eta)$ and $\lambda=v r^{1/4}$. For any fixed small absolute $\xi>0$, increasing $K$ sufficiently gives
$$
 \mathbb E e^{-\lambda\psi(KB|\theta_i|)}
 \le q^{-1}\left(1+2\sum_{j\ge1}
    e^{-\sqrt{K/2}\,v r^{-1/4}\sqrt j}\right)
 \le q^{-1}(1+\xi\eta r^2).
$$
Indeed $KB/q\ge1$. The sum with exponent $-t\sqrt j$ is at most $C e^{-t/2}$ when $t\ge1$, and $v r^{-1/4}\ge v+\tfrac14\log(1/r)$ since $v\ge1$. Also
$$
 \eta r^{1/4}
 \le (s/k)r^{1/4}\big(\log q+\log(1/r)\big)
 \le C_0(s/k)\log q
$$
for an absolute $C_0$. Multiplying the exponential Markov bound by the character count, the probability of any character of order $q$ satisfying $L_{KB}\le b\eta/v$ is at most
$$
       q^{-s}\exp\{k(b\eta r^{1/4}+\xi\eta r^2)\}\le q^{-s/2}
$$
if $b,\xi$ are sufficiently small. Summing over $q\ge2$ costs $o(1)$ as $s\to\infty$.

The probability that some nontrivial character has zero phase on the whole sample is at most $\sum_{q\ge2}q^{-s}=o(1)$. Otherwise every character of order $2\le q\le2B$ has $L_{KB}\ge1/k$ from one nonzero entry. Finally $L_B\ge K^{-2}L_{KB}$. This proves Lemma 7. $\square$

Lemmas 6 and 7 prove the lower bound of (4). The upper bound and the conclusion for $G$ follow from §4 and Theorem 1. Here lifts of generators of $A$ generate $G$. Indeed, if $G=H G_2$ for the subgroup $H$ of lifts, then $G_j\subset H G_{j+1}$ by the generating commutators modulo $G_{j+1}$ in §2. Hence $G=H$.

### Sharpness and the scope of the conjecture

Let $A=\mathbb F_q^{k-s}$ for a prime $q$, with $1\le k-s$ and $s\to\infty$. Put $u=(s/k)\log q$. Here $B=qe^{-u}$, and $\eta$ is comparable to $\min(1,u)$. If $s/k<1/2$ this follows from $\log q/2\le\log(2B)\le2\log q$. Otherwise both truncated quantities are bounded below by an absolute positive constant. When $u$ is bounded below by a fixed small absolute constant the deterministic upper bound suffices.

For $u$ below that cutoff, take
$$
    t=\lceil 4ku/\log(e/u)\rceil .
$$
Choose the cutoff sufficiently small. Since $ku=s\log q\to\infty$, one has $t\le k/2$ eventually and $\log(k/t)\ge\frac12\log(e/u)$. Indeed $t/k\le 4u/\log(e/u)+1/k\le 5u$ eventually. Thus $\binom kt\ge(k/t)^t\ge e^{2ku}$. With high probability the tuple spans. Conditional on spanning, the evaluations of all linear functionals form a uniform $(k-s)$-dimensional subspace of $\mathbb F_q^k$ by invariance of the full-rank matrix law under invertible column operations. Each nonzero vector belongs to it with probability $(q^{k-s}-1)/(q^k-1)\ge q^{-s}/2$. For two noncollinear vectors the inclusion indicators have nonpositive covariance, since after the first inclusion the second has probability $(q^{k-s}-q)/(q^k-q)$. The $\binom kt$ binary vectors of weight $t$ are pairwise noncollinear. The mean count tends to infinity and its variance is at most the mean. Hence with high probability one such vector occurs. The inverse image of an interval of $\lfloor q/2\rfloor$ points under the corresponding functional has conductance at most $3t/(kq)\le C w/B$. This proves the sharpness assertion of Theorem 3.

For a direct contradiction to the assertion in [1, §8, Conjecture 2] with a positive absolute constant, take $q=2$ and $k=d+\lceil\sqrt d\rceil$. A hyperplane containing the first $d-1$ generators gives $h_A\le(k-d+1)/k\to0$, while $B^{-1}\to1/2$. The probability of failure to span is at most $2^{d-k}$. Thus even restricting to connected outcomes does not rescue the statement as printed. In the binary case $h_A=\lambda_A/2$ exactly. A character minimizing the gap gives a hyperplane of conductance $\lambda_A/2$, and the reverse bound is the indicator test. Thus a universal assertion $h_A\asymp\sqrt{\lambda_A}$ also fails on these connected examples. The binary example lies outside the stronger rank assumptions of the spectral-gap estimate [1, Theorem E] discussed alongside the conjecture. Theorem 3 gives the proposed order of magnitude for abelian groups with a fixed proportional rank margin, and quantifies the worst loss as that margin shrinks.


## 6. The cost of variation inside commutator fibers

We now prove Theorem 4. In addition to (1), we need a stronger estimate for indicators. Constants in this section may depend only on $\delta$ and the fixed bound on $L$.

With high probability the following two conditions hold for the same tuple in $A$.

* Every proper subgroup misses at least a fraction $\rho>0$ of the tuple.
* For every nontrivial character and $p=1/4$,
$$
                 \frac1k\sum_i|\theta_i|^p\ge c B^{-p}. \tag{9}
$$

To prove the first, any proper subgroup is annihilated by some nontrivial character. For order $q$, a fixed character vanishes in phase on all but at most $\rho k$ places with probability at most $\exp(kH(\rho))q^{-(1-\rho)k}$, where $H(\rho)=-\rho\log\rho-(1-\rho)\log(1-\rho)$ and $\rho<1/2$. This uses the binomial sum bound obtained by weighting subsets by Bernoulli probabilities. Multiply by $q^{(1-\delta)k}$ and choose $\rho$ so small that $\rho\le\delta/4$ and $H(\rho)\le(\delta/4)\log 2$. The sum is bounded by $\sum_{q\ge2}q^{-\delta k/2}=o(1)$.

For $q\le 2B$ this already implies (9). For $q>2B$, apply the first estimate in Lemma 7 with $\psi(x)$ replaced by $x^p$. Its integral of $\exp(-x^p)$ is finite and the same exponential Markov bound applies. This proves both conditions.

For each $2\le j\le L$ let $P_j$ average on cosets of $G_{j+1}$ and put $P_1=P_A$. Write $V_j=\|(P_j-P_{j-1})f\|_2^2$. The summands of this orthogonal layer are representations of exact depth $j$, meaning that $G_{j+1}$ acts trivially and $G_j$ nontrivially. If $V_j>0$, sample a summand with probability its squared component norm divided by $V_j$. Independently choose $j$ tuple indices uniformly with replacement. Let $X$ be the absolute centered phase of the resulting scalar commutator from §2. Then
$$
                      \mathbb E X^p\ge \rho^{j-1} c B^{-p}. \tag{10}
$$
In each of the first $j-1$ slots, the elements for which the remaining section of a nontrivial multilinear character becomes identically one form a proper subgroup. On surviving these choices use (9) in the final slot. This proof works for every lift.

**Lemma 8 [PROVED].** For every indicator $f$,
$$
               \|f-P_A f\|_2^2\le C\sqrt B\, b_G(f). \tag{11}
$$

*Proof.* Take an integer $T\ge2$ and let $m$ be uniform on $0,\ldots,T^2-1$. Write $m=aT+b$ with both digits in $[0,T-1]$. Form the product of two length-$j$ nested commutators on the same sampled indices. In the first raise entries one and two to powers $a,T$ respectively. In the second raise entry one to power $b$. All other powers are one. In every depth-$j$ summand this word acts by the original scalar to power $m$. As a word in the chosen generators and their inverses it has length at most $2l_jT$. This construction uses the same $m$ for every summand.

Take the digits independently of the indices and sampled summand. By the geometric series used in (7), the mean squared displacement of $f$ by this word is at least $V_j\Pr(X\ge T^{-2})$. Orthogonality allows us to discard the other layers. For an indicator, squared displacement equals the measure of a symmetric difference. Expand the word without cancellation. Each preceding prefix acts isometrically by translation, so translating one letter at a time gives an upper bound $4l_jT b_G(f)$ on its expectation, since each letter has a uniform index conditional on the digits, even when letters repeat. Here $l_j=3\cdot2^{j-1}-2$ as in §1. Thus
$$
            \Pr(X\ge u)\le\min(1,C_j b_G(f)u^{-1/2}/V_j),
                        \qquad 0<u\le1/2
$$
by $T=\lceil u^{-1/2}\rceil$. Integration against $p u^{p-1}$, splitting at $(C_j b_G(f)/V_j)^2$, gives $\mathbb E X^p\le C'_j (b_G(f)/V_j)^{2p}$ since $p<1/2$. If the splitting point exceeds $1/2$, the bound follows directly from $X\le1/2$. Combining with (10) yields $V_j\le C\sqrt B\, b_G(f)$. Sum the bounded number of layers. $\square$

The coarea step of §2 now yields
$$
             \frac{h_A}{1+2C\sqrt B\,h_A}\le h_G\le h_A .
$$
By (4), $h_A\asymp_\delta B^{-1}$. This proves the claimed ratio and in particular shows that cuts with conductance $O(1/B)$ differ from a union of $A$-fibers by at most $O_{\delta,L}(B^{-1/2})$ of their own size. Indeed round $P_A1_S$ to its nearest bit and use $|1_S-\operatorname{round}(P_A1_S)|\le 2|1_S-P_A1_S|$.

For completeness, $\lambda_A\ge c_\delta B^{-2}$ follows by the character energy formula $\mathbb E_i(1-\cos(2\pi\theta_i))\ge8\mathbb E_i|\theta_i|^2$ and the power-mean inequality $\mathbb E_i|\theta_i|^2\ge(\mathbb E_i|\theta_i|^{1/4})^8$ together with (9). For $B>2$ partition the phase cube $[0,1)^k$ into $\lceil B/2\rceil^k<n$ equal cubes. Two characters have phases in the same cube and their quotient has all centered distances at most $2/B$. Thus $\lambda_A\le 8\pi^2/B^2$. For smaller $B$ use $\lambda_A\le2$. For $L=1$ the projection is the identity. For $L\ge2$ apply Theorem 1 to obtain the exact gap equality once $B$ is large, and (2) to get comparability throughout. This completes Theorem 4. $\square$

## 7. Scope and attribution

* The comparison (1) is deterministic. Its spectral input is the vector-dependent choice in (6). The factor in the cut bound has exponential base four. The dihedral example forces at least base two. The optimal cut dependence is open here.
* The central-extension proof of (2) is included to delimit the part of [2, Conjecture 2] that survives. The principle behind the factor four is explicitly recorded in [3]. The Heisenberg angle and associated spectrum are known [4, Examples 2.1, 2.3 and Corollary 2.11]. Example 2.3 of [4] credits Ershov and Jaikin-Zapirain [6, §4.1] for the angle. We use that spectrum to test the proposed dependence on the least prime. Our bounds do not determine the sharp odd-order ratio.
* Theorem 3 uses the normalized one-sided flow convention. Counting both directions would change a fixed factor. It answers a restricted version of [1, §8, Conjecture 2] and exhibits the missing rank issue. The conclusion for nonabelian groups in Theorem 4 concerns bounded nilpotency class. There is no claim of a comparable lower bound for all finite groups.
* Theorem 4 uses random projected generators. Hermon and Olesker-Taylor [5, Theorem E] prove expansion for nilpotent groups when $k$ exceeds the rank of the direct sum of the lower central factors by at least a constant times $\log |G|$. Hermon, Huang and Salez [2, Theorem 2.3 and §3.1] allow arbitrary lifts of random projections under their degree condition (DC). Their Theorem 2.4 gives bounds with degree dependence outside (DC). Proposition 4.8 and §5.2 of [2] also use compression of commutator powers and path comparisons. Theorem 4 here works under a proportional excess over $d(A)$ at bounded class, including outside (DC), with an estimate for cuts. No cutoff or mixing-profile assertion follows here merely from the gap comparison. Neither the companion abelian-distance manuscript nor its asymptotic estimates are used as lemmas.

**Example separating the hypotheses [PROVED].** For odd primes $p\to\infty$ put $r=\lceil e^p\rceil$ and take $G$ to be a product of $r$ copies of the Heisenberg group in §3, with $k=4r$. Then $L=2$, $n=p^{2r}$, $d(A)=2r$ and $B=\sqrt p$. With probability tending to one the projected generators are nonzero and distinct up to sign, by the union bound $O(k^2/n)$. Thus the size of the symmetrized projected support in [2] is $8r$ with equal weights. The right side of (DC) is then $\log n/(5\max(\log\log |G|,2))=O(r\log p/p)=o(r)$. The direct sum in [5] has rank $3r$, with $k-3r=o(\log|G|)$. Theorem 4 nevertheless gives exact gap equality with high probability and a relative cut error of order at most $p^{-1/4}$.

### References

1. J. Hermon and S. Olesker-Taylor, [Geometry of random Cayley graphs of Abelian groups](https://doi.org/10.1214/22-AAP1899), *Annals of Applied Probability* 33 (2023), 3520–3562. [Author version, §8](https://arxiv.org/pdf/2102.02801#page=34).
2. J. Hermon, X. Huang and J. Salez, [Cutoff for random walks on nilpotent groups](https://arxiv.org/html/2610.35561v1), arXiv:2610.35561v1, preprint, 26 October 2026. See §3.2, Conjecture 2, and Theorem 2.3. Cited for problem statements and comparison only.
3. U. Hadad, [Kazhdan constants of group extensions](https://arxiv.org/pdf/0902.3152#page=4), Theorem 1.8 on central extensions.
4. P.-E. Caprace, M. Conder, M. Kaluba and S. Witzel, [Hyperbolic generalized triangle groups, property (T) and finite simple quotients](https://doi.org/10.1112/jlms.12668), *Journal of the London Mathematical Society* (2022).
5. J. Hermon and S. Olesker-Taylor, [Cutoff for almost all random walks on Abelian groups](https://doi.org/10.4171/JEMS/1743), *Journal of the European Mathematical Society* 28 (2026), 1913–1977. See Theorem E.
6. M. Ershov and A. Jaikin-Zapirain, *Property (T) for noncommutative universal lattices*, Inventiones Mathematicae 179 (2010), 303–347. Cited via [4, Example 2.3].
