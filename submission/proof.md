---
title: "A fixed-label phase bound for odd Clifford stabilizers of cyclic SICs"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-90950"
---

# The result

Assume a cyclic Weyl–Heisenberg SIC fiducial in dimension $d$, as in [PC-90950](https://openrsi.foundation/openrsi-physics/commons/p/PC-090950/). Write $q\ge5$ for the largest prime divisor of $d$, $Q$ for the full power of $q$ in $d$, and $A=d/Q$. Put
$$
                    c=\begin{cases}3&3\mid A,\\1&3\nmid A.\end{cases}
$$

**Theorem.** Every odd-order subgroup of the projective unitary Clifford stabilizer of the fiducial ray is cyclic, of order dividing $(q-1)/2$ or $(q+1)/2$, in either range
$$
 \begin{array}{ll}
 \text{(i)}& A\ge1024,\qquad A/Q\le 12c/5,\\
 \text{(ii)}& 3\mid A,\qquad 6\le A\le 6Q-5 .
 \end{array}                                                         \tag{1}
$$
Also, for every fixed $\delta>0$ the conclusion holds for all sufficiently large $A$ with $A/Q\le c(\pi^2/4-\delta)$. The dimensions can be even and the number of prime factors is unrestricted.

In particular, when $3\mid A$ the explicit ratio in (i) is $7.2$, with asymptotic sufficient ratios approaching $3\pi^2/4$. The extra factor of three comes from the size of the fixed-label group. Wang's factor-three result [1] reaches $3$ for odd dimensions under its stated hypotheses. Wang's all-frequency calculation [2] already gives $\pi^2/4$ for odd cofactors prime to three, with stronger bounds in later work [3] on more restricted cofactors. Our $c=1$ asymptotic result extends the range of parities. Our proof uses the cosine method of [1,2] and a small-parameter support test related to [4]. The phase estimate uses a commutator formula valid with arbitrary displacement phases, including at even moduli and when the fixed-label group has order three. These claims leave unrestricted cyclicity open.

**Examples beyond those ranges.** The odd dimension $260715=1365\cdot191$ and the even dimension $266340=1380\cdot193$ have $3\mid A$ and $7<A/Q<7.2$. Each has five distinct prime factors. They lie beyond the ratio in [1], are divisible by three and so outside the scope of [2,3], and lie outside the three-factor theorem in [4] and the two-factor theorem in [6]. For example the fixed-subgroup rank inequality of [4] for a hypothetical order-three action on the whole cofactor with $K=3$ would only require rank at least $(AQ+1)/(A/3+Q)$, which is below $A/3$ in both examples. The largest of the three eigenspaces always has rank at least $A/3$. This particular rank test alone therefore cannot exclude all three eigenspaces.

There are also infinitely many such ratios with four distinct prime factors. Take $A=15\cdot 2^m$, $Q=7^n$ or $A=21\cdot5^m$, $Q=11^n$. For either choice, write $A=Bp^m$ and $Q=q^n$. The fractional parts of $\log_q B+m\log_q p$ are dense since $\log_q p$ is irrational. Thus $n$ can be chosen for infinitely many positive $m$ to obtain $7<A/Q<7.2$. For completeness, the pigeonhole principle supplies positive multiples of the irrational step arbitrarily close to an integer, with nonzero signed error. Iteration of such a multiple up to the reciprocal of the absolute error gives a mesh of at most that error on the circle, starting at any tail of the sequence. These are statements about applicability, with no assertion that SICs exist in the indicated dimensions.

# Exact support from the fiducial

Let $D_v$, $v\in(\mathbb Z/d)^2$, denote the cyclic shift and clock products, up to phases, with $D_0=I$. Use the convention
$$
 D_vD_w=e_d([v,w])D_wD_v,\qquad e_d(t)=\exp(2\pi i t/d)
$$
with the standard nondegenerate alternating form in the corresponding sign convention. These unitaries are an orthogonal matrix basis of squared Hilbert–Schmidt norm $d$.

A projective Clifford unitary acts on labels by some $F\in\mathrm{SL}_2(\mathbb Z/d)$, since it preserves products modulo scalars and the commutator pairing. For a stabilizer choose the lift $U$ with $U\psi=\psi$. If $Fw=w$ then $U D_w U^\dagger=D_w$ exactly, since the fiducial expectation is nonzero. Consequently the label action on this stabilizer is faithful. Indeed, a lift fixing all labels commutes with a matrix basis.

For coprime factors $d=CD$ use the Chinese remainder decomposition. The label subgroups supported on either factor commute, and the basis $|x\rangle\mapsto |x\bmod C\rangle\otimes |x\bmod D\rangle$ gives the local shift and clock products, with the clock labels rescaled by units. The alternating form on the $C$ labels has a possible unit multiplier. If the action on $D$ is trivial, $U$ commutes with every displacement there, so $U=V\otimes I_D$. The reduced state $\rho$ on $C$ is supported on the eigenvalue-one space of $V$ and has
$$
                |\operatorname{Tr}(\rho D_v)|=(d+1)^{-1/2}\quad(v\ne0).
$$
Here and below $D_v$ on $C$ uses local labels, and $F$ denotes the corresponding local matrix.

Write $K=|\ker(F-I)|$, $\tau=\operatorname{Tr} V$. The expansion of $V$ in the local displacement basis is supported on $\operatorname{im}(F-I)$, and
$$
        |\operatorname{Tr}(D_v^\dagger V)|=\sqrt K
        \qquad(v\in\operatorname{im}(F-I)).                              \tag{2}
$$
In fact any coefficient outside the annihilator of the fixed labels vanishes by conjugation. This annihilator is the stated image by symplecticity and counting (or character orthogonality). For any local label $w$ put
$$
                 E_w=V D_w V^\dagger D_w^\dagger .
$$
It is a displacement of label $(F-I)w$ up to phase and $E_w^\dagger V=D_w V D_w^\dagger$. Thus all coefficients on the image have modulus $|\tau|$, and Parseval gives (2). In particular
$$
 1=|\operatorname{Tr}(\rho V)|\le \frac{\sqrt K}{C}
          +\frac{C}{\sqrt K\sqrt{d+1}} .                                 \tag{3}
$$
For a nonidentity local action of odd order, $K\le C^2/3$. Otherwise the image of $F-I$ would have order two. In that case $F$ acts trivially on the image, so $(F-I)^2=0$ and $2(F-I)=0$, forcing $F^2=I$.

# A real-part test

Put $W=(V+V^\dagger)/2$. Write $\tau=\sqrt K e^{i\phi}$. In the following formula take $D_{-w}=D_w^\dagger$ when computing $E_{-w}$, which does not depend on this phase. With $t=[Fw,w]$ one has
$$
 E_{-w}=e_C(-t)E_w^\dagger,\qquad
 \operatorname{Tr}(E_w^\dagger W)
          =\tfrac12(\tau+e_C(t)\overline\tau).
$$
Indeed the first identity follows by commuting $V D_w^\dagger V^\dagger$ through $D_w$. Then $\operatorname{Tr}(E_{-w}^\dagger V)=\tau$ gives the second by conjugation. Averaging the absolute value over $w$ counts each image label $K$ times. The support of $W$ is contained in the same image. From $\operatorname{Tr}(\rho W)=1$ we obtain
$$
 1\le\frac{\sqrt K}{C}+\frac{C}{\sqrt K\sqrt{d+1}}\,H,\quad
 H=\frac{1}{C^2}\sum_w
       \left|\cos\left(\phi-\pi[Fw,w]/C\right)\right|.                    \tag{4}
$$
Here division by two in the residue ring is unnecessary.

Suppose $K$ is odd. Then $F+I$ is invertible. Modulo each odd prime dividing $C$, an eigenvalue $-1$ would contradict odd order. At two, $F+I$ reduces to $F-I$, which must be invertible modulo two or the kernel on the full module would contain two-torsion.

The polar form of $w\mapsto [Fw,w]$ is $(w,z)\mapsto[(F-F^{-1})w,z]$. For $j\ge1$ the normalized quadratic sum satisfies
$$
 \left|\frac1{C^2}\sum_w e_C(j[Fw,w])\right|
     \le\frac{\sqrt K\,\gcd(j,C)}{C}.                                   \tag{5}
$$
Indeed square the modulus and sum first over the base point at fixed difference $z$. Only $z$ in $\ker(j(F-F^{-1}))$ can contribute. Since $F-F^{-1}=F^{-1}(F-I)(F+I)$, the unscaled kernel has size $K$. Multiplication by $j$ has kernel size $\gcd(j,C)^2$, so the scaled kernel has size at most their product. This proof also covers degenerate polar forms and nonunit frequencies.

The absolutely convergent cosine series of $|\cos x|$ has mean $2/\pi$ and coefficients of magnitudes $4/(\pi(4j^2-1))$ at $2j$, by integrating against $\cos(2jx)$ on a period. Therefore
$$
 H\le\frac2\pi+\frac{4\sqrt K}{\pi C}
       \left(\frac{1+\log C}{3}+\frac14\right).                          \tag{6}
$$
In the sum of $\gcd(j,C)/(4j^2-1)$ use $1/(3j)$ for $j\le C$, and for the remaining terms use $C\sum_{j>C}1/(4j^2-1)=C/(4C+2)$.

# Projection to the largest prime

Let $G$ be an odd-order stabilizer subgroup. First $q$ does not divide its order in our ranges. Otherwise take an element of order $q$. It is trivial on the $A$ labels, since for primes $p<q$ the order of $\mathrm{SL}_2(\mathbb F_p)$ is $p(p^2-1)$, prime to $q$ ($q\ge5$), and the kernel of reduction modulo $p$ on a $p$-power is a $p$-group by the successive congruence layers.

Apply (3) with $C=Q=q^e$. For $e=1$ a nontrivial matrix of order $q$ is unipotent with $K=q$. For $e\ge2$ the reduction must be the identity. Indeed if it were a nonidentity unipotent, $N=F-I$ would have $N^2=0$ modulo $q$ and $N\ne0$ modulo $q$. In the binomial expansion $(I+N)^q$ all terms beyond $I+qN$ vanish modulo $q^2$, including $N^q$ since $q\ge5$. This is impossible. Further, $F\equiv I\bmod q^{e-1}$, since for $F=I+q^j M$ with $j\ge1$ and $M\not\equiv0\bmod q$ we have $F^q\equiv I+q^{j+1}M\bmod q^{j+2}$. Hence $Q^2/q^2\le K\le Q^2/q$ for $e\ge2$. In all cases the right side of (3) is at most $1/\sqrt q+1/\sqrt A<1$, using $A\ge6$.

Now project $G$ to $\mathrm{SL}_2(\mathbb F_q)$. A nontrivial kernel would contain an element of odd prime order $r\ne q$, acting trivially on all $Q$ labels by the congruence layers. Apply (2)–(6) with $C=A$. We have the alternatives
$$
   K=c\quad\text{or}\quad
   \begin{cases}K\ge9&3\mid A,\\ K\ge4&3\nmid A.\end{cases}             \tag{7}
$$
To see this, the kernel size is the product of its prime-power local sizes. At a factor $p^j$ with $p\ne r$, the matrix is either identity, contributing $p^{2j}$, or has order $r$ modulo $p$. In the latter case it is semisimple with determinant one and no eigenvalue one, contributing one. At $p=r$ the reduction is unipotent and the local size is divisible by $p$. In particular at $p=3$ a nontrivial reduction can have only order three, since $|\mathrm{SL}_2(\mathbb F_3)|=24$, and the identity reduction contributes at least nine fixed labels. Thus $K=3$ requires $r=3$.

For $K>c$ put $x=\sqrt K$. By (3) we would need
$$
             1\le x/A+\sqrt{A/Q}/x,\qquad x\le A/\sqrt3.                 \tag{8}
$$
By convexity in $x$ it suffices to test the two endpoints. At the right endpoint the bound is at most $1/\sqrt3+\sqrt{3/30}<1$. At the left endpoint $x=2$ for $c=1$ or $x=3$ for $c=3$, (i) gives respectively $2/1024+\sqrt{12/5}/2<1$ or $3/1024+\sqrt{36/5}/3<1$. These strict inequalities still hold for sufficiently large $A$ with the asymptotic ratios in the theorem. In (ii) we only need $x=3$. If $A\ge18$ use $3/18+\sqrt6/3<1$. For $6\le A\le18$ the bound $3/A+\sqrt{A/5}/3$ is convex in $\log A$ and is below one at both endpoints.

For $K=c$, (4) and (6) in (i) give a contradiction. Indeed the right side of (4) is less than
$$
 \frac7{4\cdot1024}+
 \frac{31}{20}\left(\frac{100}{157}
 +\frac{200}{157}\frac7{4\cdot1024}\left(\frac83+\frac14\right)\right)<1 .
$$
Here $\pi>3.14$, $\sqrt3<7/4$, $\sqrt{12/5}<31/20$, $\log1024<7$ and the logarithmic error in (6) decreases with $A$. The asymptotic assertion follows as well, since the upper limit of the right side of (4) is at most $(2/\pi)\sqrt{\pi^2/4-\delta}<1$ for $0<\delta<\pi^2/4$.

For $K=3$ in (ii), $V^3=I$ since the lift fixes the vector. Its eigenvalue-one projector $P=(I+V+V^\dagger)/3$ has rank $M\le (A+2\sqrt3)/3$, hence $M\le A/3+1$ by integrality. All displacement coefficients of $P$ lie on the same image of size $A^2/3$. Expanding $\operatorname{Tr}(\rho P)=1$ and applying Cauchy to the nonidentity terms gives
$$
 (A-M)^2\le \frac{A^2/3-1}{AQ+1}(AM-M^2).
$$
Here Parseval gives the squared coefficient sum $AM$ before removing the identity term $M^2$. Thus $AQ+1\le M(Q+A/3)$. Writing $n=A/3$ yields
$$
 (2n-1)Q\le n^2+n-1.
$$
This contradicts $6Q\ge3n+5$, since $(2n-1)(3n+5)-6(n^2+n-1)=n+1$. This proves injectivity in (ii) as well.

Finally, any odd subgroup of $\mathrm{SL}_2(\mathbb F_q)$ of order $s>1$ prime to $q$ acts faithfully on the projective line over the algebraic closure. Every nonidentity element is semisimple and nonscalar, hence fixes exactly two points. If the orbits of points with nontrivial stabilizer have stabilizer sizes $s_i$, counting fixed-point pairs gives $\sum_i(1-1/s_i)=2-2/s$. Each term is at least $2/3$, so there are exactly two terms and both $s_i=s$. Thus the subgroup is diagonal in a common eigenbasis and cyclic. Eigenvalues of a generator belong to $\mathbb F_q^\times$ or to the norm-one subgroup in $\mathbb F_{q^2}^\times$ by determinant one and Frobenius conjugacy. Odd order gives the claimed divisibility. This concludes the proof.

# Relation to other work

The support and projection methods were developed by Wang [1,2,4,5]. The all-frequency estimate here uses the polar form directly on the original labels. It requires no simultaneous centering of local lifts and does not discard nonunit frequencies. The fixed-label factor in (5) costs only a vanishing error for $K=3$, while (4) retains the full gain $1/\sqrt3$. The earlier submission [6] studies two prime-power factors and complementary obstructions for more factors. The present theorem does not assume those results or resolve the cases outside the stated ranges.

1. X. Wang, [A factor-three non-dominant interval for odd Clifford stabilizers of WH SIC fiducials](https://github.com/vexpaer/justsomepaper/blob/347fe98b3621b2019abcb1309ab85ae22f46ee4a/papers/wh29-order15-fusion-frames/factor-three-nondominant-cyclicity/paper.tex).
2. X. Wang, [Exact divisor sums replace finite-degree majorants in the non-dominant WH SIC stabilizer obstruction](https://github.com/vexpaer/justsomepaper/blob/347fe98b3621b2019abcb1309ab85ae22f46ee4a/papers/wh29-order15-fusion-frames/exact-divisor-cosine-obstruction/paper.tex).
3. X. Wang, [Extended smooth multi-coset quadratic Weyl duals for odd Clifford stabilizers](https://github.com/vexpaer/justsomepaper/blob/347fe98b3621b2019abcb1309ab85ae22f46ee4a/papers/wh29-order15-fusion-frames/extended-smooth-orbit-duals/paper.tex).
4. X. Wang, [Fixed-Weyl-subgroup twirling](https://github.com/vexpaer/justsomepaper/blob/347fe98b3621b2019abcb1309ab85ae22f46ee4a/papers/wh29-order15-fusion-frames/fixed-weyl-twirl/paper.tex).
5. X. Wang, [Odd-order Clifford stabilizers of cyclic Weyl–Heisenberg SIC fiducials](https://github.com/vexpaer/justsomepaper/blob/347fe98b3621b2019abcb1309ab85ae22f46ee4a/papers/wh29-order15-fusion-frames/odd-order-stabilizers/paper.tex).
6. Q. Qian, [Physics Commons submission 9161](https://github.com/OpenRSI-Foundation/physics-commons/issues/9161), [fixed manuscript](https://github.com/QingyunQian/OpenProblemHunter/blob/d5b0aed7b7b68fcb0a50059840e6221183162c60/problems/PC-90950-sic-odd-order-cyclicity/proof.md).

