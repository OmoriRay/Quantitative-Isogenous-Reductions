# Supersingular rational primes in all residue degrees

Local note for #22 at 53aef55. All references to the manuscript are to
[paper/main.tex](../paper/main.tex) at that revision. The estimates below
are conditional supplements to Theorem B. The discussion of Theorem A uses
the manuscript's local and height inequalities as inputs.

## Results and hypotheses

Let $E/F$ be a geometrically non-CM elliptic curve over a number field,
$d=[F:\mathbf Q]$, $j=j(E)$, and $m$ the number of geometric isogeny
classes among its conjugates. Count a rational prime once if **some**
$v\mid p$ of good reduction is supersingular. Write $\Sigma$ for this
set and $P(T)=\#\{p\in\Sigma:p\le T\}$. Constants may depend on $E,F$.
For $T\ge3$ we obtain the following bounds.

| Assumption and test | Upper bound |
|---|---|
| Artin holomorphy and GRH, Theorem B cycle test | $T^{1-1/(3m+1)}(\log T)^{-1+2/(3m+1)}$ |
| Same assumptions, exact swap witnesses only | $T^{5/8}(\log T)^{-1/4}$ |
| Dedekind GRH, swap witnesses only | $T^{2/3}(\log T)^{-1/3}$ |
| Dedekind GRH, all witnesses | $T^{3/4}(\log T)^{-1/2}$ |

Dedekind GRH means GRH for all number-field zeta functions. In the Artin
arguments it suffices to assume GRH for the kernel fields below and
holomorphy for their nontrivial irreducible Artin functions over
$\mathbf Q$. Factorization of the zeta function then gives the requisite
zero condition. We also give the all-witness proof directly under these
Artin assumptions. Independence of $m$ concerns the exponents only.

## The finite image

Take representatives $E_i$ among the conjugates, with $E_1=E$.
For each conjugate of each representative choose an isogeny to its
representative, taking identities where possible and isomorphisms
whenever the invariants agree. Fix a finite Galois extension
$K/\mathbf Q$ defining the curves, the maps and their conjugates and
containing $F$. Exclude finitely many auxiliary primes $\ell$, including
2 and divisors of all chosen degrees. Use bases of the $\ell$-torsion
and write $H=\mathrm{PGL}_2(\mathbf F_\ell)$, $H^+=\mathrm{PSL}_2(\mathbf F_\ell)$.
Apply $\sigma\in G_{\mathbf Q}$ on torsion and then the chosen isogeny
${}^\sigma E_i\to E_{\sigma i}$. The projective maps on the arrows
$i\to\sigma i$ give a continuous homomorphism with image

$$
 G=G_\ell\subset H^m\rtimes S_m .
$$

Indeed the two isogenies in a composition comparison are in the same
one-dimensional rational Hom space by non-CM. Their degree ratio is the
square of the rational multiplier, an $\ell$-unit. Thus the projective
comparison also holds on torsion. All actions use finite data.

Over $K$ this is the projectivization of the usual product. By Serre's
open image theorem for one curve and
[Lombardo, Theorem 1.1](https://arxiv.org/pdf/1501.04600) for pairwise
geometrically non-isogenous non-CM curves, the adelic image is open in
the group with common determinant. An open subgroup contains the
unrestricted special linear factors away from finitely many primes.
Consequently $N=(H^+)^m\subset G$, and $n=|G|\asymp\ell^{3m}$
since $|H|=\ell(\ell^2-1)=2|H^+|$. This is the only independence used.
In a coset of $N$ the permutation and determinant square classes are
fixed, possibly correlated. Conditional on that coset the coordinates
are independent uniform on their respective $H^+$-cosets. Holding the
other arrows fixed makes a cycle product uniform on one such coset,
by normality. Thus a bound on a mean of a nonnegative function over
$H$ loses at most a factor two for this product.

The kernel field $L_\ell/\mathbf Q$ ramifies only over a fixed finite
set $S$ and $\ell$, by good reduction on restriction to $G_K$ and
exclusion of ramification in $K$. Enlarge $S$ to cover $2,3$, all
bad primes and degree divisors in the finite data, primes of nonintegrality
of conjugate invariants, reductions to $0,1728$, and collisions between
distinct conjugate invariants. These exclusions are finite by non-CM and
the nonzero differences in $K$. We can spread out all maps over the
remaining good models. For a fixed auxiliary prime we can always charge
$S\cup\{\ell\}$ separately at cost $O(1)$.

## A smoothed character estimate

For a class function $u$ put
$\bar u=|G|^{-1}\sum_g u(g)$ and
$\lambda(u)=\sum_{\chi\in\mathrm{Irr}(G)}\chi(1)|\langle u,\chi\rangle|$,
using normalized counting measure. If $u\ge0$, $X\ge3$, and
$\ell\le X$, then under the Artin assumptions

$$
 \sum_{\substack{X<p\le2X\\p\notin S\cup\{\ell\}}} u(g_p)
 \ll \bar u\,X/\log X+
       \lambda(u)\sqrt X\,\log(2\ell)/\log X,                 \tag{1}
$$

where $g_p$ is rational arithmetic Frobenius. Inverse conventions merely
dualize the characters.

Here are the uniformity details. For a representation of dimension $b$
and lower ramification groups $I_i$ at a rational prime $r$, put
$e=|I_0|$. The local conductor exponent satisfies

$$
 a_r(\rho)=\sum_{i\ge0}\frac{|I_i|}{e}\operatorname{codim} V^{I_i}
 \le \frac{2b}{e}\sum_{i\ge0}(|I_i|-1)
 \le 2b(1+v_r(e)).
$$

The first sum is the conductor formula. Only nontrivial groups contribute.
The different formula gives the middle sum, at most $e-1+e v_r(e)$
over the maximal unramified subfield. Indeed in the derivative of an
Eisenstein polynomial at a uniformizer the nonzero terms have distinct
valuations modulo $e$, and the leading term gives this bound. Since
$e\mid n$, summing with weights $\log r$ gives $\log q(\rho)\ll b(\sum_{r\in S\cup\{\ell\}}\log r+\log n)\ll b\log(2\ell)$, including
wild inertia. The same different estimate gives
$\log |D_{L_\ell}|/n\ll\log(2\ell)$. Every subfield has at most this
log root discriminant by the tower formula.

Take a fixed smooth nonnegative function supported in $(1/2,3)$,
at least one on $[1,2]$. Apply
[Zywina, Lemma 7.1 and Sec. 2](https://arxiv.org/pdf/1508.07682)
with this weight at scale $X$. His parameter
$M(L/k)=2[L:k]|D_k|^{1/[k:\mathbf Q]}\prod_{r\text{ ramified below }L/k}r$
has logarithm $O(\log(2\ell))$ here, also for intermediate towers.
The smoothed logarithmically weighted prime-power sum has main term
$\bar u X\int f$ and error $O_f(\lambda(u)\sqrt X\log(2\ell))$
by character expansion. At ramified primes the trace convention is on
inertia invariants, equivalently averaging over inertia. This respects
nonnegativity. Alternatively their removal costs
$O(\lambda(u)(|S|+1)\log(3X))$ by counting powers. Higher powers at
unramified primes are nonnegative after recombination and can be
dropped for an upper bound. Even in absolute value their cost is
$O(\lambda(u)\sqrt X)$, by $\|u\|_\infty\le\lambda(u)$ and
$\sum_{k\ge2}\vartheta((3X)^{1/k})\ll\sqrt X$ with $2^k\le3X$.
Divide by $\log X$ to get (1).

We will also use (1) **under Dedekind GRH alone** with $\lambda(u)$
replaced by $\sum |c_i|[G:J_i]$ for any expression
$u=\sum c_i\operatorname{Ind}_{J_i}^G\theta_i$ in linear characters.
For one term put $k=L_\ell^{J_i}$, $L=L_\ell^{\ker\theta_i}$.
The extension $L/k$ is cyclic. Apply the same lemma over $k$ to its
linear character, using abelian holomorphy and GRH for $L$. The error
has the factor $[k:\mathbf Q]=[G:J_i]$. Artin induction of Euler
factors identifies the full logarithmic derivative sums, including
inertia. At an unramified $p$ a Frobenius orbit of length $a$ on
$G/J_i$ contributes only at multiples of $a$, with factor
$a\log p=\log N\mathfrak p$. The pole coefficient is one exactly
for trivial $\theta_i$, agreeing with the mean by reciprocity. The
preceding removals work with the same replacement. This argument needs
no holomorphy assertion for other constituents of a monomial character.

## First bound from the manuscript's exceptional set

Choose a prime above a witnessing $v$ and a rational Frobenius lift
$\sigma$ there. Outside the exclusions, inertia is trivial on $K$
and $\sigma^{f_v}$ fixes $F$, since the local extension at $v$
is unramified of degree $f_v$. Its action on $E[\ell]$ is that of
Frobenius at $v$. If the class cycle has length $r\mid f_v$ and
product $B$, this action is projectively $B^{f_v/r}$. The eigenvalue
ratio for supersingular Frobenius is a unit at every finite place
(equal slopes at $p$) of absolute value one at infinity, hence a root
of unity by Kronecker. It has degree at most two, so its order divides
12. Frobenius is semisimple on the rational Tate module (central in the
semisimple endomorphism algebra over the residue field), hence its
twelfth power is scalar, also on torsion.

Thus $g_p$ belongs to the conjugacy-stable set $C$ with some cycle
product killed by $R=12\operatorname{lcm}(1,\ldots,d)$.
For $\ell>R$ these products are semisimple. In each of the two torus
types there are at most $R$ possibilities up to conjugacy, since the
tori are cyclic of orders $\ell\pm1$. Each class has $O(\ell^2)$
elements by centralization by its torus. Conditioning on $N$-cosets
and summing over cycles gives $|C|/n\ll\ell^{-1}$.
By Cauchy-Schwarz and Parseval,
$\lambda(1_C)\le\sqrt{n}\sqrt{|C|/n}\ll\ell^{(3m-1)/2}$.
Equation (1) now costs

$$
 X/(\ell\log X)+\sqrt X\,\ell^{(3m-1)/2}+O(1).
$$

Take a prime $\ell\asymp (X/(\log X)^2)^{1/(3m+1)}$.
Dyadic summation gives the first row of the table, hence in particular
$P(T)\ll_\epsilon T^{1-1/(3m+1)+\epsilon}$. Throughout, a positive
power of $X$ times a fixed log power sums dyadically to the same order
at $T$, and bounded initial ranges are absorbed into the constant.

## P1. Two steps of transport

Keep the witnessing prime of $\overline{\mathbf Q}$ fixed and let
$A$ be the geometric special fiber of $E$. For supersingular $A$,
$[p]$ is purely inseparable of degree $p^2$, since its separable
degree is the number of geometric points of $A[p]$, namely one.
Thus

$$
 [p]=\iota\circ F_{A^{(p)}}\circ F_A,\qquad
 \iota:A^{(p^2)}\xrightarrow{\sim} A ,
$$

where $F_A$ denotes relative Frobenius. Indeed a purely inseparable
map of smooth curves of degree $p^2$ over a perfect field factors
through the second relative Frobenius with residual degree one, as
seen on function fields. In particular $\bar j^{p^2}=\bar j$.
Reduction of $\sigma^2 j$ is $\bar j^{p^2}$, so exclusion of
collisions gives **$\sigma^2j=j$ in characteristic zero**. This only
fixes $\mathbf Q(j)$ pointwise. The residue degree of $F$ can
exceed two.

The class of $E$ therefore has cycle length one or two. Compose the
chosen isogeny for the second arrow with the $\sigma$-conjugate of
the first, obtaining ${}^{\sigma^2}E\to E$. Since the source has
invariant $j$, choose an isomorphism $h$ to $E$. The composite
equals $[b]h$ for some nonzero integer $b$, by
$\operatorname{End}_{\overline{\mathbf Q}}E=\mathbf Z$. Its degree
is a product of chosen degrees, so $\ell\nmid b$. On reduction
$\bar h=\pm\iota$, because $p>3$ and the reduced invariant avoids
$0,1728$, giving precisely the two origin-preserving automorphisms.
On prime-to-$p$ torsion the action of $\sigma$ specializes to
relative Frobenius into the conjugate fiber, by the residue action on
coordinates. Functoriality of relative Frobenius moves the first isogeny
past the second Frobenius with a $p$-twist. Thus the two-step map on
the special fiber is $[\pm bp]$, and its projective torsion action
is trivial. In arrow notation the only necessary tests are

$$
 B^2=1\quad\text{on a fixed class},\qquad
 ab=1\quad\text{on a swapped pair}
$$

(with $a,b$ now the two projective arrows). The order of the product
is immaterial for equality to one. A swap requires even $f_v$.
A fixed isogeny class need not fix its particular invariant in one step.

For a fixed class the one-step endomorphism $U=\bar\phi F_A$ has
degree $Dp$, where $D=\deg\phi$ belongs to a fixed finite list.
Here the preceding argument in the endomorphism ring gives
$U^2=[\pm Dp]$, since $|b|=D$. The integer $Dp$ is nonsquare
as $p\nmid D$. Hence $U$ cannot be rational scalar, whose degree
would be a rational square. Subtracting the scalar-square identity
from $U^2-[\operatorname{tr}U]U+[Dp]=0$ in the rational endomorphism
algebra forces $\operatorname{tr}U=0$, then $U^2=[-Dp]$.
In particular the torsion characteristic polynomial is $x^2+Dp$.
This reasoning precedes reduction of the polynomial modulo $\ell$.
A scalar square alone in a finite matrix group would allow scalars.

## Exact tests under Artin holomorphy

For a class index or unordered pair $s$, let $G_s$ be its stabilizer.
Pull back a test on its arrow group along the natural homomorphism
from $G_s$, then induce to $G$. Explicitly,

$$
 (\operatorname{Ind}_{G_s}^G u)(g)
 =\sum_{xG_s:\,gxG_s=xG_s}u(x^{-1}gx).
$$

The cosets parameterize the orbit of $s$. Sum over one representative
per orbit. A witness contributes at least one to the resulting
nonnegative class function for its type. These indices and the number
of orbits are bounded in terms of $m$. The mean of an induced test
is its mean on the stabilizer. Pullback along any homomorphism cannot
increase $\lambda$, since each pulled-back character decomposes with
nonnegative multiplicities and unchanged total dimension. Induction
costs at most the index by the same reasoning. In particular there is
no need for the arrow projection to be onto.

On fixed indices use $1_{B^2=1}$ on $H$. The preceding torus count
with $R=2$ gives support $O(\ell^2)$, so $\lambda\ll\ell$ by
Cauchy-Schwarz on $H$. The mean on $G_s$ is $O(1/\ell)$ by the
$N$-coset argument. Equation (1) costs
$O(X/(\ell\log X)+\ell\sqrt X)$. Taking
$\ell\asymp X^{1/4}/\sqrt{\log X}$ gives the stated all-witness
order for this part.

On $W=H^2\rtimes S_2$ use zero off swaps and $\delta_1(ab)$ on
$(a,b)\tau$, where $\tau$ interchanges the factors. For every
irreducible $\rho$ of $H$, of degree $d_\rho$, extend
$\rho\boxtimes\rho$ by sending $\tau$ to plus or minus the tensor
flip. The characters $\chi_\rho^\pm$ agree off swaps and take values
$\pm\operatorname{tr}\rho(ab)$ on swaps, by expanding the tensor
trace in a basis. The regular character identity gives the test exactly as

$$
 \frac{1}{2|H|}\sum_\rho d_\rho(\chi_\rho^+-\chi_\rho^-),
 \qquad
 \lambda\le\frac{\sum_\rho d_\rho^3}{|H|}
 \le\max_\rho d_\rho\le\ell+1 .
$$

The last inequality follows from
[Adams, character tables, Sec. 6.3](https://math.umd.edu/~jda/characters/characters.pdf)
(degrees $1,\ell,\ell-1,\ell+1$ for odd $\ell$).
In each swapping $N$-coset the product hits one with probability
at most $1/|H^+|$, giving mean $O(\ell^{-3})$. Equation (1) costs
$O(X/(\ell^3\log X)+\ell\sqrt X)$.
Take $\ell\asymp X^{1/8}(\log X)^{-1/4}$ for
$O(X^{5/8}(\log X)^{-1/4})$. We can use different auxiliary primes
for the two witness sets since the permutation of the geometric classes
is independent of $\ell$.

## Line tests under Dedekind GRH

Let $\mathcal L=\mathbf P^1(\mathbf F_\ell)$, $h=\ell+1$.
For a fixed line $L$ of $B\in H$ let $r_L(B)$ be the eigenvalue
on $L$ divided by the scalar on the quotient. It is well defined
projectively and multiplicative on the line stabilizer. Use

$$
 u(B)=\sum_{L:BL=L}1_{r_L(B)=-1}.
$$

For odd $\ell$ it counts the two eigenlines of a split nontrivial
involution and vanishes otherwise. Its mean in either determinant coset
is $O(1/\ell)$. In the full group this follows also by summing over
lines, since the line stabilizer has index $h$ and the ratio is onto.
Fourier expansion of the ratio condition gives

$$
 u=\frac1{\ell-1}\sum_{\nu\in\widehat{\mathbf F_\ell^\times}}
 \overline{\nu(-1)}\operatorname{Ind}_{H_L}^{H}(\nu\circ r_L).
$$

The sum of absolute coefficients times indices is $h$. This
monomial bound survives arbitrary pullback. Indeed decompose the
coset space into orbits of the pulling group. Each orbit contributes
an induction of the transported linear character on a point stabilizer,
and the indices sum to the original size. Subsequent induction to
$G$ is transitive and costs its bounded index.

For each rational prime with a fixed witness, choose one witness and
its degree $D$ once. By P1 it contributes two whenever $-Dp$ is
a square modulo $\ell$ and $\ell\nmid 2Dp$. Put
$Z=X^{1/4}/\sqrt{\log X}$. Uniformly for $X<p\le2X$, a positive
proportion of the primes in $[Z,2Z]$ qualify. Indeed the quadratic
field $\mathbf Q(\sqrt{-Dp})$ has discriminant $O(X)$. Lemma 7.1
for its nontrivial quadratic character with a fixed smooth nonzero
nonnegative weight supported inside $(1,2)$ gives error
$O(\sqrt Z\log(2X))=o(Z)$. The trivial sum has main term
$Z\int f$, and powers and ramified terms cost
$O(\sqrt Z+\log(2X)\log(2Z))$ even allowing all prime divisors of
the discriminant. Half the sum of trivial and quadratic weights
therefore supplies $\gg Z/\log Z$ split primes, compared with
$O(Z/\log Z)$ primes in total. Omit the fixed auxiliary exceptions.
Averaging (1) for the induced tests now bounds the fixed count by
$O(X/(Z\log X)+Z\sqrt X)$. The averaging is over primes for each
witness, so it assumes no independence between splitting conditions.

For swaps let $W$ act on $\mathcal L^2$ by
$(a,b)\tau(L,M)=(aM,bL)$. On the stabilizer $J$ of a base pair
take the product $r$ of the two arrow ratios, including for swaps.
For precision, choose bases on each line and quotient, and take for
each arrow its line multiplier divided by its quotient multiplier in
those bases. Scalars cancel, basis changes cancel in the product,
and composition permutes the factors, making $r:J\to\mathbf F_\ell^\times$
a homomorphism. Write $\epsilon$ for permutation sign.
Use zero on nonswaps and on swaps use

$$
 v((a,b)\tau)=\frac1h
 \#\{(L,M):aM=L,\ bL=M,\ r=1\}
 =\frac1h\sum_{L:abL=L}1_{r_L(ab)=1}.
$$

Indeed $M=bL$ is forced. The values are **one for identity product,
$1/(\ell+1)$ for a nontrivial unipotent product, and zero otherwise**.
Equal eigenvalues give exactly those two cases projectively. Thus this
is a majorant. There are $(\ell+1)(\ell-1)$ nontrivial unipotents,
by their unique fixed line and its translation subgroup. The mean in
a swapping coset is at most $(1+(\ell^2-1)/h)/|H^+|=O(\ell^{-2})$.
By Fourier expansion and the swap indicator $(1-\epsilon)/2$,

$$
 v=\frac{1}{2h(\ell-1)}
 \sum_\nu\left(\operatorname{Ind}_J^W(\nu\circ r)
 -\operatorname{Ind}_J^W(\epsilon|_J\cdot(\nu\circ r))\right).
$$

The index is $h^2$, so the monomial cost is $h$. Pull back and
induce as above. Choosing $\ell\asymp X^{1/6}(\log X)^{-1/3}$
in $X/(\ell^2\log X)+\ell\sqrt X$ proves the Dedekind swap row.
Dyadic summation and addition of the fixed bound finish the proof.

## Weighted sums and the two high ranks

Write $P(t)\ll t^\alpha(\log t)^{-\beta}$ with $1/2<\alpha<1$
and $\beta$ fixed. For $U\ge3$, partial summation (or geometric
summation in dyadic intervals) gives, for fixed real $a,s$,

$$
 \sum_{\substack{p>U\\p\in\Sigma}}\frac{(\log p)^a}{p^s}
 \ll U^{\alpha-s}(\log U)^{a-\beta}\quad(s>\alpha).
$$

For $s<\alpha$ the same right side bounds the sum up to $U$.
The implied constants need not be uniform as $s$ approaches $\alpha$.
At $s=\alpha$ one sums $k^{a-\beta}$ over dyadic indices $k$,
so the tail converges for $a<\beta-1$ and is then
$O((\log U)^{1+a-\beta})$. In particular with
$(\alpha,\beta)=(3/4,1/2)$ the tails for $1/p$ and
$\log p/(p-1)$ are respectively
$O(U^{-1/4}/\sqrt{\log U})$ and $O(U^{-1/4}\sqrt{\log U})$.
The analogous log-weighted swap tails have orders
$U^{-3/8}(\log U)^{3/4}$ under Artin and
$U^{-1/3}(\log U)^{2/3}$ under Dedekind GRH. Each assertion is an
upper bound. The first row of the table alone allows
$\alpha=1-1/(3m+1),\ \beta=1-2/(3m+1)$.

In the non-isogenous branch of A let $Y<N\le2Y$ be the sampled
squarefree degrees, $L=\log Y$, and $M=|\Omega|$ the number of
active good places outside the fixed exceptions before deletions.
At level $s=n+1$ the short maps have degree at most $2Y$.
The quantity $R_i$ counts retained maps at levels where the short
span has rank $i$, with weight $\log q_v=f_v\log p$.
Both ranks three and four require supersingularity, since ordinary
geometric Hom has rank at most two. Here $e_v=1$. Theorem C(i)
and the ball count in the manuscript bound the numbers respectively
by $O(Y^{3/2}p^{-s/2})$ and $O(Y^2p^{-s})$. Nonempty such levels
require respectively $p^s\le64Y^3$ and $p^s\le16Y^2$, by bounding
each minimum by $\sqrt{2Y}$. Sum the geometric series and use
$\sum_{v\mid p} f_v\le d$. Thus

$$
 R_4\ll Y^2\sum_{\substack{p\le16Y^2\\p\in\Sigma}}
 \frac{\log p}{p-1}\ll Y^2 .
$$

The majorant from primes $p>U$ is $O(Y^2U^{-1/4}\sqrt{\log U})$.
Extending the numerical sum to infinity adds $O(Y^{3/2}\sqrt L)$
after multiplication by $Y^2$. This supplies no asymptotic for $R_4$
and gives no saving on its small-prime contribution.

For rank three split at $U$ and bound the large primes using the
actual number of places and eventual monotonicity. For $M\ge1$,

$$
 R_3\ll Y^{3/2}\left(U^{\alpha-1/2}(\log U)^{1-\beta}
                 +M\log U/\sqrt U\right).
$$

Here $(\sqrt p-1)^{-1}\ll p^{-1/2}$. Choose
$U\asymp\max(3,M^{1/\alpha}(\log(3M))^{\beta/\alpha})$.
The factor after $Y^{3/2}$ becomes
$M^{1-1/(2\alpha)}(\log(3M))^{1-\beta/(2\alpha)}$.
In particular

$$
 R_3\ll Y^{3/2}M^{1/3}(\log(3M))^{2/3}
 \ll Y^{11/6}L^{2/3}\qquad(1\le M\le Y).
$$

For $M=0$ both counts vanish. For a subset supported only on swap
witnesses the exponents on $M,\log(3M)$ become $1/5,4/5$ or
$1/4,3/4$, respectively. The full estimate cannot assume every
witness is a swap.

## What remains in A

The lower mass after deletions is $\gg Y^2L$ when $M\le\eta Y$
for sufficiently small fixed $\eta$. The improved estimates make
the relative high-rank costs $O(1/L)$ and $O(Y^{-1/6}L^{-1/3})$.
The following losses in the manuscript are independent of that saving.

* Sampling avoids all supersingular rational primes and a fixed set.
  The Euler product for the density is positive already from Theorem B.
  One needs a lower bound for it, a truncation of the squarefree and
  forbidden-prime tails and a fixed cap $\psi(N)\le KY$ using the
  first moment. Here $K$ denotes a numerical cap. The rank-one
  deletion can still remove one degree per active place.
* Fixed places can cost $O(Y^2)$ at early levels and require deletions
  at late levels. Bad places and the height identity have $O(Y^2)$
  total errors. Replacing $D(N)$ by $\log N$ costs
  $O(Y^2\log L)$ in that identity.
* In rank two let $A_v$ be the least positive degree on the initial
  plateau. For $p\mid A_v$ the ranges cut at $Y/L^2$ cost
  $O(Y^2)$ and $O(Y^2\log L)$. For $p\nmid A_v$, separating
  $\psi(A_v)/A_v$ at $B>1$ gives $O(BMYL+Y^2L/B)$ by the
  single-degree height budget and second moment, with $O(MY)$ for
  the subsequent levels. These include ordinary places. Choose $B$
  large before taking $\eta$ small.
* The individual modular-polynomial height budget still yields only
  $\log q_v\ll Y\log Y$ for all active places. Thus $M\gg Y$ and
  $Y=\log x/(C_0\log\log x)$ still give the order
  $\log x/\log\log x$. A better upper bound on supersingularity
  alone does not change that scale.

### Archimedean counting and a route toward constants

At lines 773-847 the qualitative
[Clozel-Oh-Ullmo, Corollary 1.8(1)](https://bpb-us-w2.wpmucdn.com/campuspress.yale.edu/dist/5/5177/files/2025/11/hecke.pdf)
applies in dimension two. Part (2) states its rate for $n\ge3$,
with a Ramanujan qualification for extending that rate to $n=2$.
One can bypass a rate for individual degrees here. The following
argument replaces both the exceptional-plane estimate and the
equidistribution step for the aggregate inequality.

Fix an embedding, $j(\tau)=y,\ j(\tau')=z$ in that embedding.
The curves are geometrically non-isogenous and $z\ne0,1728$.
Choose a small disk of radius $r_0<1$ around $z$ with an inverse
branch at $\tau'$ on a neighborhood of its closure. For
$|j(\tau_i)-z|\le r\le r_0$ translate the Hermite representative
on the left by $\mathrm{SL}_2(\mathbf Z)$ into this branch. Write
its rows as $(a,b),(c,d')$. Then

$$
 |c\tau+d'|\asymp\sqrt Y,\qquad
 |a\tau+b-\tau'(c\tau+d')|\le C r\sqrt Y.
$$

These follow from the imaginary part formula and the derivative
bound on the branch. Chosen matrices count occurrences injectively,
since equality implies the same determinant and the same left coset,
hence the same Hermite representative. Repeated quotient invariants
are allowed. There are $O(Y)$ bottom rows. For each, the top row
is a point of the fixed planar lattice $\mathbf Z\tau+\mathbf Z$
in a translated disk, giving $O((1+r\sqrt Y)^2)$ choices by packing.
Dropping the determinant restriction in this upper bound gives

$$
 \#\text{occurrences within }r\ll Y+r^2Y^2 .
$$


At $r=Y^{-12}$ one needs a smaller bound. Fix an arbitrary separation
$H_0\ge1$. For large $Y$ each bottom row admits at most one top
row by the lattice spacing. Two distinct such bottom rows at Euclidean
distance $\le H_0$ give an integral difference matrix $g\ne0$ of
norm $\ll H_0+1$, by subtracting the two displayed inequalities
and inverting $(a,b)\mapsto a\tau+b$. Its residual
$|a\tau+b-\tau'(c\tau+d')|$ is $\le2CY^{-23/2}$.
The minimum residual on this finite nonzero list is positive.
Indeed zero with zero bottom forces zero top, and otherwise the
imaginary part formula gives positive determinant and an isogeny.
Hence the bottom rows are $H_0$-separated for sufficiently large
$Y$, giving $O((1+\sqrt Y/H_0)^2)$ with a constant independent
of $H_0$. Taking $H_0$ large first proves $o(Y)$ exceptional
degrees. For a prescribed deletion fraction this needs only a finite
list and certified positive lower bounds for its residuals.

Delete these degrees at all embeddings. In the disk the positive
singularity is at most $O(1)+\log(r_0/|j(\tau_i)-z|)$ by compactness
and nonvanishing of the modular discriminant. Integrating the count
against $dr/r$ from $Y^{-12}$ to $r_0$ costs
$O(Y\log Y+Y^2)$. Outside the disk the summand is bounded above
on compacta and is $-6\log\operatorname{Im}\tau_i+O(1)$ at the
cusp in standard representatives. There are $O(Y^2)$ occurrences.
This proves the one-sided $O(Y^2)$ bound for the archimedean sum
over **any** remaining subset.

### Remaining quantitative inputs

For a numerical version one would still need to track at least the
following data.

1. Construct the conjugate classes, isogenies, fields, and exclusions.
   Supply an open-image threshold (including the one-curve case),
   constants for conductors, explicit formula and prime intervals, or
   for the unconditional route the actual constants and range in
   [Thorner-Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823).
   An upper bound can absorb the possible exceptional-zero term as in
   B. Convert these data to a numerical reciprocal tail, density and
   sample threshold, including the finite Chinese remainder modulus.
2. Bound the inverse branch, lattice packing, finite separation list,
   discriminant product and cusp estimates at every embedding.
   At each fixed finite place quantify escape of the first minimum.
   For a chosen short cutoff there are only finitely many special-fiber
   maps to consider. Each eventually fails to lift by rigidity,
   formal existence and geometric non-isogeny. A numerical proof needs
   certified bounds or verified finite lifting tests, including
   ramification and degrees divisible by the residue characteristic.
3. Track the lattice constants, CM height and root counts in C(ii),
   modular-polynomial height constants, exceptional bad-place degrees,
   prime sums and both moment bounds. Propagate them through the
   deletion fractions, mass, $B,\eta,C_0$, the semistable extension,
   changes of curves and descent, including the finite discarded
   places. The separate CM and geometrically isogenous cases of A
   also require their own thresholds.

These steps have not been made numerical here. No effective threshold,
formal equivalence with Lean, or priority claim is asserted.

## Comparison and checks

* [Elkies, Theorem B (1991)](https://www.numdam.org/article/AST_1991__198-199-200__127_0.pdf)
  states an unconditional $O(x^{3/4})$ for non-CM curves over
  $\mathbf Q$ and defers analytic details. Its scope differs from
  rational support for an arbitrary base field.
* [Zywina, Theorem 1.2 and Sec. 4](https://arxiv.org/pdf/1508.07682)
  gives $O_E(x^{3/4}/\sqrt{\log x})$ for trace zero over
  $\mathbf Q$ under GRH, equivalent there to supersingularity away
  from small primes. The splitting and line argument above uses the
  transported polynomial and separately treats class swaps.
  [Bellaiche](https://arxiv.org/abs/1308.1022) develops the Littlewood
  complexity approach to Chebotarev underlying the character cost.
* [Hui, Theorem 1.2](https://arxiv.org/pdf/2504.08088) counts primes
  of **norm** at most $x$ for non-CM abelian varieties and K3 surfaces.
  With monodromy dimension $g$, the GRH exponent is
  $1-1/(2g)+\epsilon$, with numerator replaced by rank minus one
  in the connected version. For a non-CM elliptic curve $g=4$,
  rank two, giving $7/8+\epsilon$. The reciprocal sum there uses
  $1/q_v$. A witness of degree $f$ here can have norm as large
  as $T^f$, and is charged $1/p$. Likewise
  [Wang](https://arxiv.org/abs/2402.12218) treats norm counts for
  absolutely simple abelian surfaces in specified endomorphism cases.
  Restriction of scalars need not be supersingular when only one
  reduction factor is.
* [David-Fu-Wang](https://arxiv.org/abs/2612.09208) concerns lower
  bounds for places of geometrically isogenous reduction, the target
  of A. Its count by norm is distinct from the auxiliary upper bound
  on rational support used for sampling here.

Run `python -B -X utf8 scripts/check_artin.py` from the repository root
with Python 3.10 or later. The [stdlib script](../scripts/check_artin.py)
enumerates projective elements for $\ell=3,5,7,11,13$ and all ordered
pairs for $3,5,7$. It compares arrow ratios with matrix multiplication,
checks each determinant coset separately and tests the flip formula
using the character table of $H\simeq S_4$ at $\ell=3$. It also
checks abstract residue orbits, nonsquare degrees, pair induction,
prime-power traces of signed permutations and exact exponent balances.
For every sampled arrow and line, the script independently compares the
ratio with the diagonal ratio in adapted bases at both endpoints.
It checks exact orbit sizes and, for each admissible sampled pair $(p,D)$,
counts all traces visited in the Hasse interval and requires a scalar
square exactly at trace zero.
Sixteen deliberately altered formulas or assumptions must each fail
their designated check. These are finite consistency tests. They do
not verify the geometric or analytic theorems or their hypotheses.
