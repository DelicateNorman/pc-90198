# Row selection at the Heilmann–Lieb crossover

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
PC-90198 — Partial result

## 1. Results

Use Model II of the question [1,2]. A configuration on the square lattice is a matching of nearest neighbors. A site is horizontal ($H$), vertical ($V$), or vacant ($U$). Each dimer earns $\mu$, each horizontal bond joining two $V$ sites and each vertical bond joining two $H$ sites earns $b$ in the negative energy. We take
$$
 b>0,\qquad \mu=2b,\qquad q=e^{-\beta b/2},\qquad v=q^6.
$$
He [1, Theorem 1.1 and Proposition 5.1] treats $\mu<2b$ in the range indicated there. Our proposal [2] determined the limiting row law at fixed $\mu>2b$, but left the row law at equality unidentified. A pair defect and a vacant site now have the **same** leading weight.

**Theorem.** At equality there is an explicitly specified, translation invariant, complement symmetric, exponentially mixing bit process $\nu$ (Section 4). Make a tiling $Q_H$ by using it for the staggered row bits: in horizontal row $y$, the indicator of an incoming dimer from the left at column $x$, xor the parities of $x$ and $y$, is bit $y$. Define $Q_V$ by interchanging axes.

* For Gibbs laws with a common full-rank period lattice, all subsequential weak limits as $\beta\to\infty$ are mixtures of $Q_H,Q_V$. Every such mixture occurs, even with fully translation invariant approximants.
* This conclusion on limits holds also for varying period lattices $\Lambda$ of index $M$ with $Mv\to0$ and both coordinate projections of $\Lambda$ having index $o(\beta)$ in $\mathbb Z$. In particular it holds if $M=o(\beta)$.


* With **no** restriction on the periods, take a fixed word $w$ of length $k$ and write $s_{x,y}$ for that same xor bit in any matching. For a periodic Gibbs law $P$ set
$$
 G_{x,y}=\left(\prod_{j=0}^{k-1}H(x,y+j)\right)
 [\mathbf1_{\{s_{x,y},\ldots,s_{x,y+k-1}\ {\rm form}\ w\}}-\nu(w)] .
$$
Then $\overline{(P G)^2}\le C_k/\beta$ for all sufficiently large $\beta$, and similarly with axes exchanged. Here $H$ also denotes the indicator; the bar averages a common period cell including parity. The constants may depend on $b$. Section 6 gives the limiting densities of both leading defect types separately, with error $O(\beta^{-1/2})$ after division by $v$.

The mixing assertion refers to the **limiting transverse bit process**, for fixed local functions separated along that chain. This does not prove absence of symmetry breaking at any fixed finite temperature, nor extremality among all DLR measures at such a temperature. The full phase classification at and above the crossover is left open.


## 2. Solving the auxiliary chain at these couplings

Write $X,Y,Z$ for Pauli matrices and use subscripts for sites. The open staggered chain in [2] on $R$ sites at the crossover is
$$
 \sum_i X_i+\frac12\sum_i(X_iX_{i+1}+Y_iY_{i+1}).
$$
The bond term moves $01$ to $10$ and conversely. Rotate each spin by $\pi/2$ about $X$, giving
$$
 K_R=\sum_i X_i+\tfrac12\sum_i(X_iX_{i+1}+Z_i Z_{i+1}),
$$
where the second sum uses only internal bonds. The bit measured by $Z$ before rotation is now measured by $-Y$. We need stability against many different local sources, not just a leading eigenvalue.

We use a Kirkwood–Thomas expansion [3,4], with the paired **and** single flips in its linear part. For a finite set $S\subset\mathbb Z$ let $\chi_S=\prod_{i\in S}Z_i$, $X_S=\prod_{i\in S}X_i$. For a singleton or nearest-neighbor bond $I$ let $h_I=1$ or $1/2$, respectively. Put
$$
 W(S)=|S|+|\partial S|/2 ,
$$
where $\partial S$ consists of bonds meeting $S$ in one site. Take translation invariant real coefficients $g_S$ for nonempty finite sets, with norm
$$
 \|g\|=\sum_{\min S=0}W(S)D^{\operatorname{diam} S}|g_S|,\qquad D=1.005.
$$
For the two kinds of flips form the diagonal operators
$$
 G_I=\sum_{|S\cap I|\ {\rm odd}}g_S\chi_S,\qquad d_I=e^{-2G_I}.
$$
Indeed each translation orbit contributes $|S|$ times to the singleton sum and $|\partial S|$ times to the bond sum. Let $b_I(g)$ denote the sum defining $G_I$ with $\chi_S$ replaced by $D^{\operatorname{diam} S}$ and absolute coefficients. For $I_1=\{0\}$, $I_2=\{0,1\}$,
$$
 b_{I_1}(g)+b_{I_2}(g)/2=\|g\|,\qquad
 \max_I b_I(g)\le\|g\|
$$
since $|\partial S|\le 2|S|$.

For a diagonal Walsh series $f=\sum f_S\chi_S$ of absolutely summable coefficients denote by $[f]_S$ the sum of its coefficients over translates of $S\ne\varnothing$; use $[f]_\varnothing=f_\varnothing$. We want every nonconstant orbit coefficient of
$$
 A=d_{I_1}+d_{I_2}/2+\chi_{I_2}/2
$$
to vanish. The linear part from the exponentials contributes $-2W(S)g_S$. Thus with $N(z)=e^{-2z}-1+2z$ the equation is
$$
 g_S=T(g)_S=g_S^0+
 \frac{[N(G_{I_1})+N(G_{I_2})/2]_S}{2W(S)},\qquad
 g_S^0=\begin{cases}1/12 & S\text{ a bond},\\0 &\text{otherwise}.\end{cases}
$$

Here are explicit contraction bounds. For products of Walsh terms all hitting $I$, the diameter of the symmetric difference is at most the sum of diameters plus one: the convex hulls all meet the same site or bond. Use diameter zero for the empty set. With $a=D/6$, $r=.12$, and $b_I(g^0)=a$ for both types, expansion of $N$ therefore gives
$$
 \|T(g^0)-g^0\|\le\tfrac34D(e^{2a}-1-2a),\qquad
 \|T'(g)\|\le D(e^{2(a+s)}-1)\quad(\|g-g^0\|\le s).
$$
For the second estimate a differentiated factor contributes $b_I(\dot g)$; the two weighted contributions sum to $\|\dot g\|$. These absolutely convergent expansions also justify differentiation.


The derivative bound is below $.782$ up to $r$. The image distance from $g^0$ is below $.118$ since
$$
 \tfrac34 D(e^{2a}-1-2a)+D\left(\tfrac12(e^{2(a+r)}-e^{2a})-r\right)<.118.
$$
These strict tests follow for instance by summing through degree 10 and bounding the remaining exponential series by twice the next term. Thus iteration from $g^0$ converges in this complete weighted space. Odd-cardinality coefficients stay zero by the symmetric difference rule. Set $p=[A]_\varnothing$ at the resulting fixed point. In particular for $d_i=d_{\{i\}}$,
$$
 \sum_S |(1-d_i)_S| D^{\operatorname{rad}_i S}\le e^{2(a+r)}-1=:\theta<.78,\tag{1}
$$
where subscripts on parentheses denote individual Walsh coefficients and $\operatorname{rad}_i S=\max_{j\in S}|j-i|$ (zero for the empty set). In fact for factors hitting $i$ use the sum of diameters directly. A bond flip also has a bounded weighted coefficient sum about its left endpoint, allowing one extra factor $D$.

## 3. A local positive decomposition

All infinite diagonal series here converge uniformly by absolute summability. A state means a consistent family of local density matrices, extended to norm limits of local operators. For either flip put
$$
 B_I=d_I-X_I\ge0.
$$
On the two configurations related by that flip the two values of $d_I$ are positive reciprocals because $G_I$ changes sign. The off-diagonal entries are $-1$, so positivity follows on each pair, also in the infinite system by truncation. All norms are bounded uniformly.


For any interval $J$ of $R$ sites,
$$
 \left\|K_J+\sum_{I\subset J}h_I B_I-pR\right\|\le C. \tag{2}
$$
Sum all translates of $A$ with anchors in $J$, removing a single bounded right boundary term. Reanchor each nonconstant monomial at its own minimum site: in the anchor sum this moves at most $2|\min S|$ terms for a monomial $\chi_S$. The total error is bounded by the finite first moment of the absolute coefficients of $A$ from the weighted bounds. The reanchored nonconstant terms cancel orbit by orbit. This proves (2), with the sum over just singleton and bond flips.

It follows that $\lambda_{\max}(K_J)\le pR+C$. For the reverse bound use the normalized real vector of amplitudes
$$
 \exp\left(\sum_{\varnothing\ne S\subset J}g_S\chi_S\right)
$$
applied to the all-ones vector in the $Z$ basis, extended by any product state outside. The ratio of flipped to original amplitudes is exactly the $d_I$ computed with sets inside $J$. Its difference from the full $d_I$ is $O(D^{-\operatorname{dist}(I,J^c)})$, since omitted sets meeting $I$ reach outside. Thus the total expected penalty in (2) is bounded. We have proved
$$
 |\lambda_{\max}(K_R)-pR|\le C .
$$
Letting centered intervals exhaust the line and taking a subsequence of local density matrices gives a state $\omega$ with $\omega(B_I)=0$ everywhere, by the same estimate. Convergence on these operators follows from uniform local approximation.


## 4. Stability, uniqueness and the row process

For any state $\tau$ write $\epsilon_i=\tau(B_{\{i\}})^{1/2}$. Use vector notation for a state, with cyclic unit vector $\Omega_\tau$ (equivalently use the inner product $\tau(A^*B)$ modulo zero norm). Then
$$
 \|(d_i-X_i)\Omega_\tau\|\le C\epsilon_i
$$
by positivity and the uniform norm bound. If $i\in S$, the real part of $\tau(\chi_S X_i)$ vanishes by anticommutation. Consequently
$$
 \tau(\chi_S)=\tau(\chi_S(1-d_i))+O(\epsilon_i). \tag{3}
$$
For $\omega$ the error is zero.

For $S$ in a fixed interval of length $k$ starting at $x$ this gives
$$
 |(\tau-\omega)(\chi_S)|\le C_k\sum_j D^{-|j-x|}\epsilon_j. \tag{4}
$$
Indeed expand the right side of (3) recursively, choosing the least remaining index $i$ whenever the current set is nonempty. An empty character gives zero difference. At each step the new radius about $x$ is at most the old radius plus the radius of the multiplying term about $i$. Hence the total absolute coefficients after $n$ steps weighted by $D$ to the current radius are at most $D^k\theta^n$ by (1). The unexpanded difference is bounded by twice the unweighted mass. The errors at step $n$ are bounded by $C D^k\theta^n\sum_j D^{-|j-x|}\epsilon_j$, proving (4). The argument also gives the same bound with initial factor $\sum_S |f_S|D^{\operatorname{rad}_x S}$ for a diagonal series $f$ in place of a single character.

For a general operator $O$ of norm at most one on that interval we still have
$$
 |\tau(O)-\omega(O)|\le C_k\sum_j D^{-|j-x|}\epsilon_j . \tag{5}
$$
Expand in the finitely many Pauli words $\chi_S X_T$ up to phases. Acting on $\Omega_\tau$, replace a rightmost $X_i$ by $d_i$ and move this diagonal factor to the left through the other flips, changing signs of some Walsh coefficients. Iterate. This produces a diagonal $f_O$ independent of the state with weighted coefficient sum about $x$ bounded by $C_k$: products multiply bounds, since a union radius is at most the sum of radii. The vector error costs $C_k\sum_{i\in[x,x+k-1]}\epsilon_i$; it is zero for $\omega$. Apply (4) to $f_O$. This proves uniqueness among states with vanishing penalties, and therefore translation invariance. In particular it specifies all expectations by convergent expansion and recursion.

**Mixing.** For diagonal characters $\chi_S,\chi_T$ on disjoint fixed windows, expand the covariance in $\omega$ using (3) on the first set until it hits $T$ or becomes empty. As long as the chosen $i$ is outside $T$, the same identity holds for the product by anticommutation. Empty sets give zero. If the distance from $x$ to $T$ is $l$, the total mass stopped by a hit is at most $D^k D^{-l}/(1-\theta)$ by the same radius estimate. Thus the covariance is exponentially small. More generally for nonempty disjoint sets inside two radii $r,s$ about $x,y$, the bound is $C D^{r+s-|x-y|}$, also true trivially for overlapping sets. This extends by absolute summation to the two weighted diagonal series. For general local observables $O,P$ use the inner product of $O^*\Omega_\omega$ and $P\Omega_\omega$ and the exact diagonal replacements just proved. Hence $\omega$ clusters exponentially on fixed local observables.


Define $\nu$ by simultaneous single-site measurements of $-Y$ in $\omega$ (eigenvalue $+1$ is bit zero). It is stationary and mixing as stated. It is invariant under complement since global conjugation by $X$ preserves the penalties by even cardinality, and changes the sign of $Y$.

**Sources.** A useful consequence of (5) is that for any collection of self-adjoint local $O_i$, each of norm at most one, anchored at $i$ and supported in at most $k$ consecutive sites starting there within $J$,
$$
 \lambda_{\max}\left(K_J+\sum_i t_i(O_i-\omega(O_i))\right)
 \le pR+C_k+C_k\sum_i t_i^2 . \tag{6}
$$
The same estimate allows a bounded number per anchor with adjusted constants. Extend any test state outside $J$ and combine (2) with (5). For $j\in J$ the error is bounded by
$C_k\sum_j\epsilon_j\sum_i |t_i|D^{-|j-i|}$,
absorbed by $\sum_{j\in J}\epsilon_j^2$ and $C_k\sum t_i^2$ by the summable convolution bound on $\ell^2$. For $j\notin J$ use bounded $\epsilon_j$ and Cauchy–Schwarz with the summable boundary tails, costing $C_k(1+\sum t_i^2)$. Maximize to obtain (6). No spatial regularity of the coefficients is needed.


## 5. Quantitative transfer to the plane

We adapt [2, pressure.md, upper.md and gibbs.md]. Two differences are essential: the width will grow linearly in $\beta$, and the source can vary at **every** site. We give the estimates to justify both.

On an even square torus of $N=n^2$ vertices add $(\mu+2b)N/2$ to the energy. The shifted weight is
$$
 q^{4\#U+\operatorname{TV}_x(V)+\operatorname{TV}_y(H)}
$$
by counting adjacent pairs of ones in each cyclic line as the number of ones minus half the transitions. Draw a dual edge across a bond of different site labels or two vacancies. Use connected components by shared dual vertices. Let $B$ count components of six edges enclosing a transverse dimer, and $D_7$ the number of edges in components of size at least seven. These are sums of bounded local terms since one only needs to inspect bounded components. Tilt the weight by
$$
 a^{\#U}c^B d^{D_7}\exp\left(v\sum_z\eta_zG_z\right),
$$
where $a,c,d$ lie in $[1/2,2]$ and $\eta$ is arbitrary periodic with $|\eta_z|\le1$. Here and below use a fixed word and take $n$ along multiples of the periods and all required divisors. Write $\mathcal P$ for the thermodynamic log partition function per vertex with these tilts and $\mathcal P_0$ for its untilted value. The limit at each fixed temperature exists by the boundary argument below.

Put
$$
 m_1=\omega(X_0),\qquad m_2=\omega((X_0X_1+Z_0Z_1)/2),\qquad p=m_1+m_2.
$$
The last equality follows by taking expectations in (2). The bounds we need are
$$
 \begin{aligned}
 \mathcal P_0/v&\ge p/2-O(1/\beta),\\
 \mathcal P/v&\le p/2+C_k(1/\beta+\overline{\eta^2}) \quad(a=c=1),\\
 \mathcal P/v&\le [p+(a-1)m_1+(c-1)m_2]/2\\
 &\hspace{13mm}+C(1/\beta+(a-1)^2+(c-1)^2)\quad(\eta=0).
 \end{aligned}\tag{7}
$$
The last bound is needed only for $a,c$ near 1. Constants are independent of the periods. For each $\beta$ take an even $R\sim\delta\log(1/q)$ with $\delta>0$ sufficiently small fixed; in particular $R\ge k$ eventually.

### Lower bound

Use strips of $R$ horizontal rows separated by one fully horizontal row. In each $R+2$ columns of each strip allow at most one isolated vacancy or one isolated vertical dimer in the middle $R$ columns, the dimer staying within the strip. All other sites are horizontal. The events have a complete ring of horizontal neighbors and weight $v$ each. A horizontal incoming mask records dimers from the left; the next mask is the complement except that event positions require incoming and outgoing zero. In staggered coordinates the no-event rule is identity. A single flip is allowed in half the middle columns; a paired flip is allowed for opposite staggered bits in half the columns. The exact block transfer is therefore unitarily equivalent to $I+(R/2)v K_R$. Choose an even number of blocks, so the trace of the power is at least the power of the largest eigenvalue. The lower bound is
$$
 \mathcal P_0\ge
 \frac{\log(1+(R/2)v\lambda_{\max}(K_R))}{(R+1)(R+2)}
 =v(p/2+O(1/R+vR^2)).
$$


### Cutting at the larger components

For large $n$ the small components are just unit squares around single vacancies or two-square rectangles around transverse dimers. Indeed there is no degree-one vertex by going around a plaquette, so each contains a cycle. For length at most six these are the only possible cycles; a four-cycle has no chord or outside two-step shortcut allowing an extra one or two edges without a leaf. The ring of nearest and diagonal neighbors has one common nonvacant label since its bonds have dual edges meeting the cycle. A single interior site cannot find a same-label partner, so is vacant; two have the same nonvacant label by the absent middle edge, and must match together. Filling the interior with the ring label erases the small cycle. Interior sites of distinct events cannot touch even diagonally. Costs before the source are $av$ and $cv$ respectively.

The skeleton left has $\ell=D_7$ edges. The remaining weight is at most $C^\ell q^\ell$ apart from the source: every $HV$ bond costs one transition, each remaining vacancy pays four powers, and all its incident edges are in the skeleton. At most $3^{1+\ell}$ backgrounds are possible by deleting the crossed primal bonds. Divide the rows into strips of width $R$ starting at even coordinates. Use maximal runs of columns completely horizontal **in the filled background** across the strip, including cyclic runs. Do the transpose for vertical background. These disjoint rectangles miss at most $C R\ell$ sites: a missed site in either orientation lies in a slice with a label change, and remaining vacancies charge directly to the skeleton. At most $C(\ell+n/R)$ runs occur by charging noncyclic starts to changes.

Record missed sites' actual states, including direction to partner, at cost $\exp(C R\ell)$. Any transverse event from one of them to a rectangle forces a site in a slice; the half inside is determined by the outside partner. Drop event weights touching missed sites, which only enlarges the bound. Pair events joining two rectangles must cross strip divisions, with at most $2N/R$ candidate bonds. Fix the selected subset of $J$ such bonds and pay $(cv)^J$ once, with both ends forced. There are at most $2J+C R\ell$ forced sites. Ordinary longitudinal dimers through run ends are covered by allowing arbitrary end masks.


### The two-slice bound

In horizontal rectangles insert internal windows using the incoming staggered bits, initially without the all-horizontal indicator. The lost or extra source costs at most
$$
 \exp(C_k v(N/R+R\ell+J+\#\text{internal events})).
$$
Indeed windows crossing divisions have at most $kN/R$ anchors. Each internal event or forced site invalidates at most $2k$ windows; in vertical rectangles a nonzero anchor must itself be on a transverse event or forced site. Missed anchors cost at most $C R\ell$ terms. Include the per-event surcharge by multiplying internal activities by $e^{C_k v}$.

In a slice allow arbitrary disjoint vacancy and pair events off the forced sites, dropping isolation. Given event and forced sites, the transfer is a partial permutation of masks requiring zeros at these sites; all other sites are longitudinal. Its norm is at most one before source and weights. This counts every admissible matching with its partners, allowing inconsistent choices only to enlarge the sum. The sum of norms for $j$ additional events is bounded by $e^{C_k Rv}(C Rv)^j/j!$ by at most $2R$ possible event locations. Thus even a forced slice costs at most $e^{C_k Rv}$.

Pair consecutive slices in a run. In two unforced slices in staggered coordinates the product is, up to unitary rotation,
$$
 I+v\left(K_R+(a-1)\sum_i X_i+
 (c-1)\sum_i(X_iX_{i+1}+Z_i Z_{i+1})/2+
 \sum_z\eta_z O_z\right)+O_k(R^2 v^2).
$$
Here the last sum runs over internal horizontal windows in the two slices, each $O_z$ the rotated word projector minus its $\omega$ expectation. This sum is absent in vertical rectangles.


In fact each one-event transition is directed in one slice and reversed in the next, contributing once per direction. The no-event diagonal source can be expanded with error $O_k((Rv)^2)$, the one-event terms incur $O_k(R^2v^2)$ from changing diagonal weights and surcharges, and the displayed exponential counting bound controls the rest. Thus there is no unspecified width dependence in the remainder.

The first-order operator is self-adjoint and of norm $O_k(R)$. By (6) the log norm of this product is at most
$$
 v\left(R p'+C_k+C_k\sum_z\eta_z^2\right)+C_k R^2v^2,
 \qquad p'=p+(a-1)m_1+(c-1)m_2+C[(a-1)^2+(c-1)^2].
$$
Here the bond sum has $R-1$ terms, absorbed by the constant error, and the projected source terms in (6) have the required uniform norm before centering. The estimate is used only with $a=c=1$ or $\eta=0$ and $a,c$ near 1, so $p'>0$.

### Summation and the choice of width

There are at most $N/(2R)$ good pairs. Pairs containing a forced site additionally cost at most $\exp(C_k Rv(J+R\ell))$ in total. One unmatched slice and arbitrary end masks per run cost at most $\exp(C_k R(\ell+n/R))$, including cyclic traces. The sum over crossing bonds is bounded by
$(1+cv\exp(C_k Rv))^{2N/R}$. Combining the estimates, apart from the good-pair bulk bound and $\exp(C_k(n+vN/R))$, all skeleton costs are bounded by
$$
 (qe^{C_k R})^\ell ,
$$
enlarging constants since $Rv\le1$. A connected dual edge set of length $l$ rooted at a vertex has at most $16^l$ choices by traversing doubled edges. Summing independently over candidate components, including possible winding, adds at most $\sum_{l\ge7}(16 q e^{C_k R})^l$ to the per-site logarithm. Choose $\delta$ so small that $C_k\delta<1/14$. This last cost is $O(q^{6.5})=o(v/R)$. Taking $n\to\infty$ first, all other per-site errors are at most $C_k(v/R+Rv^2+v\overline{\eta^2})$. This proves (7).

## 6. Consequences for arbitrary periods

Here are details of the thermodynamic and DLR step. For each fixed temperature and fixed periodic source use square free boxes with no crossing dimers. Dropping crossing dimers on any seam changes only a bounded number of local terms per unit length, and the preimage multiplicity is at most exponential in seam length. Conversely free pieces give a valid configuration together, changing local weights by at most the same type of boundary factor. Compare also with any admissible exterior, including fixed crossing dimers: delete internal dimers hitting forbidden vertices, or drop the exterior to recover a free matching. All terms whose values can change must be included; their difference from free-box terms is a boundary cost. The shifted representation agrees on finite changes by endpoint cancellation. Tiling large boxes by squares of side $m$ divisible by the periods proves existence (limsup and liminf differ by $O(1/m)$), and torus and conditional pressures agree. The constants for this step may depend on temperature since the volume limit is first.


Let $\rho_U,\rho_B,\rho_7$ denote period-averaged expected counts per vertex for vacancies, six-edge pair events and skeleton edges, respectively. Apply Jensen to the exponential tilt under the untilted box conditional law, average over the exterior in the given DLR measure, divide by volume and take the limit. This gives
$$
 (\log a)\rho_U+(\log c)\rho_B+(\log d)\rho_7
     +v\overline{\eta_z P G_z}\le\mathcal P-\mathcal P_0 .
$$
Use $a=c=d=1$ and $\eta_z=t P G_z$ with small constant $t>0$. Absorb $C_k t^2$ into $t$ to get $\overline{(P G)^2}\le C'_k/\beta$. This source is deterministic and periodic even though chosen using the law. The axis-interchanged argument is identical.

With $\eta=0$, use $d=2$ alone and then use $a$ or $c$ alone equal to $\exp(\pm\beta^{-1/2})$ in (7). Uniformly,
$$
 \rho_7/v=O(1/\beta),\qquad
 \rho_U/v=m_1/2+O(\beta^{-1/2}),\qquad
 \rho_B/v=m_2/2+O(\beta^{-1/2}). \tag{8}
$$
The constants sum to $p/2=F(1,1)$ of [2]. Both are positive: the all-$X$-plus trial gives $p\ge1.5$, while $m_1,m_2\le1$.

For the varying-lattice claim first note the mean probability of seeing a drawn edge in any fixed neighborhood is $O_k(v)$ by (8), since the total edge density is bounded by $4\rho_U+6\rho_B+\rho_7$. At a particular translate the probability is therefore $O_k(Mv)$. If $Mv\to0$, any weak limit is supported on full parallel tilings: no label changes and no vacancies.

To control $P G_z$ at a particular anchor, take the common lattice $\Lambda'=\Lambda\cap 2\mathbb Z^2$ of index at most $4M$. The horizontal translation orbits of the quotient have equal size and number equal to the index $d_y$ of the vertical projection of $\Lambda'$ (at most twice that for $\Lambda$). On each orbit the mean square is $O_k(d_y/\beta)$ by nonnegativity. Successive horizontal anchors have the same $G$ unless some row in the window changes horizontal coverage across that step. Indeed where both sites are horizontal the incoming mask complements, canceled by the change of column parity. Any such change is a drawn edge. Thus the **sum** of absolute successive expectation changes around any one orbit is $O_k(Mv)$, by summing the local exceptional probabilities over the whole quotient. Consequently
$$
 |P G_z|\le C_k\left(\sqrt{d_y/\beta}+Mv\right)
$$
for every anchor. Use the other projection after swapping axes. The claimed assumptions force both bounds to vanish. In a limiting horizontal tiling the indicator in $G$ is one, and in a vertical tiling it is zero. Testing all words at all anchors thus gives exactly the stated conditional distributions, with no conditioning needed for orientations of zero mass. Translation invariance of $Q_H,Q_V$ follows from stationarity and complement symmetry.


## 7. Attaining both orientations

We include the orientational argument so as not to assume the scale separation in [1]. This follows the reflection and bad-block idea reviewed there in Sections 2.3 and 4.1. At fixed $\beta$ take an invariant, axis-symmetric plane limit $P$ of periodic square tori with side a power of two. It is Gibbs by locality of the specification.

Call a $2\times2$ block good if its four sites have one common label $H$ or $V$, and bad otherwise. For any prescribed $j$ distinct anchors we have
$$
 P(\text{all bad})\le (5^4 q)^{j/4}
$$
for small $q$. Indeed at least $j/4$ anchors lie on a single disjoint parity grid. On the torus, reflection in two opposite parallel seams of this grid gives the Cauchy–Schwarz bound on the bad-event intersection probability by the geometric mean of its two reflected doubles. To see positivity, fix the crossing-edge occupancies. They must agree on the two sides under reflection, and their dimer rewards split equally. All remaining crossing factors are positive semidefinite kernels: across a horizontal bond one gets
$1+(e^{\beta b}-1)V_{\rm left} V_{\rm right}$
and across a vertical bond the analogue with $H$. Multiplying, expanding and summing the common crossing data gives a sum of products with identical half-system weights. The block events use only data available on their side, including the common crossing data.


If $L$ is the number of blocks of this grid and $u>0$ the probability all are bad, maximize the probability for a marked subset of blocks divided by $u^{\#\text{marks}/L}$. Both doubles of any maximizing pattern still maximize, since their mark counts sum to twice the original count. A nonempty maximizer exists since the full and empty patterns both give one. Starting from one mark, reflect across its right boundary, doubling a marked interval in a row repeatedly until the whole row is marked; do the same vertically with rows. Hence the full pattern maximizes and the maximum is one. With all blocks bad, every block pays at least one power of $q$ from vacancies or internal transitions. There are at most $5^{4L}$ configurations and the shifted partition sum is at least one by a full horizontal tiling. Thus $u^{1/L}\le5^4q$, proving the claim after passage to the plane.

Now use **all** anchors. Nearest-neighbor good anchors cannot have different orientations since the blocks overlap. For any two fixed anchors the probability one is good horizontal and the other good vertical is $o(1)$ as $q\to0$, uniformly in their distance. Here are details. Draw dual edges across changes of the bit “good horizontal” on the anchor lattice. Each crosses a bond with at least one bad endpoint. On a simple dual path of $l$ edges, or a simple circuit, one may choose those endpoints in at most $2^l$ ways, with at least $l/4$ distinct bad anchors. Thus the probability all its edges are drawn is at most $2^l(5^4q)^{l/16}$. There are at most $4^l$ paths from any specified start. This excludes infinite components for small $q$, by a union bound over starts. Degrees are even, so each finite component decomposes into simple circuits. A primal path between anchors with different bits crosses the drawing an odd number of times, so some circuit surrounds one endpoint. At most $C(l+1)^2 4^l$ circuits of length $l$ surround a given anchor. Summing proves the assertion.


Let $h$ be the limiting spatial frequency of good horizontal anchors under $P$ (pointwise ergodic theorem for square averages). Symmetry and the one-block estimate give $P h\to1/2$. Also $P[h(1-h)]\to0$ by averaging the uniform two-anchor estimate, including the probability the second is bad. Hence $P(h>1/2)\to1/2$ and the conditional expectation of $h$ on this event tends to one. The event is invariant and unchanged by finite modifications, so conditioning gives a translation invariant Gibbs measure. In particular the event can be read from the exterior of each finite set by omitting the finitely affected anchors. By invariance the good horizontal probability tends to one under these laws. Section 6 forces convergence to $Q_H$; exchange axes and take fixed mixtures to finish the proof.


## References

1. Q. He, [Nematic order in monomer-dimer models of Heilmann and Lieb with lateral attraction in dimensions d >= 2](https://arxiv.org/pdf/2610.08600v2), especially p. 3, Sections 2.3, 3.2, 4.1 and Proposition 5.1. The scale restriction in the full classification is not assumed away.
2. X. Zhang and Z. Cui, [PC-90198 proposal #2028](https://github.com/OpenRSI-Foundation/physics-commons/issues/2028), [fixed proofs and code](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/2cefcd10aeba75dd28f5c1e6ff56cd4655090639/nematic). In particular pressure.md, upper.md and gibbs.md for the event decomposition, strips and pressure sources.
3. J. R. Kirkwood and L. E. Thomas, [Expansions and phase transitions for the ground state of quantum Ising lattice systems](https://doi.org/10.1007/BF01211959), publisher abstract and bibliographic record for attribution.
4. N. Datta and T. Kennedy, [Expansions for one quasiparticle states in spin 1/2 systems](https://arxiv.org/pdf/cond-mat/0104199v2), Section 2, in particular (15)–(21), for the log amplitude, symmetric differences and fixed point technique. Our bounds for the specified couplings are derived here.
