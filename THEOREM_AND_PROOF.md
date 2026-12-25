# A sharp bulk anomaly bound for ordinary R gauging in six dimensions

Bo Chen · University of Hong Kong · 2026

## 1. Theorem and comparison

**Theorem.** Consider six-dimensional $\mathcal N=(1,0)$ supergravity with $n_T=1$, ordinary gauged $U(1)_R$ (neutral hyperinos), remaining compact semisimple algebra $\mathfrak g=\bigoplus_i\mathfrak g_i$, and the anomaly and characteristic lattice conditions of §2. Write $h_i=h_i^\vee$ for the dual Coxeter number. The positive heights $y_i$ defined there satisfy the sharp bulk inequality

$$\sum_i\frac{\dim\mathfrak g_i}{1+h_i^\vee/y_i}
=\sum_i\frac{y_i\dim\mathfrak g_i}{y_i+h_i^\vee}\le25.$$

Models I, III and IV of Becker–You (BY, arXiv:2605.17643v3, Table 4) attain equality. With integral heights the semisimple rank is at most 25 (attained by III), hence total rank at most 26. In general the bounds are 45 and 46. Only finitely many gauge algebras and massless matter multiplicity spectra satisfy these conditions. For $SU(2)^p\times SU(3)^q$ the parameter $K=k+1$ of BY §4 obeys $K\le7$, leaving at most the twelve triples in §6. Neither a representation cutoff nor a BPS string spectrum enters the argument.

**Trace projection.** Becker–Sezgin–Tennyson (arXiv:2507.22127v2, (2.6)–(2.8)) separate a primitive trace and subtract its reference contribution in the reducible coefficient. In their single-primitive convention, writing $F$ for the reference representation, the contraction of §3 gives $B(R)=b_R^{\rm BST}B(F)+c_R^{\rm BST}I_F^2$. The index expression in BY (A.2) has the projected form $B(R)/I_F^2$ after conversion to basic indices. A projection differs from a raw coefficient of the squared trace: the defining four of $SU(4)$ has $B=29/68$ and zero such coefficient in its own trace basis. Applying the functional to the full anomaly identity avoids a choice of primitive basis.

**Worldsheet comparison.** Kim–Shiu–Vafa (arXiv:1905.08261, (11), (27)) sum Sugawara contributions $k_i d_i/(k_i+h_i)$ at current levels $k_i$ and bound them by $c_L$ using worldsheet unitarity. Kim–Vafa–Xu (arXiv:2411.19155v3, pp. 21–22) and Hamada–Jeon–Kim (arXiv:2607.05496, (2.8)) use the H-string budget $c_L=20$ for factors pairing positively with its charge. Here $y_i=(1,0)\cdot b_i$ has the same formal role, but the real null vector $(1,0)$ need not be an integral lattice charge or support a unitary two-dimensional probe string. A worldsheet bound at those same levels with $c_L=20$ would be stronger. The constant 25 follows instead from simultaneous bulk matter covariance in §4.

## 2. Exact hypotheses and conventions

Use the BY local anomaly equations with ordinary R gauging (hyperinos neutral under R), no other abelian vectors, no extra interacting sectors, and nonnegative full or allowed half hypermultiplicities. A complex irrep counts in full units, with conjugate identified; half units require a pseudoreal product. Include singlets. Assume the usual integral unimodular string lattice containing $a,b_i,b_R/2$, with $a$ characteristic, meaning $a\cdot b=b^2\pmod2$ on it. These are explicit hypotheses, not deduced solely from perturbative anomaly freedom. Only some of their consequences are needed. The algebra need not be simply laced.

Write $d_i=\dim\mathfrak g_i$, $h_i=h_i^\vee$, $W=\sum d_i=n_V-1$, $K=(n_V+4)/12$, $H=n_H=12(K+20)$. Thus $W=12K-5$. In real null coordinates with product $xy'+yx'$, take $a=(-2,-2)$, $b_R=(-K,2)$, $b_i=(x_i,y_i)$. Indeed $(b_R/2)^2=-K$ is integral, $a\cdot(b_R/2)=K-2$, and swapping null axes if necessary gives the displayed form. Thus $K$ is a positive integer. These are **not** assumed integral coordinates of a unimodular basis.

Use the basic invariant form (long roots of squared length 2). For a single-factor irrep of dimension $m$ let $I$ be its quadratic trace index, including BY's $\lambda$; $I_{\rm adj}=2h$. For each product irrep give the point mass $w=$ multiplicity times its **whole** dimension. Then $\sum w=H$. Define $Q_i=\sum w I_i/m_i$. The local equations give

$$
2x_i-Ky_i=-2h_i,\qquad Q_i=12(x_i+y_i)+2h_i=6(K+2)y_i-10h_i,
$$
$$
\sum w\frac{I_i I_j}{m_i m_j}=x_i y_j+x_j y_i\quad(i\ne j).
$$

Explicitly, BY (2.6)–(2.20) give $H-n_V=244$, $a^2=8$, $b_i\cdot(b_R/2)=-h_i$ and $a\cdot b_i=(2h_i-Q_i)/6$. After fixing $a$, the components of $b_R$ have sum $2-K$ and product $-2K$, fixing the axes up to exchange. For multiplicity $n$, $w=n\prod_j m_j$: the single trace has multiplier $w/m_i$ and the pair trace $w/(m_i m_j)$. Every trace is linear in $n$. A half hyper therefore contributes one factor of $1/2$ even when a squared index appears after contraction. For example, Model I's half $(1,248,4)$ contributes $120$ to $Q_{E_8}$ and $30$ to the last pair.

Algebraically $y_i=(Q_i+10h_i)/(6(K+2))>0$ since $Q_i\ge0$ and $h_i>0$. This agrees with kinetic positivity: in the cone $j_+,j_->0$, choose $j_+/j_-$ larger than $K/2$ and every $-x_i/y_i$ to make all gauge pairings positive. Rationality follows from the indices. The numbers $2x_i,2y_i$ have integral sum $-a\cdot b_i$ and integral product $2b_i^2$, so as rational roots of a monic integral polynomial they are integers. Hence $y_i\ge1/2$. When $y_i=1/2$, $x_i=b_i^2\equiv-2x_i-1\pmod2$ is odd. Thus $4\mid K$ and $x_i=K/4-h_i$.

## 3. Contracting the quartic equation

For one factor let $T_a$ be Hermitian generators in an orthonormal Lie algebra basis. Then $\sum T_a^2=C\mathbf1$ with $C=dI/m$. Expanding the double commutator $\sum_a[T_a,[T_a,T_b]]=2hT_b$ gives $\sum_a T_aT_bT_a=(C-h)T_b$. For a standard real Gaussian vector $X$ on the algebra, Wick's three pairings therefore give

$$
B(R):=\frac{\mathbb E\,\mathrm{tr}_R(X^aT_a)^4}{\mathbb E|X|^4}
=\frac{m(3C^2-hC)}{d(d+2)}=\frac{3dI^2/m-hI}{d+2}.
$$

The two uncrossed pairings give $mC^2$ each, the crossed one $mC(C-h)$, and $\mathbb E|X|^4=d(d+2)$. In particular $B(\mathrm{adj})=10h^2/(d+2)$. In basic normalization the pure gauge part of factorization is the polynomial identity

$$\sum_R\frac{w_R}{m_i}\operatorname{tr}_{R_i} X^4-\operatorname{tr}_{\rm adj} X^4=3b_i^2|X|^4.$$

Indeed $\operatorname{tr}_F X^2=\lambda_i|X|^2$ and BY (2.14) gives $-\lambda_i^2 B_i=3b_i^2$ for their adjoint-minus-matter coefficient $B_i$. Cancellation of every primitive quartic, including both independent ones of $D_4$, holds before contraction. Applying the functional to this entire identity and using $3b_i^2=6x_i y_i$ gives

$$
3d_i\sum w(I_i/m_i)^2=(d_i+2)6x_i y_i+10h_i^2+h_i Q_i.
$$

## 4. Covariance obstruction

Put $u_i=h_i/y_i$, $Z_i=I_i/(m_i y_i)$, $M_i=\sum w Z_i=6(K+2)-10u_i$. Substituting the previous equations, including the mixed equations, gives

$$
\sum w Z_i Z_j=K-u_i-u_j+\delta_{ij}\frac{2K(1+u_i)}{d_i}.
$$

Indeed $x_i/y_i=K/2-u_i$ gives the off-diagonal entries immediately. On the diagonal, division of the contracted equation by $y_i^2$ yields, suppressing $i$,

$$3d\sum w Z^2=3(d+2)(K-2u)+10u^2+u[6(K+2)-10u]=3d(K-2u)+6K(1+u).$$

The Gram matrix of $Z_i-M_i/H$ for the positive measure $w$ is positive semidefinite: its quadratic form at $v$ is $\sum w(\sum_i v_i(Z_i-M_i/H))^2$. Its entries subtract $M_i M_j/H$ from the second moments. Completing the square, with $c=12K/25-6/5$, gives

$$
0\preceq D-\frac{2K}{25}\mathbf1\mathbf1^t-\frac{100}{H}(u-c\mathbf1)(u-c\mathbf1)^t,
\qquad D_{ii}=\frac{2K(1+u_i)}{d_i},\quad D_{ij}=0\ (i\ne j).
$$

Drop the last negative semidefinite term and test on $D^{-1}\mathbf1$. Dividing by the positive quadratic factor yields the central inequality

$$\boxed{\displaystyle\sum_i\frac{d_i}{1+h_i/y_i}\le25.}$$

In detail, with $A=6(K+2)$ the square completion uses $10A-H=100c$ and $HK-A^2=-2KH/25-100c^2$. For $S=\mathbf1^tD^{-1}\mathbf1>0$ the test gives $S-(2K/25)S^2\ge0$ and the sum is $2KS$. No independence of matter charges is assumed.

**Sharpness.** In BY order the $(d,h,y)$ triples for I are $(133,18,1),(248,30,2),(10,3,1)$, giving $7+31/2+5/2=25$. For IV they are $(3,2,3),(45,8,1),(91,12,3)$, giving $9/5+5+91/5=25$. For III, $E_8\times SU(18)$ has rank $8+17=25$ and costs $248/31+323/19=25$.

For III take the even unimodular null lattice with characteristic $a=(-2,-2)$, $b_R/2=(-24,1)$, $b_1=(-6,1)$ and $b_2=(6,1)$. The single hyper in $(1,\wedge^3\mathbf{18})$ gives $H=816$, $Q=(0,120)$ and zero mixed index. For traceless eigenvalues $z_j$, summing $(z_i+z_j+z_k)^4$ over triples gives $36\sum z_j^4+42(\sum z_j^2)^2$; the adjoint sum over differences has coefficients $36,6$. Thus the primitive cancels and the difference is $36|X|^4$. For $E_8$ there is no primitive quartic and the difference is $-36|X|^4$. This realizes equality in the stated anomaly system.

## 5. Lie types and exhaustive outer bound

For simple rank $r$, the classical $(d,h)$ pairs are $A:(r(r+2),r+1)$, $B:(r(2r+1),2r-1)$, $C:(r(2r+1),r+1)$, $D:(r(2r-1),2r-2)$ starting at ranks $1,3,2,4$ respectively after isomorphisms. Exceptional $(r,d,h)$ are $(2,14,4),(4,52,9),(6,78,12),(7,133,18),(8,248,30)$. Direct substitution gives $d/(1+h)\ge r$ and $d/(1+2h)>r/2$. Thus rank is at most 25 if all heights are at least one, and strictly less than 50 always. This already proves finiteness of the algebra and massless representation multiplicity data: bounded rank gives bounded $W,H$; an occurring product has dimension at most $2H$, and each highest-weight label plus one is at most the dimension by the corresponding simple-root string. This is not finiteness of couplings or UV completions.

For a sharper bound restrict to the $SU(2)$ Lie algebra of a long root $\alpha$. Its coroot has squared norm two, so the embedding has basic index one also for nonsimply laced types. Cauchy–Schwarz gives $|\langle\beta,\alpha^\vee\rangle|\le2$ for every root, with equality only at $\pm\alpha$. Hence the adjoint contains one triplet, doublets and singlets. For an $m$-plet with weights $t=m-1,m-3,\ldots,1-m$, the normalized traces are

$$I_m=\tfrac12\sum t^2=\frac{m(m^2-1)}6,\qquad F_m=\tfrac14\sum t^4=\frac{m(m^2-1)(3m^2-7)}{60}.$$

Thus the triplet has index four and there are $2h-4$ doublets. Since $F_m-I_m/2=m(m^2-1)(m^2-4)/20\ge0$, with equality only for singlets and doublets, the adjoint difference is six and $F_{\rm adj}=h+6$. Evaluating the full anomaly identity on this coroot and subtracting half the matter index gives

$$0\le h+6+6xy-Q/2=6(x-1)(y-1).$$

Hence a half-height factor requires $x\le1$ and $Q=3K+6-10h\ge0$ as well as odd integral $x=K/4-h$. For rank above 25 there must be such a factor. Since $d\le113r$ for all types of rank at most 49, it suffices to test positive multiples of four with $12K-5\le49\cdot113$.

For each $K$, assign each type the price $\lfloor10^6 d/(1+2h)\rfloor$ if it passes those half-height tests, otherwise $\lfloor10^6d/(1+h)\rfloor$. These are **lower** bounds in millionths, never rounded up. Allow arbitrary repetitions even when mutually incompatible. Starting with cost zero at $(0,0)$ and infinity elsewhere, minimize cost at total (rank, dimension) by adding one type at a time, retaining ranks through 49 and dimensions through $12K-5$. For any actual solution its multiset gives a path costing at most 25,000,000. The largest rank above 25 passing this relaxation at exact dimension $12K-5$ is **45**. A passing state is not a witness. Python implements powers-of-two multiplicity blocks (every allowed count has a binary expansion); C++ implements the ascending unbounded recurrence. Both cap inaccessible states at budget plus one. All entries and sums fit signed integers: in C++ each type price is at most $10^6 d/(1+h)\le 10^6\cdot 113\cdot49/3$, and multiplication uses 64 bits. Python uses signed 64-bit arrays.

Explicitly, for each $K=4,8,\ldots,460$, let $F_j(R,W)$ be the minimum scaled price with the first $j$ types. For type $(r,d)$ of price $P$ the recurrence is

$$F_j(R,W)=\min\{F_{j-1}(R,W),\ P+F_j(R-r,W-d)\}.$$

Negative arguments are inaccessible. The alternatives partition multisets according to absence or presence of the last type; removing one copy proves the second term. All prices are positive, so capping costs above budget cannot create an affordable state. The search covers all 195 types and tests each exact target at ranks 26 through 49. In particular it excludes 46, 47, 48 and 49.

## 6. Removing the full high-$k$ tail of BY section 4

Now $3p+8q=12K-5$, so $p=1\pmod4$, $q=2\pmod3$, $K\ge2$. Here $h$ is 2 or 3. For $K\ge16$ the denominator in the boxed inequality is at most 7 and $W>175$. For $9\le K\le15$ it is at most 4 except possibly at $K=12$; there the half-height $SU(3)$ has $x=0$ and fails parity, so the maximum is 5. In each case $W$ exceeds 25 times that maximum.

At $K=8$ a half-height $SU(2)$ fails parity. A half-height $SU(3)$ has $u=6$, so mixed nonnegativity forces every other $u\le2$, costing at least $(91-8)/3>25$. Without half heights let $s$ count height-one $SU(3)$ factors. Each other $SU(3)$ has height at least $3/2$, hence

$$p+2s+\tfrac83(q-s)\le25.$$

For $(p,q)=(1,11),(9,8),(17,5),(25,2)$ this requires $s\ge8$ or is impossible. On each of the $s$ factors $x=y=1$, $Q=30$. The long-root difference vanishes, so only singlets, fundamentals or conjugate fundamentals occur: an $SU(3)$ irrep of labels $(a,b)$ has highest long-coroot weight $a+b$, necessarily at most one. Any two such factors have mixed index 2. No irrep can charge three of them: the third contributes a dimension at least 3 to the pair index, and each such product is complex because of its fundamental on a separate simple factor, so cannot be a half hyper. For one fixed factor the matter meeting its different partners is therefore disjoint. Each partner consumes $3\cdot2$ of its quadratic index, including spectator dimensions. This requires $30\ge6(s-1)$, a contradiction. Thus $K\le7$, equivalently BY $k\le6$ and $n_V\le80$.

In the disjointness step, duality acts separately on each gauge factor. For a product meeting a fixed unit factor and one unit partner, let $N$ include multiplicity and all other dimensions. Its pair contribution is $N\cdot1\cdot1=N$, whereas the fixed quadratic contribution is $3N$. Summing over partners counts each product at most once. The minimum required index is $6\cdot7=42>30$.

Since $n_V=12K-4$, this eliminates the entire tail $n_V\ge92$. Enumerating $p=1,5,\ldots$ with $3p\le12K-21$ and retaining integer $q=(12K-5-3p)/8$ gives the following outer list; membership is a necessary condition.

| $K$ | $(p,q)$ |
|---:|:---|
| 2 | (1,2) |
| 3 | (5,2) |
| 4 | (1,5), (9,2) |
| 5 | (5,5), (13,2) |
| 6 | (1,8), (9,5), (17,2) |
| 7 | (5,8), (13,5), (21,2) |

## 7. Independent finite checks

The Python certificate generates all 195 simple types through rank 49. For each it reflects simple roots to obtain the adjoint profile, constructs a reduced longest Weyl word and its positive coroots, and enumerates nonzero dominant labels in nondecreasing fundamental-index order. The Weyl dimension product is monotone in every label, so pruning beyond dimension 816 exhausts this test domain (2,247 irreps, counting conjugates separately). The dimension threshold applies only to this check.

Demazure operators along the word produce weight multiplicities, whose sum is checked against the Weyl product. For $P(X)=\sum_\mu n_\mu\mu(X)^4$ on the Cartan, the radial Laplacian at a regular multiple of the Weyl vector is

$$\Delta_{\mathfrak t}P(X)+2\sum_{\alpha>0}\frac{\partial_{\alpha^\vee}P(X)}{(\alpha^\vee,X)}.$$

This invariant quadratic equals $4(d+2)B(R)|X|^2$: spherical averaging commutes with the Laplacian and sends the quartic to $B(R)|X|^4$. Thus the weight computation tests §3 independently. For the three eights of $D_4$ the fourth traces on a long coroot and directions of Dynkin labels $(1,2,3,4),(1,2,4,3)$ form a matrix of rank three, despite equal Gaussian projections.

BY Tables 3 and 4 supply separate matter and coordinate inputs. Rows encode twice the multiplicity followed by component dimensions in factor order. For Model VI the $SU(3)$ representation of dimension 15 has labels $(4,0)$ up to conjugation. The checks compare total dimensions, R pairings, quadratic and pair indices, and fourth traces on the long coroot, under Gaussian projection and at two regular directions. All eleven costs, the twelve triples and the 152 surviving search rows (16 at rank 45) are recorded in `results/certificate.json`.
