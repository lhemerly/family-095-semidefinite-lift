# A 36 by 36 semidefinite lift for the Family 095 cone

**Transcendence v30 · Computer-assisted proof · Research note for review**

Theorem 1.1 of [An Exact Semidefinite Lift of a Nonspectrahedral Hyperbolicity Cone](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/An-Exact-Semidefinite-Lift-of-a-Nonspectrahedral-Hyperbolicity-Cone-October-5-2026/build/sections/introduction.tex) gives a homogeneous real pencil of order 100 with 307 auxiliary variables. We give the entire equivalence for the same closed cone with a pencil of order **36** and **24** auxiliary variables. Padding with a zero block and unused variables also proves the stated sizes. Both pencils are supplied explicitly.

The key observation is that the two complex columns of the matching witness in the [manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/An-Exact-Semidefinite-Lift-of-a-Nonspectrahedral-Hyperbolicity-Cone-October-5-2026/build/sections/matching.tex) have opposite one-sided Fourier supports. The converse needs only the corresponding test vectors. V30 extracted their real span from 481 formal coefficient vectors. The reported savings are relative to this manuscript's construction. We make no claim of priority, optimality or runtime gains.

## 1. Statement

Write $\mathbb S^n$ for the real symmetric matrices of order $n$. Define

$$Q(y)=\begin{pmatrix}
 y_1^2+y_2^2&-y_1y_2&-y_1y_3\\
 -y_1y_2&y_2^2+y_3^2&-y_2y_3\\
 -y_1y_3&-y_2y_3&y_3^2+y_1^2
\end{pmatrix},\quad
\Phi_y\begin{pmatrix}a&r^T\\r&T\end{pmatrix}
=\begin{pmatrix}\mathrm{tr}(Q(y)T)&-r^TQ(y)\\-Q(y)r&aQ(y)\end{pmatrix}.$$

Let $x=(X,Z,y)\in\mathbb S^4\times\mathbb S^4\times\mathbb R^3$, $e=(I_4,I_4,0)$ and

$$p(x)=\det\big((\det X)Z-\Phi_y(\mathrm{adj}\,X)\big).$$

Let $K$ be the set of $x$ for which every root of $p(te-x)$ is real and nonnegative, counting zero as allowed.

**Claim.** The polynomial is hyperbolic in direction $e$. There are explicitly specified real symmetric matrices of order 36 such that for every real input

$$x\in K\quad\Longleftrightarrow\quad
 \exists v\in\mathbb R^{24},\quad
 \sum_{i=1}^{23}x_i A_i+\sum_{j=1}^{24}v_jB_j\succeq0.$$

We use the two upper triangles in lexicographic order followed by the three entries of $y$. This proof does not use the companion result that the cone is nonspectrahedral in its original coordinates.

## 2. Angular factor and slice

For $w=\exp(i\theta)$, $c=\cos\theta$, $s=\sin\theta$, put $Y=(\eta c,\eta s,\xi)$. Every $y$ occurs this way. For a complex matrix with two columns, a tilde replaces each column by its real and imaginary parts, in that order. Use the manuscript's angular factor

$$F(w,\eta,\xi)=\frac{1}{\sqrt2}\begin{pmatrix}
 -\eta w^{-1}&-\eta w\\
 \eta s w^{-2}+i\xi&\eta s w^2+i\xi\\
 \eta c w^{-2}+\xi&-\eta c w^2+\xi
\end{pmatrix}.$$

The first exact identity checked below is $\widetilde F\widetilde F^T=\mathrm{Re}(FF^*)=Q(Y)$. With $r_j$ the four real columns define

$$B(r)=\begin{pmatrix}0&r^T\\-r&0\end{pmatrix},\quad
 \mathcal B=(B(r_1)^T,\ldots,B(r_4)^T)^T,\qquad
 L=\begin{pmatrix}I_4\otimes X&\mathcal B\\\mathcal B^T& Z\end{pmatrix}.$$

Block multiplication gives $\sum_j B(r_j)^T W B(r_j)=\Phi_Y(W)$ for symmetric $W$. Indeed the upper left entry sums $r_j^TT r_j$ and the other blocks follow immediately from $\sum_jr_jr_j^T=Q(Y)$. The separate checker verifies the 60 pairs of symmetric basis elements for $W$ and the Gram matrix.

For invertible $X$ the block determinant gives

$$\det L=(\det X)^4\det(Z-\Phi_Y(X^{-1}))=p(X,Z,Y).$$

Both sides are polynomials in the slice coordinates, so this equality extends to singular $X$. The pencil takes value $I_{20}$ at $e$. Hence $p(te-x)=\det(tI_{20}-L)$ on the slice. Symmetry gives real roots and $p(e)=1$. The exact membership criterion is $L\succeq0$.

## 3. The matching witness

Set $Q(y,z)=(Q(y+z)-Q(y)-Q(z))/2$. For any symmetric real $S$ of order three and any $z=(\tau\cos\alpha,\tau\sin\alpha,\rho)$ we need $C(w)$ with

$$\widetilde C\widetilde C^T=Q(z),\qquad
 \mathrm{Re}\,\mathrm{tr}(F^*SC)=\mathrm{tr}(S Q(Y,z)).$$

Write $a=\exp(i\alpha)$, $R=F(a,\tau,\rho)$, $N=SR$, and $(p_+,p_-)=N_{3,:}-i N_{2,:}$ with one-based row numbers. Define

$$g=p_++\overline{p_-},\quad h=p_+-\overline{p_-},\quad
 \Delta=|g|^2+|h|^2,\quad \kappa=a^2 w^{-2},$$
$$A=|g|^2+|h|^2\kappa,\quad B=gh(1-\kappa),\quad
 M=\begin{pmatrix}A&\overline B\\-B&\overline A\end{pmatrix}.$$

If $\Delta>0$ take $C=RM/\Delta$. The identity $MM^*=\Delta^2 I$ proves the Gram property. For the second identity the executable certificate expands the cleared equality for completely symbolic parameters. The following are exact instructions for reproducing the finite algebraic step.

1. Work over the Gaussian integers with independent real indeterminates $\eta,\xi,\tau,\rho$ and the six symmetric entries of $S$, adjoining Laurent variables $w,a$. Conjugation negates $i$ and inverts $w,a$. Substitute $2c=w+w^{-1}$ and $2s=i(w^{-1}-w)$ and the same formulas at $a$.
2. Put $F'=2\sqrt2 F$, $R'=2\sqrt2 R$. Build $M',\Delta'$ from $R'$ by the same rule, and $C'=R'M'$. Put $Y'=2Y$, $z'=2z$. The prime on $M,\Delta$ scales each by eight.
3. Expand both sides of each of the following identities, collect equal Laurent monomials and compare integer coefficients. Here $T(U)=U+\overline U$ acts entrywise.

$$T(F'F'^*)=4Q(Y'),\qquad M'M'^*=(\Delta')^2 I,$$
$$T(C'C'^*)=4(\Delta')^2Q(z'),$$
$$T(\mathrm{tr}(F'^* S C'))=
2\Delta'\,\mathrm{tr}\big(S[Q(Y'+z')-Q(Y')-Q(z')]\big).$$

The four differences have empty coefficient lists in **algebra95.py**. The standalone replay performs the matrix products over the supplied exact coefficient ring. The common sides have 21, 442, 3129 and 348 terms respectively, counting entries separately. Since $C'=2\sqrt2\Delta'C$, division gives the required identities for every parameter with $\Delta>0$. No sample of angles or real matrices is used for this step.

If $\Delta=0$ and $z=0$, take $C=0$. Otherwise row two or row three of $R$ is nonzero since the corresponding diagonal entries of $Q(z)$ sum to $z_1^2+z_2^2+2z_3^2>0$. Choose $S_0$ projecting onto that row. Its pair $(g,h)$ is nonzero. For $S+t S_0$ with $t=1,2$, the two pairs are multiples of the pair for $S_0$, because $g=h=0$ for $S$. Thus $M/\Delta$ is identical for these two choices. The same $C$ works for both. Subtract the second pairing identity from twice the first to get the identity for $S$. This covers the degenerate case without forming a quotient by zero.

**Crucial restriction.** In both cases the first column of $C$ has only frequencies $0,-2$, and the second only $0,2$. This follows from the two columns of $M$, because $R$ is constant in $w$. It also holds for the perturbation argument just given.

## 4. The smaller finite pencil

Arrange the first sixteen components of a real test vector $q$ into four consecutive blocks of length four. For each within-block position take the four real components across blocks to be the realification of

$$(a_0+a_1 w^{-2},\, b_0+b_1 w^2),\qquad a_0,a_1,b_0,b_1\in\mathbb C.$$

Use independent coefficients at each position. The bottom four components are arbitrary real constants. This defines a space $V$ of real dimension $4\cdot8+4=36$.

Consider $q^TLq$ for $q\in V$. The four top blocks pair through real parts of Hermitian products in matching columns, so their frequencies are differences within each of $\{0,-2\}$ and $\{0,2\}$. The same pairing with $F$ gives the cross term. Its $\eta$ frequencies in the first and second columns of $F$ are respectively $\{-1,-3\}$ and $\{1,3\}$, and its $\xi$ frequencies are zero. Thus only the following real coefficients are needed. Each positive frequency means a cosine and a sine.

| Coordinate | Frequencies | Count |
|---|---|---:|
| Ten entries of $X$ | 0, 2 | 30 |
| Ten entries of $Z$ | 0 | 10 |
| $\eta$ | 1, 3 | 4 |
| $\xi$ | 0, 2 | 3 |
| **Total** | | **47** |

Take a real linear functional $\Lambda$ on this 47-dimensional function space. Prescribe its values on the constant-frequency entries of $X,Z$ and on $\eta c,\eta s,\xi$ to be the desired output $X,Z,y$. The other 24 values are free. In a fixed basis $q_i$ of $V$, the matrix with entries $\Lambda(q_i^TLq_j)$ is homogeneous linear in these 47 coordinates. Its positive semidefiniteness is precisely positivity on all tests in $V$.

## 5. Both implications, including singular inputs

If $x\in K$ choose the angular representation of $y$ and let $\Lambda$ evaluate at that angle and the given slice coordinates. The slice is positive semidefinite, so this is a feasible lift.

Conversely assume a feasible functional. Constant top tests give $X\succeq0$. For any $u=(u_0,u')\in\mathbb R^4$ put $J=(u',-u_0I_3)$, so $B(r)u=J^Tr$. Fix symmetric $D$ of order four and take $S=JDJ^T$ in the matching identity, with $z=y$ fixed at the output. If $b_j$ are the four columns of $\widetilde C$, use top blocks $-DJ^T b_j$ and bottom block $u$. This is in $V$ since the same real matrix acts on all four columns. The top contribution uses the constant Gram $Q(y)$ and the cross term uses the second matching identity. Applying $\Lambda$ yields

$$0\le u^TZu+\mathrm{tr}(JDXDJ^TQ(y))-2\mathrm{tr}(JDJ^TQ(y)).$$

Here the cross term before applying $\Lambda$ was linear in $Y$, and $\Lambda(Y)=y$. Now choose $D=(X+\epsilon I)^{-1}$ for any $\epsilon>0$. Using $DXD=D-\epsilon D^2$ gives

$$u^T(Z-\Phi_y(D))u\ \ge\ \epsilon\,\mathrm{tr}(JD^2J^TQ(y))\ \ge\ 0.$$

The last inequality follows from $Q(y)\succeq0$. The slice Schur complement gives $L(X+\epsilon I,Z,y)\succeq0$ for every $\epsilon>0$ at any fixed angular representation of $y$. Let $\epsilon$ decrease to zero. The slice remains positive semidefinite by continuity of each quadratic form. This takes a limit only in a fixed matrix space. It never assumes that a linear image of a closed cone is closed. Section 2 now gives $x\in K$, proving the claim.

## 6. Files and checking boundary

The original test space in the [paper's construction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/An-Exact-Semidefinite-Lift-of-a-Nonspectrahedral-Hyperbolicity-Cone-October-5-2026/build/sections/lift.tex) allows every component in the five real harmonics through frequency two. It contains $V$. A functional on the 47 coordinates extends by evaluation for the forward implication, and any feasible full functional restricts to the smaller tests for the reverse implication. Equivalently one may simply use the same two proofs with the larger space. Thus the supplied 100 by 100 pencil also works on the whole closed cone.

The JSON pencils use a fixed congruence and a common positive scale to obtain integer data. Replace $L$ by $4\,\mathrm{diag}(\sqrt2 I_{16},I_4)L\,\mathrm{diag}(\sqrt2 I_{16},I_4)$ and double the five real harmonics in the test basis. The top rescaling preserves $V$. The first 23 matrices are the output coordinates. The rest are auxiliary. Each upper triangle lists zero-based row, column and integer coefficient. Reflect off-diagonal entries without halving. The harmonic index is 0 for the constant, $2k-1$ for cosine and $2k$ for sine.

**check95.py** reconstructs the full matrix at fifteen distinct unit-circle points using integer arithmetic on the rational half-angle parametrization. Each entry has Laurent degree at most seven. Multiplication by $w^7$ gives an ordinary polynomial of degree at most fourteen, so the fifteen comparisons are conclusive. The checker verifies the test span and all 330 coefficient congruences against the smaller pencil, treating omitted coefficients as zero. It rejects altered coefficients and a zero projection.

The symbolic adapter, the test-space restriction and the mathematical argument are part of this experiment. The original calculation used v30 for exact matrix products, basis extraction, rational rank and ordered coefficient checks. The public replay uses independent arithmetic routines. This is a computer-assisted proof with a written mathematical reduction. It is not a formal proof in Lean or an autonomous derivation from the PDF. The separate [Lean scope](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/095.md) describes the companion nonspectrahedrality result. No claim about the absence of proofs elsewhere is needed.


## Appendix. A second way to check the matching step by hand

For readers wishing to audit the symbolic calculation, there is also a short frequency argument, following the paper. Use the real pairing $(F,C)_S=\mathrm{Re}\,\mathrm{tr}(F^*SC)$, put $U=F(w,1,0)$ and $V=F(w,0,1)$, and write $M_0=M/\Delta$ for the normalized rotation. In the zero-denominator perturbation case use the rotation for $S_0$. Let $p=N_3-iN_2$, $m=N_3+iN_2$ and $n=N_1$, with the subscripts indicating rows. Use a hat for right multiplication by $M_0$.

Direct expansion gives $\widehat p_++\overline{\widehat p_-}=g$ and $\widehat p_+-\overline{\widehat p_-}=h\kappa$. These follow by inserting $A,B$ in $gA+\overline h B$ and $hA-\overline g B$ and cancelling $\Delta$. If $g=h=0$ both identities hold since $p=0$. Consequently $\sqrt2(V,C)_S=\mathrm{Re}(g)$ is constant. Expanding the two columns of $U$ gives

$$\sqrt2 (U,C)_S=\mathrm{Re}\left(
 \frac{w^3}{2}h\kappa+w\left(
 \frac{\widehat m_+}{2}-\widehat n_+
 -\frac{\overline{\widehat m_-}}{2}-\overline{\widehat n_-}
 \right)\right).$$

Only the first harmonic survives. The bracket has frequencies $0,-2$ and $w^3\kappa=a^2w$. At $\theta=\alpha$ the rotation is identity. Polarizing the angular Gram equation on this fixed plane identifies the two pairings there. The constant one is therefore correct everywhere.

For $\tau\ne0$, differentiate the constant Gram identity for $C$ at $\alpha$ to get $(R,C')_S=0$, where primes in this appendix mean angular derivatives. Also $(V,C')_S=0$, hence $(U(\alpha),C')_S=0$. Differentiating the angular Gram identity for $\tau U+\rho V$ and dividing by $2\tau$ now shows that the derivative of $(U,C)_S$ matches that of $\mathrm{tr}(S Q((c,s,0),z))$ at $\alpha$. Two first harmonics agreeing there in value and derivative coincide. This proves the pairing for $\tau\ne0$. To include vertical $z$ in this argument, approximate it by nonvertical vectors. For fixed $S$, the entries of the rotations are uniformly bounded by one and have a fixed finite frequency support, so their Fourier coefficients are bounded. Take a convergent subsequence of those finitely many coefficients and pass to the identities. The direct Laurent proof covers this case without a limit.
