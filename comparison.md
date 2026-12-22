# A non-collinear four-ghost-line comparison

## 1. Observable and result

We give a low-order test for [YM-D8](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-D8). The reference is the **ghost loop** in the log density with four labelled external gauge fields. Strip $g^4$ and the momentum delta. Multiply the projected coefficient by $128\pi^2$ and call the result $W$. The effective-action convention would reverse the sign. We use the scalar antighost dictionary, transverse Landau gauge and the scale before conversion to scheme X as in [the November assessment, sections 2 and 6](https://github.com/yang-mills-group/submissions/blob/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7/reviews/openai-20261104/docs/matching/november-matching-assessment.pdf).

The test uses the following incoming momenta, polarizations and adjoint colour vectors. Polarizations are intentionally **not normalized**. Use $\mathfrak{su}(2)$ with $[u,v]=u\times v$ in an oriented orthonormal frame. In a frame with structure constants $\lambda\epsilon_{abc}$ the four-vertex answer acquires the factor $\lambda^4$ for the same numerical coordinates.

| Leg | $p_i$ | $e_i$ | $h_i$ |
|---|---|---|---|
| 1 | $(1,1,0,0)$ | $(1,-1,1,1)$ | $(1,0,0)$ |
| 2 | $(0,-1,1,0)$ | $(1,1,1,1)$ | $(1,1,0)$ |
| 3 | $(-1,1,0,0)$ | $(1,1,-1,1)$ | $(0,1,0)$ |
| 4 | $(0,-1,-1,0)$ | $(1,0,0,1)$ | $(1,-1,0)$ |

Each $e_i\cdot p_i=0$, the four $p_i$ sum to zero, and every nonempty proper subset has nonzero sum. The external momenta span three dimensions. The logarithmic residue and the local classical Yang–Mills quartic vertex both vanish under this projection. Nevertheless the ghost-loop coefficient is nonzero. In the above units,

$$
-8.12304256663499\ \le W\le\ -8.12304256663498,\qquad W\le-121/20 .
$$

The second, weaker inequality follows independently by a pointwise polynomial bound and two elementary moments. The projected coefficient is independent of the mass scale. At infrared length $\rho$ the heat-kernel version satisfies

$$
W-W_\rho=-12\rho^{-4}-\frac{32}{3}\rho^{-6}+\frac{75}{2}\rho^{-8}+O(\rho^{-10}).
$$

Here and below lengths are in the inverse momentum unit of the table. [moments.md](moments.md) and [cutoff.md](cutoff.md) supply separate certificates for these claims.

This comparison applies to the scalar-antighost expansion of the five ordered histories at one loop. It provides finite targets for a reader extended to independent momenta, colours and polarizations. The frozen [GhostBoxSource.lean](https://github.com/yang-mills-group/submissions/blob/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7/reviews/openai-20261104/checks/matching/GhostBoxSource.lean) uses one repeated momentum, colour and coordinate polarization. We do not claim to have executed such an extended Lean reader. There is no conclusion about the full four-gluon vertex, a sum over exchange graphs, operator mixing or all-order scheme conversion.

## 2. Conventional determinant and the two cancellations

For a cycle $\sigma$ of labels starting with 1, write $a_j=e_{\sigma(j)}$, $F_i v=h_i\times v$, and $T_\sigma=\operatorname{tr}(F_{\sigma(1)}\cdots F_{\sigma(4)})$. Set $q_1=0$ and $q_{j+1}=q_j+p_{\sigma(j)}$ with cyclic indexing, so $q_5=0$. Define

$$
D_j=|k+q_j|^2,\qquad N_\sigma(k)=\prod_j a_j\cdot(k+q_j),\qquad
g_\sigma=N_\sigma/\prod_j D_j .
$$

Writing $M=-\partial\cdot D=M_0+g M_1$ gives the quartic log-determinant term $-\operatorname{Tr}[(M_0^{-1}M_1)^4]/4$. The four labelled differentiations leave six cyclic orders. A transverse vertex supplies $-iF_{\sigma(j)}$ times the corresponding scalar product. The two adjacent momenta give identical products since $a_j\cdot p_{\sigma(j)}=0$. Four factors of $-i$ multiply to one. Reversing the cyclic order transposes the colour product with four minus signs, and the loop substitution taking each edge momentum to its negative in the reversed routing has the same scalar value. Both orientations are already included.

The identity $F_a F_b=ba^\top-(a\cdot b)I$ gives $T_{abcd}=(h_a\cdot h_b)(h_c\cdot h_d)+(h_a\cdot h_d)(h_b\cdot h_c)$. On cycles $1234,1243,1324$ the traces are $0,-1,1$, respectively. Thus $\sum_\sigma T_\sigma=0$. In the same routing the leading homogeneous integrand at large momentum, $\prod_i(e_i\cdot k)/|k|^8$, is common to all cycles. Its cancellation is pointwise. Each soft point has two vanishing factors by transversality, so the quotient is bounded locally. In particular

$$
W=-\frac8{\pi^2}\int_{\mathbb R^4}\left(\sum_\sigma T_\sigma g_\sigma(k)\right)d^4 k
$$

is an absolutely convergent integral of the **sum**. Individual rational summands cannot be integrated separately without subtraction. Translating a routing changes a large-ball integral by at most a bounded-width shell times $O(R^{-4})$, hence by $O(R^{-1})$ at ball radius $R$.

For the local tree check write $P,Q,R$ for the products of the two colour dot products for partitions $12|34,13|24,14|23$. Use $A,B,C$ for the same polarization products. Expansion of the local quartic invariant $\sum_{\mu,\nu}|[A_\mu,A_\nu]|^2$ gives, up to a common factor,

$$
(Q-R)(B-C)+(P-R)(A-C)+(P-Q)(A-B).
$$

Here $(P,Q,R)=(-1,0,1)$ and $(A,B,C)=(4,0,4)$, giving zero. This removes a possible additive multiple of that local tree tensor. At the level of a single graph starting at $g^4$, a near-identity replacement $g=g_X+O(g_X^3)$ and field rescalings $1+O(g_X^2)$ preserve its leading coefficient. These two facts alone cannot eliminate every finite change to a full connected amplitude.

## 3. Independent dimensional calculation

For general nonexceptional transverse inputs define the normalized finite scalar for each cycle as the finite part of $128\pi^2\mu_{\rm DR}^{2\epsilon}\int g_\sigma\,d^D k/(2\pi)^D$, where $D=4-2\epsilon$ and $\mu_{\rm DR}^2=e^{\gamma_E}\bar\mu^2/(4\pi)$. Denote the average on the four-component probability simplex by $\langle f\rangle=6\int_{\Delta_3} f\,dx$ with one coordinate dropped. Set

$$
m=\sum x_j q_j,\quad V=\sum_{i<j}|q_i-q_j|^2 x_i x_j,\quad d_j=a_j\cdot(q_j-m),
$$

$$
S=\sum_{\rm pairings}(a_i\cdot a_j)(a_k\cdot a_l),\quad
B=\sum_{i<j}(a_i\cdot a_j)\prod_{l\ne i,j}d_l,\quad C=\prod_j d_j .
$$

The letters $B,C$ here denote polynomials in the simplex coordinates. With total Schwinger parameter $t$ the volume factor is $t^3dt\,dx$. Completing the square gives $e^{-tV}(4\pi t)^{-D/2}$ times the Gaussian moment $S/(4t^2)+B/(2t)+C$. The external vectors stay in the four physical dimensions. The Gaussian covariance is $I/(2t)$ on those components for every regulator. Integrating $t$ gives

$$
(4\pi\mu_{\rm DR}^2)^\epsilon
\left\langle
\frac S3\Gamma(\epsilon)V^{-\epsilon}
+\frac{2B}3\Gamma(1+\epsilon)V^{-1-\epsilon}
+\frac{4C}3\Gamma(2+\epsilon)V^{-2-\epsilon}
\right\rangle .
$$

At each corner $V$ is comparable to distance from the vertex and the simplex measure contributes a quadratic radial factor. Thus the parameter moments and their first regulator derivatives are locally integrable near $\epsilon=0$, including for the inverse square. Subtracting the pole gives

$$
F_\sigma=\left\langle \frac S3\log\frac{\bar\mu^2}{V}
+\frac{2B}{3V}+\frac{4C}{3V^2}\right\rangle,\qquad
W=-\sum_\sigma T_\sigma F_\sigma .
$$

The two shifted-numerator terms disappear in the common transverse collinear specialization. For the benchmark $S=8$ and $W=2(F_{1243}-F_{1324})$. The two channels have the same unordered distance data. The logarithmic term thus cancels even before quadrature, by relabelling simplex coordinates. Keeping the logarithmic term alone would incorrectly give zero.

For an independent four-dimensional identification one may subtract $\prod_i(e_i\cdot k)/(|k|^2+1)^4$ in every cycle. Its normalized regulated value is $(S/3)(4\pi\mu_{\rm DR}^2)^\epsilon\Gamma(\epsilon)$ by the same Gaussian calculation. Its finite part is $(S/3)\log\bar\mu^2$. The differences decay as $O(|k|^{-5})$. To justify continuity in $D$, one can integrate the Feynman-parameter representation of the difference, shifting the reference by $m$ in each integrand. In four dimensions the shift incurs the vanishing shell error above, uniform in $m$. For the fourth Gaussian moment the subtracted integrand has the extra factor $e^{-tV}-e^{-t}$ at small $t$. The lower moments are already integrable there. At large $t$ the simplex bounds just given apply. This reproduces the same finite part. The reference terms cancel in the primary projection.

## 4. Ordered scales and the finite reader

Use the conventions of the [pinned source](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/MS/ScaleForest/Glue.lean) and the [one-loop assessment](https://github.com/yang-mills-group/submissions/blob/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7/reviews/openai-20261104/docs/matching/november-matching-assessment.pdf). This section states the reduction explicitly so that it can be tested independently of formal evaluator code.

Take the five ordered binary trees with four $KAc$ leaves, three ghost bridges and a ghost closure. Restrict $K=-\partial\bar c$, with no external antifields. The [source history argument of #4807](https://github.com/Greyyy-HJC/PC-141/blob/260cfbe64dcebd58946ad981a367abfada291611/histories.md) uses only species and labels and applies unchanged. In the scalar dictionary write $b=\bar c$. A leaf has sign $+$ for odd order $bc$ and $-$ for $cb$. An ordered line has sign $+$ for $cb$ and $-$ for $bc$. At a bridge take the stable split of the external word, with sign for inversions of odd letters. Insert the two new endpoints at the heads of the two words. The right one crosses the remaining odd letter on the left, contributing another minus sign. The factor two in the bridge cancels the ordered bulk factor $1/2$. Every half-line retains its own $1/2$.

[sectors.py](sectors.py) enumerates the trees, external assignments, both end choices and all consistent rankings. The old odd endpoints of an open tree split one per child, with species opposite the new endpoint on that child. The even letters have a unique stable split for each assignment of labels to the leaves. Each bridge momentum equals the negative net left momentum before insertion. Treating the closure momentum as an indeterminate four-vector, the script checks its affine coefficient and all offsets at every leaf. Traverse from the antighost to the ghost at a vertex, then to the next antighost. Net momentum zero at the vertex forces precisely $q_{j+1}-q_j=p_{\sigma(j)}$. The internal colour metric identifies the outgoing ghost index with the next antighost index, giving the ordered trace. Relabelling at the closure may translate the loop origin. There is no remaining commutativity assumption on the matrices.

There are 384 contractions per tree before strict ranking. For a bridge the two internal rankings interleave, and the new line comes last. The closing line is last overall. After interleaving there are 2304 terms, sixteen of sign $-$ and weight magnitude $1/16$ for each of the six cycles and 24 permutations of the four edge scales. For fixed cycle and ranking the scalar factors and trace agree term by term. Thus the sign and multiplicity of the summed sector are exactly those of the determinant.

For a compact scale range $0<a<r<\rho$ the line density is $2r^3 D e^{-r^2D}\,dr$, with $D$ the corresponding squared momentum here. Its integral is $(H(a^2D)-H(\rho^2 D))/D$ where $H(u)=(1+u)e^{-u}$. The rank cells cover the four-scale cube up to ties of zero measure. Compact positive scales give Gaussian domination. At fixed scales the split radial variable $s$ in the orthogonal complement enters the four lines only through a polynomial of degree at most four in $s^2$ times $e^{-A s^2}$, $A=\sum r_j^2$. The numerator uses physical external polarizations only. The ghost line contributes no extra vector trace. For $z=-\epsilon$ the split-radial rule on each monomial gives

$$
-\frac1{\Gamma(1+z)}\int_0^\infty s^{2z}
\frac{d}{ds}\left(s^{2j}e^{-A s^2}\right)ds=(z)_j A^{-z-j}.
$$

Here $(z)_0=1$. The identity follows by differentiating and using the gamma recurrence, also for $j=0$ treated directly. It holds through $z=0$ in a complex neighbourhood. With the source measure factor $(4\pi)^{-z}$ it matches the continued Gaussian moments, including regulator derivatives. No inference from agreement only at integer dimensions is necessary.

For clarity about the ultraviolet limit, put $t_j=r_j^2$, $T=\sum t_j$ and $x_j=t_j/T$. Before integration, the extra line factors are $\prod t_j D_j$. Rescaling loop momentum by $T^{-1/2}$ gives $T^3 dT\,dx$ from the scales, $T^{-2+\epsilon}$ from the loop measure and at worst $T^{-2}$ from the numerator. The line factors are polynomials in the rescaled momentum and bounded external shifts times $\prod x_j$. After Gaussian integration the coefficients are bounded on the closed simplex, uniformly on compact regulator sets. The bound $O(T^{-1+\Re\epsilon})$ permits removal of $a$ at fixed $\rho$ for small positive $\Re\epsilon$. For the primary sum, the leading rescaled integrand is independent of the routing and proportional to $\sum T_\sigma=0$ **before** setting the regulator to zero. The error has an extra $O(\sqrt T)$ by the bounded shifts and polynomial Gaussian moments. Thus this summed test is regular across zero and has no pole times an evanescent factor.

The finite-length result therefore uses $\prod_j(1-H(\rho^2D_j))$ multiplying $g_\sigma$. One direct check of this continuation is to expand the numerator of each regulated line as $H(a^2D)-H(\rho^2D)$ and use
$$
\frac{H(bD)}{D}=\int_b^\infty e^{-tD}\,dt+b e^{-bD}.
$$
Here $b$ is a squared length. After the Gaussian average, each line insertion $t_j D_j$ is obtained by applying $-t_j\partial_{t_j}$ to the corresponding exponential before averaging. Integrate by parts at fixed other positive times, after taking the ultraviolet limit with $0<\Re\epsilon<1$. The lower boundary term vanishes since the other times keep the Gaussian regular there. At intermediate stages each remaining factor $t_iD_i$ is bounded in the rescaled Gaussian moments as above. Terms without upper boundary contributions obey the same integrable small-$T$ power count. A boundary term at $\rho^2$ keeps $T$ away from zero. This justifies successive integrations by parts and gives the identity above by subtraction.

The uncut term now has the Schwinger representation of section 3. Every correction has at least one lower bound or point mass at positive squared length $\rho^2$. This removes the small-$T$ divergence. For large $T$, the exponent contains $\sum_{i<j}t_it_j|q_i-q_j|^2/T$. With $t_j$ maximal this bounds the damping exponent below by a positive multiple of the sum of the other three parameters. Only the largest need be integrated to infinity without exponential decay, where $T^{-2+\Re\epsilon}$ is integrable near zero regulator. Hence the corrections can be evaluated at $D=4$ spacetime dimensions. Their exact sum is the cutoff difference in [cutoff.md](cutoff.md).

The pinned comparison source proves `tree_pole` for the proper trees and `finite_reading` for each final closure. We use the associated pure-pole prescription in the physical scale coordinate $\log\bar\mu+(\gamma_E-\log(4\pi))/2$. The argument here is a written comparison of the expanded rules, with exact discrete and integral checks. The map from the full source's tensor operations to those rules is not machine-checked here.
